"""Per-glacier melt_f calibration by scan + bisection (round 5).

Replaces OGGM's run_dynamic_melt_f_calibration for our long transient runs.
Why (2026-10-24, see CLAUDE.md): in a run from DYN_YS to 2025, the 2000-2020
mass balance responds to melt_f non-monotonically and mostly the "wrong" way
(a higher melt_f gives a smaller glacier and less mass loss). OGGM's local
search starts in the static direction with steps of ~0.3, and gets trapped by
small bumps and local optima. Solutions often exist 1-1.5 melt_f units away.

Method, per glacier, temp_bias and prcp_fac fixed (static calibration):
1. Scan: one run per melt_f in GRID (plus the static melt_f). Each run goes
   from ys to the end of the climate, from the RGI-date flowlines, and gives
   the 2000-2020 dmdtda (mass change / RGI area, as OGGM), the volume at the
   inversion's reference year and the area at the RGI date. A run that errors
   (e.g. domain exit) is a missing point.
2. Brackets: neighbouring scan points (non-missing) where the mismatch
   (model - target) changes sign. A scan point already within tolerance is a
   root as well.
3. Choice between several roots: SELECT = 'volume' (default) takes the root
   whose (interpolated) volume ratio V/V_inv is closest to 1; 'static' takes
   the one closest to the static melt_f.
4. Bisection (Illinois / regula falsi) inside the chosen bracket until
   |mismatch| <= tolerance (ref error x err_scaling) or MAX_BISECT runs.
5. No sign change at all: the scan point with the smallest |mismatch|.
6. A final run with the chosen melt_f, written with output_filesuffix (the
   run we keep), and melt_f written to the gdir settings.

Returns a dict of diagnostics (one row of dyn_calib_reg11.csv), with the
scan curves as compact strings for later analysis.
"""
import logging
import numpy as np
import xarray as xr

from oggm import entity_task, tasks
from oggm.core.massbalance import MonthlyTIModel, MultipleFlowlineMassBalance

log = logging.getLogger(__name__)

GRID = np.arange(2.0, 10.01, 1.0)
MAX_BISECT = 8


def _run(gdir, melt_f, ys, filesuffix, yr0, yr1, vol_yr, rgi_yr):
    """One transient run; returns (dmdtda, V(vol_yr), A(rgi_yr)) or raises."""
    mb = MultipleFlowlineMassBalance(gdir, mb_model_class=MonthlyTIModel,
                                     melt_f=melt_f)
    tasks.run_from_climate_data(gdir, ys=ys, output_filesuffix=filesuffix,
                                mb_model=mb)
    with xr.open_dataset(gdir.get_filepath('model_diagnostics',
                                           filesuffix=filesuffix)) as ds:
        ds = ds.load()
    m = ds['mass_kg']
    dmdtda = float((m.sel(time=yr1) - m.sel(time=yr0)) / gdir.rgi_area_m2 /
                   (yr1 - yr0))
    vol = float(ds['volume_m3'].sel(time=vol_yr))
    area = float(ds['area_min_h_m2'].sel(time=rgi_yr))
    return dmdtda, vol, area


@entity_task(log)
def scan_calib(gdir, ys=1500, err_scaling=0.2, hug_shift=0.,
               select='volume', output_filesuffix='_hist_dyn_calib'):
    """Scan + bisection melt_f calibration of one glacier (see module doc).

    Parameters
    ----------
    ys : int
        start year of every run (from the RGI-date flowlines)
    err_scaling : float
        tolerance = Hugonnet error x err_scaling
    hug_shift : float
        added to the Hugonnet target (kg m-2 yr-1)
    select : str
        'volume' or 'static': how to choose between several roots
    output_filesuffix : str
        suffix of the final run (the one we keep)
    """
    ref = dict(gdir.observations['ref_mb'])
    target = float(ref['value']) + hug_shift
    tol = float(ref['err']) * err_scaling
    y0, y1 = ref['period'].split('_')
    yr0, yr1 = int(y0[:4]), int(y1[:4])
    rv = gdir.observations['ref_volume_m3']
    v_inv, vol_yr = float(rv['value']), int(rv['year'])
    rgi_yr = int(gdir.rgi_date)
    mf_static = float(gdir.settings['melt_f'])
    tmp = '_scan_tmp'

    cache = {}  # melt_f -> (mismatch, v_ratio, a_ratio, err)

    def evaluate(mf):
        mf = float(np.round(mf, 4))
        if mf in cache:
            return cache[mf]
        try:
            d, v, a = _run(gdir, mf, ys, tmp, yr0, yr1, vol_yr, rgi_yr)
            out = (d - target, v / v_inv, a / gdir.rgi_area_m2, '')
        except Exception as e:  # missing point (domain exit, ...)
            out = (np.nan, np.nan, np.nan, f'{type(e).__name__}: {e}'[:120])
        cache[mf] = out
        return out

    # 1. scan
    pts = sorted(set([float(np.round(x, 4)) for x in GRID] + [round(mf_static, 4)]))
    for mf in pts:
        evaluate(mf)

    # 2. roots / brackets
    ok = [mf for mf in pts if np.isfinite(cache[mf][0])]
    hits = [mf for mf in ok if abs(cache[mf][0]) <= tol]
    brackets = [(a, b) for a, b in zip(ok[:-1], ok[1:])
                if np.sign(cache[a][0]) != np.sign(cache[b][0])
                and a not in hits and b not in hits]

    def lin_root(a, b):
        ma, mb_ = cache[a][0], cache[b][0]
        w = ma / (ma - mb_)
        return a + w * (b - a), cache[a][1] + w * (cache[b][1] - cache[a][1])

    cands = [(mf, cache[mf][1], 'hit') for mf in hits] + \
            [(*lin_root(a, b), (a, b)) for a, b in brackets]
    n_roots = len(cands)
    status = ''
    n_bisect = 0
    if not cands:
        if ok:
            best = min(ok, key=lambda x: abs(cache[x][0]))
            status = 'no root: best scan point'
        else:
            best = mf_static
            status = 'all scan runs failed'
    else:
        # 3. choose
        if select == 'volume':
            cands.sort(key=lambda c: abs(c[1] - 1) if np.isfinite(c[1]) else 1e9)
        else:
            cands.sort(key=lambda c: abs(c[0] - mf_static))
        mf_c, _, how = cands[0]
        if how == 'hit':
            best, status = mf_c, 'converged (scan point)'
        else:
            # 4. Illinois bisection
            a, b = how
            fa, fb = cache[a][0], cache[b][0]
            best = a if abs(fa) < abs(fb) else b
            status = 'bracket not resolved'
            side = 0
            for n_bisect in range(1, MAX_BISECT + 1):
                c = b - fb * (b - a) / (fb - fa)
                fc = evaluate(c)[0]
                if not np.isfinite(fc):
                    status = 'run error inside bracket'
                    break
                if abs(fc) < abs(cache[best][0]):
                    best = float(np.round(c, 4))
                if abs(fc) <= tol:
                    status = 'converged (bisection)'
                    break
                if np.sign(fc) == np.sign(fb):
                    b, fb = c, fc
                    if side == -1:
                        fa /= 2
                    side = -1
                else:
                    a, fa = c, fc
                    if side == 1:
                        fb /= 2
                    side = 1

    # 6. final run with the chosen melt_f, kept under output_filesuffix
    best = float(best)
    final_err = ''
    try:
        d, v, a = _run(gdir, best, ys, output_filesuffix, yr0, yr1, vol_yr,
                       rgi_yr)
        mis, vr, ar = d - target, v / v_inv, a / gdir.rgi_area_m2
    except Exception as e:
        mis = vr = ar = np.nan
        final_err = f'{type(e).__name__}: {e}'[:120]
    gdir.settings['melt_f'] = best

    curve = ';'.join(f'{mf:g}:{cache[mf][0]:.0f}:{cache[mf][1]:.2f}'
                     if np.isfinite(cache[mf][0]) else f'{mf:g}:nan:nan'
                     for mf in pts)
    return {
        'used_spinup_option': 'scan: ' + status,
        'status': status,
        'melt_f_before_dynamic_calibration': mf_static,
        'melt_f': best,
        'dmdtda_mismatch_dynamic_calibration_reference': target,
        'dmdtda_dynamic_calibration_given_error': tol,
        'dmdtda_mismatch_with_initial_melt_f': cache[round(mf_static, 4)][0],
        'dmdtda_mismatch_dynamic_calibration': mis,
        'within_tol': bool(abs(mis) <= tol) if np.isfinite(mis) else False,
        'v_ratio': vr,
        'v_ratio_static': cache[round(mf_static, 4)][1],
        'a_rgi_ratio': ar,
        'n_roots': n_roots,
        'n_runs': len(cache) + 1,
        'n_bisect': n_bisect,
        'n_failed_scan': sum(1 for mf in pts if not np.isfinite(cache[mf][0])),
        'scan_curve': curve,
        'scan_errors': '|'.join(sorted(set(cache[mf][3] for mf in pts
                                           if cache[mf][3])))[:300],
        'final_error': final_err,
        'hug_shift': hug_shift,
    }

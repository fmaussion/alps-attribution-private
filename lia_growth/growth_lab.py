"""Idealised LIA growth experiments: OGGM bed geometry / Glen A vs Henz et al. 2025.

No LMR forcing, no calibration: each glacier starts from its RGI-date flowline (round 7
L5 gdir, a5v10 top particle) and grows under a slowly lowered steady MB (quasi steady
state, as Henz et al. did with IGM). The trajectory V(A) is compared with the LIA
outline area and the Henz volume (notes/lia_growth.md).

MB models (both: one scalar control, lowered slowly after a hold at the RGI-geometry
balance value):
- `lin`: the Henz et al. profile, 0.005 / 0.009 m ice per m above / below the ELA,
  accumulation capped at 2 m ice / yr. Control = ELA (m), lowered by RATE['lin'] m / yr.
  Like for like with Henz: same MB, so the differences are bed + dynamics.
- `cmb`: OGGM's MonthlyTIModel of the gdir (calibrated melt_f, prcp_fac, temp_bias),
  mean annual MB over 1991-2020 (a ConstantMassBalance, BE + LAPrec era, no LMR), with a
  temperature shift. Control = dT (K), lowered by RATE['cmb'] K / yr.

Geometry configs (CONFIGS): any combination of
- lam:       trapezoid lambda of the glacier part, scalar or (lo, hi): linear in the
             normalised RGI-date surface elevation along the flowline (0 = terminus,
             1 = top). Anything else than OGGM's 12 redoes the inversion (per point).
- alpha:     no rectangular fallback: where the lambda trapezoid has no solution, a
             trapezoid with bottom width alpha * w and its own lambda (1 - alpha) w / h.
             None = OGGM's rectangle (lambda 0).
- vol_fac:   factor on the inversion reference volume (deeper / shallower bed).
- lam_ds:    lambda of the ice-free valley trapezoid (bottom width refit to the terrain
             cross-section, as OGGM does); w0_min its minimum bottom width (OGGM 50 m).
- glen_a_fac: factor on the inversion glen_a, forward run only (the bed stays).
The inversion glen_a is always refit to the reference volume (x vol_fac), fs = 0.
"""
import os
import sys
import copy
import warnings

import numpy as np
import pandas as pd
from scipy.optimize import brentq

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(f'{HERE}/..')
for p in (f'{ROOT}/lia_geometry',):   # OGGM fmaussion/oggm@adapbs: PYTHONPATH or pip
    if p not in sys.path:
        sys.path.insert(0, p)
warnings.filterwarnings('ignore')

import glacier_lab as lab                                         # noqa: E402
from oggm import cfg                                              # noqa: E402
from oggm.core import centerlines                                 # noqa: E402
from oggm.core.inversion import sia_thickness_via_optim           # noqa: E402
from oggm.core.flowline import MixedBedFlowline, SemiImplicitModel  # noqa: E402
from oggm.core.massbalance import MassBalanceModel, MonthlyTIModel  # noqa: E402

SEC = 365.25 * 86400
HMIN = 2.                                 # ice thicker than this counts as area
HENZ = dict(acc=0.005, abl=0.009, cap=2.)  # m ice / m, m ice / yr
CMB_YEARS = (1991, 2020)
DT_GRID = np.arange(-5, 2.001, 0.05)
Z_GRID = np.arange(0, 5500.1, 10.)
HOLD = 100                                # years at the balance value before the ramp
RATE = dict(lin=0.25, cmb=0.002)          # m / yr (Henz: 0.125-0.25), K / yr
SNAP = 10                                 # flowline snapshot every SNAP years

CONFIGS = {
    'ref': {},
    'gA025': dict(glen_a_fac=0.25),
    'gA05': dict(glen_a_fac=0.5),
    'gA2': dict(glen_a_fac=2.),
    'vf08': dict(vol_fac=0.8),
    'vf12': dict(vol_fac=1.2),
    'nr02': dict(alpha=0.2),
    'nr005': dict(alpha=0.05),
    'v4': dict(lam_ds=4.),
    'v2': dict(lam_ds=2.),
    'el4_12': dict(lam=(4., 12.), alpha=0.2),
    'el2_12': dict(lam=(2., 12.), alpha=0.2),
    'el4_20': dict(lam=(4., 20.), alpha=0.2),
    'el12_20': dict(lam=(12., 20.), alpha=0.2),
    'nr02v4': dict(alpha=0.2, lam_ds=4.),
    'el4_20v4': dict(lam=(4., 20.), alpha=0.2, lam_ds=4.),
    'ref_r05': dict(rate_fac=0.5),        # half the ramp rate: quasi steady state?
    # round 2 (2026-11-06): stiffer ice (terminus up) + narrow valley (terminus down)
    'gA05v4': dict(glen_a_fac=0.5, lam_ds=4.),
    'gA05nr02v4': dict(glen_a_fac=0.5, alpha=0.2, lam_ds=4.),
    'gA025nr02v4': dict(glen_a_fac=0.25, alpha=0.2, lam_ds=4.),
}


# ----------------------------------------------------------------------------- geometry
def _solve_h(slope, w, flux, lam, alpha, settings, glen_a):
    """SIA thickness of one point with a lambda trapezoid, or the alpha fallback.
    Returns (h, lambda used)."""
    try:
        h = sia_thickness_via_optim(slope, w, flux, settings=settings, shape='trapezoid',
                                    t_lambda=lam, glen_a=glen_a, fs=0.)
        return h, lam
    except ValueError:
        pass
    # no solution: section of a trapezoid with bottom width alpha * w == a rectangle of
    # width (1 + alpha) / 2 w (alpha None: OGGM's rectangle)
    a = 1. if alpha is None else alpha
    h = sia_thickness_via_optim(slope, (1 + a) / 2 * w, flux, settings=settings,
                                shape='rectangular', glen_a=glen_a, fs=0.)
    if h <= 0:        # tiny flux at the top: no ice
        return 0., lam
    return h, (1 - a) * w / h


def _filter_terminus(h, lam, w, hgt, ds_sfc, n_smoothing=5, min_ice_thick=1.,
                     max_depression=5.):
    """OGGM's filter_inversion_output with per-point lambdas (elevation bands)."""
    h, lam = h.copy(), lam.copy()
    if len(h) < 3:    # as OGGM: too few points to filter
        return h
    n_smoothing = min(n_smoothing, len(h) - 1)
    sl = slice(len(h) - n_smoothing, len(h))
    bed = hgt[sl] - h[sl]
    if ds_sfc[0] - bed[-1] > max_depression:
        d = np.abs(np.diff(ds_sfc[:5]))
        new_last = ds_sfc[0] + (np.average(d) if len(d) else 0.)
        bed = bed + np.linspace(0, new_last - bed[-1], n_smoothing)
    nh = hgt[sl] - bed
    max_h = np.where(lam[sl] > 0, w[sl] / np.where(lam[sl] > 0, lam[sl], 1) - 1., 1e4)
    nh = np.clip(np.minimum(nh, max_h), min_ice_thick, None)
    h[sl] = nh
    return h


def invert(gdir, lam=12., alpha=None, vol_fac=1.):
    """Inversion with per-point lambdas; glen_a refit to the reference volume x vol_fac.
    Returns thick, lambdas (per point of the glacier part), glen_a."""
    cl = gdir.read_store('inversion_input')[-1]
    s = gdir.settings
    slope = np.clip(cl['slope_angle'], np.deg2rad(s['min_slope']), np.pi / 2)
    w, flux, hgt, dx = cl['width'], cl['flux'], cl['hgt'], cl['dx']
    if np.ndim(lam) == 0:
        lam_i = np.full(len(w), float(lam))
    else:
        zs = (hgt - hgt.min()) / max(hgt.max() - hgt.min(), 1.)
        lam_i = lam[0] + (lam[1] - lam[0]) * zs
    ds_sfc = gdir.read_store('downstream_line')['surface_h']
    v_ref = gdir.observations['ref_volume_m3']['value'] * vol_fac

    def thick(glen_a):
        h, lu = np.zeros(len(w)), lam_i.copy()
        for i in range(len(w)):
            if flux[i] > 0:
                h[i], lu[i] = _solve_h(slope[i], w[i], flux[i], lam_i[i], alpha, s, glen_a)
        h = _filter_terminus(h, lu, w, hgt, ds_sfc)
        # keep the bottom width > 0 (MixedBedFlowline requires it)
        lu = np.minimum(lu, np.where(h > 0, 0.99 * w / np.maximum(h, 1e-3), lu))
        return h, lu

    def vol(h, lu):
        return np.sum((2 * w - lu * h) / 2 * h * dx)

    la = brentq(lambda x: vol(*thick(10 ** x)) - v_ref, -27, -21, xtol=1e-4)
    h, lu = thick(10 ** la)
    return h, lu, 10 ** la


def valley(gdir, fl, lam_ds, w0_min=None):
    """The flowline with another valley trapezoid (glacier_lab.modify_flowlines)."""
    ng = lab.n_glacier_points(gdir)
    lam, widths = fl._lambdas.copy(), fl.widths_m.copy()
    w0_min = cfg.PARAMS['trapezoid_min_bottom_width'] if w0_min is None else w0_min
    bs, th = lab.valley_terrain(gdir)
    bs = pd.Series(bs).interpolate().bfill().ffill().values
    th = pd.Series(th).interpolate().bfill().ffill().values
    w0 = centerlines._trapezoidal_bottom_width_from_terrain_cross_section_area(
        th, bs, np.full(len(bs), lam_ds), w0_min)
    ds = slice(ng, fl.nx)
    assert np.all(fl.thick[ds] == 0)
    lam[ds] = lam_ds
    widths[ds] = w0
    return MixedBedFlowline(line=fl.line, dx=fl.dx, map_dx=fl.map_dx,
                            surface_h=fl.surface_h, bed_h=fl.bed_h, section=fl.section,
                            bed_shape=fl.bed_shape, is_trapezoid=fl.is_trapezoid,
                            lambdas=lam, widths_m=widths, rgi_id=fl.rgi_id, gdir=gdir)


def build(gdir, lam=12., alpha=None, vol_fac=1., lam_ds=None, w0_min=None,
          glen_a_fac=1.):
    """RGI-date model flowline of a config, and the forward glen_a."""
    fl = gdir.read_store('model_flowlines')[-1]
    glen_a = float(gdir.settings['inversion_glen_a'])
    if not (np.ndim(lam) == 0 and float(lam) == 12. and alpha is None and vol_fac == 1.):
        h, lu, glen_a = invert(gdir, lam=lam, alpha=alpha, vol_fac=vol_fac)
        ng = len(h)
        assert np.allclose(fl.widths_m[:ng], gdir.read_store('inversion_input')[-1]['width'])
        bed, sec = fl.bed_h.copy(), fl.section.copy()
        lam_a, is_trap = fl._lambdas.copy(), fl.is_trapezoid.copy()
        w = fl.widths_m[:ng]
        bed[:ng] = fl.surface_h[:ng] - h
        sec[:ng] = (2 * w - lu * h) / 2 * h
        lam_a[:ng] = lu
        is_trap[:ng] = True
        fl = MixedBedFlowline(line=fl.line, dx=fl.dx, map_dx=fl.map_dx,
                              surface_h=fl.surface_h, bed_h=bed, section=sec,
                              bed_shape=fl.bed_shape, is_trapezoid=is_trap,
                              lambdas=lam_a, widths_m=fl.widths_m, rgi_id=fl.rgi_id,
                              gdir=gdir)
    if lam_ds is not None or w0_min is not None:
        lam_ds = fl._lambdas[lab.n_glacier_points(gdir)] if lam_ds is None else lam_ds
        fl = valley(gdir, fl, lam_ds, w0_min)
    return fl, glen_a * glen_a_fac


# ----------------------------------------------------------------------------------- MB
class CtrlMB(MassBalanceModel):
    """Annual MB (m ice / s) = f(z, ctrl), ctrl a scalar set from outside."""

    def __init__(self, f, ctrl=0.):
        super().__init__()
        self.f, self.ctrl = f, ctrl
        self.hemisphere = 'nh'
        self.valid_bounds = [-1e4, 2e4]

    def get_annual_mb(self, heights, year=None, fl_id=None, fls=None, **kw):
        return self.f(np.asarray(heights, dtype=float), self.ctrl) / SEC

    def get_monthly_mb(self, heights, year=None, fl_id=None, fls=None, **kw):
        return self.get_annual_mb(heights)


def henz_b(z, ela):
    d = z - ela
    return np.where(d > 0, np.minimum(HENZ['acc'] * d, HENZ['cap']), HENZ['abl'] * d)


def cmb_table(gdir):
    """Mean annual MB (m ice / yr) 1991-2020 on (DT_GRID, Z_GRID), gdir's calibration."""
    mb = MonthlyTIModel(gdir, filename='climate_historical', check_calib_params=False)
    tb0 = mb.temp_bias
    out = np.zeros((len(DT_GRID), len(Z_GRID)))
    for i, dt in enumerate(DT_GRID):
        mb.temp_bias = tb0 + dt
        out[i] = np.mean([mb.get_annual_mb(Z_GRID, year=y)
                          for y in range(CMB_YEARS[0], CMB_YEARS[1] + 1)], axis=0) * SEC
    return out


def cmb_func(table):
    def f(z, dt):
        x = np.clip((dt - DT_GRID[0]) / (DT_GRID[1] - DT_GRID[0]), 0, len(DT_GRID) - 1.001)
        i = int(x)
        r = (1 - (x - i)) * table[i] + (x - i) * table[i + 1]
        return np.interp(z, Z_GRID, r)
    return f


def mb_func(gdir, kind):
    return henz_b if kind == 'lin' else cmb_func(cmb_table(gdir))


def balance_ctrl(f, kind, fl):
    """Control value with zero total MB on the glacier part of flowline fl."""
    ok = fl.thick > 0
    z, a = fl.surface_h[ok], fl.widths_m[ok] * fl.dx_meter
    g = lambda c: np.sum(a * f(z, c))
    lo, hi = (500., 5000.) if kind == 'lin' else (DT_GRID[0], DT_GRID[-1])
    if g(lo) * g(hi) > 0:
        return np.nan
    return brentq(g, lo, hi, xtol=1e-3)


def ela_of(f, c):
    """ELA of the profile f at control c."""
    b = f(Z_GRID, c)
    i = np.where(np.diff(np.sign(b)) > 0)[0]
    if len(i) == 0:
        return np.nan
    i = i[0]
    return Z_GRID[i] + 10 * (-b[i]) / (b[i + 1] - b[i])


# ------------------------------------------------------------------------------ the run
ZB = np.arange(500, 5001, 50.)            # surface elevation bins of the snapshots
SNAP_FULL = 50                            # full flowline every SNAP_FULL years


def balance_ctrl_group(fs, kind, fls):
    """Control value with zero total MB over all glaciers of a group."""
    def g(c):
        tot = 0.
        for f, fl in zip(fs, fls):
            ok = fl.thick > 0
            tot += np.sum(fl.widths_m[ok] * fl.dx_meter * f(fl.surface_h[ok], c))
        return tot
    lo, hi = (500., 5000.) if kind == 'lin' else (DT_GRID[0], DT_GRID[-1])
    if g(lo) * g(hi) > 0:
        return np.nan
    return brentq(g, lo, hi, xtol=1e-3)


def grow(gdirs, fls, glen_as, fs, c0, c_end, rate, a_stop=np.inf, v_stop=np.inf,
         max_years=6000):
    """Grow the glaciers of a group in lockstep: hold c0 for HOLD years, then lower the
    control by rate / yr down to c_end. Stops early when the group area > a_stop and the
    group volume > v_stop (km2, km3), or when a glacier leaves its domain.

    Returns {rgi_id: (yearly diagnostics, snapshots)} and the stop reason. a_valley is the
    area beyond the RGI-date terminus. Snapshots: every SNAP years the area / volume per
    50 m surface elevation bin (ZB), every SNAP_FULL years the flowline (surface_h, thick,
    widths_m, up to the furthest point reached)."""
    mbs = [CtrlMB(f, c0) for f in fs]
    models = [SemiImplicitModel([copy.deepcopy(fl)], mb_model=mb, y0=0, glen_a=ga, fs=0.,
                                gdir=gd) for gd, fl, ga, mb in zip(gdirs, fls, glen_as, mbs)]
    i_rgi = [np.where(fl.thick > 0)[0][-1] for fl in fls]
    rows = [[] for _ in fls]
    binned = [{} for _ in fls]
    full = [{} for _ in fls]
    imax = [0 for _ in fls]
    nyears = min(HOLD + int(np.ceil((c0 - c_end) / rate)), max_years)
    reason = 'c_end'
    for t in range(nyears + 1):
        c = c0 if t <= HOLD else c0 - rate * (t - HOLD)
        try:
            for mb, model in zip(mbs, models):
                mb.ctrl = c
                if t > 0:
                    model.run_until(t)
        except RuntimeError:
            reason = 'domain'
            break
        at, vt = 0., 0.
        for j, model in enumerate(models):
            m = model.fls[-1]
            dxm = m.dx_meter
            ice = m.thick > HMIN
            last = np.where(ice)[0]
            a = np.where(ice, m.widths_m * dxm, 0.)
            imax[j] = max(imax[j], last[-1] if len(last) else 0)
            r = dict(t=t, ctrl=c, volume_km3=m.volume_m3 * 1e-9, area_km2=a.sum() * 1e-6,
                     a_valley_km2=a[i_rgi[j] + 1:].sum() * 1e-6,
                     length_m=(last[-1] + 1) * dxm if len(last) else 0.,
                     z_term=m.bed_h[last[-1]] if len(last) else np.nan,
                     zmin_sfc=m.surface_h[last[-1]] if len(last) else np.nan)
            rows[j].append(r)
            at += r['area_km2']
            vt += r['volume_km3']
            if t % SNAP == 0:
                k = np.clip(np.digitize(m.surface_h, ZB) - 1, 0, len(ZB) - 1)
                binned[j][t] = (np.bincount(k, weights=a, minlength=len(ZB)),
                                np.bincount(k, weights=np.where(ice, m.section, 0) * dxm,
                                            minlength=len(ZB)))
            if t % SNAP_FULL == 0:
                full[j][t] = (m.surface_h.copy(), m.thick.copy(), m.widths_m.copy())
        if t > HOLD and at > a_stop and vt > v_stop:
            reason = 'targets'
            break
    out = {}
    for j, gd in enumerate(gdirs):
        n = min(imax[j] + 3, fls[j].nx)
        fu = {t: dict(surface_h=v[0][:n].astype(np.float32), thick=v[1][:n].astype(np.float32),
                      widths_m=v[2][:n].astype(np.float32)) for t, v in full[j].items()}
        out[gd.rgi_id] = (pd.DataFrame(rows[j]).set_index('t'),
                          dict(binned=binned[j], full=fu, i_rgi=i_rgi[j]))
    return out, reason

"""AdaPBS calibration of melt_f, prcp_fac, temp_bias of one glacier (lmr_2025 gdirs).

Forward model: the 1500 -> 2025 run of dl/aletsch_forward.py (same PARAMS, same
gdir), but each particle runs with its own settings file (parent: the gdir's
settings.yml, which keeps the static calibration and glen_a) and its own output
suffix, so particles can run in parallel on one gdir.

Targets: Hugonnet dmdtda 2000-2020 (per RGI area), area and volume at the RGI
date (time 2004).

Usage: python calib_aletsch.py [--n 200] [--it 8] [--workers 8] [--tag name]
       RGI_ID=<id> for another glacier.

Area error (cluster addition, 2026-10-31): sigma_area^2 = (area_err A_rgi)^2
+ area_k dA^2, with dA the largest area of the last 5 ice grid points of the
main RGI-date flowline (the step by which the model area changes).
--area_k 0 (default) = the laptop runs; 1/4 = half a step as tolerance.
"""
import argparse
import json
import multiprocessing as mp
import os
import sys
import time
from pathlib import Path

import numpy as np
import xarray as xr

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE / 'dl'))
import aletsch_forward as af  # noqa: E402
try:   # fast scalar floatyear_to_date (bit-identical, ~35% faster runs); optional
    import fastdate  # noqa: E402
except ImportError:
    fastdate = None
from oggm import GlacierDirectory, cfg, tasks  # noqa: E402
from oggm.core.adapbs import run_adapbs, glogit  # noqa: E402

def terminus_step_km2(gdir, n_last=5, min_h=2.):
    """Largest area (km2) of the last n_last ice grid points of the main flowline.

    Read from model_flowlines.npz with plain numpy (no OGGM API needed).
    """
    f = os.path.join(gdir.dir, 'model_flowlines.npz')   # get_filepath() still says .pkl
    z = np.load(f, allow_pickle=False)
    fl = json.loads(str(z['__meta__']))['root']['items']
    i = len(fl) - 1
    f = fl[i]['fields']
    dx_m = f['dx']['v'] * f['map_dx']['v']
    thick = z[f'model_flowlines/{i}/surface_h'] - z[f'model_flowlines/{i}/bed_h']
    w = z[f'model_flowlines/{i}/widths_m']
    return float((w[thick > min_h] * dx_m * 1e-6)[-n_last:].max())


WD = HERE / 'wd'
OUT = HERE / 'out'
PARAMS = ['melt_f', 'prcp_fac', 'temp_bias']
Y0, Y1 = af.REF_PERIOD

_gdir = None


def _init_worker():
    global _gdir
    if fastdate is not None:
        fastdate.patch()
    cfg.initialize(logging_level='CRITICAL')
    cfg.PARAMS['map_proj'] = 'utm'
    cfg.PARAMS['prcp_fac'] = af.PRCP_FAC
    cfg.PARAMS['prcp_fac_min'] = 0.1
    cfg.PARAMS['prcp_fac_max'] = 10
    cfg.PARAMS['melt_f'] = af.MELT_F
    cfg.PARAMS['trapezoid_lambdas'] = af.LAMBDA
    cfg.PARAMS['border'] = af.BORDER
    cfg.PARAMS['use_multiprocessing'] = False
    cfg.PARAMS['store_diagnostic_variables'] = ['volume', 'volume_bsl', 'area',
                                                'area_min_h', 'length', 'mass']
    cfg.PARAMS['min_ice_thick_for_area'] = 2.
    cfg.PARAMS['min_ice_thick_for_length'] = 2.
    cfg.PATHS['working_dir'] = str(WD)
    # The workers start together and OGGM's outline reader creates/deletes a
    # temporary .properties file in the gdir: retry on that race
    import random
    for attempt in range(10):
        try:
            _gdir = GlacierDirectory(af.RGI_ID)
            break
        except FileNotFoundError:
            if attempt == 9:
                raise
            time.sleep(random.uniform(0.2, 2.0))


def run_particle(args):
    """One forward run. Returns (dmdtda, area, vol at state year), extras."""
    suffix, (mf, pf, tb), rgi_area_m2, state_year, area_var = args
    gdir = _gdir
    nan = dict(pred=[np.nan] * 3, area=np.full(526, np.nan), length=np.full(526, np.nan),
               volume=np.full(526, np.nan), dmdtda_model_area=np.nan, error='')
    t0 = time.time()
    try:
        gdir.create_new_settings(suffix, data={'melt_f': float(mf), 'prcp_fac': float(pf),
                                               'temp_bias': float(tb)},
                                 parent_filesuffix='', ignore_existing=True, overwrite=True)
        tasks.run_from_climate_data(gdir, ys=af.YS, climate_filename='climate_historical',
                                    settings_filesuffix=suffix, output_filesuffix=suffix,
                                    continue_on_error=False)
        fp = gdir.get_filepath('model_diagnostics', filesuffix=suffix)
        with xr.open_dataset(fp) as ds:
            ds = ds.load()
        ds['time'] = ds.time.astype(int)
        dm = float(ds.mass_kg.sel(time=Y1) - ds.mass_kg.sel(time=Y0))
        a_mod = float(ds.area_m2.sel(time=slice(Y0, Y1 - 1)).mean())
        # area target and stored area series: OGGM's `area` (any ice) or
        # `area_min_h` (ice thicker than min_ice_thick_for_area, 2 m)
        av = ds['area_min_h_m2'] if area_var == 'min_h' else ds['area_m2']
        out = dict(pred=[dm / rgi_area_m2 / (Y1 - Y0),
                         float(av.sel(time=state_year)) * 1e-6,
                         float(ds.volume_m3.sel(time=state_year)) * 1e-9],
                   area=av.values * 1e-6, length=ds.length_m.values,
                   volume=ds.volume_m3.values * 1e-9,
                   dmdtda_model_area=dm / a_mod / (Y1 - Y0) if a_mod > 0 else np.nan, error='',
                   run_time=time.time() - t0)
    except Exception as e:  # domain overflow, numerical errors...
        out = nan
        out['error'] = f'{type(e).__name__}: {e}'[:200]
        out['run_time'] = time.time() - t0
    finally:
        for f in [gdir.get_filepath('settings', filesuffix=suffix),
                  gdir.get_filepath('model_diagnostics', filesuffix=suffix)]:
            if os.path.exists(f):
                os.remove(f)
    return out


def main():
    if fastdate is not None:
        fastdate.patch()
    ap = argparse.ArgumentParser()
    ap.add_argument('--n', type=int, default=200)
    ap.add_argument('--it', type=int, default=8)
    ap.add_argument('--thr', type=float, default=0.3)
    ap.add_argument('--workers', type=int, default=8)
    ap.add_argument('--seed', type=int, default=0)
    ap.add_argument('--mb_err', type=float, default=1., help='factor on the Hugonnet error')
    ap.add_argument('--area_err', type=float, default=0.05, help='fraction of the RGI area')
    ap.add_argument('--vol_err', type=float, default=0.3, help='fraction of the inversion volume')
    ap.add_argument('--area_k', type=float, default=0.,
                    help='weight of the area discretisation step in the area error (0: off)')
    ap.add_argument('--prior_sd', type=float, default=1.)
    ap.add_argument('--tag', default='default')
    ap.add_argument('--slim', action='store_true',
                    help='region runs: no pickle, float32 series from --series_from, compressed')
    ap.add_argument('--series_from', type=int, default=1800, help='first year kept with --slim')
    ap.add_argument('--area_var', choices=['area', 'min_h'], default='area',
                    help='area target and stored series: OGGM area (any ice) or area_min_h (> 2 m)')
    opts = ap.parse_args()
    OUT.mkdir(exist_ok=True)

    # Fresh gdir from the URL (the forward script writes into settings.yml),
    # then the static calibration is read once and kept in a file
    static_file = OUT / f'{af.RGI_ID}_static.json'
    gdir = af.setup(str(WD))
    t = af.targets(gdir)
    static = {p: float(gdir.settings[p]) for p in PARAMS}
    static_file.write_text(json.dumps(static))
    print(f'{af.RGI_ID} targets {t}\nstatic {static}', flush=True)

    # Prior: logit-normal around the static calibration
    x0 = np.array([static[p] for p in PARAMS])
    x_min = np.array([x0[0] / 2, x0[1] / 2, x0[2] - 2])
    x_max = np.array([x0[0] * 2, x0[1] * 2, x0[2] + 2])
    obs = np.array([t['dmdtda'], t['area_km2'], t['vol_km3']])
    d_area = terminus_step_km2(gdir)
    area_sig = np.sqrt((opts.area_err * t['area_km2']) ** 2 + opts.area_k * d_area ** 2)
    obs_err = np.array([opts.mb_err * t['dmdtda_err'], area_sig,
                        opts.vol_err * t['vol_km3']])
    print(f'terminus grid point {d_area:.4f} km2 ({d_area / t["area_km2"]:.1%} of the area)', flush=True)
    print('prior min', x_min, 'centre', x0, 'max', x_max, '\nobs', obs, '+-', obs_err, flush=True)

    pool = mp.get_context('spawn').Pool(opts.workers, initializer=_init_worker)

    def forward(theta, iteration):
        t0 = time.time()
        jobs = [(f'_ada_it{iteration}_p{k}', th, gdir.rgi_area_m2, t['state_year'], opts.area_var)
                for k, th in enumerate(theta)]
        res = pool.map(run_particle, jobs, chunksize=1)
        pred = np.array([r['pred'] for r in res])
        errs = [r['error'] for r in res if r['error']]
        print(f'  iteration {iteration + 1}: {len(theta)} runs in {time.time() - t0:.0f}s, '
              f'{len(errs)} failed' + (f' (e.g. {errs[0]})' if errs else ''), flush=True)
        extras = {k: np.array([r[k] for r in res])
                  for k in ['area', 'length', 'volume', 'dmdtda_model_area', 'run_time']}
        extras['error'] = np.array([r['error'] for r in res])
        return pred, extras

    t0 = time.time()
    res = run_adapbs(forward, obs, obs_err, x_min, x_max,
                     prior_mean=glogit(x0, x_min, x_max), prior_sd=opts.prior_sd,
                     n_particles=opts.n, max_iterations=opts.it,
                     neff_threshold=opts.thr, rng=np.random.default_rng(opts.seed))
    pool.close()
    if not opts.slim:
        import pickle
        with open(OUT / f'{af.RGI_ID}_{opts.tag}_raw.pkl', 'wb') as f:
            pickle.dump(res, f)
    print(f'total {len(res["weights"])} runs in {time.time() - t0:.0f}s')
    print(res['diagnostics'].to_string())

    ex = res['extras']
    ds = xr.Dataset(
        {**{p: ('particle', res['theta'][:, k]) for k, p in enumerate(PARAMS)},
         **{f'posterior_{p}': ('resampled', res['posterior_theta'][:, k])
            for k, p in enumerate(PARAMS)},
         'weight': ('particle', res['weights']),
         'iteration': ('particle', res['iteration']),
         'pred': (('particle', 'target'), res['pred']),
         'dmdtda_model_area': ('particle', ex['dmdtda_model_area']),
         'run_time': ('particle', ex['run_time']),
         'area_km2': (('particle', 'time'), ex['area']),
         'length_m': (('particle', 'time'), ex['length']),
         'volume_km3': (('particle', 'time'), ex['volume']),
         'error': ('particle', ex['error'].astype(str)),
         'obs': ('target', obs), 'obs_err': ('target', obs_err)},
        coords={'target': ['dmdtda', 'area_km2', 'vol_km3'],
                'time': np.arange(af.YS, 2026)})
    diag = res['diagnostics']
    for c in diag.columns:
        ds[f'adapbs_{c}'] = ('adapbs_iteration', diag[c].values)
    ds.attrs.update({f'opt_{k}': str(v) for k, v in vars(opts).items()})
    ds.attrs.update(rgi_id=af.RGI_ID, exp=af.EXP, tree=af.TREE, prior_min=x_min, prior_max=x_max, prior_centre=x0,
                    prior_sd=opts.prior_sd, static=json.dumps(static),
                    log_evidence=res['log_evidence'], terminus_step_km2=d_area)
    fout = OUT / f'{af.RGI_ID}_{opts.tag}.nc'
    if opts.slim:
        # every particle and weight kept; series as float32 from series_from
        ds = ds.sel(time=slice(opts.series_from, None))
        for v in ['area_km2', 'length_m', 'volume_km3']:
            ds[v] = ds[v].astype('float32')
        enc = {v: {'zlib': True, 'complevel': 4} for v in ds.data_vars
               if ds[v].dtype.kind == 'f'}
        ds.to_netcdf(fout, encoding=enc)
    else:
        ds.to_netcdf(fout)
    print('saved', fout)


if __name__ == '__main__':
    main()

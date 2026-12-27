"""AdaPBS calibration (melt_f, prcp_fac, temp_bias) of one glacier with model levers.

As the round 7 regional calibration (adapbs/laptop/calib_aletsch.py, tag region_v8_a5v10:
100 particles, <= 6 iterations, Neff threshold 0.3, Hugonnet dmdtda 2000-2020 with
0.2 x its error, area_min_h at the RGI date 5% (+ area_k 0.25 x the terminus step),
inversion volume 10%, logit-normal prior around the static calibration, x/÷2 for
melt_f and prcp_fac, +-2 K for temp_bias), but each forward run is glacier_lab.run with
the levers given on the command line (lam_ds, w0_min, glen_a_fac, temp_grad).

    PYTHONPATH=oggm_adapbs $LOCAL_PY lab_calib.py RGI60-11.00897 <tag> [lever=value ...]
        [--workers 8] [--n 100] [--it 6]
-> calib/<RGI>_<tag>.nc: every particle (parameters, weight, predictions) and its
   yearly length / area / volume / terminus elevation from 1800.
"""
import argparse
import multiprocessing as mp
import os
import sys
import time

import numpy as np
import xarray as xr

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import glacier_lab as lab  # noqa: E402
from oggm import GlacierDirectory, cfg  # noqa: E402
from oggm.core.adapbs import run_adapbs, glogit  # noqa: E402

PARAMS = ['melt_f', 'prcp_fac', 'temp_bias']
SERIES_FROM = 1800
OUT = os.path.join(HERE, 'calib')
_g = {}


def _init_worker(rgi_id, wd, levers):
    lab.setup([], working_dir=wd)          # cfg only
    if levers.get('cl'):
        cfg.PARAMS['border'] = 160
    cfg.PARAMS['use_multiprocessing'] = False
    # workers start together, and OGGM's outline reader creates / deletes a temporary
    # .properties file in the gdir: retry on that race (as calib_aletsch.py)
    import random
    for attempt in range(10):
        try:
            _g['gdir'] = GlacierDirectory(rgi_id)
            break
        except FileNotFoundError:
            if attempt == 9:
                raise
            time.sleep(random.uniform(0.2, 2.0))
    _g['levers'] = levers


def run_particle(args):
    suffix, (mf, pf, tb), state_year = args
    gdir = _g['gdir']
    t0 = time.time()
    try:
        df = lab.run(gdir, suffix=suffix, melt_f=mf, prcp_fac=pf, temp_bias=tb,
                     **_g['levers'])
        dm = df.mass_kg.loc[2020] - df.mass_kg.loc[2000]
        pred = [dm / gdir.rgi_area_m2 / 20, df.area_km2.loc[state_year],
                df.volume_km3.loc[state_year]]
        s = df.loc[SERIES_FROM:]
        out = dict(pred=pred, area=s.area_km2.values, length=s.length_m.values,
                   volume=s.volume_km3.values, z_term=s.z_term.values, error='')
    except Exception as e:
        n = 2026 - SERIES_FROM
        out = dict(pred=[np.nan] * 3, area=np.full(n, np.nan), length=np.full(n, np.nan),
                   volume=np.full(n, np.nan), z_term=np.full(n, np.nan),
                   error=f'{type(e).__name__}: {e}'[:200])
    finally:
        for f in [gdir.get_filepath('settings', filesuffix=suffix),
                  gdir.get_filepath('model_diagnostics', filesuffix=suffix)]:
            if os.path.exists(f):
                os.remove(f)
    out['run_time'] = time.time() - t0
    return out


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('rgi_id')
    ap.add_argument('tag')
    ap.add_argument('levers', nargs='*', help='lever=value')
    ap.add_argument('--workers', type=int, default=8)
    ap.add_argument('--n', type=int, default=100)
    ap.add_argument('--it', type=int, default=6)
    ap.add_argument('--thr', type=float, default=0.3)
    ap.add_argument('--seed', type=int, default=0)
    ap.add_argument('--mb_err', type=float, default=0.2)
    ap.add_argument('--area_err', type=float, default=0.05)
    ap.add_argument('--vol_err', type=float, default=0.1)
    ap.add_argument('--area_k', type=float, default=0.25)
    ap.add_argument('--prior_sd', type=float, default=1.)
    ap.add_argument('--mf_range', type=float, default=2.,
                    help='melt_f bounds: static / r .. static * r (a5v10: 2)')
    ap.add_argument('--pf_range', type=float, default=2.,
                    help='prcp_fac bounds: static / r .. static * r (a5v10: 2)')
    ap.add_argument('--tb_range', type=float, default=2.,
                    help='temp_bias bounds: static -+ r K (a5v10: 2)')
    o = ap.parse_args()
    def _val(v):
        try:
            return float(v)
        except ValueError:
            return v
    levers = {k: _val(v) for k, v in (a.split('=') for a in o.levers)}
    os.makedirs(OUT, exist_ok=True)
    wd = os.environ.get('LAB_WD') or f'/tmp/lab_{o.rgi_id}_{o.tag}'
    if levers.get('cl'):
        gdir = lab.setup_centerlines(o.rgi_id, working_dir=wd)[0]
        wd = f'{wd}/cl'
    else:
        gdir = lab.setup(o.rgi_id, working_dir=wd)[0]
    s, obs_ = gdir.settings, gdir.observations
    x0 = np.array([float(s[f'adapbs_static_{p}']) for p in PARAMS])
    x_min = np.array([x0[0] / o.mf_range, x0[1] / o.pf_range, x0[2] - o.tb_range])
    x_max = np.array([x0[0] * o.mf_range, x0[1] * o.pf_range, x0[2] + o.tb_range])
    ty = int(obs_['ref_volume_m3']['year'])
    obs = np.array([obs_['ref_mb']['value'], gdir.rgi_area_km2,
                    obs_['ref_volume_m3']['value'] * 1e-9 * levers.get('vol_fac', 1.)])
    # terminus step of the RGI-date flowline (as calib_aletsch.terminus_step_km2)
    fl = gdir.read_store('model_flowlines')[-1]
    d_area = float((fl.widths_m[fl.thick > lab.HMIN] * fl.dx_meter * 1e-6)[-5:].max())
    obs_err = np.array([o.mb_err * obs_['ref_mb']['err'],
                        np.sqrt((o.area_err * obs[1]) ** 2 + o.area_k * d_area ** 2),
                        o.vol_err * obs[2]])
    print(f'{o.rgi_id} {o.tag} levers {levers}\n obs {obs} +- {obs_err}\n prior {x_min} '
          f'{x0} {x_max}', flush=True)

    if 'lam_gl' in levers or 'adapt' in levers or 'vol_fac' in levers:  # inversion once
        a = lab.prepare_lambda(gdir, levers.get('lam_gl', 12.), adapt=levers.get('adapt'),
                               vol_fac=levers.get('vol_fac', 1.))
        print(f' lam_gl / adapt: inversion_glen_a {a:.3e}', flush=True)
    pool = mp.get_context('spawn').Pool(o.workers, initializer=_init_worker,
                                        initargs=(o.rgi_id, wd, levers))

    def forward(theta, it):
        t0 = time.time()
        res = pool.map(run_particle, [(f'_c{it}_{k}', th, ty) for k, th in enumerate(theta)],
                       chunksize=1)
        errs = [r['error'] for r in res if r['error']]
        print(f'  it {it + 1}: {len(theta)} runs {time.time() - t0:.0f}s, {len(errs)} failed'
              + (f' ({errs[0]})' if errs else ''), flush=True)
        return (np.array([r['pred'] for r in res]),
                {k: np.array([r[k] for r in res]) for k in
                 ['area', 'length', 'volume', 'z_term', 'error', 'run_time']})

    t0 = time.time()
    res = run_adapbs(forward, obs, obs_err, x_min, x_max, prior_mean=glogit(x0, x_min, x_max),
                     prior_sd=o.prior_sd, n_particles=o.n, max_iterations=o.it,
                     neff_threshold=o.thr, rng=np.random.default_rng(o.seed))
    pool.close()
    print(f'{len(res["weights"])} runs in {time.time() - t0:.0f}s')
    print(res['diagnostics'].to_string())
    ex = res['extras']
    ds = xr.Dataset(
        {**{p: ('particle', res['theta'][:, k]) for k, p in enumerate(PARAMS)},
         'weight': ('particle', res['weights']), 'iteration': ('particle', res['iteration']),
         'pred': (('particle', 'target'), res['pred']),
         'area_km2': (('particle', 'time'), ex['area'].astype('f4')),
         'length_m': (('particle', 'time'), ex['length'].astype('f4')),
         'volume_km3': (('particle', 'time'), ex['volume'].astype('f4')),
         'z_term': (('particle', 'time'), ex['z_term'].astype('f4')),
         'error': ('particle', ex['error'].astype(str)),
         'obs': ('target', obs), 'obs_err': ('target', obs_err)},
        coords={'target': ['dmdtda', 'area_km2', 'vol_km3'],
                'time': np.arange(SERIES_FROM, 2026)})
    ds.attrs.update({f'opt_{k}': str(v) for k, v in vars(o).items()})
    ds.attrs.update(rgi_id=o.rgi_id, tag=o.tag, levers=str(levers), state_year=ty,
                    prior_min=x_min, prior_max=x_max, prior_centre=x0,
                    log_evidence=res['log_evidence'])
    fo = os.path.join(OUT, f'{o.rgi_id}_{o.tag}.nc')
    ds.to_netcdf(fo)
    print('saved', fo)


if __name__ == '__main__':
    main()

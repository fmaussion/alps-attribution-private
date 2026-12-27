"""Forward runs of calibrated configs under other forcings (as the round 7 pipeline:
calibrate once on ens010, then run every member with the same parameters).

For each glacier and config: the top particle of calib/<RGI>_<config>.nc (its levers from
the file attributes; config 'a5v10' = the round 7 gdir settings, no file) is rerun with
each forcing variant (member, tpert). Stored: yearly area_min_h / volume / length
1800-2025.

    PYTHONPATH=oggm_adapbs python sample_forward.py <id_file> <out_dir> <configs> [nproc]
    (array job: every SLURM_ARRAY_TASK_COUNT-th glacier)
-> <out_dir>/fwd_<task>.nc, dims (config, variant, rgi_id, time)
"""
import ast
import os
import sys
import multiprocessing as mp

import numpy as np
import xarray as xr

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import glacier_lab as lab  # noqa: E402
from oggm import GlacierDirectory, cfg  # noqa: E402

LAB = os.environ.get('LAB_DIR', '/home/www/fmaussion/runs/lmr_2025/lia_geometry')
VARIANTS = {'ens010': (10, None), 'ens118': (118, None),
            'ens010_cool02': (10, 'cool02'), 'ens118_cool02': (118, 'cool02')}
TIMES = np.arange(1800, 2026)


def _init(wd):
    lab.setup([], working_dir=wd)
    cfg.PARAMS['use_multiprocessing'] = False


def params(rid, config):
    if config == 'a5v10':
        return {}, {}
    with xr.open_dataset(f'{LAB}/calib/{rid}_{config}.nc') as ds:
        w = ds.weight.values
        top = int(np.nanargmax(np.where(ds.error.values == '', w, 0)))
        p = {k: float(ds[k].values[top]) for k in ['melt_f', 'prcp_fac', 'temp_bias']}
        lev = ast.literal_eval(ds.attrs['levers'])
    lev.pop('member', None)
    return p, lev


def one(args):
    rid, config, var = args
    member, tpert = VARIANTS[var]
    gdir = GlacierDirectory(rid)
    sfx = f'_fw_{config}_{var}'
    nan = np.full(len(TIMES), np.nan)
    try:
        p, lev = params(rid, config)
        df = lab.run(gdir, suffix=sfx, member=member, tpert=tpert, **p, **lev).reindex(TIMES)
        return df.area_km2.values, df.volume_km3.values, df.length_m.values
    except Exception as e:
        print(rid, config, var, type(e).__name__, str(e)[:150], flush=True)
        return nan, nan, nan
    finally:
        for f in [gdir.get_filepath('settings', filesuffix=sfx),
                  gdir.get_filepath('model_diagnostics', filesuffix=sfx)]:
            if os.path.exists(f):
                os.remove(f)


if __name__ == '__main__':
    idf, out_dir, configs = sys.argv[1], sys.argv[2], sys.argv[3].split(',')
    nproc = int(sys.argv[4]) if len(sys.argv) > 4 else 8
    ids = [l.strip() for l in open(idf) if l.strip()]
    task = int(os.environ.get('SLURM_ARRAY_TASK_ID', 0))
    ntask = int(os.environ.get('SLURM_ARRAY_TASK_COUNT', 1))
    ids = ids[task::ntask]
    wd = os.environ.get('LAB_WD') or f'/tmp/fwd_{task}'
    ok = []
    for rid in ids:
        try:
            lab.setup([rid], working_dir=wd)
            ok.append(rid)
        except Exception as e:
            print(rid, 'no gdir', e, flush=True)
    # lam_gl / adapt / vol_fac inversions: once per glacier before the pool
    for rid in ok:
        gd = GlacierDirectory(rid)
        for c in configs:
            try:
                _, lev = params(rid, c)
            except Exception:
                continue
            if any(k in lev for k in ['lam_gl', 'adapt', 'vol_fac']):
                lab.prepare_lambda(gd, lev.get('lam_gl', 12.), adapt=lev.get('adapt'),
                                   vol_fac=lev.get('vol_fac', 1.))
    jobs = [(r, c, v) for c in configs for v in VARIANTS for r in ok]
    with mp.get_context('spawn').Pool(nproc, initializer=_init, initargs=(wd,)) as pool:
        res = pool.map(one, jobs, chunksize=2)
    shp = (len(configs), len(VARIANTS), len(ok), len(TIMES))
    A, V, L = (np.array([r[k] for r in res]).reshape(shp).astype('f4') for k in range(3))
    dims = ('config', 'variant', 'rgi_id', 'time')
    ds = xr.Dataset({'area_min_h': (dims, A), 'volume': (dims, V), 'length': (dims, L)},
                    coords={'config': configs, 'variant': list(VARIANTS), 'rgi_id': ok,
                            'time': TIMES})
    os.makedirs(out_dir, exist_ok=True)
    ds.to_netcdf(f'{out_dir}/fwd_{task:03d}.nc',
                 encoding={v: {'zlib': True} for v in ['area_min_h', 'volume', 'length']})
    print('done', len(ok), 'glaciers', flush=True)

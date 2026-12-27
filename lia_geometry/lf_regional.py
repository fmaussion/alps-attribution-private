"""Alps-wide forward runs with pre-1850 temperature perturbations (no recalibration).

As round 7 (runs 1500 -> 2025, AdaPBS a5v10 top particle of each glacier, nothing put
back at run time), through glacier_lab.run on the L5 state tree, for a list of
experiments "<name>:<member>:<tpert>" (tpert '' = none; see make_tpert.py). One chunk
of the 11-01 glaciers (round 7 chunking, 100 per chunk) x all experiments.

    LF_EXPS="base010:10: base118:118: c010_cool02:10:cool02 ..." \
        python lf_regional.py <chunk_idx> <out_dir> [nproc]
-> <out_dir>/chunk###.nc: area_min_h (km2), volume (km3), length (m), yearly 1800-2025,
   dims (exp, rgi_id, time).
"""
import os
import sys
import time
import multiprocessing as mp

import numpy as np
import pandas as pd
import xarray as xr
import geopandas as gpd

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import glacier_lab as lab  # noqa: E402
from oggm import utils, workflow, cfg, GlacierDirectory  # noqa: E402

T0 = 1800
TIMES = np.arange(T0, 2026)
_g = {}


def _init(wd):
    lab.setup([], working_dir=wd)
    cfg.PARAMS['use_multiprocessing'] = False


def one(args):
    rid, name, member, tpert = args
    gdir = GlacierDirectory(rid)
    sfx = f'_lf_{name}'
    try:
        df = lab.run(gdir, suffix=sfx, member=member, tpert=tpert or None)
        s = df.reindex(TIMES)
        out = (s.area_km2.values, s.volume_km3.values, s.length_m.values, '')
    except Exception as e:
        n = np.full(len(TIMES), np.nan)
        out = (n, n, n, f'{type(e).__name__}: {e}'[:200])
    finally:
        for f in [gdir.get_filepath('settings', filesuffix=sfx),
                  gdir.get_filepath('model_diagnostics', filesuffix=sfx)]:
            if os.path.exists(f):
                os.remove(f)
    return out


if __name__ == '__main__':
    chunk, out_dir = int(sys.argv[1]), sys.argv[2]
    nproc = int(sys.argv[3]) if len(sys.argv) > 3 else 8
    exps = [e.split(':') for e in os.environ['LF_EXPS'].split()]
    wd = os.environ.get('LAB_WD') or f'/tmp/lf_{chunk}'
    lab.setup([], working_dir=wd)
    rgidf = gpd.read_file(utils.get_rgi_region_file('11', version='62'))
    rgidf = workflow.get_rgi_chunk(rgidf, chunk, chunk_size=100)
    rgidf = rgidf.loc[rgidf.O2Region == '1']
    if os.environ.get('LF_MAXN'):    # tests
        rgidf = rgidf.iloc[:int(os.environ['LF_MAXN'])]
    if len(rgidf) == 0:
        raise SystemExit(0)
    t0 = time.time()
    gdirs = []
    for rid in rgidf.RGIId:      # one by one: the 75 glaciers without flowlines fail here
        try:
            gd = lab.setup([rid], working_dir=wd)[0]
            gd.read_store('model_flowlines')
            gdirs.append(rid)
        except Exception as e:
            print(rid, 'no gdir:', e, flush=True)
    print(f'chunk {chunk}: {len(gdirs)} gdirs in {time.time() - t0:.0f}s, {len(exps)} exps',
          flush=True)
    jobs = [(rid, n, int(m), tp) for n, m, tp in exps for rid in gdirs]
    with mp.get_context('spawn').Pool(nproc, initializer=_init, initargs=(wd,)) as pool:
        res = pool.map(one, jobs, chunksize=4)
    shp = (len(exps), len(gdirs), len(TIMES))
    A, V, L = (np.array([r[k] for r in res]).reshape(shp) for k in range(3))
    err = np.array([r[3] for r in res]).reshape(shp[:2])
    ds = xr.Dataset({'area_min_h': (('exp', 'rgi_id', 'time'), A.astype('f4')),
                     'volume': (('exp', 'rgi_id', 'time'), V.astype('f4')),
                     'length': (('exp', 'rgi_id', 'time'), L.astype('f4')),
                     'error': (('exp', 'rgi_id'), err.astype(str))},
                    coords={'exp': [e[0] for e in exps], 'rgi_id': gdirs, 'time': TIMES})
    ds['member'] = ('exp', [int(e[1]) for e in exps])
    ds['tpert'] = ('exp', [e[2] for e in exps])
    ds.area_min_h.attrs['units'] = 'km2'
    ds.volume.attrs['units'] = 'km3'
    ds.length.attrs['units'] = 'm'
    os.makedirs(out_dir, exist_ok=True)
    enc = {v: {'zlib': True} for v in ['area_min_h', 'volume', 'length']}
    ds.to_netcdf(f'{out_dir}/chunk{chunk:03d}.nc', encoding=enc)
    nerr = int((err != '').sum())
    print(f'chunk {chunk} done in {time.time() - t0:.0f}s, {nerr} failed runs', flush=True)

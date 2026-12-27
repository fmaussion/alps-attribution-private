"""OGGM climatic ELA for every RGI glacier of the L5 state tree (a5v10 top particle).

Climatic ELA = height where the mean annual MB (MonthlyTIModel, gdir settings) of a
period is zero, on a 10 m height grid (as ela_henz.py). No geometry needed: per glacier
only settings.yml and the climate files are taken out of the L5 tar (into a temp dir).
Members: 010 (climate_historical, the calibration member) and the 5 state members.
Also the ablation / accumulation gradients (500 m below / above the ELA) for 1800-1849.

    PYTHONPATH=../lia_geometry/oggm_adapbs:../lia_geometry $LOCAL_PY ela_all.py [nproc]
-> out/ela_all_rgi.csv (one row per RGI glacier x member)
"""
import os
import sys
import glob
import shutil
import tarfile
import tempfile
import warnings
import multiprocessing as mp

import numpy as np
import pandas as pd

warnings.filterwarnings('ignore')
HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(f'{HERE}/..')
TREE = f'{ROOT}/lmr_gdirs_v8_202610/states/a5v10_1850/RGI62/b_240/L5/RGI60-11'
PARAMS = f'{ROOT}/lmr_gdirs_v8_202610/exps/pf3.5_mf5_lam12/params.cfg'
OUT = f'{HERE}/out'
Z = np.arange(1000, 4800, 10.)
PERIODS = {'1800_1849': (1800, 1849), '1850_1875': (1850, 1875),
           '1971_1990': (1971, 1990), '2000_2019': (2000, 2019)}
MEMBERS = {10: '', 7: '_hist_ens007', 23: '_hist_ens023', 83: '_hist_ens083',
           118: '_hist_ens118', 169: '_hist_ens169'}
SEC = 365.25 * 86400
WIN = 500.
KEEP = ('settings.yml', 'glacier_grid.json', 'outlines.tar.gz', 'diagnostics.json',
        'climate_historical')


def zero_cross(z, b):
    i = np.where(np.diff(np.sign(b)) > 0)[0]
    if len(i) == 0:
        return np.nan
    i = i[0]
    return z[i] + (z[i + 1] - z[i]) * (-b[i]) / (b[i + 1] - b[i])


def grad(z, b, lo, hi):
    ok = (z >= lo) & (z <= hi) & np.isfinite(b)
    return np.polyfit(z[ok], b[ok], 1)[0] if ok.sum() >= 3 else np.nan


def url_to_path(url):
    return url.replace('https://cluster.klima.uni-bremen.de/~', '/home/www/')


def level_chain():
    """[(label, tree dir of RGI60-11 tars), ...] from L5 down to the base, read from the
    manifests of the first glacier (each level is a delta on its parent)."""
    import json
    chain = [('L5', TREE)]
    tar0 = sorted(glob.glob(f'{TREE}/RGI60-11.0*.tar'))[0]
    while True:
        lab, tdir = chain[-1]
        with tarfile.open(f'{tdir}/{os.path.basename(tar0)}') as o:
            mem = [m for m in o.getmembers() if m.name.endswith('.tar.gz')][0]
            with tarfile.open(fileobj=o.extractfile(mem), mode='r:gz') as i:
                man = [m for m in i.getmembers() if m.name.endswith(f'{lab}.manifest.json')]
                if not man:
                    break
                par = json.load(i.extractfile(man[0])).get('parent')
        if not par:
            break
        chain.append((par['label'], f"{url_to_path(par['base_url'])}RGI62/b_240/"
                                    f"{par['label']}/RGI60-11"))
    return chain


def extract(chain, grp, d):
    """Extract the KEEP files of every glacier of the group, highest level first."""
    for lab, tdir in chain:
        p = f'{tdir}/{grp}.tar'
        if not os.path.exists(p):
            continue
        with tarfile.open(p) as outer:
            for mem in outer.getmembers():
                if not mem.name.endswith('.tar.gz'):
                    continue
                with tarfile.open(fileobj=outer.extractfile(mem), mode='r:gz') as inner:
                    sel = [m for m in inner.getmembers()
                           if os.path.basename(m.name).startswith(KEEP)
                           and not os.path.exists(f'{d}/{m.name}')]
                    inner.extractall(d, members=sel, filter='data')


def one_tar(args):
    path, chain = args
    from oggm import cfg, GlacierDirectory
    from oggm.core.massbalance import MonthlyTIModel
    cfg.initialize(file=PARAMS, logging_level='CRITICAL')
    cfg.PARAMS['use_multiprocessing'] = False
    tmp = tempfile.mkdtemp(prefix='ela_all_', dir=os.environ.get('ELA_TMP'))
    cfg.PATHS['working_dir'] = tmp
    rows = []
    grp = os.path.basename(path)[:-4]           # RGI60-11.017
    sub = f'{tmp}/per_glacier/RGI60-11'
    exdir = f'{tmp}/ex'
    extract(chain, grp, exdir)
    for rid in sorted(os.listdir(exdir)):
        if True:
            d = f'{sub}/{rid[:11]}'
            os.makedirs(d, exist_ok=True)
            shutil.move(f'{exdir}/{rid}', f'{d}/{rid}')
            try:
                gdir = GlacierDirectory(rid, base_dir=f'{tmp}/per_glacier')
                for m, sfx in MEMBERS.items():
                    if not os.path.exists(gdir.get_filepath('climate_historical',
                                                            filesuffix=sfx)):
                        continue
                    mb = MonthlyTIModel(gdir, filename='climate_historical',
                                        input_filesuffix=sfx)
                    r = dict(rgi_id=rid, member=m, rgi_area=gdir.rgi_area_km2,
                             melt_f=mb.melt_f, prcp_fac=mb.prcp_fac,
                             temp_bias=mb.temp_bias, ref_hgt=mb.ref_hgt)
                    for p, (a, b) in PERIODS.items():
                        bz = np.mean([mb.get_annual_mb(Z, year=y)
                                      for y in range(a, b + 1)], axis=0) * SEC
                        e = zero_cross(Z, bz)
                        r[f'ela_{p}'] = e
                        if p == '1800_1849' and np.isfinite(e):
                            r['gabl_1800_1849'] = grad(Z, bz, e - WIN, e)
                            r['gacc_1800_1849'] = grad(Z, bz, e, e + WIN)
                            r['bmax_1800_1849'] = bz.max()
                    rows.append(r)
            except Exception as e:
                print(rid, 'ERROR', repr(e)[-400:], flush=True)
            shutil.rmtree(f'{d}/{rid}', ignore_errors=True)
    shutil.rmtree(tmp, ignore_errors=True)
    print(grp, len(rows), flush=True)
    return rows


if __name__ == '__main__':
    nproc = int(sys.argv[1]) if len(sys.argv) > 1 else 8
    tars = sorted(glob.glob(f'{TREE}/RGI60-11.0*.tar'))
    if os.environ.get('ELA_TEST'):
        tars = tars[:1]
    chain = level_chain()
    print(chain, flush=True)
    with mp.get_context('spawn').Pool(nproc) as pool:
        res = pool.map(one_tar, [(t, chain) for t in tars], chunksize=1)
    df = pd.DataFrame([r for rr in res for r in rr])
    os.makedirs(OUT, exist_ok=True)
    fn = 'ela_all_rgi_test.csv' if os.environ.get('ELA_TEST') else 'ela_all_rgi.csv'
    df.to_csv(f'{OUT}/{fn}', index=False)
    print('done', df.rgi_id.nunique(), 'glaciers', len(df), 'rows')

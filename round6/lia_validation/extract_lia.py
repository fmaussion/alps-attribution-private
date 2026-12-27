"""Per-glacier LIA state of every round 5 HIST member (ens_pf3.5_mf5_lam12).

For each member and glacier (all 3892 of 11-01; NaN = no output):
- area_max / year_amax / vol_at_amax / vol_max over each window
  (1800-1875 = the project's LIA window; 1820-1860 as the brief's check);
- area / volume in 1850, 2003 (RGI date) and 2015 (Reinthaler's present day).

Before 1850 HIST == NAT of the same member, so the 192 HIST members cover
the pre-1850 ensemble; from 1850 they all share the same climate.

    python extract_lia.py      # ~20 s with 8 processes
-> lia_model_hist.nc (member, rgi_id), km2 / km3
"""
import glob
import os
import re
from concurrent.futures import ProcessPoolExecutor

import numpy as np
import xarray as xr

HERE = os.path.dirname(os.path.abspath(__file__))
DATA = f'{HERE}/../../round5/output_ens/ens_pf3.5_mf5_lam12'
WINDOWS = [(1800, 1875), (1820, 1860)]
N_JOBS = int(os.environ.get('N_JOBS', 8))


def member(f):
    num = re.search(r'hist_(ens\d+)_reg11', f).group(1)
    with xr.open_dataset(f) as ds:
        ds = ds[['volume', 'area_min_h']].sel(time=list(range(1800, 1876)) + [2003, 2015]).load()
    ds['time'] = ds.time.astype(int)
    a, v = ds.area_min_h * 1e-6, ds.volume * 1e-9
    out = {f'{n}_{y}': x.sel(time=y) for y in [1850, 2003, 2015]
           for n, x in [('area', a), ('vol', v)]}
    a, v = a.sel(time=slice(1800, 1875)), v.sel(time=slice(1800, 1875))
    for y0, y1 in WINDOWS:
        aw, vw = a.sel(time=slice(y0, y1)), v.sel(time=slice(y0, y1))
        ok = aw.notnull().all('time')
        iy = aw.fillna(-1).argmax('time')
        tag = f'{y0}_{y1}'
        out[f'area_max_{tag}'] = aw.max('time').where(ok)
        out[f'vol_at_amax_{tag}'] = vw.isel(time=iy).where(ok)
        out[f'vol_max_{tag}'] = vw.max('time').where(ok)
        out[f'year_amax_{tag}'] = aw.time[iy].astype(float).where(ok)
    o = xr.Dataset({k: x.drop_vars([c for c in x.coords if c != 'rgi_id'])
                    for k, x in out.items()})
    return o.expand_dims(member=[num])


if __name__ == '__main__':
    files = sorted(glob.glob(f'{DATA}/lmr_mira_hist_ens*_reg11.nc'))
    print(f'{len(files)} HIST members')
    with ProcessPoolExecutor(N_JOBS) as ex:
        res = list(ex.map(member, files))
    ds = xr.concat(res, 'member')
    ds.attrs['source'] = DATA
    ds.attrs['units'] = 'area km2 (area_min_h), volume km3'
    ds.to_netcdf(f'{HERE}/lia_model_hist.nc')
    print(ds)

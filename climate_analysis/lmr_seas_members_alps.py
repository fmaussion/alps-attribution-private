"""Alpine glacier-weighted series of the 800 LMR Seasonal posterior members.

The members (tas anomaly, 2 deg, seasonal DJF/MAM/JJA/SON, 800-2000) are downloaded to
~/www_oggm/climate/lmr/LMR_Seasonal/members_tas/tas_ens<k>.nc (wget, 2026-11-04, from
https://atmos.uw.edu/~zilumeng/LMR_Seasonal/data/members/tas/; 594 MB each, ~475 GB).
For each member: the 7 grid points nearest to the RGI 11-01 glaciers with their glacier-
area weights, taken from flat_lmr_seas.nc (extract.py, same grid as tas_mean.nc) ->
weighted seasonal series. Only complete files are read (size == member 0's); results are
cached, so the script can be rerun while the download goes on.

    $LOCAL_PY lmr_seas_members_alps.py [--loop]   (--loop: repeat until all 800 are done)
-> series/lmr_seas_members_alps_seasonal.csv (rows: time index, cols: members),
   series/lmr_seas_members_alps_{jja,ann}.csv (year x member)
"""
import glob
import os
import sys
import time

import netCDF4
import numpy as np
import pandas as pd
import xarray as xr

HERE = os.path.dirname(os.path.abspath(__file__))
MEM = '/home/users/fmaussion/www_oggm/climate/lmr/LMR_Seasonal/members_tas'
OUT = f'{HERE}/series/lmr_seas_members_alps_seasonal.csv'
N = 800


def points():
    f = xr.open_dataset(f'{HERE}/flat_lmr_seas.nc', decode_times=False)
    return (f.lon.values, f.lat.values, f.weight.values / f.weight.values.sum(),
            f.year.values, f.season.values)


def extract(path, plon, plat, w):
    with netCDF4.Dataset(path) as d:
        lat, lon = d['lat'][:], d['lon'][:]
        ilat = [int(np.abs(lat - y).argmin()) for y in plat]
        ilon = [int(np.abs(lon - (x % 360)).argmin()) for x in plon]
        tas = d['tas']
        cols = [np.asarray(tas[:, 0, i, j], dtype=float) for i, j in zip(ilat, ilon)]
    return np.average(np.array(cols), axis=0, weights=w)


def run_once():
    plon, plat, w, year, season = points()
    done = pd.read_csv(OUT, index_col=0) if os.path.exists(OUT) else pd.DataFrame(index=range(len(year)))
    full = os.path.getsize(f'{MEM}/tas_ens0.nc') if os.path.exists(f'{MEM}/tas_ens0.nc') else None
    new = 0
    for k in range(N):
        c = f'ens{k:03d}'
        p = f'{MEM}/tas_ens{k}.nc'
        if c in done.columns or not os.path.exists(p) or os.path.getsize(p) != full:
            continue
        try:
            done[c] = extract(p, plon, plat, w)
            new += 1
        except Exception as e:      # still being written, or broken
            print(c, e, flush=True)
    if new:
        done = done[sorted(done.columns)]
        done.to_csv(OUT)
        s = done.assign(year=year, season=season)
        s.loc[s.season == 'JJA'].drop(columns='season').set_index('year').to_csv(
            f'{HERE}/series/lmr_seas_members_alps_jja.csv')
        s.drop(columns='season').groupby('year').mean().to_csv(
            f'{HERE}/series/lmr_seas_members_alps_ann.csv')
    print(f'{time.strftime("%H:%M")}: {done.shape[1]} members cached (+{new})', flush=True)
    return done.shape[1]


if __name__ == '__main__':
    while True:
        n = run_once()
        if '--loop' not in sys.argv or n >= N:
            break
        time.sleep(600)

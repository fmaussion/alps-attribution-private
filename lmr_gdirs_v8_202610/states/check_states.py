"""Check a round 7 state tree against the round 7 ensemble (plain xarray, no OGGM).

    python check_states.py <tree dir> <round 7 dataset dir>

Per member, on the glaciers of the tree's chunk files:
1. the run to 1850 (check/state1850_*) == the ensemble HIST member, 1500-1850;
2. the HIST run from the 1850 state (runs/hist_*) == the ensemble HIST, 1850-2025
   (a restart: round6 found tiny differences for a few small glaciers).
Exits non-zero if (1) is not exact to 1e-6 relative.
"""
import glob
import re
import sys

import numpy as np
import xarray as xr

tree, ens = sys.argv[1], sys.argv[2]
fails = []
members = sorted({re.search(r'_(ens\d{3})_reg11', f).group(1)
                  for f in glob.glob(f'{tree}/check/state1850_ens*_reg11_chunk*.nc')})
for m in members:
    st = xr.open_mfdataset(sorted(glob.glob(f'{tree}/check/state1850_{m}_reg11_chunk*.nc')),
                           combine='nested', concat_dim='rgi_id').load()
    hi = xr.open_mfdataset(sorted(glob.glob(f'{tree}/runs/hist_{m}_reg11_chunk*.nc')),
                           combine='nested', concat_dim='rgi_id').load()
    e = xr.open_dataset(f'{ens}/lmr_mira_hist_{m}_reg11.nc').sel(rgi_id=st.rgi_id).load()
    a = st.volume.sel(time=slice(1500, 1850)).sum('rgi_id')
    b = e.volume.sel(time=slice(1500, 1850)).sum('rgi_id')
    d1 = float(np.nanmax(np.abs(a - b) / b))
    yrs = slice(1850, 2025)
    a2 = hi.volume.sel(time=yrs)
    b2 = e.volume.sel(time=yrs)
    reg = float(np.nanmax(np.abs(a2.sum('rgi_id') - b2.sum('rgi_id')) / b2.sum('rgi_id')))
    per = (np.abs(a2 - b2) / b2.where(b2 > 0)).max('time')
    nbad = int((per > 1e-3).sum())
    print(f'{m}: {st.sizes["rgi_id"]} glaciers; to 1850 max rel diff {d1:.1e}; HIST from the '
          f'state: regional max rel diff {reg:.1e}, glaciers > 0.1% off: {nbad}; '
          f'V1850 {float(b.sel(time=1850)) * 1e-9:.3f} km3')
    if not d1 < 1e-6:
        fails.append(m)
print('FAILED:', fails if fails else 'none')
sys.exit(1 if fails else 0)

"""Summary of a state tree: L4 states per member, regional 1850 volume vs the
ensemble; and, if built, the L5 HIST runs (runs/) vs the ensemble HIST.

Usage: python summarize_states.py [name] (default sw_pf3.5_mf5_lam12_1850),
with the oggm_env python, on the login node. Reads <name>/check/ and the
round5 ensemble; counts the bundles of <name>/RGI62/b_240/L4.
"""
import glob
import os
import sys

import numpy as np
import pandas as pd
import xarray as xr

HERE = os.path.dirname(os.path.abspath(__file__))
NAME = sys.argv[1] if len(sys.argv) > 1 else 'sw_pf3.5_mf5_lam12_1850'
TREE = f'{HERE}/{NAME}'
ENS = '/home/www/fmaussion/runs/lmr_2025/round5/output_ens/ens_pf3.5_mf5_lam12'
SUB = pd.read_csv('/home/www/fmaussion/runs/lmr_2025/round5/filtered_ens/'
                  'ens_pf3.5_mf5_lam12/glacier_statistics_reg11.csv', index_col=0).index

bundles = glob.glob(f'{TREE}/RGI62/b_*/L4/RGI60-11/*.tar')
print(f'{NAME}: {len(bundles)} L4 bundles, '
      f'{sum(os.path.getsize(b) for b in bundles) / 1e9:.2f} GB')

rows = []
for f in sorted(glob.glob(f'{TREE}/check/state1850_ens*_reg11_chunk000.nc')):
    m = os.path.basename(f).split('_')[1]
    st = xr.concat([xr.open_dataset(x) for x in sorted(
        glob.glob(f'{TREE}/check/state1850_{m}_reg11_chunk*.nc'))], 'rgi_id')
    v = st.volume.sel(time=1850)
    ens = xr.open_dataset(f'{ENS}/lmr_mira_hist_{m}_reg11.nc').volume.sel(time=1850)
    ens = ens.sel(rgi_id=v.rgi_id)
    common = v.rgi_id.isin(SUB)
    rows.append(dict(member=m, glaciers=int(v.size),
                     with_state=int(np.isfinite(v).sum()),
                     vol1850_subset_km3=float(v.where(common).sum()) * 1e-9,
                     ens_vol1850_subset_km3=float(ens.where(common).sum()) * 1e-9,
                     max_abs_diff_m3=float(np.nanmax(np.abs(v - ens)))))
df = pd.DataFrame(rows).set_index('member')
print(df.round(3).to_string())

# L5: the HIST runs from the states
b5 = glob.glob(f'{TREE}/RGI62/b_*/L5/RGI60-11/*.tar')
if b5:
    print(f'\nL5: {len(b5)} bundles, {sum(os.path.getsize(b) for b in b5) / 1e9:.2f} GB')
    rows = []
    for m in df.index:
        fs = sorted(glob.glob(f'{TREE}/runs/hist_{m}_reg11_chunk*.nc'))
        run = xr.concat([xr.open_dataset(x) for x in fs], 'rgi_id')
        ens = xr.open_dataset(f'{ENS}/lmr_mira_hist_{m}_reg11.nc').volume
        common = run.rgi_id.isin(SUB)
        r = dict(member=m, chunks=len(fs),
                 with_run=int(np.isfinite(run.volume.isel(time=-1)).sum()))
        for y in [1850, 1900, 1950, 2000, 2020]:
            r[f'V{y}'] = float(run.volume.sel(time=y).where(common).sum()) * 1e-9
        e = ens.sel(rgi_id=run.rgi_id, time=run.time)
        r['max_rel_diff_vs_ens'] = float(np.nanmax(np.abs(run.volume - e) /
                                                  np.maximum(np.abs(e), 1.)))
        rows.append(r)
    print(pd.DataFrame(rows).set_index('member').round(6).to_string())

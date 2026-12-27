"""Leclercq length changes vs the round 7 HIST members (no new runs).

For the Leclercq glaciers with records spanning 1860-2000: length change per period, and
the retreat from the LIA max (obs max 1840-1875, model max 1800-1875) to the last obs,
for every HIST member of round7/output_ens/<NAME> (default ens_v8_adapbs_a5v10).
Also the corrected regional LIA area per member (round7/figs/lia_max_corrected_<NAME>.csv
if present).

    $LOCAL_PY member_lengths.py
-> members/member_lengths_<NAME>.csv, figs/member_lengths_<NAME>.png
"""
import glob
import os

import numpy as np
import pandas as pd
import xarray as xr
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(f'{HERE}/..')
NAME = os.environ.get('NAME', 'ens_v8_adapbs_a5v10')
LEC = f'{ROOT}/climate_analysis/leclercq_alps/leclercq_alps_pre1850.csv'
P = [(1860, 1920), (1920, 1970), (1970, 2000)]
STATES = ['ens023', 'ens007', 'ens083', 'ens010', 'ens169', 'ens118']

lec = pd.read_csv(LEC)
lec['rgi_id'] = lec.rgi_id.replace({'RGI60-11.03648': 'RGI60-11.03646'})
ids = sorted(lec.rgi_id.unique())
files = sorted(glob.glob(f'{ROOT}/round7/output_ens/{NAME}/lmr_mira_hist_ens*_reg11.nc'))
L = {}
for f in files:
    m = os.path.basename(f).split('_')[3]
    with xr.open_dataset(f) as ds:
        x = ds.length.sel(rgi_id=ids, time=slice(1800, 2025)).load()
    x['time'] = x.time.astype(int)
    L[m] = x.to_pandas()
rows = []
for rid, o in lec.groupby('rgi_id'):
    o = o.sort_values('year')
    end = o[o.year <= 2010].iloc[-1]
    full = o.year.min() <= 1860 and o.year.max() >= 2000
    r0 = dict(rgi_id=rid, name=o.name.iloc[0], full=full, end_year=int(end.year))
    obs = dict(r0, member='obs', retreat=float(end.dL_rel))
    for a, b in P:
        obs[f'd{a}_{b}'] = np.interp(b, o.year, o.dL) - np.interp(a, o.year, o.dL)
    rows.append(obs)
    for m, x in L.items():
        s = x[rid]
        r = dict(r0, member=m, retreat=s.loc[int(end.year)] - s.loc[1800:1875].max())
        for a, b in P:
            r[f'd{a}_{b}'] = s.loc[b] - s.loc[a]
        rows.append(r)
d = pd.DataFrame(rows)
os.makedirs(f'{HERE}/members', exist_ok=True)
d.to_csv(f'{HERE}/members/member_lengths_{NAME}.csv', index=False)

cols = [f'd{a}_{b}' for a, b in P]
full = d.loc[d.full]
med = full.groupby('member')[cols].median()
ret = d.groupby('member').retreat.median()
obs_ret = d.loc[d.member == 'obs'].set_index('rgi_id').retreat
d2 = d.loc[d.member != 'obs'].copy()
d2['ret_ratio'] = d2.retreat / d2.rgi_id.map(obs_ret)
rr = d2.groupby('member').ret_ratio.median()
tab = med.join(ret).join(rr)
pd.set_option('display.width', 200)
print(f'{full.rgi_id.nunique()} glaciers with 1860-2000 records; {len(L)} HIST members')
print(tab.loc[['obs'] + STATES].round(2))
q = tab.drop('obs').quantile([0.05, 0.5, 0.95])
print('member P5 / P50 / P95\n', q.round(2))
print('corr over members, 1860-1920 change vs retreat ratio:',
      round(tab.drop('obs')[cols[0]].corr(tab.drop('obs').ret_ratio), 2))

lia = f'{ROOT}/round7/figs/lia_max_corrected_{NAME}.csv'
if os.path.exists(lia):
    la = pd.read_csv(lia)
    print(la.head(3).to_string())

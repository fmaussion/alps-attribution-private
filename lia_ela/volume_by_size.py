"""Round 7 LIA volume per LIA outline group vs Henz et al. 2025, by size class.

Per LIA outline: the RGI glaciers whose main LIA outline it is (lia_rgi6_links), summed;
round 7 HIST member (default ens118), the year of max group area_min_h over 1800-1875,
volume that year. Only outlines with a modelled RGI group (no outline correction here).

    $LOCAL_PY volume_by_size.py [member] -> out/volume_by_size_<member>.csv
"""
import os, sys
import numpy as np, pandas as pd, xarray as xr
HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(f'{HERE}/..')
m = int(sys.argv[1]) if len(sys.argv) > 1 else 118
ds = xr.open_dataset(f'{ROOT}/round7/output_ens/ens_v8_adapbs_a5v10/'
                     f'lmr_mira_hist_ens{m:03d}_reg11.nc').sel(time=slice(1800, 1875))
hz = pd.read_csv(f'{ROOT}/data/LIA_IGM_thicknesses/'
                 'Alps-wide_glacier_geometry_50m_resolution_henz_et_al_2025.csv').set_index('LIA_ID')
links = pd.read_csv(f'{ROOT}/data/inventories/lia_rgi6_links.csv')
main = links.loc[links.is_main_lia & links.RGIId.isin(ds.rgi_id.values)]
a = ds.area_min_h.to_pandas()
v = ds.volume.to_pandas()
rows = []
for lid, g in main.groupby('LIA_ID'):
    if lid not in hz.index:
        continue
    ag = a[g.RGIId].sum(axis=1) / 1e6
    y = ag.idxmax()
    rows.append(dict(lia_id=lid, n_rgi=len(g), henz_area=hz.loc[lid, 'Area_LIA'],
                     henz_vol=hz.loc[lid, 'volume'], henz_ela=hz.loc[lid, 'ela'],
                     mod_area=ag.max(), mod_vol=v.loc[y, g.RGIId].sum() / 1e9, year=y))
d = pd.DataFrame(rows).set_index('lia_id')
d.to_csv(f'{HERE}/out/volume_by_size_ens{m:03d}.csv')
d['cls'] = pd.cut(d.henz_area, [0, 0.5, 1, 2, 5, 10, 20, 200])
t = d.groupby('cls', observed=True)[['henz_area', 'mod_area', 'henz_vol', 'mod_vol']].sum()
t['n'] = d.groupby('cls', observed=True).size()
t['area_ratio'] = t.mod_area / t.henz_area
t['vol_ratio'] = t.mod_vol / t.henz_vol
t['henz_thk'] = t.henz_vol / t.henz_area * 1e3
t['mod_thk'] = t.mod_vol / t.mod_area * 1e3
t.loc['all'] = t.sum()
for c, (x, y) in {'area_ratio': ('mod_area', 'henz_area'), 'vol_ratio': ('mod_vol', 'henz_vol')}.items():
    t.loc['all', c] = t.loc['all', x] / t.loc['all', y]
t.loc['all', 'henz_thk'] = t.loc['all', 'henz_vol'] / t.loc['all', 'henz_area'] * 1e3
t.loc['all', 'mod_thk'] = t.loc['all', 'mod_vol'] / t.loc['all', 'mod_area'] * 1e3
print(f'member {m:03d}, {len(d)} LIA outlines with a modelled group')
print(t.round(2).to_string())

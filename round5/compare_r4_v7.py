"""How well do round 4 and v7 runs match Hugonnet and the inversion volume?

Steps 1 and 2 of the 2026-10-24 step back (see CLAUDE.md, v7 section):
1. round 4: the 6 HIST members of lam8_jjas_dyn (year-1 runs, all with the
   ens183 dyn melt_f), regional and per glacier;
2. v7 (border 160, OGGM dyn calibration from 1000, the round4 set-up),
   calibrated on ens183, ens148 and ens010.

All on the common set of glaciers with output in every run. Mass = 900 x
volume (no firn without the snow model). Per glacier: dmdtda 2000-2020 =
(M2020 - M2000) / RGI area / 20 (as OGGM), against the Hugonnet value and its
error (from round4's dyn_calib_reg11.csv; the same observations in v7).

    python compare_r4_v7.py  ->  figs/compare_r4_v7_{regional,classes}.csv
"""
import os
import numpy as np
import pandas as pd
import xarray as xr

R = '/home/www/fmaussion/runs/lmr_2025'
HERE = os.path.dirname(os.path.abspath(__file__))
R4 = f'{R}/round4/ensemble/output/lam8_jjas_dyn'
RUNS = {f'r4 HIST ens{m} (ens183 params)': (f'{R4}/lmr_mira_hist_ens{m}_reg11.nc', 'v5')
        for m in ['183', '053', '123', '124', '153', '178']}
RUNS.update({
    'v7 calib ens183': (f'{R}/round5/output/default_ens183/hist_dyn_calib_reg11.nc', 'default_ens183'),
    'v7 calib ens148': (f'{R}/round5/output/default_ens148/hist_dyn_calib_reg11.nc', 'default_ens148'),
    'v7 calib ens010': (f'{R}/round5/output/default/hist_dyn_calib_reg11.nc', 'default'),
})
STATS = {'v5': f'{R}/lmr_gdirs_v5_202610/exps/lam8_jjas/RGI62/b_160/L3/summary/glacier_statistics_11.csv'}
for k in ['default_ens183', 'default_ens148', 'default']:
    STATS[k] = f'{R}/lmr_gdirs_v7_202610/exps/{k}/RGI62/b_160/L3/summary/glacier_statistics_11.csv'

obs = pd.read_csv(f'{R}/round4/sensitivity/output/lam8_jjas_dyn/dyn_calib_reg11.csv', index_col=0)
target = obs.dmdtda_mismatch_dynamic_calibration_reference
sigma = obs.dmdtda_dynamic_calibration_given_error / 0.2

data = {}
for name, (f, sk) in RUNS.items():
    with xr.open_dataset(f) as ds:
        v = ds.volume.sel(time=[2000, 2003, 2020]).load().to_pandas().T
        a03 = ds.area.sel(time=2003).load().to_pandas()
    st = pd.read_csv(STATS[sk], index_col=0, low_memory=False)
    data[name] = (v, a03, st)

common = target.dropna().index
for v, a03, st in data.values():
    ok = v.dropna().index
    common = common.intersection(ok[(v.loc[ok] > 0).all(axis=1)])
st0 = data[next(iter(data))][2]
A = st0.rgi_area_km2.reindex(common) * 1e6
print(f'common set: {len(common)} glaciers, {A.sum() / 1e6:.0f} km2 '
      f'({100 * A.sum() / 1e6 / st0.loc[st0.index.str.startswith("RGI60-11.0"), "rgi_area_km2"].sum():.1f}% of 11-01)')
tgt, sig = target[common], sigma[common]
tgt_reg = np.average(tgt, weights=A)

rows, cls_rows = [], []
bins = [0, 0.5, 1, 5, 10, 100]
cls = pd.cut(A / 1e6, bins)
for name, (v, a03, st) in data.items():
    v = v.loc[common]
    m = 900 * v
    dmdtda = (m[2020] - m[2000]) / A / 20
    mis = dmdtda - tgt
    inv = st.inv_volume_km3.reindex(common) * 1e9
    rows.append({
        'run': name,
        'dmdtda reg': np.average(dmdtda, weights=A),
        'target reg': tgt_reg,
        'mismatch reg': np.average(dmdtda, weights=A) - tgt_reg,
        'dV 00-20 km3': (v[2020].sum() - v[2000].sum()) / 1e9,
        'V2003/Vinv': v[2003].sum() / inv.sum(),
        'A2003/Argi': a03.reindex(common).sum() / A.sum(),
        '% area |mis|<=0.2s': 100 * A[mis.abs() <= 0.2 * sig].sum() / A.sum(),
        '% area |mis|<=1s': 100 * A[mis.abs() <= sig].sum() / A.sum(),
        'contrib mis>0': (mis.clip(lower=0) * A).sum() / A.sum(),
        'contrib mis<0': (mis.clip(upper=0) * A).sum() / A.sum(),
        'median |mis|': mis.abs().median(),
    })
    for c, idx in mis.groupby(cls, observed=True).groups.items():
        w = A[idx]
        cls_rows.append({'run': name, 'area class km2': str(c), 'n': len(idx),
                         'area share %': 100 * w.sum() / A.sum(),
                         'mean mis (area-w)': np.average(mis[idx], weights=w),
                         'contrib to reg mis': (mis[idx] * w).sum() / A.sum(),
                         'V2003/Vinv': v.loc[idx, 2003].sum() / inv[idx].sum(),
                         '% area within 1s': 100 * w[mis[idx].abs() <= sig[idx]].sum() / w.sum()})

pd.set_option('display.width', 250)
reg = pd.DataFrame(rows).set_index('run')
cl = pd.DataFrame(cls_rows).set_index(['run', 'area class km2'])
os.makedirs(f'{HERE}/figs', exist_ok=True)
reg.to_csv(f'{HERE}/figs/compare_r4_v7_regional.csv')
cl.to_csv(f'{HERE}/figs/compare_r4_v7_classes.csv')
print(reg.round(2).to_string())
print()
print(cl.round(2).to_string())

"""Static calibration of v8 (LAPrec precip) vs v7 (Mira's random precip, ens148
from 1850), same configuration (pf3.5 mf5 lam12, b240, ens010 temperature).

Usage: python compare_v7.py [v8 exp] [v7 exp]  -> prints, writes compare_v7.csv
"""
import os
import sys

import numpy as np
import pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
E8 = sys.argv[1] if len(sys.argv) > 1 else 'pf3.5_mf5_lam12'
E7 = sys.argv[2] if len(sys.argv) > 2 else 'sw_pf3.5_mf5_lam12'
P8 = f'{HERE}/exps/{E8}'
P7 = f'{HERE}/../lmr_gdirs_v7_202610/exps/{E7}'


def load(p):
    st = pd.read_csv(f'{p}/RGI62/b_240/L3/summary/glacier_statistics_11.csv', index_col=0,
                     low_memory=False)
    st = st[st.rgi_subregion == '11-01']
    tb = pd.read_csv(f'{p}/temp_bias/temp_bias.csv')
    return st, tb


rows = {}
for name, p in [('v8 LAPrec', P8), ('v7 random', P7)]:
    st, tb = load(p)
    ok = st.error_task.isna() if 'error_task' in st else pd.Series(True, index=st.index)
    a = st.rgi_area_km2
    w = a[ok] / a[ok].sum()
    r = {'glaciers': len(st), 'failed': int((~ok).sum()),
         'failed area km2': a[~ok].sum(),
         'failed tasks': ', '.join(f'{k} {v}' for k, v in st.loc[~ok, 'error_task'].value_counts().items())
         if 'error_task' in st else ''}
    for c in ['prcp_fac', 'melt_f', 'temp_bias']:
        r[f'{c} area-weighted'] = (st.loc[ok, c] * w).sum()
        r[f'{c} median'] = st.loc[ok, c].median()
    r['melt_f == prior (%area)'] = 100 * w[np.isclose(st.loc[ok, 'melt_f'], 5)].sum()
    pf = st.loc[ok, 'prcp_fac']
    r['prcp_fac at the +-20% bound (%area)'] = 100 * w[np.isclose(pf, 0.8 * 3.5, atol=1e-3)
                                                    | np.isclose(pf, 1.2 * 3.5, atol=1e-3)].sum()
    r['inv volume km3'] = st.loc[ok, 'inv_volume_km3'].sum()
    r['temp bias file, area-weighted'] = (tb.median_temp_bias_w_area_grouped * tb.rgi_area_km2).sum() \
        / tb.rgi_area_km2.sum()
    rows[name] = r
tab = pd.DataFrame(rows)
print(tab.to_string())
tab.to_csv(f'{HERE}/compare_v7.csv')

# Per glacier: how the parameters moved
st8, _ = load(P8)
st7, _ = load(P7)
c = st8.index[st8.error_task.isna()].intersection(st7.index[st7.error_task.isna()])
a = st8.loc[c, 'rgi_area_km2']
for k in ['prcp_fac', 'melt_f', 'temp_bias']:
    d = st8.loc[c, k] - st7.loc[c, k]
    print(f'{k}: v8 - v7 median {d.median():+.2f}, area-weighted {(d * a).sum() / a.sum():+.2f}, '
          f'P10/P90 {d.quantile(.1):+.2f}/{d.quantile(.9):+.2f}')

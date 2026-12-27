"""LIA max area / volume / mean thickness per MB lever config, 18 test glaciers, vs Henz.

From the stored series of the lia_geometry calibrations (calib/<RGI>_<tag>.nc, ens010
forcing): weighted over the top NTOP particles, area max over 1800-1875 and the volume
that year. The Henz comparison only for LIA outlines made of one RGI glacier (n_rgi == 1
in out/summary_lia.csv); for the others only the ratio to ref.

    $LOCAL_PY lia_volume_levers.py -> out/lia_volume_levers.csv
"""
import os
import numpy as np
import pandas as pd
import xarray as xr

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(f'{HERE}/..')
TAGS = ['ref', 'tg50', 'tg80', 'pg05', 'pg10', 'snow', 'wide']
NTOP = 20
ids = [l.strip() for l in open(f'{ROOT}/lia_geometry/test_ids.txt') if l.strip()]
s = pd.read_csv(f'{HERE}/out/summary_lia.csv', index_col=0)
s = s.loc[s.member == 10]
rows = []
for rid in ids:
    for tag in TAGS:
        f = f'{ROOT}/lia_geometry/calib/{rid}_{tag}.nc'
        if not os.path.exists(f):
            continue
        with xr.open_dataset(f) as ds:
            w = ds.weight.values
            top = np.argsort(-w)[:NTOP]
            top = top[w[top] > 0]
            a = ds.area_km2.sel(time=slice(1800, 1875)).values[top]
            v = ds.volume_km3.sel(time=slice(1800, 1875)).values[top]
            v03 = ds.volume_km3.sel(time=2003).values[top]
            a03 = ds.area_km2.sel(time=2003).values[top]
        iy = np.nanargmax(a, axis=1)
        amax = a[np.arange(len(top)), iy]
        vmax = v[np.arange(len(top)), iy]
        ww = w[top] / w[top].sum()
        rows.append(dict(rgi_id=rid, tag=tag, a_lia=np.sum(ww * amax), v_lia=np.sum(ww * vmax),
                         a_2003=np.sum(ww * a03), v_2003=np.sum(ww * v03)))
d = pd.DataFrame(rows)
d['h_lia'] = d.v_lia / d.a_lia * 1e3
d['dv_lia_2003'] = d.v_lia - d.v_2003
ref = d.loc[d.tag == 'ref'].set_index('rgi_id')
for c in ['a_lia', 'v_lia', 'h_lia', 'dv_lia_2003']:
    d[f'{c}_vs_ref'] = d[c] / d.rgi_id.map(ref[c])
d['n_rgi'] = d.rgi_id.map(s.n_rgi)
d['henz_area'] = d.rgi_id.map(s.henz_area)
d['henz_h'] = d.rgi_id.map(s.henz_vol / s.henz_area * 1e3)
d.loc[d.n_rgi > 1, ['henz_area', 'henz_h']] = np.nan
d['a_vs_henz'] = d.a_lia / d.henz_area
d['h_vs_henz'] = d.h_lia / d.henz_h
d.to_csv(f'{HERE}/out/lia_volume_levers.csv', index=False)
pd.set_option('display.width', 200)
print('medians over the 18 (vs ref) and over the single-RGI outlines (vs Henz, n =',
      int((s.loc[ids, 'n_rgi'] == 1).sum()), ')')
print(d.groupby('tag')[['a_lia_vs_ref', 'v_lia_vs_ref', 'h_lia_vs_ref', 'dv_lia_2003_vs_ref',
                        'a_vs_henz', 'h_vs_henz']].median().round(3).to_string())
print(d.loc[d.n_rgi == 1].pivot(index='rgi_id', columns='tag', values='h_vs_henz')
      .round(2).to_string())

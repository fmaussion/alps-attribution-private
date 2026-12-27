"""Tables from out/ela_henz.csv and out/wgms_ela.csv (see ela_henz.py).

    $LOCAL_PY analyse.py  -> prints the tables, writes out/summary_lia.csv, out/summary_wgms.csv
"""
import os
import numpy as np
import pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
pd.set_option('display.width', 250)
pd.set_option('display.max_columns', 40)
pd.set_option('display.max_rows', 200)

names = {}
for l in open(f'{HERE}/ids.txt'):
    if '#' in l and l.strip().startswith('RGI'):
        rid, n = l.split('#')
        names[rid.strip()] = n.strip().split(' (')[0]

d = pd.read_csv(f'{HERE}/out/ela_henz.csv')
d['name'] = d.rgi_id.map(names).fillna('')
w = pd.read_csv(f'{HERE}/out/wgms_ela.csv')

# --- WGMS: present-day ELA and ablation gradient, obs vs ens010 ------------------------
# ELA above the top band (no zero crossing, all negative) -> the top band, both sides
allneg = w.ela_obs.isna() & (w.b_mean_obs < 0)
w.loc[allneg, 'ela_obs'] = w.loc[allneg, 'zhi']
w['ela_mod_c'] = np.minimum(w.ela_mod, w.zhi)
w = w.loc[w.ela_obs.notna()]
ws = w.groupby('rgi_id').agg(name=('name', 'first'), n=('year', 'size'),
                             y0=('year', 'min'), y1=('year', 'max'),
                             ela_obs=('ela_obs', 'median'), ela_mod=('ela_mod_c', 'median'),
                             gabl_obs=('gabl_obs', 'median'),
                             gabl_mod=('gabl_mod', 'median'))
for p, (a, b) in {'7190': (1971, 1990), '0019': (2000, 2019)}.items():
    ww = w.loc[(w.year >= a) & (w.year <= b)]
    g = ww.groupby('rgi_id')
    ok = g.size() >= 10
    ws[f'ela_obs_{p}'] = g.ela_obs.median().where(ok)
    ws[f'ela_mod_{p}'] = g.ela_mod_c.median().where(ok)
ws['dela'] = ws.ela_mod - ws.ela_obs
ws['gratio'] = ws.gabl_mod / ws.gabl_obs
ws = ws.loc[ws.n >= 10]

# --- LIA ----------------------------------------------------------------------------
cols = ['name', 'member', 'henz_area', 'area_ens083', 'area_ens118', 'henz_zmin',
        'zmin_ens118', 'henz_ela', 'ela0_henzprof_henzgeom', 'ela_1800_1849',
        'ela_1850_1875', 'ela0_oggmprof_henzgeom', 'dT_henzgeom', 'ela0_oggmprof_oggmgeom',
        'dT_oggmgeom', 'ela0_henzprof_ens118', 'ela0_henzprof_ens083', 'gabl_1800_1849',
        'gabl_1971_1990', 'ela_1971_1990', 'ela_2000_2019']
d = d.set_index('rgi_id')
d['ela0_henzprof_oggmgeom'] = np.where(d.member == 118, d.ela0_henzprof_ens118,
                                       d.ela0_henzprof_ens083)
d['area_oggmgeom'] = np.where(d.member == 118, d.area_ens118, d.area_ens083)
d['d_clim_henz'] = d.ela_1800_1849 - d.henz_ela        # model LIA climate vs Henz
d['d_ela0_profile'] = d.ela0_oggmprof_henzgeom - d.ela0_henzprof_henzgeom  # profile shape
d['d_ela0_geom'] = d.ela0_henzprof_oggmgeom - d.ela0_henzprof_henzgeom     # geometry
d['area_ratio'] = d.area_oggmgeom / d.henz_area
for c in ['vol', 'zmean', 'aar']:
    d[f'{c}_oggmgeom'] = np.where(d.member == 118, d[f'{c}_ens118'], d[f'{c}_ens083'])
d['vol_ratio'] = d.vol_oggmgeom / d.henz_vol
d['dzmean'] = d.zmean_oggmgeom - d.zmean_henz
d['daar'] = d.aar_oggmgeom - d.aar_henz
d['dz_terminus'] = np.where(d.member == 118, d.zmin_ens118, d.zmin_ens083) - d.henz_zmin
d = d.join(ws[['ela_obs', 'ela_mod', 'ela_obs_7190', 'ela_mod_7190', 'ela_obs_0019',
               'ela_mod_0019', 'gabl_obs', 'gabl_mod', 'n']], rsuffix='_w')
# Delta ELA LIA -> 1971-90 / 2000-19
d['dELA7190_obs'] = d.ela_obs_7190 - d.henz_ela                 # WGMS - Henz
d['dELA7190_mod_clim'] = d.ela_1971_1990 - d.ela_1800_1849      # transient vs transient
d['dELA7190_mod_ss'] = d.ela_1971_1990 - d.ela0_oggmprof_henzgeom  # vs own ss ELA of obs
d['dELA0019_obs'] = d.ela_obs_0019 - d.henz_ela
d['dELA0019_mod_clim'] = d.ela_2000_2019 - d.ela_1800_1849
d['dELA0019_mod_ss'] = d.ela_2000_2019 - d.ela0_oggmprof_henzgeom
d.to_csv(f'{HERE}/out/summary_lia.csv')
ws.to_csv(f'{HERE}/out/summary_wgms.csv')

big = d.henz_area >= 5
for m in [118, 10]:
    x = d.loc[d.member == m]
    print(f'\n=== member {m:03d}: per glacier (areas km2, elevations m, dT K) ===')
    print(x[['name', 'henz_area', 'area_oggmgeom', 'dz_terminus', 'henz_ela',
             'ela0_henzprof_henzgeom', 'ela_1800_1849', 'ela_1850_1875',
             'ela0_oggmprof_henzgeom', 'dT_henzgeom', 'ela0_oggmprof_oggmgeom',
             'dT_oggmgeom', 'ela0_henzprof_oggmgeom', 'vol_ratio', 'dzmean', 'aar_henz',
             'aar_oggmgeom']].round(2).sort_values(
        'henz_area', ascending=False).to_string())
    for lab, sel in [('all', np.ones(len(x), bool)), ('LIA area >= 5 km2', (x.henz_area >= 5).values)]:
        xx = x.loc[sel]
        print(f'\n-- member {m:03d}, {lab} (n={len(xx)}), medians / area-weighted means:')
        for c in ['henz_ela', 'ela0_henzprof_henzgeom', 'ela_1800_1849', 'ela_1850_1875',
                  'd_clim_henz', 'ela0_oggmprof_henzgeom', 'd_ela0_profile', 'dT_henzgeom',
                  'ela0_oggmprof_oggmgeom', 'dT_oggmgeom', 'd_ela0_geom', 'area_ratio',
                  'vol_ratio', 'dzmean', 'aar_henz', 'aar_oggmgeom', 'daar',
                  'dz_terminus', 'gabl_1800_1849']:
            v = xx[c]
            wm = np.average(v.dropna(), weights=xx.loc[v.notna(), 'henz_area'])
            print(f'   {c:26s} median {v.median():9.3f}   area-wt {wm:9.3f}')

print('\n=== WGMS present day: ELA (median of years, capped at the top band) and ablation '
      'gradient (m ice / m, 500 m below the ELA), ens010 ===')
print(ws.round(4).to_string())
print('\nmedian model - obs ELA:', round(ws.dela.median()),
      ' | gradient ratio mod/obs median:', round(ws.gratio.median(), 2),
      f'(IQR {ws.gratio.quantile(.25):.2f}-{ws.gratio.quantile(.75):.2f})',
      ' | obs gradient median', round(ws.gabl_obs.median(), 4))

print('\n=== Delta ELA LIA -> 1971-90 and 2000-19 (member 118 / 010) ===')
for m in [118, 10]:
    x = d.loc[(d.member == m)]
    cc = ['name', 'henz_ela', 'ela_obs_7190', 'dELA7190_obs', 'dELA7190_mod_clim',
          'dELA7190_mod_ss', 'ela_obs_0019', 'dELA0019_obs', 'dELA0019_mod_clim',
          'dELA0019_mod_ss']
    xx = x.loc[x.ela_obs_7190.notna() | x.ela_obs_0019.notna(), cc]
    print(f'-- member {m:03d}')
    print(xx.round(0).to_string())
    print(xx.drop(columns='name').median().round(0).to_string())

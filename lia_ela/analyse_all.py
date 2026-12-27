"""OGGM climatic LIA ELA vs Henz et al. 2025 for every confidently linked LIA outline.

Per LIA outline (Reinthaler & Paul / Henz LIA_ID), the RGI glaciers whose main LIA outline
it is (lia_rgi6_links). OGGM ELA = RGI-area-weighted mean of the per-glacier climatic ELAs
(out/ela_all_rgi.csv, ela_all.py). Kept ("confident") when
  - >= 90% of the group's RGI area lies inside the outline (frac_in), and
  - RGI glaciers with another main outline cover <= 10% of the group's overlap (leak).
The strict variant also asks frac_of_rgi >= 0.8 for every glacier of the group.

    $LOCAL_PY analyse_all.py -> out/analyse_all.txt (stdout), out/ela_all_lia.csv,
                                out/ela_all_lia_ens118_confident.csv, figs/lia_ela_alps.png
"""
import os
import numpy as np
import pandas as pd
import geopandas as gpd
from scipy import stats
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.colors import LinearSegmentedColormap, TwoSlopeNorm

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(f'{HERE}/..')
HZ_CSV = (f'{ROOT}/data/LIA_IGM_thicknesses/'
          'Alps-wide_glacier_geometry_50m_resolution_henz_et_al_2025.csv')
LIA_SHP = f'{ROOT}/data/LIA_glacier_outlines_Alps/LIA_Alps_Reinthaler_Paul_2024.shp'
LINKS = f'{ROOT}/data/inventories/lia_rgi6_links.csv'
REGIONS = {1: 'Dauphiné', 2: 'Cottian/Maritime', 3: 'Graian', 4: 'Savoy Prealps',
           5: 'Pennine', 6: 'Bernese', 7: 'Glarus', 8: 'Lepontine', 9: 'Rhaetian W',
           10: 'Rhaetian E', 11: 'Rhaetian S', 12: 'Tauern W', 13: 'Dolomites/Julian',
           14: 'Northeastern'}
FRAC_IN, LEAK, FRAC_STRICT = 0.9, 0.1, 0.8
C_HZ, C_OG, INK, MUTED, GRID = '#2a78d6', '#eb6834', '#1f1f1d', '#6b6b66', '#e6e6e2'
STATES = [7, 23, 83, 118, 169]
pd.set_option('display.width', 200)

# --- per RGI glacier ELAs -> per member table, plus the mean of the 5 states
e = pd.read_csv(f'{HERE}/out/ela_all_rgi.csv')
ecols = [c for c in e.columns if c.startswith(('ela_', 'gabl', 'gacc'))]
st = e.loc[e.member.isin(STATES)].groupby('rgi_id')[ecols].mean()
st['member'] = 0         # 0 = mean of the 5 states
st = st.join(e.loc[e.member == 118].set_index('rgi_id')[['rgi_area', 'melt_f', 'prcp_fac',
                                                         'temp_bias']]).reset_index()
e = pd.concat([e, st], ignore_index=True)

# --- links and the confident groups
l = pd.read_csv(LINKS)
main = l.loc[l.is_main_lia]
g = main.groupby('LIA_ID').agg(n_rgi=('RGIId', 'size'), ov=('overlap_km2', 'sum'),
                               rgia=('rgi_area_km2', 'sum'), minfr=('frac_of_rgi', 'min'))
g['frac_in'] = g.ov / g.rgia
g['leak'] = (l.loc[~l.is_main_lia].groupby('LIA_ID').overlap_km2.sum()
             .reindex(g.index).fillna(0) / g.ov)
g['confident'] = (g.frac_in >= FRAC_IN) & (g.leak <= LEAK)
g['strict'] = g.confident & (g.minfr >= FRAC_STRICT)

hz = pd.read_csv(HZ_CSV).set_index('LIA_ID')
lia = gpd.read_file(LIA_SHP).set_index('LIA_ID')
cen = lia.geometry.to_crs(lia.estimate_utm_crs()).centroid.to_crs(4326)
hz['lon'], hz['lat'] = cen.reindex(hz.index).x, cen.reindex(hz.index).y


def wavg(x, w):
    ok = np.isfinite(x)
    return np.average(x[ok], weights=w[ok]) if ok.all() else np.nan   # all or nothing


rows = []
mg = main[['LIA_ID', 'RGIId']].merge(e, left_on='RGIId', right_on='rgi_id')
for (lid, m), x in mg.groupby(['LIA_ID', 'member']):
    w = x.rgi_area.values
    r = dict(lia_id=lid, member=m, rgi_area=w.sum(), n_mod=len(x))
    for c in ecols + ['temp_bias', 'prcp_fac', 'melt_f']:
        r[c] = wavg(x[c].values, w)
    rows.append(r)
d = pd.DataFrame(rows).set_index('lia_id')
d = d.join(g).join(hz[['ela', 'Area_LIA', 'reg_ID_NEW', 'solar_angl', 'aspect', 'precip',
                       'slope', 'lon', 'lat']])
d = d.loc[d.ela.notna() & (d.n_mod == d.n_rgi)]
d['reg_ID_NEW'] = d.reg_ID_NEW.astype(int)          # Henz ELA + every RGI glacier modelled
d['dela'] = d.ela_1800_1849 - d.ela
d.index.name = 'lia_id'
d.to_csv(f'{HERE}/out/ela_all_lia.csv')

print(f'LIA outlines with an RGI group: {len(g)}; confident {g.confident.sum()} '
      f'(strict {g.strict.sum()}); Henz outlines {len(hz)}, with an ELA {hz.ela.notna().sum()}')


def summary(x, col='dela'):
    v, w = x[col], x.Area_LIA
    ok = v.notna()
    v, w, xx = v[ok], w[ok], x[ok]
    res = v - np.average(v, weights=w)
    oc = 'ela_1800_1849' if col == 'dela' else col.replace('dela_', 'ela_')
    return dict(n=len(v), area=w.sum().round(0), median=v.median(),
                area_wt=np.average(v, weights=w), p16=v.quantile(0.16), p84=v.quantile(0.84),
                mad=np.median(np.abs(v - v.median())), rmse=np.sqrt(np.mean(v ** 2)),
                rmse_debiased=np.sqrt(np.mean(res ** 2)),
                r=stats.pearsonr(xx.ela, xx[oc])[0] if oc in xx else np.nan,
                frac_100=(np.abs(v) <= 100).mean())


print('\n== OGGM climatic ELA 1800-1849 - Henz ELA (m), confident links ==')
tab = []
for lab, sel in [('ens118', d.member == 118), ('ens010', d.member == 10),
                 ('5 states mean', d.member == 0)]:
    for sub, ss in [('all', d.confident), ('strict', d.strict),
                    ('LIA >= 1 km2', d.confident & (d.Area_LIA >= 1)),
                    ('LIA >= 5 km2', d.confident & (d.Area_LIA >= 5)),
                    ('not confident', ~d.confident)]:
        tab.append(dict(member=lab, subset=sub, **summary(d.loc[sel & ss])))
print(pd.DataFrame(tab).round(2).to_string(index=False))

x = d.loc[(d.member == 118) & d.confident].copy()
for p in ['1850_1875', '1971_1990', '2000_2019']:
    x[f'dela_{p}'] = x[f'ela_{p}'] - x.ela
print('\n== other periods, ens118, confident: OGGM ELA(period) - Henz ELA ==')
print(pd.DataFrame([dict(period=p, **summary(x, f'dela_{p}'))
                    for p in ['1850_1875', '1971_1990', '2000_2019']]).round(2).to_string())

# --- regional and local patterns
x['dhz_reg'] = x.ela - x.groupby('reg_ID_NEW').ela.transform('median')
x['dog_reg'] = x.ela_1800_1849 - x.groupby('reg_ID_NEW').ela_1800_1849.transform('median')
reg = x.groupby('reg_ID_NEW').agg(n=('ela', 'size'), area=('Area_LIA', 'sum'),
                                  henz=('ela', 'median'), oggm=('ela_1800_1849', 'median'),
                                  dela=('dela', 'median'),
                                  dela_p16=('dela', lambda v: v.quantile(0.16)),
                                  dela_p84=('dela', lambda v: v.quantile(0.84)),
                                  tb=('temp_bias', 'median'), pf=('prcp_fac', 'median'))
reg['name'] = [REGIONS[i] for i in reg.index]
reg['dela_area_wt'] = (x.dela * x.Area_LIA).groupby(x.reg_ID_NEW).sum() / \
    x.Area_LIA.groupby(x.reg_ID_NEW).sum()
print('\n== by Henz region (ens118, confident): medians ==')
print(reg.round(1).to_string())
rr = reg.loc[reg.n >= 10]
print(f'\nregional medians (n >= 10, {len(rr)} regions): r = '
      f'{stats.pearsonr(rr.henz, rr.oggm)[0]:.2f}; Henz range {rr.henz.max() - rr.henz.min():.0f}'
      f' m, OGGM range {rr.oggm.max() - rr.oggm.min():.0f} m; '
      f'regression slope OGGM on Henz {np.polyfit(rr.henz, rr.oggm, 1)[0]:.2f}')
print(f'within-region anomalies: r = {stats.pearsonr(x.dhz_reg, x.dog_reg)[0]:.2f}, '
      f'std Henz {x.dhz_reg.std():.0f} m, std OGGM {x.dog_reg.std():.0f} m')
print(f'all outlines: r = {stats.pearsonr(x.ela, x.ela_1800_1849)[0]:.2f}, slope OGGM on '
      f'Henz {np.polyfit(x.ela, x.ela_1800_1849, 1)[0]:.2f}, std Henz {x.ela.std():.0f}, '
      f'std OGGM {x.ela_1800_1849.std():.0f}')

print('\n== ΔELA (OGGM - Henz) vs drivers, ens118, confident: Spearman rho ==')
for c in ['solar_angl', 'aspect', 'precip', 'slope', 'Area_LIA', 'lon', 'lat', 'temp_bias',
          'prcp_fac', 'melt_f', 'ela']:
    rho, p = stats.spearmanr(x[c], x.dela, nan_policy='omit')
    print(f'{c:12s} rho {rho:+.2f} (p {p:.1e})')
x['sun_cls'] = pd.qcut(x.solar_angl, 5)
print('\nby Henz median sun incidence angle quintile:')
print(x.groupby('sun_cls', observed=True).agg(n=('dela', 'size'), dela=('dela', 'median'),
                                              henz_dev=('dhz_reg', 'median'),
                                              oggm_dev=('dog_reg', 'median')).round(0))
x['size_cls'] = pd.cut(x.Area_LIA, [0, 0.5, 1, 2, 5, 10, 20, 200])
print('\nby LIA area class:')
print(x.groupby('size_cls', observed=True).agg(n=('dela', 'size'), dela=('dela', 'median'),
                                               p16=('dela', lambda v: v.quantile(0.16)),
                                               p84=('dela', lambda v: v.quantile(0.84)))
      .round(0))
# remove the sun-angle effect (linear on Henz's own within-region anomaly)
ok = x.solar_angl.notna()
print(f'(sun angle missing for {(~ok).sum()} outlines)')
k = np.polyfit(x.solar_angl[ok], x.dhz_reg[ok], 1)
x['ela_sun'] = x.ela - k[0] * (x.solar_angl - x.solar_angl.median())
k2 = np.polyfit(x.solar_angl[ok], x.dog_reg[ok], 1)
print(f'\nwithin-region ELA vs sun angle: Henz {k[0]:.1f}, OGGM {k2[0]:.1f} m / deg')
print(f'Henz ELA with the sun-angle effect removed: '
      f'r(Henz, OGGM) {stats.pearsonr(x.ela_sun[ok], x.ela_1800_1849[ok])[0]:.2f} (was '
      f'{stats.pearsonr(x.ela[ok], x.ela_1800_1849[ok])[0]:.2f}), debiased RMSE '
      f'{np.nanstd(x.ela_1800_1849 - x.ela_sun):.0f} m (was {x.dela[ok].std():.0f})')

# --- benchmark: geometric ELAs of the LIA outlines (Henz CSV: THAR 0.5, AAR 0.67, AABR)
# Any ELA that keeps a glacier alive lies inside its elevation range, so part of the
# agreement is built in. How much does OGGM know beyond the glacier's position?
x = x.join(hz[['THAR', 'AAR', 'AABR_alps']])
print('\n== benchmark vs geometric ELA methods (same outlines) ==')
bt = []
for c in ['ela_1800_1849', 'THAR', 'AAR', 'AABR_alps']:
    dv = x[c] - x.ela
    an = x[c] - x.groupby('reg_ID_NEW')[c].transform('median')
    rg = x.groupby('reg_ID_NEW').agg(h=('ela', 'median'), v=(c, 'median'),
                                     n=('ela', 'size')).query('n >= 10')
    bt.append(dict(method=c, bias_median=dv.median(), r=stats.pearsonr(x.ela, x[c])[0],
                   rmse_debiased=dv.std(), r_within_region=stats.pearsonr(x.dhz_reg, an)[0],
                   reg_slope=np.polyfit(rg.h, rg.v, 1)[0],
                   bias_lt05km2=dv[x.Area_LIA < 0.5].median(),
                   bias_ge1km2=dv[x.Area_LIA >= 1].median(),
                   rmse_ge1km2=dv[x.Area_LIA >= 1].std(),
                   sun_slope=np.polyfit(x.solar_angl[ok], an[ok], 1)[0]))
print(pd.DataFrame(bt).round(2).to_string(index=False))
r1 = x.ela - np.polyval(np.polyfit(x.AABR_alps, x.ela, 1), x.AABR_alps)
r2 = x.ela_1800_1849 - np.polyval(np.polyfit(x.AABR_alps, x.ela_1800_1849, 1), x.AABR_alps)
print(f'partial r(Henz, OGGM | AABR) = {stats.pearsonr(r1, r2)[0]:.2f}')
x.to_csv(f'{HERE}/out/ela_all_lia_ens118_confident.csv')


# --- figures
def style(ax):
    ax.grid(color=GRID, lw=0.6)
    ax.set_axisbelow(True)
    for sp in ['top', 'right']:
        ax.spines[sp].set_visible(False)
    ax.tick_params(colors=MUTED, labelsize=8)


div = LinearSegmentedColormap.from_list('div', ['#1f5fae', '#7fa8d8', '#e8e8e4', '#f0a07a',
                                                '#c0461b'])
sz = lambda a: 4 + 10 * np.sqrt(a)
fig = plt.figure(figsize=(15, 10))
gs = fig.add_gridspec(2, 3, height_ratios=[1, 1])
ax = fig.add_subplot(gs[0, 0])
o = x.sort_values('Area_LIA', ascending=False)
ax.scatter(o.ela, o.ela_1800_1849, s=sz(o.Area_LIA), c=C_OG, edgecolor='white', lw=0.5,
           alpha=0.8, zorder=3)
lim = [2200, 3500]
ax.plot(lim, lim, color=MUTED, lw=1)
for dd in [-100, 100]:
    ax.plot(lim, np.add(lim, dd), color=MUTED, lw=0.6, ls=':')
ax.set_xlim(lim)
ax.set_ylim(lim)
s = summary(x)
ax.text(0.03, 0.97, f'n = {s["n"]}, {s["area"]:.0f} km² LIA\nbias median {s["median"]:+.0f} m, '
        f'area-wt {s["area_wt"]:+.0f} m\nP16–P84 {s["p16"]:+.0f} to {s["p84"]:+.0f} m\n'
        f'r = {s["r"]:.2f}, {100 * s["frac_100"]:.0f}% within ±100 m',
        transform=ax.transAxes, va='top', fontsize=8, color=INK)
ax.set_xlabel('Henz et al. LIA ELA (m)', color=MUTED)
ax.set_ylabel('OGGM climatic ELA 1800–1849, ens118 (m)', color=MUTED)
ax.set_title('a  per LIA outline (marker ~ LIA area), 1:1 ± 100 m', fontsize=9, color=INK,
             loc='left')
style(ax)

ax = fig.add_subplot(gs[0, 1:])
norm = TwoSlopeNorm(0, -300, 300)
sc = ax.scatter(o.lon, o.lat, s=sz(o.Area_LIA), c=o.dela.clip(-300, 300), cmap=div,
                norm=norm, edgecolor='#555', lw=0.3, zorder=3)
cb = fig.colorbar(sc, ax=ax, shrink=0.8, pad=0.01)
cb.set_label('OGGM − Henz ELA (m)', color=MUTED)
cb.ax.tick_params(colors=MUTED, labelsize=8)
for i, v in x.groupby('reg_ID_NEW')[['lon', 'lat']].median().iterrows():
    ax.text(v.lon, v.lat + 0.12, str(i), fontsize=10, color=INK, ha='center', weight='bold')
ax.set_aspect(1 / np.cos(np.deg2rad(46)))
ax.set_title('b  OGGM − Henz ELA (bold: Henz region IDs)', fontsize=9, color=INK, loc='left')
style(ax)

ax = fig.add_subplot(gs[1, 0])
rs = reg.sort_values('henz')
yy = np.arange(len(rs))
ax.hlines(yy, rs.henz, rs.oggm, color=GRID, lw=3)
ax.scatter(rs.henz, yy, color=C_HZ, s=40, zorder=3, label='Henz')
ax.scatter(rs.oggm, yy, color=C_OG, s=40, zorder=3, label='OGGM ens118')
ax.set_yticks(yy, [f'{i} {rs.loc[i, "name"]} (n {rs.loc[i, "n"]})' for i in rs.index],
              fontsize=8)
ax.set_xlabel('median ELA (m)', color=MUTED)
ax.set_title('c  regional medians', fontsize=9, color=INK, loc='left')
ax.legend(fontsize=8, frameon=False, loc='lower right')
style(ax)

ax = fig.add_subplot(gs[1, 1])
ax.scatter(x.solar_angl, x.dhz_reg, s=6, color=C_HZ, alpha=0.25, lw=0)
ax.scatter(x.solar_angl, x.dog_reg, s=6, color=C_OG, alpha=0.25, lw=0)
b = pd.qcut(x.solar_angl, 10)
gb = x.groupby(b, observed=True)
ax.plot(gb.solar_angl.median(), gb.dhz_reg.median(), color=C_HZ, lw=2, marker='o',
        label='Henz')
ax.plot(gb.solar_angl.median(), gb.dog_reg.median(), color=C_OG, lw=2, marker='o',
        label='OGGM ens118')
x['daabr_reg'] = x.AABR_alps - x.groupby('reg_ID_NEW').AABR_alps.transform('median')
ax.plot(gb.solar_angl.median(), x.groupby(b, observed=True).daabr_reg.median(), color=MUTED,
        lw=1.5, ls='--', marker='s', ms=4, label='AABR of the LIA outline (geometry only)')
ax.set_ylim(-500, 500)
ax.axhline(0, color=MUTED, lw=0.6)
ax.set_xlabel('Henz median sun incidence angle (°; low = shaded / N-facing)', color=MUTED)
ax.set_ylabel('ELA − regional median (m)', color=MUTED)
ax.set_title('d  local pattern: ELA anomaly vs sun exposure (deciles)', fontsize=9,
             color=INK, loc='left')
ax.legend(fontsize=8, frameon=False)
style(ax)

ax = fig.add_subplot(gs[1, 2])
ax.scatter(x.Area_LIA, x.dela, s=6, color=C_OG, alpha=0.3, lw=0)
b = pd.cut(x.Area_LIA, [0, 0.25, 0.5, 1, 2, 5, 10, 20, 200])
gb = x.groupby(b, observed=True)
ax.plot(gb.Area_LIA.median(), gb.dela.median(), color=INK, lw=2, marker='o',
        label='median')
ax.fill_between(gb.Area_LIA.median(), gb.dela.quantile(0.16), gb.dela.quantile(0.84),
                color=MUTED, alpha=0.2, lw=0, label='P16–P84')
x['daabr'] = x.AABR_alps - x.ela
ax.plot(gb.Area_LIA.median(), x.groupby(b, observed=True).daabr.median(), color=MUTED, lw=1.5,
        ls='--', marker='s', ms=4, label='AABR − Henz (geometry only)')
ax.set_xscale('log')
ax.set_ylim(-500, 500)
ax.axhline(0, color=MUTED, lw=0.6)
ax.set_xlabel('LIA area (km²)', color=MUTED)
ax.set_ylabel('OGGM − Henz ELA (m)', color=MUTED)
ax.set_title('e  OGGM − Henz ELA vs glacier size', fontsize=9, color=INK, loc='left')
ax.legend(fontsize=8, frameon=False)
style(ax)
fig.tight_layout()
fig.savefig(f'{HERE}/figs/lia_ela_alps.png', dpi=140)
print('ok')

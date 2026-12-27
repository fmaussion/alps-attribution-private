"""Summary and figure of precip_wgms.py (reads precip_wgms/stats.csv, mb.csv).

Output: precip_wgms/summary.csv, figs/precip_wgms.png, figs/precip_wgms_series.png
"""
import os

import numpy as np
import pandas as pd
import matplotlib.pyplot as plt

HERE = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.join(HERE, 'precip_wgms')
st = pd.read_csv(f'{OUT}/stats.csv')
st['rnd'] = st.variant.str.startswith('rnd')
SEASONS = ['annual', 'winter', 'summer']
METRICS = ['r', 'r_detr', 'rmse', 'std_ratio']
MAIN = [('ens148', 'C0', 'ens148 (current, random)'), ('mira', 'C3', 'ERA5 (Mira)'),
        ('era5', 'k', 'ERA5 (original)'), ('laprec', 'C2', 'LAPrec 0.25°'),
        ('laprec5k', 'C8', 'LAPrec 5 km')]

# Median over glaciers, per variant; the random members give a null range
rows = []
for s in SEASONS:
    d = st[st.season == s]
    med = d.groupby('variant')[METRICS].median()
    r = {'season': s, 'n_glaciers': d.rgi_id.nunique()}
    for v, _, _ in MAIN:
        for m in METRICS:
            r[f'{v}_{m}'] = med.loc[v, m]
    rm = med[med.index.str.startswith('rnd')]
    for m in METRICS:
        r[f'rnd_{m}_min'] = rm[m].min()
        r[f'rnd_{m}_max'] = rm[m].max()
    # per glacier: how often is the variant better than ens148 (r_detr)?
    p = d.pivot(index='rgi_id', columns='variant', values='r_detr')
    for v in ['mira', 'era5', 'laprec', 'laprec5k']:
        r[f'{v}_better_r_detr_frac'] = (p[v] > p['ens148']).mean()
        r[f'{v}_minus_ens148_r_detr_median'] = (p[v] - p['ens148']).median()
    # where does each glacier's random-member mean sit? (mean over the 20)
    r['rnd_mean_r_detr'] = d[d.rnd].groupby('rgi_id').r_detr.mean().median()
    rows.append(r)
summ = pd.DataFrame(rows).set_index('season').T
summ.to_csv(f'{OUT}/summary.csv', float_format='%.3f')
print(summ.round(3).to_string())

fig, axs = plt.subplots(2, 3, figsize=(16, 9), sharey='row')
for j, s in enumerate(SEASONS):
    d = st[st.season == s]
    order = d[d.variant == 'ens148'].sort_values('r_detr').rgi_id.values
    names = d.drop_duplicates('rgi_id').set_index('rgi_id').name
    x = {g: i for i, g in enumerate(order)}
    for i, (m, lab) in enumerate([('r_detr', 'r, detrended'), ('rmse', 'RMSE (mm w.e.)')]):
        ax = axs[i, j]
        dr = d[d.rnd]
        ax.scatter(dr.rgi_id.map(x), dr[m], color='grey', s=8, alpha=.4,
                   label='other random members (20)')
        for v, c, vlab in MAIN:
            dv = d[d.variant == v]
            ax.scatter(dv.rgi_id.map(x), dv[m], color=c, s=30, label=vlab, zorder=3)
        ax.set_xticks(range(len(order)), [names[g].title()[:14] for g in order],
                      rotation=90, fontsize=7)
        if j == 0:
            ax.set_ylabel(lab)
        if i == 0:
            ax.set_title(f'{s} balance vs WGMS ({len(order)} glaciers)')
            ax.axhline(0, color='grey', lw=.5)
axs[0, 0].legend(fontsize=8, loc='lower right')
fig.suptitle('Fixed-geometry OGGM MB with HIST temperature and different precip, '
             'each recalibrated to Hugonnet 2000–2020 (WGMS hydrological years 1953–2020)')
fig.tight_layout()
fig.savefig(os.path.join(HERE, 'figs', 'precip_wgms.png'), dpi=130)

# Example series: winter balance of the glaciers with the longest winter records
mb = pd.read_csv(f'{OUT}/mb.csv')
w = mb[(mb.season == 'winter') & mb.wgms.notna() & (mb.variant == 'ens148')]
top = w.groupby('rgi_id').size().sort_values(ascending=False).index[:4]
names = st.drop_duplicates('rgi_id').set_index('rgi_id').name
fig, axs = plt.subplots(len(top), 1, figsize=(12, 2.6 * len(top)), sharex=True)
for ax, g in zip(axs, top):
    d = mb[(mb.rgi_id == g) & (mb.season == 'winter')]
    o = d[d.variant == 'ens148'].set_index('year').wgms
    ax.plot(o, 'o-', color='grey', ms=3, lw=1.5, label='WGMS')
    for v, c, vlab in MAIN:
        dv = d[d.variant == v].set_index('year').model
        rr = st[(st.rgi_id == g) & (st.season == 'winter') & (st.variant == v)].r_detr
        ax.plot(dv, color=c, lw=1.2, label=f'{vlab} (r detr. {rr.iloc[0]:.2f})')
    ax.set_title(f'{names[g].title()}: winter balance', fontsize=10)
    ax.set_ylabel('mm w.e.')
    ax.legend(fontsize=7, ncol=4, loc='upper left')
fig.tight_layout()
fig.savefig(os.path.join(HERE, 'figs', 'precip_wgms_series.png'), dpi=130)
print('wrote figs/precip_wgms.png, figs/precip_wgms_series.png')

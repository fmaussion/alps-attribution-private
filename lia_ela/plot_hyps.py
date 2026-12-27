"""Figure: LIA hypsometry Henz vs OGGM (HEF, Aletsch) and OGGM LIA climate ELA vs Henz ELA.

    PYTHONPATH=../lia_geometry/oggm_adapbs:../lia_geometry $LOCAL_PY plot_hyps.py
-> figs/lia_hyps_ela.png
"""
import os
import pickle
import numpy as np
import pandas as pd
import geopandas as gpd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

import ela_henz as eh

HERE = os.path.dirname(os.path.abspath(__file__))
C_HZ, C_OG, C_RGI, INK, MUTED = '#2a78d6', '#eb6834', '#9a9a94', '#1f1f1d', '#6b6b66'
BINS = np.arange(1500, 4300, 100)

d = pd.read_csv(f'{HERE}/out/summary_lia.csv', index_col=0)
lia = gpd.read_file(eh.LIA_SHP).set_index('LIA_ID')
links = pd.read_csv(eh.LINKS)
main = links.loc[links.is_main_lia]


def oggm_hyps(group, key):
    z, a = [], []
    for g in group:
        with open(eh.GEOM.format(g[-5:-2]), 'rb') as f:
            rec = {r['rgi_id']: r for r in pickle.load(f)}.get(g)
        if rec is None or key not in rec:
            continue
        st = rec[key]
        ok = st['area'] > 0
        z.append(st['surface_h'][ok])
        a.append(st['area'][ok])
    return np.concatenate(z), np.concatenate(a)


fig, axs = plt.subplots(1, 3, figsize=(13, 4.6), gridspec_kw=dict(width_ratios=[1, 1, 1.1]))
for ax, (rid, name) in zip(axs[:2], [('RGI60-11.00897', 'Hintereisferner'),
                                     ('RGI60-11.01450', 'Aletsch')]):
    r = d.loc[(d.index == rid) & (d.member == 118)].iloc[0]
    lid = int(r.lia_id)
    group = sorted(main.loc[main.LIA_ID == lid, 'RGIId'])
    zh, ah, _ = eh.hyps_henz(lid, lia.loc[lid, 'geometry'])
    for (z, a), c, lab in [((zh, ah), C_HZ, 'Henz LIA'),
                           (oggm_hyps(group, 'ens118_liamax'), C_OG, 'OGGM ens118 LIA max'),
                           (oggm_hyps(group, 'rgi'), C_RGI, 'OGGM RGI date')]:
        h, _ = np.histogram(z, bins=BINS, weights=a / 1e6)
        ax.stairs(h, BINS, orientation='horizontal', color=c, lw=2,
                  label=f'{lab} ({a.sum() / 1e6:.1f} km²)')
    ax.axhline(r.henz_ela, color=C_HZ, lw=1.2, ls='--')
    ax.axhline(r.ela_1800_1849, color=C_OG, lw=1.2, ls='--')
    ax.text(ax.get_xlim()[1] * 0.97, r.henz_ela + 15, f'Henz ELA {r.henz_ela:.0f}', ha='right',
            va='bottom', color=INK, fontsize=8)
    ax.text(ax.get_xlim()[1] * 0.97, r.ela_1800_1849 - 15,
            f'OGGM ELA 1800–49 {r.ela_1800_1849:.0f}', ha='right', va='top', color=INK,
            fontsize=8)
    ax.set_title(f'{name}: AAR at Henz ELA {r.aar_henz:.2f} (Henz) vs '
                 f'{r.aar_ens118:.2f} (OGGM)', fontsize=9, color=INK, loc='left')
    ax.set_xlabel('area per 100 m band (km²)', color=MUTED)
    ax.set_ylim(zh.min() - 150, zh.max() + 50)
    ax.legend(fontsize=8, frameon=False, loc='lower right')
axs[0].set_ylabel('surface elevation (m)', color=MUTED)

ax = axs[2]
x = d.loc[d.member == 118]
s = 8 + 6 * np.sqrt(x.henz_area)
ax.scatter(x.henz_ela, x.ela_1800_1849, s=s, color=C_OG, edgecolor='white', lw=0.8,
           label='OGGM climatic ELA 1800–49 (ens118)', zorder=3)
ax.scatter(x.henz_ela, x.ela0_oggmprof_henzgeom, s=s, color=C_HZ, edgecolor='white', lw=0.8,
           label='OGGM-profile ELA₀ of the Henz geometry', zorder=3)
lim = [2350, 3300]
ax.plot(lim, lim, color=MUTED, lw=1, zorder=1)
ax.set_xlim(lim)
ax.set_ylim(lim)
ax.set_xlabel('Henz et al. LIA ELA (m)', color=MUTED)
ax.set_ylabel('OGGM (m)', color=MUTED)
ax.set_title(f'{len(x)} glaciers (marker ~ LIA area); 1:1 line', fontsize=9, color=INK,
             loc='left')
ax.legend(fontsize=8, frameon=False, loc='upper left')
for a in axs:
    a.grid(color='#e6e6e2', lw=0.6)
    a.set_axisbelow(True)
    for sp in ['top', 'right']:
        a.spines[sp].set_visible(False)
    a.tick_params(colors=MUTED, labelsize=8)
fig.tight_layout()
os.makedirs(f'{HERE}/figs', exist_ok=True)
fig.savefig(f'{HERE}/figs/lia_hyps_ela.png', dpi=150)
print('ok')

"""Figures: OGGM vs WGMS MB profiles and gradients (out of wgms_gradients.py).

    $LOCAL_PY plot_wgms_grad.py -> figs/wgms_profiles.png, figs/wgms_gradients.png,
                                   stdout (-> out/wgms_gradients.txt)
"""
import os
import pickle
import numpy as np
import pandas as pd
from scipy import stats
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

HERE = os.path.dirname(os.path.abspath(__file__))
C_OBS, C_OG, INK, MUTED, GRID = '#1f1f1d', '#eb6834', '#1f1f1d', '#6b6b66', '#e6e6e2'
BAD = ['CLARIDENFIRN']        # obs profile unusable (gradient 0.05, mean -4.9 m ice)

g = pd.read_csv(f'{HERE}/out/wgms_grad_glaciers.csv').sort_values('area', ascending=False)
prof = pickle.load(open(f'{HERE}/out/wgms_mean_profiles.pkl', 'rb'))
g['short'] = g.name.str.split(r' \(|/|,', regex=True).str[0].str.strip().str.title()
ok = ~g.name.str.upper().str.startswith(tuple(BAD))
G = g.loc[ok].copy()
G['r_abl'] = G.gabl_mod / G.gabl_obs
acc = G.loc[G.n_acc >= 5]

print(f'{len(G)} glaciers (>= 10 profile years, {", ".join(BAD)} excluded)')
for lab, s in [('all', G.area > 0), ('>= 3 km2', G.area >= 3), ('< 3 km2', G.area < 3),
               ('>= 30 years', G.n_years >= 30)]:
    x = G.loc[s]
    print(f'{lab:12s} n {len(x):2d}  ablation obs {x.gabl_obs.median() * 1e3:.1f} '
          f'OGGM {x.gabl_mod.median() * 1e3:.1f} mm/m, ratio median {x.r_abl.median():.2f}, '
          f'area-wt {np.average(x.gabl_mod, weights=x.area) / np.average(x.gabl_obs, weights=x.area):.2f}')
print(f'ablation gradient across glaciers: Spearman(obs, OGGM) '
      f'{stats.spearmanr(G.gabl_obs, G.gabl_mod)[0]:+.2f}; P10-P90 obs '
      f'{G.gabl_obs.quantile(.1) * 1e3:.1f}-{G.gabl_obs.quantile(.9) * 1e3:.1f}, OGGM '
      f'{G.gabl_mod.quantile(.1) * 1e3:.1f}-{G.gabl_mod.quantile(.9) * 1e3:.1f} mm/m')
print(f'accumulation gradient (n {len(acc)}, >= 5 years with 3 bands above the ELA): obs '
      f'{acc.gacc_obs.median() * 1e3:.1f}, OGGM {acc.gacc_mod.median() * 1e3:.1f} mm/m')
print(G[['short', 'area', 'n_years', 'y0', 'y1', 'gabl_obs', 'gabl_mod', 'r_abl', 'n_acc',
         'gacc_obs', 'gacc_mod', 'ela_obs', 'ela_mod']].round(4).to_string(index=False))


def style(ax, fs=7):
    ax.grid(color=GRID, lw=0.6)
    ax.set_axisbelow(True)
    for sp in ['top', 'right']:
        ax.spines[sp].set_visible(False)
    ax.tick_params(colors=MUTED, labelsize=fs)


# --- figure 1: mean profiles
nc = 9
nr = int(np.ceil(len(g) / nc))
fig, axs = plt.subplots(nr, nc, figsize=(18, 2.7 * nr))
for ax, (_, r) in zip(axs.flat, g.iterrows()):
    p = prof[r.rgi_id]
    ax.axvline(0, color=MUTED, lw=0.6)
    ax.fill_betweenx(p['z'], p['bo'] - p['bo_std'], p['bo'] + p['bo_std'], color=C_OBS,
                     alpha=0.12, lw=0)
    ax.plot(p['bo'], p['z'], color=C_OBS, lw=1.8, marker='o', ms=2.5, label='WGMS')
    ax.plot(p['bm'], p['z'], color=C_OG, lw=1.8, marker='o', ms=2.5, label='OGGM')
    y0, y1, n = p['years']
    bad = ' — obs unusable' if r['name'].upper().startswith(tuple(BAD)) else ''
    ax.set_title(f'{r.short[:18]} {r.area:.1f} km²{bad}', fontsize=7.5, color=INK, loc='left')
    ax.text(0.97, 0.04, f'{y0}–{y1} (n {n})\nabl {r.gabl_obs * 1e3:.1f} / '
            f'{r.gabl_mod * 1e3:.1f}', transform=ax.transAxes, ha='right', va='bottom',
            fontsize=6.5, color=INK)
    style(ax)
for ax in axs.flat[len(g):]:
    ax.set_visible(False)
axs.flat[0].legend(fontsize=6.5, frameon=False, loc='upper left')
for ax in axs[:, 0]:
    ax.set_ylabel('elevation (m)', color=MUTED, fontsize=8)
for ax in axs[-1, :]:
    ax.set_xlabel('MB (m ice / yr)', color=MUTED, fontsize=8)
fig.suptitle('Mean annual MB profiles, WGMS (± 1 std of the years) vs OGGM on the same bands '
             'and years (bands in ≥ 80% of the years). abl: ablation gradient obs / OGGM, '
             'median of the yearly fits (mm ice / m)', fontsize=10, color=INK, x=0.01,
             ha='left')
fig.tight_layout(rect=(0, 0, 1, 0.985))
fig.savefig(f'{HERE}/figs/wgms_profiles.png', dpi=110)
plt.close(fig)

# --- figure 2: gradients
fig, axs = plt.subplots(1, 3, figsize=(15, 5))
sz = lambda a: 15 + 25 * np.sqrt(a)
ax = axs[0]
for long, c, lab in [(True, C_OG, '≥ 30 years'), (False, 'white', '< 30 years')]:
    x = G.loc[(G.n_years >= 30) == long]
    ax.scatter(x.gabl_obs * 1e3, x.gabl_mod * 1e3, s=sz(x.area), color=c, edgecolor=C_OG,
               lw=1.2, label=lab, zorder=3)
for _, r in G.loc[(G.area >= 3) | (G.r_abl > 2) | (G.r_abl < 0.45)].iterrows():
    ax.annotate(r.short[:12], (r.gabl_obs * 1e3, r.gabl_mod * 1e3), fontsize=7, color=INK,
                xytext=(4, 3), textcoords='offset points')
ax.plot([0, 14], [0, 14], color=MUTED, lw=1)
ax.set_xlim(0, 14)
ax.set_ylim(0, 14)
ax.set_xlabel('WGMS ablation gradient (mm ice / m)', color=MUTED)
ax.set_ylabel('OGGM, same bands and years', color=MUTED)
ax.set_title(f'a  ablation gradient, {len(G)} glaciers (marker ~ area); 1:1', fontsize=9,
             color=INK, loc='left')
ax.legend(fontsize=8, frameon=False, loc='upper left')

ax = axs[1]
ax.scatter(G.area, G.r_abl, s=sz(G.area), color=C_OG, edgecolor='white', lw=0.8, zorder=3)
ax.axhline(1, color=MUTED, lw=1)
b = pd.cut(G.area, [0, 1, 3, 30])
gb = G.groupby(b, observed=True)
ax.plot(gb.area.median(), gb.r_abl.median(), color=INK, lw=2, marker='s', ms=5,
        label='median (< 1, 1–3, > 3 km²)')
ax.set_xscale('log')
ax.set_yscale('log')
ax.set_yticks([0.3, 0.5, 0.7, 1, 1.5, 2, 3], ['0.3', '0.5', '0.7', '1', '1.5', '2', '3'])
ax.set_xlabel('RGI area (km²)', color=MUTED)
ax.set_ylabel('OGGM / WGMS ablation gradient', color=MUTED)
ax.set_title('b  gradient ratio vs glacier size', fontsize=9, color=INK, loc='left')
ax.legend(fontsize=8, frameon=False, loc='upper right')

ax = axs[2]
ax.scatter(acc.gacc_obs * 1e3, acc.gacc_mod * 1e3, s=sz(acc.area), color=C_OG,
           edgecolor='white', lw=0.8, zorder=3)
ax.plot([-3, 10], [-3, 10], color=MUTED, lw=1)
ax.axhline(5, color='#2a78d6', lw=1.2, ls='--', label='Henz et al. (5, capped at 2 m ice)')
ax.set_xlim(-3, 10)
ax.set_ylim(-3, 10)
ax.set_xlabel('WGMS accumulation gradient (mm ice / m)', color=MUTED)
ax.set_ylabel('OGGM, same bands and years', color=MUTED)
ax.set_title(f'c  accumulation gradient (500 m above the ELA), {len(acc)} glaciers',
             fontsize=9, color=INK, loc='left')
ax.legend(fontsize=8, frameon=False, loc='upper left')
for ax in axs:
    style(ax, 8)
fig.tight_layout()
fig.savefig(f'{HERE}/figs/wgms_gradients.png', dpi=150)
print('ok')

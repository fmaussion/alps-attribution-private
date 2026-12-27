"""Plots for retreat_fraction_1850_1900.py (run that first, for the same NAME / B_YEAR).

(a) per member: corrected LIA area (1800-1875 max) vs the modelled aggregate share of the
    a -> e retreat done by b; obs share with a glacier-bootstrap 16-84% band; obs LIA area.
(b) per glacier: modelled share vs obs share. Ensemble median with P5-P95, and the median
    of the members in the lower / upper third of LIA area.

    $LOCAL_PY plot_retreat_fraction.py   (env NAME, B_YEAR as for the analysis)
-> figs/retreat_fraction_1850_<B_YEAR>_<NAME>.png
"""
import os

import numpy as np
import pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

HERE = os.path.dirname(os.path.abspath(__file__))
NAME = os.environ.get('NAME', 'ens_v8_adapbs_a5v10')
B_YEAR = int(os.environ.get('B_YEAR', 1900))
TAG = f'1850_{B_YEAR}_{NAME}'
STATES = ['ens023', 'ens007', 'ens083', 'ens169', 'ens118']
LIA_OBS, LIA_SD = 4248, 217
INK, INK2, GRID = '#0b0b0b', '#52514e', '#e4e3df'
MEM_C, BIG_C, SMALL_C = '#2a78d6', '#2a78d6', '#eb6834'

m = pd.read_csv(f'{HERE}/retreat_fraction_{TAG}_members.csv', index_col=0)
obs = m.loc['obs']
m = m.drop('obs')
g = pd.read_csv(f'{HERE}/retreat_fraction_{TAG}_glaciers.csv', index_col=0)
fc = [c for c in g.columns if c.startswith('f_ens')]
dab = g.obs_f * g.obs_dae  # obs a->b change

# glacier bootstrap of the obs aggregate share
rng = np.random.default_rng(0)
bs = []
for _ in range(5000):
    i = rng.integers(0, len(g), len(g))
    bs.append(dab.values[i].sum() / g.obs_dae.values[i].sum())
lo, hi = np.percentile(bs, [16, 84])

# linear fit share ~ LIA area, and the area at which it reaches the obs share
k, c0 = np.polyfit(m.lia_area, m.f_agg, 1)
r = np.corrcoef(m.lia_area, m.f_agg)[0, 1]
a_obs = (obs.f_agg - c0) / k
in_band = m.loc[m.f_agg >= lo]

plt.rcParams.update({'font.size': 9, 'axes.edgecolor': INK2, 'axes.labelcolor': INK,
                     'xtick.color': INK2, 'ytick.color': INK2})
fig, axs = plt.subplots(1, 2, figsize=(11, 5), constrained_layout=True)

ax = axs[0]
ax.axhspan(lo * 100, hi * 100, color=GRID, zorder=0)
ax.axhline(obs.f_agg * 100, color=INK, lw=1.5, zorder=1)
ax.text(m.lia_area.min(), obs.f_agg * 100 + 0.6, f'obs {obs.f_agg:.0%} (16–84%: {lo:.0%}–{hi:.0%})',
        color=INK, fontsize=8, va='bottom')
ax.axvspan(LIA_OBS - LIA_SD, LIA_OBS + LIA_SD, color=SMALL_C, alpha=0.12, lw=0, zorder=0)
ax.axvline(LIA_OBS, color=SMALL_C, lw=1, ls='--', zorder=1)
ax.text(LIA_OBS + 10, 1, 'obs LIA area\n4248 ± 217', color=INK2, fontsize=8, va='bottom')
ax.scatter(m.lia_area, m.f_agg * 100, s=22, color=MEM_C, alpha=0.6, lw=0, zorder=2,
           label=f'HIST member ({len(m)})')
xs = np.array([m.lia_area.min(), max(m.lia_area.max(), LIA_OBS + LIA_SD)])
ax.plot(xs, (k * xs + c0) * 100, color=INK2, lw=1, zorder=1,
        label=f'fit, r = {r:.2f}: +{k * 1e4:.1f} pts / 100 km²')
s = m.loc[STATES]
ax.scatter(s.lia_area, s.f_agg * 100, s=60, marker='D', facecolor='white', edgecolor=INK,
           lw=1.5, zorder=3, label='perm states')
for n, row in s.iterrows():
    ax.annotate(n, (row.lia_area, row.f_agg * 100), xytext=(5, -3), textcoords='offset points',
                fontsize=7.5, color=INK)
best = m.f_agg.idxmax()
ax.annotate(best, (m.loc[best, 'lia_area'], m.loc[best, 'f_agg'] * 100), xytext=(5, 2),
            textcoords='offset points', fontsize=7.5, color=INK2)
ax.set_xlabel('LIA area, corrected 1800–1875 max (km²)')
ax.set_ylabel(f'share of the 1850 → ~2010 length retreat done by ~{B_YEAR} (%)')
ax.set_title(f'(a) Members: earlier retreat with a bigger LIA ({len(g)} glaciers, aggregate)',
             loc='left', fontsize=9.5, color=INK)
ax.grid(color=GRID, lw=0.6)
ax.set_axisbelow(True)
ax.legend(loc='lower right', fontsize=8, frameon=False)

ax = axs[1]
F = g[fc] * 100
fo = g.obs_f * 100
terc = m.lia_area.quantile([1 / 3, 2 / 3]).values
small = [f'f_{i}' for i in m.index[m.lia_area <= terc[0]]]
big = [f'f_{i}' for i in m.index[m.lia_area >= terc[1]]]
q5, q95 = F.quantile(0.05, axis=1), F.quantile(0.95, axis=1)
med_s, med_b = F[small].median(axis=1), F[big].median(axis=1)
lim = (-25, 75)
ax.plot(lim, lim, color=INK2, lw=1, ls='--', zorder=1)
ax.text(lim[1] - 2, lim[1] - 6, '1:1', color=INK2, fontsize=8, ha='right')
ax.hlines(fo, q5, q95, color=GRID, lw=3, zorder=1, label='all members P5–P95')
ax.plot(np.c_[med_s, med_b].T, np.c_[fo, fo].T, color=INK2, lw=0.6, zorder=1)
ax.scatter(med_s, fo, s=40, marker='o', color=SMALL_C, zorder=3, edgecolor='white', lw=1,
           label=f'median, smallest-LIA third (≤ {terc[0]:.0f} km²)')
ax.scatter(med_b, fo, s=44, marker='s', color=BIG_C, zorder=3, edgecolor='white', lw=1,
           label=f'median, largest-LIA third (≥ {terc[1]:.0f} km²)')
prev = -np.inf  # stack the labels where obs shares are close
for rid in fo.sort_values().index:
    yl = max(fo[rid], prev + 1.8)
    prev = yl
    x0 = max(med_b[rid], med_s[rid], q95[rid])
    ax.annotate(g.loc[rid, 'name'], (x0, fo[rid]), xytext=(x0 + 3, yl), fontsize=6.5,
                color=INK2, va='center',
                arrowprops=dict(arrowstyle='-', color=GRID, lw=0.6) if yl - fo[rid] > 0.5
                else None)
r_s = np.corrcoef(med_s, fo)[0, 1]
r_b = np.corrcoef(med_b, fo)[0, 1]
ax.set_xlim(lim)
ax.set_ylim(-5, 75)
ax.set_xlabel(f'modelled share by ~{B_YEAR} (%), same years as the obs')
ax.set_ylabel(f'observed share by ~{B_YEAR} (%)')
ax.set_title(f'(b) Glaciers: modelled vs observed share (r = {r_s:.2f} / {r_b:.2f})',
             loc='left', fontsize=9.5, color=INK)
ax.grid(color=GRID, lw=0.6)
ax.set_axisbelow(True)
ax.legend(loc='upper left', fontsize=7.5, frameon=False)

os.makedirs(f'{HERE}/figs', exist_ok=True)
out = f'{HERE}/figs/retreat_fraction_{TAG}.png'
fig.savefig(out, dpi=150)
print(out)
print(f'obs agg {obs.f_agg:.3f}, bootstrap 16-84 {lo:.3f}-{hi:.3f}')
print(f'fit: {k * 1e4:.2f} pts per 100 km2, r {r:.2f}; obs share reached at {a_obs:.0f} km2')
print(f'members with f_agg >= obs P16 ({lo:.3f}): {len(in_band)}:',
      in_band.sort_values('f_agg', ascending=False)[['f_agg', 'lia_area']].round(3).to_dict('index'))
print(f'terciles LIA area {terc.round(0)}; median share small / big third: '
      f'{m.f_agg[m.lia_area <= terc[0]].median():.3f} / {m.f_agg[m.lia_area >= terc[1]].median():.3f}')
print(f'per-glacier r with obs: small third {r_s:.2f}, big third {r_b:.2f}; '
      f'median bias small {np.median(med_s - fo):.1f}, big {np.median(med_b - fo):.1f} pts')

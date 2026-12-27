"""Round 6 version of round5/plot_lia_max.py: the LIA comparison with 5
round 6 states, the 1850 regional volume quantiles min / P25 / median /
P75 / max = ens123 / 023 / 117 / 010 / 178 (ens010, the calibration member,
stands for P75 instead of ens054, 0.6 km3 apart; ens041 is left out), ranked and labelled by their 1850 volume percentile
among the 197 NAT members (HIST == NAT before 1850).

Same data as round 5: the ensemble HIST strands (the round 6 L5 HIST
restarts are identical to them to <= 0.0085 km3 regionally) and the
per-glacier maxima of round5/filtered_ens/<NAME>/lia_max_members.csv.
References from round5/talk_common.py.

    python plot_lia_max.py   -> talk/lia_max_{volume,area}_round6.png
"""
import os
import sys

import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
import seaborn as sns

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, '../../round5'))
from talk_common import (ids, load, FDIR, VOLUME_REFS, AREA_REFS, dfo,  # noqa: E402
                         ref_lia_volume, REF_DV_ERR, REF_AREA_ERR)

# 5 states: the 1850 volume quantiles, with ens010 (the calibration member,
# P75) in place of ens054 (also P75, 0.6 km3 apart); ens041 (P90) left out
STATES = ['ens123', 'ens023', 'ens117', 'ens010', 'ens178']
WINDOW = (1800, 1875)
y0, y1 = WINDOW

_vn, _vh = load('volume')
pct = {m: 100 * (_vn.loc[1850] < _vh.loc[1850, m]).mean() for m in STATES}
order = sorted(STATES, key=lambda m: _vh.loc[1850, m])
colors = dict(zip(order, plt.cm.Reds(np.linspace(0.4, 0.95, len(order)))))
print('1850 volume percentiles: ' + ', '.join(
    f'{m} {_vh.loc[1850, m]:.1f} km3 P{pct[m]:.0f}' for m in order))


def label(m):
    return f'HIST {m} (1850: P{pct[m]:.0f})'


lm = pd.read_csv(f'{FDIR}/lia_max_members.csv', index_col=0)
nat_lm = lm.loc[lm.kind == 'nat']
hist_lm = lm.loc[lm.kind == 'hist'].set_index('member')


def lia_figure(var, col, ref_lia, ref_err, ylabel, refs, fname):
    series_nat, series_hist = load(var)
    with sns.axes_style('whitegrid'):
        fig, (ax, axr) = plt.subplots(
            1, 2, figsize=(12, 5.5), sharey=True,
            gridspec_kw={'width_ratios': [5, 1.3], 'wspace': 0.04})
        ax.axvspan(y0, y1, color='0.85', alpha=0.5, lw=0,
                   label=f'Window of the per-glacier max ({y0}–{y1})')
        for i, c in enumerate(series_nat.columns):
            ax.plot(series_nat.index, series_nat[c].values, color='C0',
                    alpha=0.15, linewidth=0.8,
                    label='NAT ensemble' if i == 0 else '_nolegend_')
        ax.plot(series_nat.index, series_nat.mean(axis=1), color='navy',
                linewidth=2, label='NAT ensemble mean')
        for m in order:
            ax.plot(series_hist.index, series_hist[m], color=colors[m],
                    linewidth=2, label=label(m))
        for r in refs:
            r(ax, series_hist[order])
        ax.set_xlim([1300, series_nat.index.max()])
        ax.set_xlabel('Year')
        ax.set_ylabel(ylabel)
        ax.legend(loc='lower left', fontsize=8.5)

        v = nat_lm[col].astype(float).values
        axr.boxplot(v, positions=[0], widths=0.5, showfliers=False,
                    medianprops={'color': 'navy', 'linewidth': 2},
                    boxprops={'color': 'C0'}, whiskerprops={'color': 'C0'},
                    capprops={'color': 'C0'})
        jit = np.random.default_rng(0).uniform(-0.15, 0.15, len(v))
        axr.scatter(jit, v, s=8, color='C0', alpha=0.4, lw=0)
        for m, x in zip(order, np.linspace(0.7, 1.3, len(order))):
            axr.scatter([x], [float(hist_lm.loc[m, col])], s=60, color=colors[m],
                        edgecolor='white', linewidth=1, zorder=3)
        axr.errorbar([2], [ref_lia], yerr=[ref_err], fmt='D', ms=8, color='k',
                     capsize=5, elinewidth=1.5, zorder=3)
        axr.set_xticks([0, 1, 2])
        axr.set_xticklabels(['NAT', 'HIST', 'Ref.'])
        axr.set_xlim(-0.6, 2.6)
        axr.set_title(f'Sum of per-glacier\nmax, {y0}–{y1}', fontsize=10)
        fig.suptitle(f'Alps-wide: {len(ids)} glaciers, {series_nat.shape[1]} NAT '
                     f'members, {len(order)} HIST members', y=0.98)
        fig.savefig(fname, bbox_inches='tight', dpi=150)
        plt.close(fig)
    h = hist_lm.loc[order, col].astype(float)
    print(f'{col}: NAT median {np.median(v):.0f} [P5–P95 {np.percentile(v, 5):.0f}–'
          f'{np.percentile(v, 95):.0f}], HIST ' + ', '.join(f'{m} {h[m]:.0f}' for m in order)
          + f'; ref {ref_lia:.0f} ± {ref_err:.0f}  -> {fname}')


lia_figure('volume', f'vol_at_amax_{y0}_{y1}', ref_lia_volume, REF_DV_ERR,
           'Total volume (km$^3$)', VOLUME_REFS, f'{HERE}/lia_max_volume_round6.png')
lia_figure('area', f'area_max_{y0}_{y1}', dfo['Area LIA'], REF_AREA_ERR * dfo['Area LIA'],
           'Total area (km$^2$)', AREA_REFS, f'{HERE}/lia_max_area_round6.png')

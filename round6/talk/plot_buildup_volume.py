"""Build-up slides from lia_max_volume_round6.png (left panel only, no LIA
window, no observations), identical axes in every step:
  step 1: the 197 NAT members (+ their mean);
  step 2: + 5 round 6 states (as plot_lia_max.py) (HIST == NAT before 1850) up to 1850;
  step 3: + their historical runs after 1850.
States ranked and labelled by their 1850 volume percentile, as in
plot_lia_max.py. Same data (round5/filtered_ens/<NAME>/).

    python plot_buildup_volume.py   -> talk/buildup_volume_step{1,2,3}.png
"""
import os
import sys

import numpy as np
import matplotlib.pyplot as plt
import seaborn as sns

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, '../../round5'))
from talk_common import ids, load  # noqa: E402

# 5 states: the 1850 volume quantiles, with ens010 (the calibration member,
# P75) in place of ens054 (also P75, 0.6 km3 apart); ens041 (P90) left out
STATES = ['ens123', 'ens023', 'ens117', 'ens010', 'ens178']
X0 = 1300

nat, hist = load('volume')
pct = {m: 100 * (nat.loc[1850] < hist.loc[1850, m]).mean() for m in STATES}
order = sorted(STATES, key=lambda m: hist.loc[1850, m])
colors = dict(zip(order, plt.cm.Reds(np.linspace(0.4, 0.95, len(order)))))
x1 = nat.index.max()
vals = np.concatenate([nat.loc[X0:].values.ravel(), hist.loc[X0:, order].values.ravel()])
ylim = (np.nanmin(vals) - 5, np.nanmax(vals) + 5)

for step in (1, 2, 3):
    with sns.axes_style('whitegrid'):
        fig, ax = plt.subplots(figsize=(10, 5.5))
        for i, c in enumerate(nat.columns):
            ax.plot(nat.index, nat[c].values, color='C0', alpha=0.15, lw=0.8,
                    label=f'NAT ensemble ({nat.shape[1]} members)' if i == 0 else '_nolegend_')
        ax.plot(nat.index, nat.mean(axis=1), color='navy', lw=2, label='NAT ensemble mean')
        if step >= 2:
            for m in order:
                h = hist[m] if step == 3 else hist[m].loc[:1850]
                ax.plot(h.index, h, color=colors[m], lw=2,
                        label=f'{"HIST " if step == 3 else ""}{m} (1850: P{pct[m]:.0f})')
            if step == 2:
                ax.axvline(1850, color='0.3', lw=1, ls=':')
        ax.set_xlim(X0, x1)
        ax.set_ylim(*ylim)
        ax.set_xlabel('Year')
        ax.set_ylabel('Total volume (km$^3$)')
        ax.set_title(f'Alps-wide: {len(ids)} glaciers', fontsize=12)
        ax.legend(loc='lower left', fontsize=8.5)
        out = f'{HERE}/buildup_volume_step{step}.png'
        fig.savefig(out, bbox_inches='tight', dpi=150)
        plt.close(fig)
        print(out)

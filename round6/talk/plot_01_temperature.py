# Talk (round 6), plot 1: HIST ens010 JJAS temperature, glacier-area
# weighted over the Alps, from 1300. Annual values (light) + 31-yr centred
# running mean.
# Input: the round 5 cache (BE_on_all HIST strand, built by
# round5/attribution/temperature_members.py).
# Output: talk/plot_01_temperature_ens010.png
# Env: MEMBER (default ens010), Y0 (default 1300).
import os

import pandas as pd
import matplotlib.pyplot as plt

MEMBER = os.environ.get('MEMBER', 'ens010')
Y0 = int(os.environ.get('Y0', 1300))
WINDOW = 31
RED = '#c0392b'
HERE = os.path.dirname(os.path.abspath(__file__))
CACHE = os.path.join(HERE, '../../round5/attribution/figs/'
                     'hist_jjas_temp_glacw_ens_pf3.5_mf5_lam12.csv')

t = pd.read_csv(CACHE, index_col=0)[MEMBER]
t.index = t.index.astype(int)
# Centred; min 15 yr so the line reaches the last year (one-sided at the end)
smooth = t.rolling(WINDOW, center=True, min_periods=15).mean()
t, smooth = t.loc[Y0:], smooth.loc[Y0:]

fig, ax = plt.subplots(figsize=(11, 4.2))
ax.plot(t.index, t, color=RED, alpha=0.3, lw=0.8, label='Annual')
ax.plot(smooth.index, smooth, color=RED, lw=2.5, label=f'{WINDOW}-yr running mean')
ax.set_xlim(Y0, t.index.max())
ax.set_ylim(10, 15)   # same as plot 2; clips 13 cold years and 2003 (15.3)
ax.set_ylabel('JJAS temperature (°C)')
ax.set_title('Alps summer temperature (glacier-area weighted)', loc='left', fontsize=12)
ax.legend(loc='upper left', frameon=False)
ax.grid(alpha=0.3)
for s in ('top', 'right'):
    ax.spines[s].set_visible(False)
out = os.path.join(HERE, f'plot_01_temperature_{MEMBER}.png')
fig.savefig(out, dpi=150, bbox_inches='tight')
print(out)
print('31-yr mean (°C):', smooth.loc[[1400, 1650, 1835, 1950, 2009, 2024]].round(2).to_dict())

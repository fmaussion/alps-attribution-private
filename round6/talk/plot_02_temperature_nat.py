# Talk (round 6), plot 2: as plot 1, 31-yr running means only, with the NAT
# climates from 1850 (blue). The NAT temperatures are the same whatever the
# glacier state (only the OGGM runs start from different 1850 states), so
# each NAT line is smoothed over its own 1850+ years only: it does not
# depend on any member's pre-1850 years. 197 NAT members (they end in
# 2005-2020, as their GCM runs).
# Centred 31-yr window, min 15 yr (one-sided at 1850 for NAT and at the
# ends).
# Input: round 5 caches (round5/attribution/figs/).
# Output: talk/plot_02_temperature_nat_<MEMBER>.png
# Env: MEMBER (default ens010), Y0 (default 1300).
import os

import pandas as pd
import matplotlib.pyplot as plt

MEMBER = os.environ.get('MEMBER', 'ens010')
Y0 = int(os.environ.get('Y0', 1300))
WINDOW = 31
RED, NAT_C, NAT_DARK = '#c0392b', '#5dade2', '#1b4f72'
HERE = os.path.dirname(os.path.abspath(__file__))
FIGS = os.path.join(HERE, '../../round5/attribution/figs')
EXP = 'ens_pf3.5_mf5_lam12'

hist = pd.read_csv(f'{FIGS}/hist_jjas_temp_glacw_{EXP}.csv', index_col=0)[MEMBER]
nat = pd.read_csv(f'{FIGS}/nat_jjas_temp_glacw_{EXP}.csv', index_col=0)
hist.index = nat.index = hist.index.astype(int)
nat = nat.drop(columns='hist_ens010').loc[1850:]


def smooth(x):
    return x.rolling(WINDOW, center=True, min_periods=15).mean()


hs = smooth(hist).loc[Y0:]
# smooth each member over its own 1850+ years only (NaN after its end)
ns = nat.apply(lambda c: smooth(c.dropna()))
med = ns.median(axis=1).where(ns.notnull().sum(axis=1) >= 100)

fig, ax = plt.subplots(figsize=(11, 4.2))
ax.plot(ns.index, ns.values, color=NAT_C, alpha=0.35, lw=0.7)
ax.plot([], [], color=NAT_C, lw=1, label=f'Natural forcing only ({ns.shape[1]} members)')
ax.plot(med.index, med, color=NAT_DARK, lw=2, label='Natural, median')
ax.plot(hs.index, hs, color=RED, lw=2.5, label='Historical')
ax.set_xlim(Y0, hs.index.max())
ax.set_ylim(10, 15)   # same as plot 1
ax.set_ylabel('JJAS temperature (°C)')
ax.set_title(f'Alps summer temperature (glacier-area weighted), {WINDOW}-yr running mean',
             loc='left', fontsize=12)
ax.legend(loc='upper left', frameon=False)
ax.grid(alpha=0.3)
for s in ('top', 'right'):
    ax.spines[s].set_visible(False)
out = os.path.join(HERE, f'plot_02_temperature_nat_{MEMBER}.png')
fig.savefig(out, dpi=150, bbox_inches='tight')
print(out)
yy = [1850, 1900, 1950, 2000]
print(pd.DataFrame({'hist': hs.loc[yy], 'nat_med': med.loc[yy],
                    'nat_p5': ns.loc[yy].quantile(0.05, axis=1),
                    'nat_p95': ns.loc[yy].quantile(0.95, axis=1)}).round(2))

# Plot 2b (for the co-authors): NAT only, all 197 members, 1300 to the
# end of each member, 31-yr running means (centred, min 15 yr at the end).
# Each member is smoothed over its own full series (own LMR before 1850,
# 1850-1900 blend into its GCM hist-nat run, which ends in 2005-2020).
# Dotted lines: the 1850-1900 blend period. Same y axis as plots 1 and 2.
# Input: round 5 cache (round5/attribution/figs/).
# Output: talk/plot_02b_temperature_nat_all.png
# Env: Y0 (default 1300).
import os

import pandas as pd
import matplotlib.pyplot as plt

Y0 = int(os.environ.get('Y0', 1300))
WINDOW = 31
NAT_C, NAT_DARK = '#5dade2', '#1b4f72'
HERE = os.path.dirname(os.path.abspath(__file__))
FIGS = os.path.join(HERE, '../../round5/attribution/figs')
EXP = 'ens_pf3.5_mf5_lam12'

nat = pd.read_csv(f'{FIGS}/nat_jjas_temp_glacw_{EXP}.csv', index_col=0)
nat.index = nat.index.astype(int)
nat = nat.drop(columns='hist_ens010')
ns = nat.apply(lambda c: c.dropna().rolling(WINDOW, center=True, min_periods=15).mean()).loc[Y0:]
med = ns.median(axis=1).where(ns.notnull().sum(axis=1) >= 100)

fig, ax = plt.subplots(figsize=(11, 4.2))
ax.plot(ns.index, ns.values, color=NAT_C, alpha=0.15, lw=0.7)
ax.plot([], [], color=NAT_C, lw=1, label=f'Natural forcing only ({ns.shape[1]} members)')
ax.plot(med.index, med, color=NAT_DARK, lw=2, label='Median')
for y in (1850, 1900):
    ax.axvline(y, color='0.4', lw=1, ls=':')
ax.set_xlim(Y0, ns.index.max())
ax.set_ylim(10, 15)   # same as plots 1 and 2
ax.set_ylabel('JJAS temperature (°C)')
ax.set_title(f'Alps summer temperature (glacier-area weighted), NAT members, '
             f'{WINDOW}-yr running mean', loc='left', fontsize=12)
ax.legend(loc='upper left', frameon=False)
ax.grid(alpha=0.3)
for s in ('top', 'right'):
    ax.spines[s].set_visible(False)
out = os.path.join(HERE, 'plot_02b_temperature_nat_all.png')
fig.savefig(out, dpi=150, bbox_inches='tight')
print(out)
yy = [1400, 1600, 1835, 1875, 1950, 2000]
print(pd.DataFrame({'median': med.loc[yy], 'p5': ns.loc[yy].quantile(0.05, axis=1),
                    'p95': ns.loc[yy].quantile(0.95, axis=1)}).round(2))

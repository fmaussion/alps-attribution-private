# Talk (round 6), plot 3: plot 2 translated into glacier volume. Regional
# volume (3784-glacier common subset) of HIST ens010 from 1300 (red), and
# the round 6 permutation runs from the ens010 1850 state under the 197 NAT
# climates (blue). Annual values, no smoothing.
# Input: round5/filtered_ens/<ENS>/volume_km3_hist_ens_reg11.csv (HIST),
#        round6/filtered/<NAME>/volume_km3_perm_reg11.csv (NAT from 1850).
# Output: talk/plot_03_volume_nat_<MEMBER>.png
# Env: MEMBER (default ens010), Y0 (default 1300).
import os

import pandas as pd
import matplotlib.pyplot as plt

MEMBER = os.environ.get('MEMBER', 'ens010')
Y0 = int(os.environ.get('Y0', 1300))
RED, NAT_C, NAT_DARK = '#c0392b', '#5dade2', '#1b4f72'
HERE = os.path.dirname(os.path.abspath(__file__))
ENS, NAME = 'ens_pf3.5_mf5_lam12', 'perm_pf3.5_mf5_lam12'

hist = pd.read_csv(f'{HERE}/../../round5/filtered_ens/{ENS}/volume_km3_hist_ens_reg11.csv',
                   index_col=0)[MEMBER].loc[Y0:]
v = pd.read_csv(f'{HERE}/../filtered/{NAME}/volume_km3_perm_reg11.csv', index_col=0)
nat = v.filter(like=f'state{MEMBER[3:]}_nat_')
med = nat.median(axis=1).where(nat.notnull().sum(axis=1) >= 100)

fig, ax = plt.subplots(figsize=(11, 4.2))
ax.plot(nat.index, nat.values, color=NAT_C, alpha=0.35, lw=0.7)
ax.plot([], [], color=NAT_C, lw=1, label=f'Natural forcing only ({nat.shape[1]} members)')
ax.plot(med.index, med, color=NAT_DARK, lw=2, label='Natural, median')
ax.plot(hist.index, hist, color=RED, lw=2.5, label='Historical')
ax.set_xlim(Y0, hist.index.max())
ax.set_ylim(0, None)
ax.set_ylabel('Glacier volume (km³)')
ax.set_title('Alps glacier volume (OGGM)', loc='left', fontsize=12)
ax.legend(loc='lower left', frameon=False)
ax.grid(alpha=0.3)
for s in ('top', 'right'):
    ax.spines[s].set_visible(False)
out = os.path.join(HERE, f'plot_03_volume_nat_{MEMBER}.png')
fig.savefig(out, dpi=150, bbox_inches='tight')
print(out)
yy = [1850, 1900, 1950, 2000, 2015]
print(pd.DataFrame({'hist': hist.loc[yy], 'nat_med': med.loc[yy],
                    'nat_p5': nat.loc[yy].quantile(0.05, axis=1),
                    'nat_p95': nat.loc[yy].quantile(0.95, axis=1)}).round(1))

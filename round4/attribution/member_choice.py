# Which NAT members to ask Mira HIST strands for? Regional volume of all NAT
# members up to 1850 (blue), with the members at the min / 25% / median /
# 75% / max of
#   (a) the 1850 volume,
#   (b) the 1820-1850 mean volume (the attribution baseline)
# in red. Run from round4/attribution/ with the oggm_env python. Env vars: EXP,
# X0 -> figs/member_choice_<EXP>.png
import os

import pandas as pd
import matplotlib.pyplot as plt

EXP = os.environ.get('EXP', 'lam8_jjas_dyn_newnat')
X0 = int(os.environ.get('X0', 1600))
BASELINE = (1820, 1850)
QS = [0, 0.25, 0.5, 0.75, 1]
QLAB = ['min', '25%', 'median', '75%', 'max']
REDS = ['#f5b7b1', '#ec7063', '#c0392b', '#922b21', '#4a0f0a']

vol = pd.read_csv(f'../ensemble/filtered/{EXP}/volume_km3_nat_ens_reg11.csv', index_col=0)
vol.index = vol.index.astype(int)
vol = vol.loc[X0:1850]


def picks(s):
    return [(s - s.quantile(q)).abs().idxmin() for q in QS]


crit = {'(a) quantiles of the 1850 volume': vol.loc[1850],
        f'(b) quantiles of the {BASELINE[0]}–{BASELINE[1]} mean volume':
            vol.loc[BASELINE[0]:BASELINE[1]].mean()}

fig, axes = plt.subplots(1, 2, figsize=(15, 5.5), sharey=True,
                         gridspec_kw=dict(wspace=0.12))
for ax, (title, s) in zip(axes, crit.items()):
    ax.plot(vol.index, vol.values, color='#2e86c1', lw=0.4, alpha=0.3)
    for m, lab, c in zip(picks(s), QLAB, REDS):
        ax.plot(vol.index, vol[m], color=c, lw=2, label=f'{lab}: {m} ({s[m]:.1f} km³)')
    if title.startswith('(a)'):
        ax.axvline(1850, color='0.3', lw=1, ls='--')
    else:
        ax.axvspan(*BASELINE, color='0.85', zorder=0)
    ax.set_title(title, loc='left', fontweight='bold')
    ax.set_xlim(X0, 1850)
    ax.set_xlabel('Year')
    ax.legend(loc='upper left', fontsize=9, frameon=False)
    ax.grid(alpha=0.3)
axes[0].set_ylabel('Regional glacier volume (km³)')
fig.suptitle(f'NAT members (blue, {vol.shape[1]}) and the candidate HIST members (red), {EXP}',
             y=0.98)
fig.savefig(f'figs/member_choice_{EXP}.png', dpi=150, bbox_inches='tight')
for title, s in crit.items():
    print(title, dict(zip(QLAB, picks(s))))

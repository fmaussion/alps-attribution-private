# Regional SNR over time for several HIST members, from the CSVs and the
# regional series of attribution.py (run that first for each MEMBER).
# Run from round5/attribution/ with the oggm_env python.
import os

import numpy as np
import pandas as pd
import matplotlib.pyplot as plt

EXP = os.environ.get('EXP', 'ens_pf3.5_mf5_lam12')
WINDOW = int(os.environ.get('WINDOW', 15))
MEMBERS = {'ens066': '1820–1850: P0', 'ens010': 'P54', 'ens041': 'P99'}
COLORS = {'ens066': '#f1948a', 'ens010': '#c0392b', 'ens041': '#641e16'}
BASELINE = (1820, 1850)
T_END = 2021
FILTERED = f'../filtered_ens/{EXP}'

fig, axes = plt.subplots(2, 2, figsize=(13, 7.5), sharex=True,
                         gridspec_kw=dict(height_ratios=[3, 2], hspace=0.08))
for col, (var, short, unit) in enumerate([('volume', 'km3', 'km$^3$'),
                                          ('area', 'km2', 'km$^2$')]):
    nat = pd.read_csv(f'{FILTERED}/{var}_{short}_nat_ens_reg11.csv', index_col=0)
    hist = pd.read_csv(f'{FILTERED}/{var}_{short}_hist_ens_reg11.csv', index_col=0)
    for df in (nat, hist):
        df.index = df.index.astype(int)
    d = lambda df: (df.rolling(WINDOW, min_periods=WINDOW).mean()
                    - df.loc[BASELINE[0]:BASELINE[1]].mean())
    dn, dh = d(nat), d(hist)
    yrs = np.arange(BASELINE[1] + 1, T_END + 1)
    ax, ax2 = axes[0, col], axes[1, col]
    q = dn.loc[yrs].quantile([0.05, 0.5, 0.95], axis=1).T
    ax.fill_between(yrs, q[0.05], q[0.95], color='#2e86c1', alpha=0.18, lw=0,
                    label='NAT ensemble, 5–95%')
    ax.plot(yrs, q[0.5], color='#1b4f72', lw=2, label='NAT median')
    for m, lab in MEMBERS.items():
        ax.plot(yrs, dh.loc[yrs, m], color=COLORS[m], lw=2, label=f'HIST {m} ({lab})')
        ax.plot(yrs, dn.loc[yrs, m], color=COLORS[m], lw=1, ls='--')
        snr = -(dh.loc[yrs, m] - dn.loc[yrs].median(axis=1)) / dn.loc[yrs].std(axis=1)
        ax2.plot(yrs, snr, color=COLORS[m], lw=2)
    ax.plot([], [], color='0.4', lw=1, ls='--', label='NAT run of the same member')
    ax.axhline(0, color='0.4', lw=0.8)
    ax.set_title(f'Regional {var}', fontweight='bold')
    ax.set_ylabel(f'Δ{var} vs {BASELINE[0]}–{BASELINE[1]} ({unit})')
    ax.grid(alpha=0.3)
    for th, c in zip([1, 1.6, 2], ['#f5b041', '#e67e22', '#c0392b']):
        ax2.axhline(th, color=c, ls='--', lw=1.2)
    ax2.set_ylabel('SNR')
    ax2.set_xlabel('Year t')
    ax2.grid(alpha=0.3)
    ax2.set_xlim(yrs[0], yrs[-1])
axes[0, 0].legend(loc='lower left', fontsize=8.5, frameon=False)
fig.suptitle(f'Attribution for three HIST members ({EXP}, {WINDOW}-yr mean ending at t). '
             'Dashed SNR lines: 1 / 1.6 / 2', y=0.94)
fig.savefig(f'figs/regional_compare_members_{EXP}_w{WINDOW}.png', dpi=150, bbox_inches='tight')

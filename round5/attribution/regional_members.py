# As the regional_*_timeseries figures of attribution.py, but with all five
# HIST members (124 053 183 153 178; ens123 left out, as in the talk plots)
# on top of the NAT ensemble, and one SNR line per member below.
#
# Run from round5/attribution/ with the oggm_env python. Env vars: EXP,
# WINDOW -> figs/regional_{volume,area}_members_<EXP>_w<WINDOW>.png
import os

import numpy as np
import pandas as pd
import matplotlib.pyplot as plt

EXP = os.environ.get('EXP', 'ens_pf3.5_mf5_lam12')
WINDOW = int(os.environ.get('WINDOW', 15))
BASELINE = (1820, 1850)
T_END = 2021
MEMBERS = ['ens066', 'ens008', 'ens010', 'ens055', 'ens041']
COLORS = ['#f1948a', '#e74c3c', '#c0392b', '#922b21', '#4a0f0a']
SNR_THRESH = [(1, 'Likely (SNR>1)', '#f5b041'), (1.6, 'Very likely (SNR>1.6)', '#e67e22'),
              (2, 'Extremely likely (SNR>2)', '#c0392b')]
NAT_C, NAT_DARK = '#2e86c1', '#1b4f72'
FILTERED = f'../filtered_ens/{EXP}'


def delta(df):
    """Trailing WINDOW-year mean minus the baseline mean (NaN for partial windows)."""
    return (df.rolling(WINDOW, min_periods=WINDOW).mean()
            - df.loc[BASELINE[0]:BASELINE[1]].mean())


for var, short, unit in [('volume', 'km3', 'km$^3$'), ('area', 'km2', 'km$^2$')]:
    nat = pd.read_csv(f'{FILTERED}/{var}_{short}_nat_ens_reg11.csv', index_col=0)
    hist = pd.read_csv(f'{FILTERED}/{var}_{short}_hist_ens_reg11.csv', index_col=0)
    for df in (nat, hist):
        df.index = df.index.astype(int)
    # Percentile of each member's NAT run in the 1850 NAT volume distribution
    v1850 = pd.read_csv(f'{FILTERED}/volume_km3_nat_ens_reg11.csv', index_col=0)
    v1850.index = v1850.index.astype(int)
    v1850 = v1850.loc[1820:1850].mean()   # 1820-1850 baseline (the quantile criterion)
    pct = {m: (v1850 < v1850[m]).mean() * 100 for m in MEMBERS}

    yrs = np.arange(BASELINE[1] + 1, T_END + 1)
    dn, dh = delta(nat).loc[yrs], delta(hist).loc[yrs]
    med, sd = dn.median(axis=1), dn.std(axis=1)

    fig, (ax, ax2) = plt.subplots(2, 1, figsize=(10, 7.5), sharex=True,
                                  gridspec_kw=dict(height_ratios=[3, 2], hspace=0.08))
    q = dn.quantile([0.05, 0.25, 0.75, 0.95], axis=1).T
    ax.fill_between(yrs, q[0.05], q[0.95], color=NAT_C, alpha=0.18, lw=0,
                    label='NAT ensemble, 5–95%')
    ax.fill_between(yrs, q[0.25], q[0.75], color=NAT_C, alpha=0.30, lw=0,
                    label='NAT ensemble, 25–75%')
    ax.plot(yrs, med, color=NAT_DARK, lw=2, label='NAT median')
    for m, c in zip(MEMBERS, COLORS):
        lab = f'HIST {m} (1820–1850: P{pct[m]:.0f})'
        ax.plot(yrs, dh[m], color=c, lw=2, label=lab)
        ax2.plot(yrs, -(dh[m] - med) / sd, color=c, lw=2)
    ax.axhline(0, color='0.4', lw=0.8)
    ax.set_ylabel(f'Δ{var} vs {BASELINE[0]}–{BASELINE[1]} ({unit})')
    ax.set_title(f'Regional {var}, Alps ({EXP}): {WINDOW}-yr mean ending at t, '
                 f'minus {BASELINE[0]}–{BASELINE[1]}')
    ax.legend(loc='lower left', fontsize=9, frameon=False)
    ax.grid(alpha=0.3)

    for th, lab, c in SNR_THRESH:
        ax2.axhline(th, color=c, ls='--', lw=1.5, label=lab)
    ax2.axhline(0, color='0.4', lw=0.8)
    ax2.set_ylabel('SNR (HIST − NAT median) / NAT std')
    ax2.set_xlabel('Year t')
    ax2.legend(loc='upper left', fontsize=9, frameon=False)
    ax2.grid(alpha=0.3)
    ax2.set_xlim(yrs[0], yrs[-1])
    fig.savefig(f'figs/regional_{var}_members_{EXP}_w{WINDOW}.png', dpi=150,
                bbox_inches='tight')
    plt.close(fig)

    snr = (-(dh[MEMBERS].sub(med, axis=0)).div(sd, axis=0)).loc[[1950, 1975, 2000, 2021]]
    print(f'{var} SNR:\n{snr.round(2).to_string()}')

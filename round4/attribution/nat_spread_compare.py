# As nat_spread.py (figure 1), but the old and the new NAT ensembles on the
# same axes: old = lmr_seas_fullsplit_oldBE NAT (lam8_jjas_dyn), new =
# lmr_seas_fullsplit_oldBE_newnat (lam8_jjas_dyn_newnat, Mira's low-pass
# merge, 2026-10-17). Without the HIST line and the "members that reach
# 2021" lines, for readability.
#
# Reads the temperature caches written by nat_spread.py (run that first for
# both) and the preprocess_mira.py CSVs. Run from round4/attribution/ with the
# oggm_env python -> figs/nat_spread_old_vs_new.png
import pandas as pd
import matplotlib.pyplot as plt

X0, T_END = 1000, 2021
RUNS = [  # label, temperature cache, filtered dataset, color
    ('old NAT', 'figs_old_nat/nat_jjas_temp_glacw.csv', 'lam8_jjas_dyn', '#7f7f7f'),
    ('new NAT', 'figs/nat_jjas_temp_glacw_lam8_jjas_dyn_newnat.csv', 'lam8_jjas_dyn_newnat', '#2e86c1'),
]


def iav(df, win=31):
    """Interannual std: anomalies from an 11-yr running mean, std in 31-yr windows."""
    anom = df - df.rolling(11, center=True).mean()
    return anom.rolling(win, center=True, min_periods=win).std()


fig, axes = plt.subplots(4, 1, figsize=(11, 11), sharex=True,
                         gridspec_kw=dict(hspace=0.12))
for label, cache, exp, c in RUNS:
    nat_t = pd.read_csv(cache, index_col=0).drop(columns='hist_ens183')
    n_t = nat_t.notnull().sum(axis=1)

    # Only where most members still run (avoid the last years with few members)
    lf = nat_t.rolling(31, center=True, min_periods=31).mean().std(axis=1).where(n_t >= 100)
    axes[0].plot(lf.index, lf, color=c, lw=2, label=label)

    q = iav(nat_t).quantile([0.05, 0.5, 0.95], axis=1).T.where(n_t >= 100)
    axes[1].fill_between(q.index, q[0.05], q[0.95], color=c, alpha=0.2, lw=0,
                         label=f'{label}, 5–95%')
    axes[1].plot(q.index, q[0.5], color=c, lw=2, label=f'{label}, median')

    for ax, (var, short) in zip(axes[2:], [('volume', 'km3'), ('area', 'km2')]):
        nat = pd.read_csv(f'../ensemble/filtered/{exp}/{var}_{short}_nat_ens_reg11.csv',
                          index_col=0)
        nat.index = nat.index.astype(int)
        sd = nat.std(axis=1).where(nat.notnull().sum(axis=1) >= 100)
        ax.plot(sd.index, sd, color=c, lw=2, label=label)

titles = ['JJAS temperature (glacier-weighted): spread across NAT members of the 31-yr running mean',
          'JJAS temperature (glacier-weighted): interannual variability (std of annual anomalies, '
          '31-yr windows)',
          'Regional glacier volume: std across NAT members',
          'Regional glacier area: std across NAT members']
for ax, title, unit in zip(axes, titles, ['K', 'K', 'km$^3$', 'km$^2$']):
    for y in (1850, 1900):
        ax.axvline(y, color='0.4', lw=1, ls=':')
    ax.grid(alpha=0.3)
    ax.set_ylim(bottom=0)
    ax.set_ylabel(unit)
    ax.set_title(title, fontsize=11, loc='left')
axes[0].legend(loc='upper left', fontsize=9, frameon=False)
axes[1].legend(loc='lower left', fontsize=9, frameon=False, ncol=2)
axes[0].text(1852, axes[0].get_ylim()[1] * 0.92, 'blend\n1850–1900', fontsize=8, color='0.4')
axes[-1].set_xlim(X0, T_END)
axes[-1].set_xlabel('Year')
fig.suptitle('NAT ensemble spread: old vs new NAT forcing (lam8_jjas_dyn, 197 members each)',
             y=0.92)
fig.savefig('figs/nat_spread_old_vs_new.png', dpi=150, bbox_inches='tight')

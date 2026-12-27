# Time of emergence (ToE) of the regional signal, and its dependence on the
# LIA (1820-1850 baseline) state.
#
# SNR(t) as in attribution.py: dX = WINDOW-yr mean ending at t minus the
# 1820-1850 mean; SNR = -(dX_hist - median dX_nat) / std dX_nat.
#
# ToE(thr) = first year t after which SNR stays > thr until T_END (not the
# first crossing: some members cross 2 already in 1880-1910 from their
# 1850-1899 forcing, then drop again). Non-parametric version (ToE_p05):
# first year after which dX_hist stays below the NAT 5th percentile.
#
# Emulator: after ~1950 the HIST state hardly depends on the member (the
# 2021 volume spread is 2.6 km3 across the 5 strands), so for any NAT member
# m (same pre-1850 forcing as its HIST strand would have):
#     dX_hist_m(t) ~ mean_HIST X(t) - baseline_m
# which gives SNR and ToE for all 197 LIA states. Only used for t >= EMU_Y0
# (a ToE equal to EMU_Y0 means "EMU_Y0 or earlier"). Validated leave-one-out
# on the 5 real HIST strands.
#
# Volume and area: the preprocess_mira.py CSVs. Length: sum of the glacier
# lengths over the common subset, from the per-glacier cube of attribution.py
# + the HIST output files (cached in figs/regional_length_<EXP>.csv).
#
# Run from round4/attribution/ with the oggm_env python. Env vars: EXP, WINDOW.
# -> figs/emergence_<EXP>_w<W>.png, emergence_{members,emulated}_<EXP>_w<W>.csv
import os

import numpy as np
import pandas as pd
import xarray as xr
import matplotlib.pyplot as plt

EXP = os.environ.get('EXP', 'lam8_jjas_dyn')
WINDOW = int(os.environ.get('WINDOW', 15))
BASELINE = (1820, 1850)
T_END = 2021
EMU_Y0 = 1950
THRESH = [1, 2]
MEMBERS = ['ens124', 'ens053', 'ens183', 'ens153', 'ens178']
COLORS = ['#f1948a', '#e74c3c', '#c0392b', '#922b21', '#4a0f0a']
FILTERED = f'../ensemble/filtered/{EXP}'
OUTPUT = f'../ensemble/output/{EXP}'
TAG = f'{EXP}_w{WINDOW}'
YRS = np.arange(BASELINE[1] + 1, T_END + 1)


def load_var(var):
    """Regional (year, member) series: NAT members and the HIST strands."""
    if var in ('volume', 'area'):
        short = 'km3' if var == 'volume' else 'km2'
        nat = pd.read_csv(f'{FILTERED}/{var}_{short}_nat_ens_reg11.csv', index_col=0)
        hist = pd.read_csv(f'{FILTERED}/{var}_{short}_hist_ens_reg11.csv', index_col=0)[MEMBERS]
        for df in (nat, hist):
            df.index = df.index.astype(int)
        return nat, hist
    cache = f'figs/regional_length_{EXP}.csv'
    if not os.path.exists(cache):
        ids = pd.read_csv(f'{FILTERED}/glacier_statistics_reg11.csv', index_col=0).index
        cube = xr.open_dataset(f'figs/cube_{EXP}.nc')
        df = cube['length'].sum('rgi_id', skipna=False).to_pandas().T * 1e-3   # km
        df.index = df.index.astype(int)
        for m in MEMBERS:
            with xr.open_dataset(f'{OUTPUT}/lmr_mira_hist_{m}_reg11.nc') as ds:
                s = ds['length'].sel(rgi_id=ids, time=slice(1800, T_END)).sum('rgi_id', skipna=False)
                df[f'hist_{m}'] = s.to_series().values * 1e-3
        df.to_csv(cache)
    df = pd.read_csv(cache, index_col=0)
    hist = df[[f'hist_{m}' for m in MEMBERS]]
    hist.columns = MEMBERS
    return df.drop(columns=hist.columns.map(lambda m: f'hist_{m}')), hist


def window_mean(df):
    return df.rolling(WINDOW, min_periods=WINDOW).mean()


def toe(above):
    """First year of the final run of True values reaching T_END (NaN if none)."""
    above = above.loc[:T_END]
    if not above.iloc[-1]:
        return np.nan
    below = above.index[~above.values]
    return above.index[0] if len(below) == 0 else below[-1] + 1


rows, emu_rows, series = [], {}, {}
for var, unit in [('volume', 'km³'), ('area', 'km²'), ('length', 'km')]:
    nat, hist = load_var(var)
    base_nat = nat.loc[BASELINE[0]:BASELINE[1]].mean()
    base_hist = hist.loc[BASELINE[0]:BASELINE[1]].mean()
    dn = (window_mean(nat) - base_nat).loc[YRS]
    med, sd, p05 = dn.median(axis=1), dn.std(axis=1), dn.quantile(0.05, axis=1)
    wh = window_mean(hist).loc[YRS]
    dh = wh - base_hist
    snr = -(dh.sub(med, axis=0)).div(sd, axis=0)
    series[var] = snr

    def emulate(mean_hist, base):
        """SNR(t) for t >= EMU_Y0 of a HIST with this baseline."""
        d = mean_hist - base
        return (-(d - med) / sd).loc[EMU_Y0:]

    for m in MEMBERS:
        r = dict(var=var, member=m, baseline=base_hist[m],
                 baseline_pct=(base_nat < base_hist[m]).mean() * 100,
                 snr_2000=snr.loc[2000, m], snr_2021=snr.loc[T_END, m],
                 toe_p05=toe(dh[m] < p05))
        # Leave-one-out emulation: the mean of the other four strands
        e = emulate(wh.drop(columns=m).mean(axis=1), base_hist[m])
        r['emu_snr_2021'] = e.loc[T_END]
        for th in THRESH:
            r[f'toe_snr{th}'] = toe(snr[m] > th)
            r[f'emu_toe_snr{th}'] = toe(e > th)
        rows.append(r)

    # All 197 LIA states, with the mean of the 5 strands
    hmean = wh.mean(axis=1)
    e = {m: emulate(hmean, base_nat[m]) for m in nat.columns}
    emu_rows[var] = pd.DataFrame(
        {'baseline': base_nat,
         'baseline_pct': [(base_nat < base_nat[m]).mean() * 100 for m in nat.columns],
         'snr_2021': [e[m].loc[T_END] for m in nat.columns],
         **{f'toe_snr{th}': [toe(e[m] > th) for m in nat.columns] for th in THRESH}},
        index=nat.columns)
    emu_rows[var]['unit'] = unit

res = pd.DataFrame(rows)
res.to_csv(f'figs/emergence_members_{TAG}.csv', index=False)
emu = pd.concat(emu_rows, names=['var', 'member'])
emu.to_csv(f'figs/emergence_emulated_{TAG}.csv')

# %% Figure: rows = ToE at SNR 2, SNR 2021; columns = volume, area, length
fig, axes = plt.subplots(2, 3, figsize=(15, 8.5), sharex='col',
                         gridspec_kw=dict(hspace=0.08, wspace=0.22))
for col, var in enumerate(['volume', 'area', 'length']):
    E = emu.loc[var]
    R = res[res['var'] == var].set_index('member')
    unit = E['unit'].iloc[0]
    for row, (ycol, rcol) in enumerate([('toe_snr2', 'toe_snr2'), ('snr_2021', 'snr_2021')]):
        ax = axes[row, col]
        ax.scatter(E['baseline'], E[ycol], s=12, color='#2e86c1', alpha=0.5,
                   label='emulated, all 197 NAT baselines')
        for m, c in zip(MEMBERS, COLORS):
            ax.scatter(R.loc[m, 'baseline'], R.loc[m, rcol], s=80, color=c, zorder=3,
                       edgecolor='k', lw=0.6, label=f'HIST {m}')
            ax.scatter(R.loc[m, 'baseline'], R.loc[m, 'emu_' + rcol], s=80, zorder=3,
                       facecolor='none', edgecolor=c, lw=1.5)
        ax.grid(alpha=0.3)
    axes[0, col].axhline(EMU_Y0, color='0.5', lw=0.8, ls=':')
    axes[0, col].set_title(f'Regional {var}', fontweight='bold')
    axes[1, col].axhline(2, color='#c0392b', ls='--', lw=1)
    axes[1, col].set_xlabel(f'1820–1850 baseline {var} ({unit})')
axes[0, 0].set_ylabel('Time of emergence, SNR > 2 for good')
axes[1, 0].set_ylabel(f'SNR in {T_END}')
axes[0, 0].scatter([], [], s=80, facecolor='none', edgecolor='k', lw=1.5,
                   label='same, emulated (leave-one-out)')
axes[0, 0].legend(loc='lower left', fontsize=8, frameon=False)
fig.suptitle(f'Emergence vs the LIA (1820–1850) state ({EXP}, {WINDOW}-yr mean ending at t). '
             f'Emulated ToE ≤ {EMU_Y0} shown at {EMU_Y0}', y=0.94)
fig.savefig(f'figs/emergence_{TAG}.png', dpi=150, bbox_inches='tight')

pd.set_option('display.width', 200)
print(res.round(2).to_string(index=False))
for var in ['volume', 'area', 'length']:
    E = emu.loc[var]
    print(f'{var}: emulated ToE(SNR>2) P5/P50/P95 over the 197 baselines: '
          f'{E.toe_snr2.quantile([.05, .5, .95]).round().tolist()}, '
          f'never: {E.toe_snr2.isna().sum()}; corr(baseline, ToE) '
          f'{E[["baseline", "toe_snr2"]].corr().iloc[0, 1]:.2f}')

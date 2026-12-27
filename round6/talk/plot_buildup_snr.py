"""Build-up slides of round6/attribution/figs/
attr_temperature_vs_glacier_conditional_<NAME>_<STATE>_w<W>_length_smb.png:
the conditional SNR (HIST STATE vs the 197 natural climates from the same
1850 state, W-yr trailing means), identical axes in every step:
  step 1: OGGM regional volume
  step 2: + area + length
  step 3: + specific mass balance
  step 4: + JJAS temperature
  step 5: volume, temperature + two "toy glaciers" (dashed)

Same computations as conditional_temperature.py (volume / area SNR read from
its snr_conditional_timeseries CSV; length, SMB and temperature recomputed
the same way; checked against its CSVs below). Toy glacier = first-order
linear response to the JJAS temperature, x(t) = x(t-1) + (T(t) - x(t-1)) / tau,
tau = 20 and 50 yr (as round5/attribution/attribution_temperature.py), run
on the same conditional temperature series (STATE's own temperature before
1850, NAT climate j from 1850) and shifted by one year like the temperature
(glacier state in year t = climate up to t-1).
The 1820-1850 baseline subtracted before the SNR is shared by HIST and all
natural runs of the state, so it cancels.

    python plot_buildup_snr.py   -> talk/buildup_snr_step{1..5}.png
Env: NAME, ENS, STATE (default ens010), WINDOW (15).
"""
import os

import numpy as np
import pandas as pd
import matplotlib.pyplot as plt

HERE = os.path.dirname(os.path.abspath(__file__))
NAME = os.environ.get('NAME', 'perm_pf3.5_mf5_lam12')
ENS = os.environ.get('ENS', 'ens_pf3.5_mf5_lam12')
STATE = os.environ.get('STATE', 'ens010')
WINDOW = int(os.environ.get('WINDOW', 15))
BASELINE = (1820, 1850)
T_END = 2021
TAUS = [20, 50]
RHO = 0.9
FILT = f'{HERE}/../filtered/{NAME}'
AFIGS = f'{HERE}/../attribution/figs'
THRESH = [(1, 'likely', '#f5b041'), (1.65, 'very likely', '#e67e22'),
          (2, 'extremely likely', '#c0392b'), (2.58, 'virtually certain', '#7b241c')]
yrs = np.arange(BASELINE[1] + 1, T_END + 1)


def delta(df):
    return df.rolling(WINDOW, min_periods=WINDOW).mean() - df.loc[BASELINE[0]:BASELINE[1]].mean()


def snr(nat, hist, sign):
    """nat: DataFrame (years x natural runs), hist: Series."""
    dn, dh = delta(nat).loc[yrs], delta(hist).loc[yrs]
    return sign * (dh - dn.median(axis=1)) / dn.std(axis=1)


def shift(x):
    x = x.copy()
    x.index = x.index + 1
    return x


def linear_response(df, tau):
    """First-order response from year 1 (as round5/attribution/attribution_temperature.py)."""
    x = df.values.astype(float)
    out = np.full_like(x, np.nan)
    f = np.nanmean(x[:100], axis=0)
    for i in range(len(x)):
        ok = np.isfinite(x[i])
        f = np.where(ok, f + (x[i] - f) / tau, np.nan)
        out[i] = f
    return pd.DataFrame(out, index=df.index, columns=df.columns)


# --- temperature: STATE's history before 1850, each NAT climate from 1850
temp = pd.read_csv(f'{HERE}/../../round5/attribution/figs/nat_jjas_temp_glacw_{ENS}.csv',
                   index_col=0)
temp.index = temp.index.astype(int)
hist_t = temp.pop('hist_ens010')            # identical for all strands from 1850
nat_t = temp.copy()
nat_t.loc[:1849] = np.repeat(temp[STATE].loc[:1849].values[:, None], temp.shape[1], axis=1)
hist_t.loc[:1849] = temp[STATE].loc[:1849].values
tn, th = shift(nat_t), shift(hist_t).rename('hist')
S = {'JJAS temperature': snr(tn, th, +1)}
for tau in TAUS:
    lr = linear_response(pd.concat([tn, th], axis=1), tau)
    S[f'toy τ={tau}'] = snr(lr[tn.columns], lr['hist'], +1)


# --- glacier: volume / area from regional_conditional.py, length / SMB as conditional_temperature.py
def perm_series(var):
    perm = pd.read_csv(f'{FILT}/{var}_perm_reg11.csv', index_col=0)
    pre = pd.read_csv(f'{FILT}/pre1850_reg11.csv', index_col=0)[f'{var}_state{STATE[3:]}']
    perm.index, pre.index = perm.index.astype(int), pre.index.astype(int)
    cols = [c for c in perm.columns if c.startswith(f'state{STATE[3:]}_nat_')]
    nat = pd.concat([pd.DataFrame({c: pre for c in cols}), perm[cols].loc[BASELINE[1]:]])
    hist = pd.concat([pre, perm[f'state{STATE[3:]}_hist'].loc[BASELINE[1]:]]).rename('hist')
    return nat, hist


g = pd.read_csv(f'{AFIGS}/snr_conditional_timeseries_{NAME}_w{WINDOW}.csv', index_col=0)
S['volume'] = g[f'volume_cond_{STATE}'].loc[yrs]
S['area'] = g[f'area_cond_{STATE}'].loc[yrs]
S['length'] = snr(*perm_series('length_km'), -1)
(vn, vh), (an, ah) = perm_series('volume_km3'), perm_series('area_km2')
smb = lambda v, a: v.diff() / a.shift(1) * 1e3 * RHO          # noqa: E731
S['SMB'] = snr(smb(vn, an), smb(vh, ah), -1)

# check against conditional_temperature.py's table
ref = pd.read_csv(f'{AFIGS}/attr_temperature_vs_glacier_conditional_{NAME}_{STATE}_w{WINDOW}'
                  '_length_smb.csv', index_col=0)
names = {'JJAS temperature': 'JJAS temperature', 'volume': 'OGGM regional volume',
         'area': 'OGGM regional area', 'length': 'OGGM regional length',
         'SMB': 'OGGM specific mass balance'}
for k, n in names.items():
    d = max(abs(S[k].loc[y] - ref.loc[n, f'snr_{y}']) for y in [1900, 1950, 1975, 2000, T_END])
    assert d < 0.006, (k, d)
print('check vs conditional_temperature.py: OK')

STYLE = {   # label, colour, width
    'volume': ('OGGM regional volume', '#c0392b', 2.6),
    'area': ('OGGM regional area', '#641e16', 2.6),
    'length': ('OGGM regional length', '#1f618d', 2.6),
    'SMB': ('OGGM specific mass balance', '#27ae60', 2.2),
    'JJAS temperature': ('JJAS temperature', '#e67e22', 1.8),
    'toy τ=20': ('Toy glacier: temperature with 20-yr memory', '#af7ac5', 2.2, '--'),
    'toy τ=50': ('Toy glacier: temperature with 50-yr memory', '#6c3483', 2.2, '--'),
}
STEPS = {1: ['volume'],
         2: ['volume', 'area', 'length'],
         3: ['volume', 'area', 'length', 'SMB'],
         4: ['volume', 'area', 'length', 'SMB', 'JJAS temperature'],
         5: ['volume', 'JJAS temperature', 'toy τ=20', 'toy τ=50']}
allv = pd.concat([S[k] for k in STYLE], axis=1)
ylim = (np.floor(allv.min().min() * 2) / 2 - 0.2, np.ceil(allv.max().max() * 2) / 2 + 0.2)


def toe(s, th):
    above = (s > th)[::-1].cummin()[::-1]
    return int(above.idxmax()) if above.any() else np.nan


for step, keys in STEPS.items():
    fig, ax = plt.subplots(figsize=(11, 5))
    for k in keys:
        lab, c, lw, *ls = STYLE[k]
        ax.plot(yrs, S[k], color=c, lw=lw, ls=ls[0] if ls else '-', label=lab)
    for th_, lab, c in THRESH:
        ax.axhline(th_, color=c, lw=1, ls=':')
        ax.text(1.01, th_, f'{lab} ({th_:g})', transform=ax.get_yaxis_transform(),
                fontsize=8, color=c, va='center', ha='left')
    ax.axhline(0, color='0.4', lw=0.8)
    ax.set_xlim(yrs[0], yrs[-1])
    ax.set_ylim(*ylim)
    ax.set_ylabel('SNR  (HIST − natural median) / natural std')
    ax.set_xlabel(f'Year (end of the {WINDOW}-yr window)')
    ax.set_title(f'Signal-to-noise ratio: HIST {STATE} vs the {nat_t.shape[1]} natural climates '
                 f'from the same 1850 glaciers ({WINDOW}-yr means)', fontsize=10.5, loc='left')
    ax.legend(loc='upper left', fontsize=9, frameon=False)
    ax.grid(alpha=0.3)
    out = f'{HERE}/buildup_snr_step{step}.png'
    fig.savefig(out, dpi=150, bbox_inches='tight')
    plt.close(fig)
    print(out)

tab = pd.DataFrame({STYLE[k][0]: {**{f'SNR {y}': S[k].loc[y] for y in [1900, 1950, 1975, 2000, T_END]},
                                  **{f'ToE>{t:g}': toe(S[k], t) for t, _, _ in THRESH}}
                    for k in STYLE}).T
with pd.option_context('display.width', 250):
    print(tab.round(2).to_string())

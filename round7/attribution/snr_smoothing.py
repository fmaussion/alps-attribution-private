"""Test: how the smoothing of signal and noise changes the detection SNR and the time of emergence.

SNR(t | S) = [median_j N_j(t | S) - H(t | S)] / std_j N_j(t | S)   (glacier: loss > 0)
SNR(t)     = [H(t) - median_j N_j(t)] / std_j N_j(t)               (temperature)
for the conditional runs of perm_a5v10 (5 states), as in regional_conditional.py and
conditional_temperature.py (same inputs, the same 1820-1850 baseline, temperature indexed
like the glacier: year t = climate year t-1). Only the smoothing changes:

glacier volume / area                     temperature (JJAS, glacier-weighted)
(a) trailing 15-yr on N and H (as now)    (d) trailing 15-yr on both (as now)
(b) no smoothing                          (e) centred 31-yr on both
(c) trailing 15-yr on N only, H raw       (f) trailing 31-yr on both

ToE = first year after which SNR stays > THR (default 2) until the end of the record.
Members are used while they have data: the NAT climates end 2005-2020, so the median
and std after 2005 come from fewer members (197 -> 127), and a centred window ends 15 yr
before the last climate year.

    python snr_smoothing.py  -> figs/snr_smoothing_<NAME>.{csv,png}, ..._timeseries.csv
"""
import os

import numpy as np
import pandas as pd
import matplotlib.pyplot as plt

NAME = os.environ.get('NAME', 'perm_a5v10')
THR = float(os.environ.get('THR', 2))
STATES = ['023', '007', '083', '169', '118']   # by 1850 volume
BASELINE = (1820, 1850)
T_END = 2021
YRS = np.arange(BASELINE[1] + 1, T_END + 1)
FILT = f'../perm/filtered/{NAME}'


def read(f):
    df = pd.read_csv(f, index_col=0)
    df.index = df.index.astype(int)
    return df


def smooth(df, kind):
    if kind == 'raw':
        out = df
    else:
        w, how = int(kind[1:]), kind[0]
        out = df.rolling(w, min_periods=w, center=(how == 'c')).mean()
    return out - df.loc[BASELINE[0]:BASELINE[1]].mean()


def snr(nat, hist, kn, kh, sign):
    dn, dh = smooth(nat, kn).loc[YRS], smooth(hist, kh).loc[YRS]
    return sign * (dh - dn.median(axis=1)) / dn.std(axis=1)


def toe(s, thr=THR):
    s = s.dropna()
    above = (s > thr)[::-1].cummin()[::-1]
    return int(above.idxmax()) if above.any() else np.nan


GLAC = {'a': ('t15', 't15'), 'b': ('raw', 'raw'), 'c': ('t15', 'raw')}
TEMP = {'d': 't15', 'e': 'c31', 'f': 't31'}

ts, rows = {}, []
pre = read(f'{FILT}/pre1850_reg11.csv')
for var in ['volume_km3', 'area_km2']:
    perm = read(f'{FILT}/{var}_perm_reg11.csv')
    for s in STATES:
        p = pre[f'{var}_state{s}']
        cols = [c for c in perm.columns if c.startswith(f'state{s}_nat_')]
        nat = pd.concat([pd.DataFrame({c: p for c in cols}), perm[cols].loc[BASELINE[1]:]])
        hist = pd.concat([p, perm[f'state{s}_hist'].loc[BASELINE[1]:]])
        r = dict(state=f'ens{s}', metric=var.split('_')[0])
        for k, (kn, kh) in GLAC.items():
            x = snr(nat, hist, kn, kh, -1)
            ts[f'{r["metric"]}_ens{s}_{k}'] = x
            r[f'toe_{k}'], r[f'snr2020_{k}'] = toe(x), x.loc[2020]
        # interannual noise of H vs the NAT spread (1900-2020)
        hr = hist.loc[1880:T_END]
        noise = (hr - hr.rolling(15, center=True, min_periods=15).mean()).loc[1900:2020].std()
        r['H_noise_over_NATsd'] = noise / nat.loc[1900:2020].std(axis=1).median()
        rows.append(r)

# temperature: conditional, identical for all states by construction (checked)
temp = read('../../climate_analysis/series/nat_jjas_glacw_newnat_r7.csv')
hist_t = temp.pop('hist')
tt = {}
for s in STATES:
    nat = temp.copy()
    nat.loc[:1849] = np.repeat(temp[f'ens{s}'].loc[:1849].values[:, None], nat.shape[1], axis=1)
    hist = hist_t.copy()
    hist.loc[:1849] = temp[f'ens{s}'].loc[:1849].values
    nat.index, hist.index = nat.index + 1, hist.index + 1   # year t = climate year t-1
    for k, kind in TEMP.items():
        tt[(s, k)] = snr(nat, hist, kind, kind, 1)
r = dict(state='all', metric='temperature')
for k in TEMP:
    d = max((tt[(s, k)] - tt[('083', k)]).abs().max() for s in STATES)
    assert d < 1e-6, (k, d)
    x = tt[('083', k)]
    ts[f'temperature_{k}'] = x
    r.update({f'toe_{k}': toe(x), f'snr2020_{k}': x.loc[2020],
              f'last_year_{k}': int(x.last_valid_index())})
rows.append(r)

tab = pd.DataFrame(rows).set_index(['metric', 'state'])
toe_t = {k: tab.loc[('temperature', 'all'), f'toe_{k}'] for k in TEMP}
g = tab.drop('temperature', level=0)
tab.loc[g.index, 'gap_b_minus_f'] = g['toe_b'] - toe_t['f']
tab.loc[g.index, 'gap_a_minus_d'] = g['toe_a'] - toe_t['d']
os.makedirs('figs', exist_ok=True)
tab.round(2).to_csv(f'figs/snr_smoothing_{NAME}.csv')
pd.DataFrame(ts).round(4).to_csv(f'figs/snr_smoothing_{NAME}_timeseries.csv')
with pd.option_context('display.width', 250, 'display.max_columns', 30):
    print(f'ToE: SNR > {THR:g} for good')
    print(tab.round(2).to_string())

# --- figure: glacier (a) vs (b), temperature (d) vs (f), smallest and largest state
fig, axs = plt.subplots(1, 2, figsize=(13, 4.8), sharey=True, gridspec_kw={'wspace': 0.06})
C = {'volume': '#c0392b', 'area': '#641e16', 'temperature': '#e67e22'}
for ax, s in zip(axs, ['023', '118']):
    for m, (k0, k1) in [('temperature', ('d', 'f')), ('volume', ('a', 'b')), ('area', ('a', 'b'))]:
        key = (lambda k: f'temperature_{k}') if m == 'temperature' else (lambda k: f'{m}_ens{s}_{k}')
        lab = {'a': 'trailing 15-yr (now)', 'b': 'no smoothing', 'd': 'trailing 15-yr (now)',
               'f': 'trailing 31-yr'}
        for k, ls, lw, al in [(k0, '--', 1.2, 0.75), (k1, '-', 2, 1)]:
            x = ts[key(k)]
            t = toe(x)
            ax.plot(x.index, x, color=C[m], ls=ls, lw=lw, alpha=al,
                    label=f'{m}, {lab[k]}: ToE {t if t == t else "–"}')
            if t == t:
                ax.plot([t], [THR], 'o', ms=5, color=C[m], alpha=al, mfc='white' if ls == '--' else C[m])
    ax.axhline(THR, color='0.3', lw=1, ls=':')
    ax.axhline(0, color='0.5', lw=0.8)
    ax.set_xlim(1851, T_END)
    ax.grid(alpha=0.3)
    ax.set_title(f'1850 state ens{s} ({"smallest" if s == "023" else "largest"} 1850 volume)',
                 loc='left', fontsize=10.5)
    ax.legend(loc='upper left', fontsize=8, frameon=False)
    ax.set_xlabel('Year t (window ends at t)')
axs[0].set_ylabel('SNR  (HIST − NAT median) / NAT std')
fig.suptitle(f'Detection SNR: current smoothing (dashed) vs proposed (solid); dots: ToE, SNR > {THR:g} '
             'for good', x=0.01, ha='left', fontsize=11.5)
fig.savefig(f'figs/snr_smoothing_{NAME}.png', dpi=150, bbox_inches='tight')
print(f'wrote figs/snr_smoothing_{NAME}.png')

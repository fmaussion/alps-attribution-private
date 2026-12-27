# Regional SNR over time of one HIST member for volume, area and length on
# the same axes (like the lower panel of the regional_*_timeseries figures
# of attribution.py).
#
# Regional length = the sum of the glacier lengths over the common subset
# (preprocess_mira.py doesn't write it, so it comes from the per-glacier NAT
# cube of attribution.py: run that first, without REGIONAL_ONLY). Volume and
# area are summed from the same cube, so they should match the CSV-based
# numbers of attribution.py.
#
# Run from round4/attribution/ with the oggm_env python. Env vars: EXP,
# MEMBER, WINDOW -> figs/regional_snr_vars_<EXP>_<MEMBER>_w<WINDOW>.png
import os

import numpy as np
import pandas as pd
import xarray as xr
import matplotlib.pyplot as plt

EXP = os.environ.get('EXP', 'lam8_jjas_dyn')
MEMBER = os.environ.get('MEMBER', 'ens183')
WINDOW = int(os.environ.get('WINDOW', 15))
BASELINE = (1820, 1850)
T_END = 2021
TIMES = [1875, 1900, 1925, 1950, 1975, 2000, 2021]
VARS = {'volume': ('volume', '#1b4f72'), 'area': ('area_min_h', '#c0392b'),
        'length': ('length', '#7d3c98')}
SNR_THRESH = [(1, 'Likely (SNR>1)', '#f5b041'), (1.6, 'Very likely (SNR>1.6)', '#e67e22'),
              (2, 'Extremely likely (SNR>2)', '#c0392b')]

ids = pd.read_csv(f'../ensemble/filtered/{EXP}/glacier_statistics_reg11.csv', index_col=0).index
nat_cube = xr.open_dataset(f'figs/cube_{EXP}.nc').load()
nat_cube['time'] = nat_cube.time.astype(int)
with xr.open_dataset(f'../ensemble/output/{EXP}/lmr_mira_hist_{MEMBER}_reg11.nc') as ds:
    hist = ds[[v for v, _ in VARS.values()]].sel(time=slice(1800, T_END), rgi_id=ids).load()
hist['time'] = hist.time.astype(int)


def delta(df):
    return (df.rolling(WINDOW, min_periods=WINDOW).mean()
            - df.loc[BASELINE[0]:BASELINE[1]].mean())


yrs = np.arange(BASELINE[1] + 1, T_END + 1)
snr = {}
for name, (v, _) in VARS.items():
    # skipna=False: a member that ended has NaN for every glacier
    nat = nat_cube[v].sum('rgi_id', skipna=False).to_pandas().T     # (time, member)
    h = hist[v].sum('rgi_id', skipna=False).to_series()
    dn, dh = delta(nat).loc[yrs], delta(h.to_frame())[v].loc[yrs]
    snr[name] = -(dh - dn.median(axis=1)) / dn.std(axis=1)
snr = pd.DataFrame(snr)

fig, ax = plt.subplots(figsize=(10, 4.5))
for name, (_, c) in VARS.items():
    ax.plot(yrs, snr[name], color=c, lw=2, label=f'{name}')
for th, lab, c in SNR_THRESH:
    ax.axhline(th, color=c, ls='--', lw=1.2, label=lab)
ax.axhline(0, color='0.4', lw=0.8)
ax.set_xlim(yrs[0], yrs[-1])
ax.set_ylabel('SNR (HIST − NAT median) / NAT std')
ax.set_xlabel('Year t')
ax.set_title(f'Regional SNR, HIST {MEMBER} ({EXP}): {WINDOW}-yr mean ending at t, '
             f'minus {BASELINE[0]}–{BASELINE[1]}', fontsize=11)
ax.legend(loc='upper left', fontsize=9, frameon=False, ncol=2)
ax.grid(alpha=0.3)
fig.savefig(f'figs/regional_snr_vars_{EXP}_{MEMBER}_w{WINDOW}.png', dpi=150,
            bbox_inches='tight')
print(snr.loc[TIMES].round(2).to_string())

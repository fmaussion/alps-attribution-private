# 31-yr (centred) running mean of the JJAS temperature of every NAT member,
# in absolute °C:
# - default: glacier-area weighted over the LMR grid cells with glaciers (the
#   nat_spread.py cache) -> figs/nat_members_abs_<EXP>.png
# - PIXEL=lon,lat (e.g. PIXEL=10.5,46.5): one LMR grid cell, read from the
#   forcing files (cached in figs/nat_jjas_temp_<lon>_<lat>_<EXP>.csv)
#   -> figs/nat_members_abs_<lon>_<lat>_<EXP>.png
# Run from round4/attribution/ with the oggm_env python. Env vars: EXP, PIXEL,
# NAT_ROUND (as nat_spread.py).
import glob
import os
from concurrent.futures import ProcessPoolExecutor

import pandas as pd
import xarray as xr
import matplotlib.pyplot as plt

EXP = os.environ.get('EXP', 'lam8_jjas_dyn_newnat')
PIXEL = os.environ.get('PIXEL', '')
NAT_ROUND = os.environ.get('NAT_ROUND', 'lmr_seas_fullsplit_oldBE_newnat'
                           if EXP.endswith('_newnat') else 'lmr_seas_fullsplit_oldBE')
NAT_FORCING = f'/home/www/fmaussion/runs/lmr_2025/data/unstacked/{NAT_ROUND}'
X0 = 1000


def jjas_pixel(f, lon, lat):
    with xr.open_dataset(f, use_cftime=True) as ds:
        t = ds.tas.sel(lon=lon, lat=lat).load()
    t = t.where(t.time.dt.month.isin([6, 7, 8, 9]), drop=True)
    return (t.groupby('time.year').mean() - 273.15).to_series()


if PIXEL:
    lon, lat = (float(v) for v in PIXEL.split(','))
    tag = f'{lon:g}E_{lat:g}N'
    where = f'grid cell {lon:g}°E {lat:g}°N'
    cache = f'figs/nat_jjas_temp_{tag}_{EXP}.csv'
    if not os.path.exists(cache):
        files = sorted(glob.glob(f'{NAT_FORCING}/ensemble/tp_nat_monthly_ens*.nc'))
        with ProcessPoolExecutor(int(os.environ.get('NJOBS', 8))) as ex:
            series = list(ex.map(jjas_pixel, files, [lon] * len(files), [lat] * len(files)))
        names = [os.path.basename(f)[-9:-3] for f in files]
        pd.DataFrame(dict(zip(names, series))).to_csv(cache)
    nat = pd.read_csv(cache, index_col=0)
    out = f'figs/nat_members_abs_{tag}_{EXP}.png'
else:
    where = 'glacier-area weighted'
    nat = pd.read_csv(f'figs/nat_jjas_temp_glacw_{EXP}.csv', index_col=0).drop(columns='hist_ens183')
    out = f'figs/nat_members_abs_{EXP}.png'
nat.index = nat.index.astype(int)
t = nat.rolling(31, center=True, min_periods=31).mean()
med = t.median(axis=1).where(t.notnull().sum(axis=1) >= 100)

fig, ax = plt.subplots(figsize=(11, 4.5))
ax.plot(t.index, t.values, color='#2e86c1', lw=0.4, alpha=0.25)
ax.plot(med.index, med, color='#1b4f72', lw=2, label='median')
ax.plot([], [], color='#2e86c1', lw=1, alpha=0.6, label=f'NAT members ({t.shape[1]})')
for y in (1850, 1900):
    ax.axvline(y, color='0.4', lw=1, ls=':')
ax.set_xlim(X0, t.last_valid_index())
ax.set_ylabel('°C')
ax.set_xlabel('Year (centre of the 31-yr window)')
ax.set_title(f'JJAS temperature, {where}, NAT members: 31-yr running mean ({EXP})',
             fontsize=10.5, loc='left')
ax.legend(loc='upper right', fontsize=9, frameon=False)
ax.grid(alpha=0.3)
fig.savefig(out, dpi=150, bbox_inches='tight')
print(out)
print(t.loc[[1100, 1400, 1700, 1835, 1900, 1950, 1975]].quantile([0.05, 0.5, 0.95], axis=1).T.round(2))

"""How far each member's 2000-2019 precipitation is from its own past.

The static calibration matches Hugonnet over 2000-2020. Each member has its
own LMR precipitation (never blended with obs), so the precipitation of the
calibration member in that window is absorbed into temp_bias, which then
applies to the whole run. A member with a wet (dry) 2000-2019 gives a warm
(cold) temp_bias. ens183 (round4) is wet, ens010 (v7 first try) is dry.

For all members with a precipitation file: the glacier-area-weighted annual
precipitation (raw, before prcp_fac), and its 2000-2019 anomaly against the
member's own 1000-1849 and 1900-1999 means. Also where each member sits in
the NAT ensemble (1820-1850 mean volume and JJAS temperature, from the
round4 lam8_jjas_dyn_newnat runs), to pick a calibration member that is
neutral in precipitation AND near the median.

    python precip_members.py     # ~5 min with 8 procs

-> figs/precip_members.csv, figs/precip_members.png
   (cache: figs/precip_glacw_members.csv, delete it to recompute)
"""
import glob
import os
from concurrent.futures import ProcessPoolExecutor

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import xarray as xr

R = '/home/www/fmaussion/runs/lmr_2025'
P_DIR = f'{R}/data/unstacked/lmr_seas_fullsplit_oldBE/ensemble'
FILT = f'{R}/round4/ensemble/filtered/lam8_jjas_dyn_newnat'
TEMP_CACHE = f'{R}/round4/attribution/figs/nat_jjas_temp_glacw_lam8_jjas_dyn_newnat.csv'
HERE = os.path.dirname(os.path.abspath(__file__))
FIGS = os.path.join(HERE, 'figs')
CACHE = os.path.join(FIGS, 'precip_glacw_members.csv')
BASE = (1820, 1850)


def weights(lat, lon):
    """RGI area of the common-subset glaciers per cell (nearest cell)."""
    st = pd.read_csv(f'{FILT}/glacier_statistics_reg11.csv', index_col=0)
    ilat = np.abs(st.cenlat.values[:, None] - lat).argmin(axis=1)
    ilon = np.abs(st.cenlon.values[:, None] - lon).argmin(axis=1)
    w = np.zeros((len(lat), len(lon)))
    np.add.at(w, (ilat, ilon), st.rgi_area_km2.values)
    return xr.DataArray(w / w.sum(), dims=('lat', 'lon'),
                        coords={'lat': lat, 'lon': lon})


def annual_precip(f):
    with xr.open_dataset(f, decode_times=xr.coders.CFDatetimeCoder(use_cftime=True)) as ds:
        w = weights(ds.lat.values, ds.lon.values)
        p = (ds.pr * w).sum(['lat', 'lon'])
        # kg m-2 s-1 -> mm per year (monthly means of the flux, noleap)
        p = p * ds['time.daysinmonth'] * 86400
        return p.groupby('time.year').sum().to_series()


if __name__ == '__main__':
    os.makedirs(FIGS, exist_ok=True)
    if os.path.exists(CACHE):
        pr = pd.read_csv(CACHE, index_col=0)
    else:
        files = sorted(glob.glob(f'{P_DIR}/p_monthly_ens*.nc'))
        names = [os.path.basename(f)[10:16] for f in files]  # ens###
        with ProcessPoolExecutor(8) as ex:
            pr = pd.DataFrame(dict(zip(names, ex.map(annual_precip, files))))
        pr.to_csv(CACHE)
    pr = pr.loc[:2019]  # the last full year of most files

    p_cal = pr.loc[2000:2019].mean()
    df = pd.DataFrame({
        'p_2000_2019': p_cal,
        'anom_vs_1000_1849_pct': 100 * (p_cal / pr.loc[1000:1849].mean() - 1),
        'anom_vs_1900_1999_pct': 100 * (p_cal / pr.loc[1900:1999].mean() - 1),
    })

    # Where the member sits in the NAT ensemble: 1820-1850 means
    vol = pd.read_csv(f'{FILT}/volume_km3_nat_ens_reg11.csv', index_col=0)
    tmp = pd.read_csv(TEMP_CACHE, index_col=0)
    df['vol_1820_1850'] = vol.loc[BASE[0]:BASE[1]].mean()
    df['tjjas_1820_1850'] = tmp.loc[BASE[0]:BASE[1]].mean()
    df['vol_pct'] = 100 * df.vol_1820_1850.rank(pct=True)
    df['tjjas_pct'] = 100 * df.tjjas_1820_1850.rank(pct=True)
    df = df.round(3)
    df.to_csv(os.path.join(FIGS, 'precip_members.csv'))

    a = df.anom_vs_1000_1849_pct
    print(f'{len(df)} members. 2000-2019 precip anomaly vs own 1000-1849: '
          f'mean {a.mean():+.2f}%, std {a.std():.2f}%, '
          f'P5/P50/P95 {a.quantile(.05):+.1f}/{a.median():+.1f}/{a.quantile(.95):+.1f}%')
    print('vs own 1900-1999: std '
          f'{df.anom_vs_1900_1999_pct.std():.2f}%')
    print(f'corr(anomaly, baseline volume) {a.corr(df.vol_1820_1850):+.2f}, '
          f'corr(anomaly, baseline T) {a.corr(df.tjjas_1820_1850):+.2f}')
    for m in ['ens183', 'ens010', 'ens044', 'ens139', 'ens066']:
        if m in df.index:
            print(m, df.loc[m].to_dict())
    # Candidates: near the median in baseline volume (P35-P65) and with a
    # precip anomaly within ±1% against both references
    c = df[(df.vol_pct.between(35, 65)) & (a.abs() <= 1)
           & (df.anom_vs_1900_1999_pct.abs() <= 1)]
    print('\nCandidates (vol P35-P65, |anomaly| <= 1% vs both):')
    print(c.sort_values('vol_pct').to_string())

    fig, axs = plt.subplots(1, 2, figsize=(11, 4.5))
    ax = axs[0]
    ax.hist(a, bins=30, color='#8aa', edgecolor='k')
    for m, col in [('ens183', 'C3'), ('ens010', 'C0')]:
        ax.axvline(df.loc[m, 'anom_vs_1000_1849_pct'], color=col, label=m)
    ax.set_xlabel('2000-2019 precip vs own 1000-1849 mean (%)')
    ax.set_ylabel('members')
    ax.legend()
    ax.set_title('Calibration-window precipitation anomaly')
    ax = axs[1]
    sc = ax.scatter(df.vol_1820_1850, a, c=df.tjjas_1820_1850, cmap='coolwarm', s=18)
    plt.colorbar(sc, ax=ax, label='JJAS T 1820-1850 (°C)')
    for m in ['ens183', 'ens010'] + list(c.index):
        ax.annotate(m[3:], (df.loc[m, 'vol_1820_1850'], df.loc[m, 'anom_vs_1000_1849_pct']),
                    fontsize=7)
    ax.axhline(0, color='k', lw=0.5)
    ax.axvline(df.vol_1820_1850.median(), color='k', lw=0.5, ls='--')
    ax.set_xlabel('NAT volume 1820-1850 (km³)')
    ax.set_ylabel('precip anomaly (%)')
    ax.set_title('Member choice')
    fig.tight_layout()
    fig.savefig(os.path.join(FIGS, 'precip_members.png'), dpi=150)
    print('Written: figs/precip_members.{csv,png}')

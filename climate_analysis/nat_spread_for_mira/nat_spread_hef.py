"""Spread of the NAT ensemble at the Hintereisferner grid point.

Reads the TpNAT_monthly_ens###.nc files as delivered (dims lon, lat, month,
year; temperature in degC), takes the grid point nearest to Hintereisferner,
averages June-September (as in our glacier runs), computes the 31-yr
centred running mean of each member, and plots:
  (a) the members' range (min-max and 5-95%) and median,
  (b) the standard deviation across members at each year.

Usage: python nat_spread_hef.py /path/to/folder/with/TpNAT_files
Needs numpy, xarray, matplotlib.
"""
import glob
import sys

import xarray as xr
import matplotlib.pyplot as plt

folder = sys.argv[1] if len(sys.argv) > 1 else '.'
LON, LAT = 10.75, 46.80        # Hintereisferner -> nearest cell 10.5E, 46.5N
MONTHS = [6, 7, 8, 9]          # JJAS
WINDOW = 31

files = sorted(glob.glob(f'{folder}/TpNAT_monthly_ens*.nc'))
series = []
for f in files:
    with xr.open_dataset(f) as ds:
        t = ds['TpNAT_monthly'].sel(lon=LON, lat=LAT, method='nearest')
        series.append(t.sel(month=MONTHS).mean('month').load())
# One row per member. Members end in different years: missing years are NaN
temp = xr.concat(series, dim='member')
lon, lat = float(temp.lon), float(temp.lat)

# 31-yr centred running mean (NaN where the window is not complete)
temp31 = temp.rolling(year=WINDOW, center=True).mean()

q = temp31.quantile([0.05, 0.5, 0.95], dim='member')
fig, (ax1, ax2) = plt.subplots(2, 1, figsize=(11, 7), sharex=True)
ax1.fill_between(temp31.year, temp31.min('member'), temp31.max('member'),
                 color='C0', alpha=0.2, lw=0, label='min–max')
ax1.fill_between(temp31.year, q.sel(quantile=0.05), q.sel(quantile=0.95),
                 color='C0', alpha=0.4, lw=0, label='5–95%')
ax1.plot(temp31.year, q.sel(quantile=0.5), color='C0', lw=1.5, label='median')
ax1.set_ylabel('°C')
ax1.set_title(f'(a) JJAS temperature at {lon}°E {lat}°N (Hintereisferner), '
              f'{WINDOW}-yr running mean, {len(files)} NAT members', loc='left')
ax1.legend(loc='upper right')

ax2.plot(temp31.year, temp31.std('member'), color='k', lw=1.5)
ax2.set_ylabel('K')
ax2.set_xlabel('Year (centre of the 31-yr window)')
ax2.set_title('(b) Standard deviation across members of the 31-yr running mean',
              loc='left')
ax2.set_ylim(bottom=0)

for ax in (ax1, ax2):
    for y in (1850, 1900):
        ax.axvline(y, color='0.4', ls=':', lw=1)
    ax.grid(alpha=0.3)
ax2.set_xlim(1000, int(temp31.year.max()))
fig.savefig('nat_spread_hef.png', dpi=150, bbox_inches='tight')
print('Saved nat_spread_hef.png')

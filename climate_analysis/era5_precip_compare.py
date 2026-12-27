"""Real ERA5 vs Mira's ERA5-based HIST precip (P_monthly_ERA.nc), glacier weighted.

(a) annual cycle 1940-1960 and 2000-2020 for both;
(b) winter (DJF: Dec of the previous year + Jan + Feb) totals 1941-2025.
Same glacier cells and weights as era5_precip_check.py.
Output: figs/era5_precip_compare.png
"""
import os

import numpy as np
import pandas as pd
import matplotlib.pyplot as plt

from era5_precip_check import ERA_FILE, HERE, W, Y0, read, read_era5

a, _, _ = read(ERA_FILE)
mira = np.einsum('ij,ijym->ym', W, a)[1940 - Y0:]       # (year, month) 1940-2025
del a
real = read_era5()                                       # (year, month) 1940-2025
years = np.arange(1940, 2026)


def cycle(x, y0, y1):
    return x[(years >= y0) & (years <= y1)].mean(axis=0)


def djf(x):
    """DJF totals for years 1941-2025 (Dec of the previous year)."""
    return x[:-1, 11] + x[1:, 0] + x[1:, 1]


fig, axs = plt.subplots(1, 2, figsize=(14, 5), gridspec_kw={'width_ratios': [1, 1.6]})
ax = axs[0]
m = np.arange(1, 13)
for x, c, lab in [(real, 'k', 'ERA5 (original)'), (mira, 'C3', 'ERA5 (Mira)')]:
    ax.plot(m, cycle(x, 1940, 1960), color=c, ls='--', label=f'{lab} 1940–1960')
    ax.plot(m, cycle(x, 2000, 2020), color=c, ls='-', lw=2, label=f'{lab} 2000–2020')
ax.set_xticks(m, ['J', 'F', 'M', 'A', 'M', 'J', 'J', 'A', 'S', 'O', 'N', 'D'])
ax.set_ylabel('mm / month')
ax.set_title('(a) annual cycle')
ax.legend(fontsize=9)

ax = axs[1]
yw = years[1:]
for x, c, lab in [(real, 'k', 'ERA5 (original)'), (mira, 'C3', 'ERA5 (Mira)')]:
    w = djf(x)
    ax.plot(yw, w, color=c, lw=.8, alpha=.5)
    ax.plot(yw, pd.Series(w).rolling(11, center=True).mean(), color=c, lw=2.2,
            label=f'{lab} (thin: annual, thick: 11-yr mean)')
    print(f'{lab}: DJF mean 1941-1960 {w[yw <= 1960].mean():.0f}, '
          f'2000-2020 {w[(yw >= 2000) & (yw <= 2020)].mean():.0f} mm')
print(f'r DJF Mira vs original: {np.corrcoef(djf(real), djf(mira))[0, 1]:.2f}')
ax.set_ylabel('mm')
ax.set_title('(b) winter (DJF) precipitation')
ax.legend(fontsize=9)
fig.suptitle('Glacier-area weighted precipitation over the Alps (115 glacier cells, 0.25°)')
fig.tight_layout()
fig.savefig(os.path.join(HERE, 'figs', 'era5_precip_compare.png'), dpi=130)
print('wrote figs/era5_precip_compare.png')
for lab, x in [('original', real), ('Mira', mira)]:
    print(lab, '1940-1960', cycle(x, 1940, 1960).round(0), '\n', lab, '2000-2020',
          cycle(x, 2000, 2020).round(0))

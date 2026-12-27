"""Compare an OGGM run's glacier length with the Leclercq record.

Env vars:
- GLACIER: Leclercq name (default 'Mer de Glace')
- RUN: OGGM output file (default round 5 HIST ens010)

Both series are compared over the years covered by the observations:
(a) length change relative to 2003 (the RGI date), in m;
(b) min-max normalised to 0-1 over that period.
Output: figs/oggm_vs_obs_length_<glacier>.png, and a print-out.
"""
import os
import numpy as np
import pandas as pd
import xarray as xr
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from oggm.utils import get_demo_file

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(os.path.join(HERE, '..', '..'))
GLACIER = os.environ.get('GLACIER', 'Mer de Glace')
RUN = os.environ.get('RUN', os.path.join(
    ROOT, 'round5/output_ens/ens_pf3.5_mf5_lam12/lmr_mira_hist_ens010_reg11.nc'))
REF_YEAR = 2003
OBS_C, MOD_C, INK, INK2, GRID = '#0b0b0b', '#2a78d6', '#0b0b0b', '#52514e', '#e4e3df'

obs = pd.read_csv(os.path.join(HERE, 'leclercq_alps_pre1850.csv'))
obs = obs[obs.name == GLACIER].sort_values('year')
assert len(obs), f'{GLACIER} not in leclercq_alps_pre1850.csv'
rgi = obs.rgi_id.iloc[0]
links = pd.read_csv(get_demo_file('rgi_leclercq_links_2014_RGIV6.csv'))
L_lec = links.loc[links.RGI_ID == rgi, 'LENGTH'].values[0]  # km

with xr.open_dataset(RUN) as ds:
    mod = ds.length.sel(rgi_id=rgi).to_series()
mod.index = mod.index.astype(int)
y0, y1 = int(obs.year.min()), int(obs.year.max())

# (a) change vs REF_YEAR (obs: linear interpolation to REF_YEAR)
o_ref = np.interp(REF_YEAR, obs.year, obs.dL)
obs['d_ref'] = obs.dL - o_ref
mod_d = mod - mod.loc[REF_YEAR]

# (b) min-max over the obs period, model annual and at obs years
def norm(x, lo, hi):
    return (x - lo) / (hi - lo)
mod_p = mod.loc[y0:y1]
obs['n'] = norm(obs.dL, obs.dL.min(), obs.dL.max())
mod_n = norm(mod_p, mod_p.min(), mod_p.max())
mod_at_obs = mod_n.reindex(obs.year.values).values
r = np.corrcoef(obs.n, mod_at_obs)[0, 1]
r_pre = np.corrcoef(obs.n[obs.year < 1850], mod_at_obs[obs.year.values < 1850])[0, 1]
r_post = np.corrcoef(obs.n[obs.year >= 1850], mod_at_obs[obs.year.values >= 1850])[0, 1]

print(f'{GLACIER} ({rgi}), run {os.path.basename(RUN)}')
print(f'Leclercq length (RGI date): {L_lec} km; OGGM {REF_YEAR}: '
      f'{mod.loc[REF_YEAR]/1000:.2f} km, year {mod.index[0]}: {mod.iloc[0]/1000:.2f} km')
print(f'Range over {y0}-{y1}: obs {obs.dL.max()-obs.dL.min():.0f} m, '
      f'OGGM {mod_p.max()-mod_p.min():.0f} m')
print(f'Max: obs {int(obs.year[obs.dL.idxmax()])}, OGGM {int(mod_p.idxmax())}; '
      f'min: obs {int(obs.year[obs.dL.idxmin()])}, OGGM {int(mod_p.idxmin())}')
for y in [1600, 1644, 1700, 1770, 1820, 1850, 1880, 1900, 1950, 1990]:
    print(f'  {y}: d vs {REF_YEAR} obs {np.interp(y, obs.year, obs.d_ref):+6.0f} m, '
          f'OGGM {mod_d.loc[y]:+6.0f} m')
print(f'r normalised (at obs years): all {r:.2f}, <1850 {r_pre:.2f}, >=1850 {r_post:.2f}')

def style(ax):
    ax.grid(axis='y', color=GRID, lw=0.8); ax.set_axisbelow(True)
    for s in ['top', 'right']:
        ax.spines[s].set_visible(False)
    ax.tick_params(colors=INK2, labelsize=9)

fig, (ax, bx) = plt.subplots(2, 1, figsize=(11, 8), sharex=True)
ax.plot(mod_d.index, mod_d.values, color=MOD_C, lw=1.6, label='OGGM')
ax.plot(obs.year, obs.d_ref, color=OBS_C, lw=1, marker='o', ms=3.5,
        label='Leclercq obs')
ax.axhline(0, color=INK2, lw=0.8)
ax.set_ylabel(f'Length change vs {REF_YEAR} (m)')
ax.set_title(f'(a) {GLACIER} ({rgi}): length change vs {REF_YEAR}', loc='left')
ax.legend(frameon=False, loc='upper right')
style(ax)
bx.plot(mod_n.index, mod_n.values, color=MOD_C, lw=1.6, label='OGGM')
bx.plot(obs.year, obs.n, color=OBS_C, lw=1, marker='o', ms=3.5,
        label='Leclercq obs')
bx.set_ylabel(f'Normalised length (0-1 over {y0}–{y1})')
bx.set_title(f'(b) min-max normalised, r = {r:.2f} at the obs years '
             f'(<1850 {r_pre:.2f}, ≥1850 {r_post:.2f})', loc='left')
bx.set_xlim(y0 - 20, 2025)
bx.set_xlabel('Year')
style(bx)
fig.text(0.01, 0.005, f'OGGM: {os.path.relpath(RUN, ROOT)}', fontsize=7.5,
         color=INK2)
fig.tight_layout(rect=(0, 0.02, 1, 1))
out = os.path.join(HERE, 'figs',
                   f'oggm_vs_obs_length_{GLACIER.replace(" ", "_")}.png')
fig.savefig(out, dpi=150)
print(out)

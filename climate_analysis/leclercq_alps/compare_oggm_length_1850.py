"""OGGM vs Leclercq glacier length, 1850 to the end of each record,
both min-max normalised to 0-1 over that period. One panel per glacier
(the 17 Alpine records starting before 1850).

Env var RUN: OGGM output file (default round 5 HIST ens010); TAG: output suffix
(default '', e.g. '_r7_ens118').
Output: figs/oggm_vs_obs_length_1850_norm<TAG>.png, oggm_vs_obs_length_1850<TAG>.csv
Bossons: the Leclercq link file gives RGI60-11.03648 (Bionnassay); the right glacier is
RGI60-11.03646 (round6/lia_validation), fixed here with RGI_FIX (2026-11-02).
"""
import os
import numpy as np
import pandas as pd
import xarray as xr
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(os.path.join(HERE, '..', '..'))
RUN = os.environ.get('RUN', os.path.join(
    ROOT, 'round5/output_ens/ens_pf3.5_mf5_lam12/lmr_mira_hist_ens010_reg11.nc'))
Y0 = 1850
TAG = os.environ.get('TAG', '')
RGI_FIX = {'Bossons': 'RGI60-11.03646'}
OBS_C, MOD_C, INK, INK2, GRID = '#0b0b0b', '#2a78d6', '#0b0b0b', '#52514e', '#e4e3df'
REGION_ORDER = ['Central (Swiss)', 'Eastern', 'Mont Blanc']

obs = pd.read_csv(os.path.join(HERE, 'leclercq_alps_pre1850.csv'))
first = obs.groupby('name').year.min()
order = (obs.drop_duplicates('name').assign(y0=lambda d: d.name.map(first))
         .assign(ro=lambda d: d.region.map(REGION_ORDER.index))
         .sort_values(['ro', 'y0']).name.tolist())

def norm(x):
    return (x - x.min()) / (x.max() - x.min())

rows = []
fig, axs = plt.subplots(3, 6, figsize=(20, 9.5), sharex=True, sharey=True)
with xr.open_dataset(RUN) as ds:
    for a, name in zip(axs.flat, order):
        g = obs[obs.name == name].sort_values('year')
        rgi = RGI_FIX.get(name, g.rgi_id.iloc[0])
        # include the last obs before 1850 so the record starts at its 1850 state
        pre = g[g.year < Y0].tail(1)
        go = g[g.year >= Y0]
        y1 = int(go.year.max())
        L = ds.length.sel(rgi_id=rgi).to_series()
        L.index = L.index.astype(int)
        m = L.loc[Y0:y1]
        o = go.set_index('year').dL
        if len(pre) and (len(o) == 0 or o.index[0] > Y0):
            # value at 1850 by linear interpolation from the last pre-1850 obs
            o.loc[Y0] = np.interp(Y0, g.year, g.dL)
            o = o.sort_index()
        on, mn = norm(o), norm(m)
        mo = mn.reindex(on.index).values
        ok = np.isfinite(mo)
        r = np.corrcoef(on.values[ok], mo[ok])[0, 1] if ok.sum() > 2 else np.nan
        rmse = np.sqrt(np.nanmean((on.values - mo) ** 2))
        rows.append(dict(name=name, rgi_id=rgi, region=g.region.iloc[0],
                         end=y1, n_obs=len(o), r=r, rmse_norm=rmse,
                         obs_range_m=o.max() - o.min(),
                         oggm_range_m=m.max() - m.min()))
        a.plot(mn.index, mn.values, color=MOD_C, lw=1.6, label='OGGM')
        a.plot(on.index, on.values, color=OBS_C, lw=1, marker='o', ms=3,
               mec='white', mew=0.4, label='Leclercq obs')
        a.set_title(f'{name}  (n={len(o)}, r={r:.2f})', fontsize=9.5,
                    color=INK, loc='left')
        a.text(0.98, 0.97, f'obs {o.max()-o.min():.0f} m\n'
               f'OGGM {m.max()-m.min():.0f} m', transform=a.transAxes,
               ha='right', va='top', fontsize=8, color=INK2)
        a.grid(axis='y', color=GRID, lw=0.8); a.set_axisbelow(True)
        for s in ['top', 'right']:
            a.spines[s].set_visible(False)
        a.tick_params(colors=INK2, labelsize=9)
a = axs.flat[-1]
a.axis('off')
a.legend(handles=[plt.Line2D([], [], color=MOD_C, lw=1.6, label='OGGM'),
                  plt.Line2D([], [], color=OBS_C, lw=1, marker='o', ms=3,
                             label='Leclercq obs')],
         loc='center', frameon=False, fontsize=10,
         title='0–1 = min–max over 1850–end of record\n'
               'r at the obs years; ranges in m',
         title_fontsize=9)
a.set_xlim(Y0, 2025)
for a in axs[:, 0]:
    a.set_ylabel('Normalised length', fontsize=9, color=INK)
fig.suptitle('Glacier length 1850–present, normalised: OGGM '
             f'({os.path.relpath(RUN, ROOT)}) vs Leclercq et al. (2014)',
             fontsize=12, color=INK)
fig.tight_layout()
fig.savefig(os.path.join(HERE, 'figs', f'oggm_vs_obs_length_1850_norm{TAG}.png'),
            dpi=130)
df = pd.DataFrame(rows)
df.to_csv(os.path.join(HERE, f'oggm_vs_obs_length_1850{TAG}.csv'), index=False)
pd.set_option('display.width', 200)
print(df.round(2).to_string(index=False))
print('median r:', round(df.r.median(), 2), ' median rmse:',
      round(df.rmse_norm.median(), 2))

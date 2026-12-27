"""Share of the post-1850 retreat that happened in 1850-B_YEAR (1900, 1925): Leclercq vs every round 7 HIST member.

Per glacier (Leclercq et al. 2014, RGI 11-01):
- a = first obs year >= 1850 (<= 1865), b = obs year closest to B_YEAR (+-10), e = last obs;
- obs fraction f = (L_b - L_a) / (L_e - L_a): the share of the a -> e length change that
  happened in a -> b.
The model fraction uses the same years (a, b, e) of the same glacier, so the comparison is
relative (% vs %), not in metres. Every HIST member of round7/output_ens/<NAME>.

Per member: median per-glacier fraction, aggregate fraction (sum of a->b / sum of a->e, which
weights the long glaciers), and median |f_mod - f_obs| (f clipped to [-0.5, 1.5] so that a
near-zero model a->e change does not blow up).

    $LOCAL_PY retreat_fraction_1850_1900.py   (env: NAME, default ens_v8_adapbs_a5v10;
                                               B_YEAR, the cutoff b, default 1900)
-> retreat_fraction_1850_<B_YEAR>_<NAME>_glaciers.csv (dates + obs / per-member fractions),
   retreat_fraction_1850_<B_YEAR>_<NAME>_members.csv (member scores, ranked)
Plots: plot_retreat_fraction.py.
"""
import glob
import os

import netCDF4 as nc
import numpy as np
import pandas as pd
import xarray as xr
from oggm.utils import get_demo_file

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(f'{HERE}/../..')
NAME = os.environ.get('NAME', 'ens_v8_adapbs_a5v10')
B_YEAR = int(os.environ.get('B_YEAR', 1900))  # cutoff b: obs closest to it (+-10)
TAG = f'1850_{B_YEAR}_{NAME}'
RGI_FIX = {'RGI60-11.03648': 'RGI60-11.03646'}  # Bossons (Leclercq links Bionnassay)
CLIP = (-0.5, 1.5)


def read_alps():
    links = pd.read_csv(get_demo_file('rgi_leclercq_links_2014_RGIV6.csv')).set_index('LID')
    d = nc.Dataset(get_demo_file('Glacier_Lengths_Leclercq.nc'))
    lids = d.variables['index'][:]  # group k holds LID index[k-1]
    out = {}
    for k, g in d.groups.items():
        lid = int(lids[int(k) - 1])
        if lid not in links.index:
            continue
        rgi = links.loc[lid, 'RGI_ID']
        if not rgi.startswith('RGI60-11.0'):  # 11-01 only (11-02 Pyrenees excluded)
            continue
        s = pd.Series(np.asarray(g.variables['dL'][:], float),
                      index=np.asarray(g.variables['years'][:]).astype(int))
        out[RGI_FIX.get(rgi, rgi)] = (g.glacier_name, s.sort_index())
    d.close()
    return out


rec = read_alps()
rows = []
for rid, (name, s) in rec.items():
    y = s.index.values
    ya = y[(y >= 1850) & (y <= 1865)]
    yb = y[np.abs(y - B_YEAR) <= 10]
    if not len(ya) or not len(yb) or y.max() < 1990:
        continue
    a, b, e = ya.min(), yb[np.argmin(np.abs(yb - B_YEAR))], y[y <= 2025].max()
    tot = s[e] - s[a]
    rows.append(dict(rgi_id=rid, name=name, a=a, b=b, e=e, obs_dab=s[b] - s[a],
                     obs_dae=tot, obs_f=(s[b] - s[a]) / tot))
g = pd.DataFrame(rows).set_index('rgi_id')

files = sorted(glob.glob(f'{ROOT}/round7/output_ens/{NAME}/lmr_mira_hist_ens*_reg11.nc'))
with xr.open_dataset(files[0]) as ds:
    g = g.loc[g.index.isin(ds.rgi_id.values)]
dab, dae = {}, {}
for f in files:
    m = os.path.basename(f).split('_')[3]
    with xr.open_dataset(f) as ds:
        x = ds.length.sel(rgi_id=g.index.values, time=slice(1840, 2025)).load()
    x['time'] = x.time.astype(int)
    L = x.to_pandas()
    la = np.array([L.loc[r.a, i] for i, r in g.iterrows()])
    lb = np.array([L.loc[r.b, i] for i, r in g.iterrows()])
    le = np.array([L.loc[r.e, i] for i, r in g.iterrows()])
    dab[m], dae[m] = lb - la, le - la
dab = pd.DataFrame(dab, index=g.index)
dae = pd.DataFrame(dae, index=g.index)
frac = dab / dae.where(dae != 0)

fo = g.obs_f.clip(*CLIP)
fm = frac.clip(*CLIP)
mem = pd.DataFrame({
    'f_median': frac.median(),
    'f_agg': dab.sum() / dae.sum(),
    'mae_f': fm.sub(fo, axis=0).abs().median(),
    'bias_f': fm.sub(fo, axis=0).median(),
    'n_neg_total': (dae > 0).sum(),  # glaciers where the model grows a -> e
})
obs_row = pd.Series({'f_median': g.obs_f.median(),
                     'f_agg': g.obs_dab.sum() / g.obs_dae.sum(), 'mae_f': 0.,
                     'bias_f': 0., 'n_neg_total': 0}, name='obs')
mem['d_agg'] = (mem.f_agg - obs_row.f_agg).abs()
mem = mem.sort_values('mae_f')
lia = f'{ROOT}/round7/figs/lia_max_corrected_{NAME}.csv'
if os.path.exists(lia):
    la = pd.read_csv(lia)
    la = la.loc[la.kind == 'hist'].set_index('member')
    mem['lia_area'] = la.area_corr.reindex(mem.index)  # corrected 1800-1875 max, km2

g = g.join(frac.add_prefix('f_'))
g.to_csv(f'{HERE}/retreat_fraction_{TAG}_glaciers.csv')
pd.concat([obs_row.to_frame().T, mem]).to_csv(
    f'{HERE}/retreat_fraction_{TAG}_members.csv')

pd.set_option('display.width', 220)
print(f'{len(g)} glaciers, {len(files)} HIST members ({NAME})')
print(g[['name', 'a', 'b', 'e', 'obs_dab', 'obs_dae', 'obs_f']].round(2).to_string())
print('\nobs:', obs_row.round(3).to_dict())
print('\nbest 10 by median |f_mod - f_obs|:\n', mem.head(10).round(3).to_string())
print('\nworst 5:\n', mem.tail(5).round(3).to_string())
print('\nmember P5 / P50 / P95:\n', mem.quantile([0.05, 0.5, 0.95]).round(3).to_string())
for m in ['ens023', 'ens007', 'ens083', 'ens010', 'ens169', 'ens118']:
    print(m, 'rank', mem.index.get_loc(m) + 1, mem.loc[m].round(3).to_dict())
if 'lia_area' in mem:
    print('corr over members with LIA area:', mem[['f_median', 'f_agg', 'mae_f']]
          .corrwith(mem.lia_area).round(2).to_dict())

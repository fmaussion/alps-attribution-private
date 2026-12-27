"""Export the round 7 regional series as simple CSVs for Mira / Gerad -> share/round7/.

From the preprocessed round 7 files (common glacier subset, area = area_min_h):
- round7/filtered_ens/ens_v8_adapbs_a5v10/: NAT ensemble (1500 -> end of member),
  HIST strands (cut to 1850 -> 2025)
- round7/perm/filtered/perm_a5v10/: conditional runs (5 states x 197 NAT + HIST)

    python share/make_round7.py
"""
import os

import pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
ENS = f'{ROOT}/round7/filtered_ens/ens_v8_adapbs_a5v10'
PERM = f'{ROOT}/round7/perm/filtered/perm_a5v10'
OUT = f'{HERE}/round7'
STATES = {'023': 'min', '007': 'P25', '083': 'median', '169': 'P75', '118': 'max'}
VARS = {'volume_km3': 3, 'area_km2': 2}  # decimals


def read(f):
    df = pd.read_csv(f, index_col=0)
    df.index = df.index.astype(int)
    df.index.name = 'year'
    return df


os.makedirs(f'{OUT}/conditional', exist_ok=True)
rows = {}
for var, nd in VARS.items():
    nat = read(f'{ENS}/{var}_nat_ens_reg11.csv')
    hist = read(f'{ENS}/{var}_hist_ens_reg11.csv').loc[1850:]
    perm = read(f'{PERM}/{var}_perm_reg11.csv')
    nat.round(nd).to_csv(f'{OUT}/nat_{var}.csv')
    hist.round(nd).to_csv(f'{OUT}/hist_{var}.csv')
    for s, q in STATES.items():
        cols = [c for c in perm.columns if c.startswith(f'state{s}_')]
        df = perm[cols].rename(columns=lambda c: c[len(f'state{s}_'):])
        df = df[['hist'] + sorted(c for c in df.columns if c != 'hist')]
        # checks: same 1850 start for every run, HIST from the state == HIST strand,
        # the twin run (state s + NAT s) == the NAT ensemble member
        assert (df.loc[1850] == df.loc[1850, 'hist']).all()
        assert ((df['hist'] - hist[f'ens{s}']) / df['hist']).abs().max() < 1e-4
        twin = ((df[f'nat_ens{s}'] - nat.loc[1850:, f'ens{s}']) / df['hist']).abs().max()
        assert twin < 1e-4, twin
        df.round(nd).to_csv(f'{OUT}/conditional/state{s}_{var}.csv')
        rows.setdefault(s, {'state': f'ens{s}', 'quantile_1850_nat_volume': q})
        rows[s][f'{var}_1850'] = round(float(df.loc[1850, 'hist']), nd)
        rows[s][f'{var}_2025_hist'] = round(float(df.loc[2025, 'hist']), nd)
pd.DataFrame(list(rows.values())).to_csv(f'{OUT}/conditional/states.csv', index=False)
print(f'written to {OUT}')
for root, _, files in sorted(os.walk(OUT)):
    for f in sorted(files):
        print(f'  {os.path.relpath(os.path.join(root, f), OUT)}')

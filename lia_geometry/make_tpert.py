"""Temperature perturbation series for glacier_lab's `tpert` lever -> forcing/<name>.csv.

All perturbations act before 1850 and are ramped out linearly over 1850 -> 1900 (factor
1 -> 0), so the shared HIST series after 1900 is untouched and NAT == HIST before 1850
would still hold. One value per year, added to every month (the members are JJAS-type).

- cool<d>: a constant −d K (d = 0.1, 0.2, 0.3): option (ii), a blanket pre-1850 cooling.
- lfmc<k>: the low-frequency deviation of LMR v2.1 MC run k (20 runs, Alps
  glacier-weighted annual, climate_analysis/series/lmr_v2.1_annual_mcruns.csv) from the
  MC-run mean, 31-yr centred running mean: option (i), the century-scale uncertainty that
  the member ensemble (central LMR + white noise) lacks (see notes/forcing_history.md,
  2026-11-03: 101-yr spread 0.12 K in the MC runs vs 0.06 K across members). The MC-run
  means are a lower bound on LMR's uncertainty.

    $LOCAL_PY make_tpert.py
"""
import os

import numpy as np
import pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(f'{HERE}/..')
OUT = f'{HERE}/forcing'
YEARS = np.arange(1, 2026)


def ramp(years):
    return np.clip((1900 - years) / 50, 0, 1)


def main():
    os.makedirs(OUT, exist_ok=True)
    r = ramp(YEARS)
    for d in [0.1, 0.2, 0.3]:
        pd.Series(-d * r, index=pd.Index(YEARS, name='year'), name='dT').to_csv(
            f'{OUT}/cool{int(round(d * 10)):02d}.csv')
    mc = pd.read_csv(f'{ROOT}/climate_analysis/series/lmr_v2.1_annual_mcruns.csv',
                     index_col=0)
    dev = mc.sub(mc.mean(axis=1), axis=0).rolling(31, center=True, min_periods=16).mean()
    dev = dev.reindex(YEARS).ffill().fillna(0)
    rows = []
    for k, c in enumerate(dev.columns):
        s = pd.Series(dev[c].values * r, index=pd.Index(YEARS, name='year'), name='dT')
        s.to_csv(f'{OUT}/lfmc{k:02d}.csv')
        rows.append(dict(name=f'lfmc{k:02d}', mean_1750_1849=s.loc[1750:1849].mean(),
                         mean_1800_1849=s.loc[1800:1849].mean(),
                         mean_1600_1849=s.loc[1600:1849].mean()))
    t = pd.DataFrame(rows).set_index('name')
    t.to_csv(f'{OUT}/lfmc_summary.csv')
    print(t.round(3).describe().round(3))


if __name__ == '__main__':
    main()

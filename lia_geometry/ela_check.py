"""Model equilibrium line altitude (ELA) through time, per glacier and forcing variant.

The AdaPBS a5v10 top particle of each glacier (the gdir settings), OGGM's
MonthlyTIModel (optionally with a temperature perturbation, glacier_lab.TPertTIModel)
evaluated on a fixed height grid: the ELA of a year is where the annual MB crosses zero
(linear interpolation). Independent of the glacier geometry, so it separates the
climate + MB-model side (how far the snowline moved since the LIA) from the dynamics.

    PYTHONPATH=oggm_adapbs $LOCAL_PY ela_check.py [id_file] [nproc]
-> out/ela_<idfile>.csv: per glacier x variant, mean ELA over the periods below, and
   their differences.
"""
import os
import sys
import multiprocessing as mp

import numpy as np
import pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import glacier_lab as lab  # noqa: E402
from oggm import GlacierDirectory, cfg  # noqa: E402
from oggm.core.massbalance import MonthlyTIModel  # noqa: E402

Z = np.arange(1000, 4800, 10.)
PERIODS = {'1820_1849': (1820, 1849), '1850_1879': (1850, 1879),
           '1971_1990': (1971, 1990), '2000_2019': (2000, 2019)}
VARIANTS = {'ens010': (10, None), 'ens118': (118, None),
            'ens010_cool02': (10, 'cool02'), 'ens118_cool02': (118, 'cool02')}


def ela_series(gdir, member, tpert):
    cis = '' if member == 10 else f'_hist_ens{member:03d}'
    cls = MonthlyTIModel
    if tpert:
        lab.TPertTIModel.dT = lab.read_tpert(tpert)
        cls = lab.TPertTIModel
    mb = cls(gdir, filename='climate_historical', input_filesuffix=cis)
    out = {}
    for y in range(1800, 2025):
        b = mb.get_annual_mb(Z, year=y)
        s = np.sign(b)
        i = np.where(np.diff(s) > 0)[0]       # first crossing from negative to positive
        if len(i) == 0:
            out[y] = np.nan
            continue
        i = i[0]
        out[y] = Z[i] + (Z[i + 1] - Z[i]) * (-b[i]) / (b[i + 1] - b[i])
    return pd.Series(out)


def one(args):
    rid, wd = args
    lab.setup([], working_dir=wd)
    gdir = GlacierDirectory(rid)
    rows = []
    for v, (m, tp) in VARIANTS.items():
        try:
            e = ela_series(gdir, m, tp)
        except Exception as ex:
            print(rid, v, ex, flush=True)
            continue
        r = dict(rgi_id=rid, variant=v)
        for p, (a, b) in PERIODS.items():
            r[f'ela_{p}'] = e.loc[a:b].mean()
        rows.append(r)
    return rows


if __name__ == '__main__':
    idf = sys.argv[1] if len(sys.argv) > 1 else f'{HERE}/test_ids.txt'
    nproc = int(sys.argv[2]) if len(sys.argv) > 2 else 6
    ids = [l.strip() for l in open(idf) if l.strip()]
    wd = os.environ.get('LAB_WD') or '/tmp/ela_wd'
    ok = []
    for rid in ids:
        try:
            lab.setup([rid], working_dir=wd)
            ok.append(rid)
        except Exception as e:
            print(rid, e)
    with mp.get_context('spawn').Pool(nproc) as pool:
        res = pool.map(one, [(r, wd) for r in ok])
    df = pd.DataFrame([r for rr in res for r in rr])
    df['d_lia_1971'] = df.ela_1971_1990 - df.ela_1820_1849
    df['d_lia_2000'] = df.ela_2000_2019 - df.ela_1820_1849
    name = os.path.basename(idf).replace('.txt', '')
    df.to_csv(f'{HERE}/out/ela_{name}.csv', index=False)
    print(df.groupby('variant')[['ela_1820_1849', 'ela_1971_1990', 'ela_2000_2019',
                                 'd_lia_1971', 'd_lia_2000']].median().round(0))

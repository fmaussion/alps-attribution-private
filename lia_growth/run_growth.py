"""Growth runs of one or more LIA outlines (all member RGI glaciers, MB kinds x configs).

Per outline, the member glaciers run in lockstep on a common control path: start at
the control that balances the group's RGI-date flowlines (lin: ELA under the Henz
profile; cmb: dT), hold HOLD years, lower until the group area > STOP x A_obs and its
volume > STOP x the larger volume target (or a glacier leaves its domain; lin: at most
down to Henz ELA - DOWN).

    $LOCAL_PY run_growth.py <LIA_ID|@file> [...] [--kinds lin,cmb] [--configs a,b] [--nproc n]
-> out/runs/<LIA_ID>.pkl: {'meta': {...}, (kind, config): {RGI: (df, snaps)}}
"""
import os
import sys
import time
import pickle
import argparse
import multiprocessing as mp

import numpy as np
import pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
DOWN = 350.
STOP = 1.5      # stop when area > STOP x A_obs and volume > STOP x the larger volume target


def one_outline(args):
    try:
        return _one_outline(args)
    except Exception as e:
        print(args[0], 'OUTLINE FAILED', repr(e), flush=True)
        return None


def _one_outline(args):
    lid, kinds, configs, wd = args
    import growth_lab as G
    out_f = f'{HERE}/out/runs/{lid}.pkl'
    tr = pd.read_csv(f'{HERE}/out/targets_rgi.csv')
    to = pd.read_csv(f'{HERE}/out/targets_outlines.csv').set_index('LIA_ID').loc[lid]
    ids = sorted(tr.loc[tr.LIA_ID == lid, 'RGIId'])
    t0 = time.time()
    # the gdirs were extracted by the main process: only open them here (re-extracting
    # in the workers corrupts the files other workers are reading)
    from oggm import GlacierDirectory
    G.lab.setup([], working_dir=wd)
    gdirs = [GlacierDirectory(r) for r in ids]
    # members that failed in the L5 tree (no model flowline, also absent from round 7)
    skip = [g.rgi_id for g in gdirs if not (g.has_file('model_flowlines'))]
    gdirs = [g for g in gdirs if g.rgi_id not in skip]
    ids = [g.rgi_id for g in gdirs]
    res = {'meta': dict(LIA_ID=lid, ids=ids, skipped=skip)}
    a_stop = STOP * to.A_obs
    v_stop = STOP * max(to.V_henz, to.V_anch)
    for kind in kinds:
        fs = [G.mb_func(g, kind) for g in gdirs]
        refs = [G.build(g)[0] for g in gdirs]
        c0 = G.balance_ctrl_group(fs, kind, refs)
        if kind == 'lin':
            c_end = to.ela_henz - DOWN
        else:
            c_end = G.DT_GRID[0]
        c_end = min(c_end, c0 - (150. if kind == 'lin' else 1.))
        res['meta'][kind] = dict(c0=c0, c_end=c_end)
        for cfg_name in configs:
            try:
                kw = dict(G.CONFIGS[cfg_name])
                rate = G.RATE[kind] * kw.pop('rate_fac', 1.)
                b = [G.build(g, **kw) for g in gdirs]
                o, reason = G.grow(gdirs, [x[0] for x in b], [x[1] for x in b], fs, c0, c_end,
                                   rate, a_stop=a_stop, v_stop=v_stop)
                res[(kind, cfg_name)] = o
                res['meta'][(kind, cfg_name)] = reason
            except Exception as e:
                print(lid, kind, cfg_name, 'FAILED', repr(e), flush=True)
    os.makedirs(os.path.dirname(out_f), exist_ok=True)
    if os.path.exists(out_f):     # rerun of some configs: merge into the existing file
        with open(out_f, 'rb') as f:
            old = pickle.load(f)
        meta = {**old['meta'], **res['meta']}
        old.update(res)
        old['meta'] = meta
        res = old
    with open(out_f, 'wb') as f:
        pickle.dump(res, f, protocol=4)
    print(lid, len(ids), 'glaciers', f'{time.time() - t0:.0f} s', flush=True)
    return lid


if __name__ == '__main__':
    import growth_lab as G
    ap = argparse.ArgumentParser()
    ap.add_argument('lids', nargs='+')
    ap.add_argument('--kinds', default='lin,cmb')
    ap.add_argument('--configs', default=','.join(G.CONFIGS))
    ap.add_argument('--nproc', type=int, default=8)
    a = ap.parse_args()
    lids = []
    for x in a.lids:
        if x.startswith('@'):
            lids += [int(l) for l in open(x[1:]) if l.strip()]
        elif x == 'all':
            lids += list(pd.read_csv(f'{HERE}/out/targets_outlines.csv').LIA_ID)
        else:
            lids.append(int(x))
    wd = os.environ.get('LAB_WD') or '/tmp/claude-10006/growth_wd'
    # download / extract the gdirs once, before the workers start
    tr = pd.read_csv(f'{HERE}/out/targets_rgi.csv')
    G.lab.setup(sorted(tr.loc[tr.LIA_ID.isin(lids), 'RGIId']), working_dir=wd)
    # big outlines first
    tro = pd.read_csv(f'{HERE}/out/targets_outlines.csv').set_index('LIA_ID')
    lids = sorted(lids, key=lambda l: -tro.loc[l, 'A_obs'])
    jobs = [(l, a.kinds.split(','), a.configs.split(','), wd) for l in lids]
    if a.nproc == 1:
        for j in jobs:
            one_outline(j)
    else:
        with mp.get_context('spawn').Pool(a.nproc) as pool:
            for r in pool.imap_unordered(one_outline, jobs):
                pass
    print('done')

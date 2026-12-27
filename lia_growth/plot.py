"""Figures from the growth runs.

figs/trajectories_<kind>.png: V(A) of a few outlines (group sums), configs as lines,
    the observed point (outline area, Henz volume and anchored target).
figs/summary.png: volume at the outline area / anchored target, per config (median and
    P25-P75 over outlines), lin and cmb.

    $LOCAL_PY plot.py
"""
import os
import pickle

import numpy as np
import pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

HERE = os.path.dirname(os.path.abspath(__file__))
SHOW = {3860: 'Aletsch group', 1307: 'Hintereis group', 432: 'Pasterze',
        1465: 'Gepatsch', 4053: 'Rhone group', 2179: 'Gries'}
LINES = {'ref': ('#1f1f1f', '-'), 'nr02': ('#2a78d6', '-'), 'el4_20': ('#2a78d6', '--'),
         'v4': ('#eb6834', '-'), 'el4_20v4': ('#7a3fb0', '-'), 'gA05': ('#3a9a5b', '-'),
         'gA025': ('#3a9a5b', '--'), 'vf12': ('#9a9a94', '-'),
         'gA05nr02v4': ('#c62828', '--')}


def group(o):
    dfs = [x[0] for x in o.values()]
    n = min(len(d) for d in dfs)
    return sum(d.iloc[:n][['volume_km3', 'area_km2']] for d in dfs)


def trajectories(kind, to):
    fig, axs = plt.subplots(2, 3, figsize=(13, 8))
    for ax, (lid, name) in zip(axs.flat, SHOW.items()):
        fp = f'{HERE}/out/runs/{lid}.pkl'
        if not os.path.exists(fp):
            ax.set_visible(False)
            continue
        with open(fp, 'rb') as f:
            res = pickle.load(f)
        t = to.loc[lid]
        for cfg, (c, ls) in LINES.items():
            if (kind, cfg) not in res:
                continue
            g = group(res[(kind, cfg)])
            ax.plot(g.area_km2, g.volume_km3, color=c, ls=ls, lw=1.5, label=cfg)
        ax.plot(t.A_obs, t.V_henz, 'o', color='#c62828', ms=8, label='Henz (outline area)')
        ax.plot(t.A_obs, t.V_anch, 's', mfc='none', mec='#c62828', ms=8, mew=1.5,
                label='anchored target')
        ax.axvline(t.A_obs, color='#c62828', lw=0.6, alpha=0.5)
        ax.set_xlim(t.A_rgi * 0.8, t.A_obs * 1.6)
        ax.set_ylim(t.V_oggm_rgi * 0.5, max(t.V_henz, t.V_anch) * 1.6)
        ax.set_title(f'{name} ({lid})', fontsize=10)
        ax.set_xlabel('area (km²)')
        ax.set_ylabel('volume (km³)')
        ax.grid(alpha=0.3)
    axs.flat[0].legend(fontsize=7, loc='upper left')
    fig.suptitle(f'Growth trajectories, MB {kind} (slow ramp from the RGI-date glacier)')
    fig.tight_layout()
    fig.savefig(f'{HERE}/figs/trajectories_{kind}.png', dpi=130)
    plt.close(fig)


def summary(m):
    """Two panels: volume at the outline area / anchored target, and the volume gain from
    the run's own adjusted present-day state (end of the hold) / Henz LIA - today."""
    cfgs = (m.groupby('config').rdV_hold.median().sort_values().index)
    fig, axs = plt.subplots(1, 2, figsize=(12, 6.5), sharey=True)
    for ax, col, lab in ((axs[0], 'rV_anch', 'volume at the outline area / anchored target'),
                         (axs[1], 'rdV_hold', 'ΔV (outline area − own present day)\n'
                                              '/ Henz ΔV (LIA − today)')):
        for k, (kind, c) in enumerate((('lin', '#2a78d6'), ('cmb', '#eb6834'))):
            d = m.loc[(m.kind == kind) & m.common]
            y = np.arange(len(cfgs)) + (k - 0.5) * 0.3
            q = d.groupby('config')[col].quantile([0.25, 0.5, 0.75]).unstack().reindex(cfgs)
            ax.errorbar(q[0.5], y, xerr=[q[0.5] - q[0.25], q[0.75] - q[0.5]], fmt='o',
                        color=c, ms=6, capsize=0, lw=1.5, label=kind)
        ax.axvline(1, color='#1f1f1f', lw=0.8)
        ax.set_xlabel(lab)
        ax.grid(alpha=0.3, axis='x')
    axs[0].set_yticks(np.arange(len(cfgs)), cfgs)
    axs[0].legend(loc='lower right')
    fig.suptitle('Median and P25–P75 over the outlines that every config grows to')
    fig.tight_layout()
    fig.savefig(f'{HERE}/figs/summary.png', dpi=130)
    plt.close(fig)


if __name__ == '__main__':
    os.makedirs(f'{HERE}/figs', exist_ok=True)
    to = pd.read_csv(f'{HERE}/out/targets_outlines.csv').set_index('LIA_ID')
    for kind in ('lin', 'cmb'):
        trajectories(kind, to)
    summary(pd.read_csv(f'{HERE}/out/metrics.csv'))

"""Compare the lever configs of lab_calib.py on the test glaciers.

Per glacier x config, for the top-weighted particle (what the L4 tree would hold) and
the weighted median over all particles:
- present-day fit: z-scores of dmdtda, area, volume (the calibration targets), and the
  area change 2003 -> 2015 (time 2004 -> 2016);
- LIA (1800-1875, year of max area): area, terminus elevation, length;
- terminus lowering LIA - RGI date, against the outline (out/terminus_groups.csv:
  DEM min in the LIA outline and in the RGI outlines of the group);
- retreat from the LIA max to the last Leclercq observation (obs: max over
  1840-1875, model: max over 1800-1875), as round6/lia_validation.

    $LOCAL_PY lab_analyse.py [config ...]
-> calib/lab_summary.csv, figs/lab_*.png
"""
import glob
import os
import sys

import numpy as np
import pandas as pd
import xarray as xr
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(f'{HERE}/..')
LEC = f'{ROOT}/climate_analysis/leclercq_alps/leclercq_alps_pre1850.csv'
BOSSONS_FIX = {'RGI60-11.03648': 'RGI60-11.03646'}
FIGS = f'{HERE}/figs'
INK, INK2, GRID = '#0b0b0b', '#52514e', '#e1e0d9'
plt.rcParams.update({'axes.edgecolor': INK2, 'axes.labelcolor': INK, 'xtick.color': INK2,
                     'ytick.color': INK2, 'axes.grid': True, 'grid.color': GRID,
                     'grid.linewidth': 0.6, 'axes.axisbelow': True, 'font.size': 9,
                     'axes.spines.top': False, 'axes.spines.right': False})


def wquant(x, w, q=0.5):
    ok = np.isfinite(x) & (w > 0)
    x, w = x[ok], w[ok]
    if len(x) == 0:
        return np.nan
    i = np.argsort(x)
    c = np.cumsum(w[i]) / w.sum()
    return float(np.interp(q, c, x[i]))


def particle_metrics(ds, lec_end):
    """Metrics for every particle (arrays over particles)."""
    t = ds.time.values
    A, L, V, Z = (ds[v].values for v in ['area_km2', 'length_m', 'volume_km3', 'z_term'])
    ty = int(ds.attrs['state_year'])
    it = np.where(t == ty)[0][0]
    win = (t >= 1800) & (t <= 1875)
    Aw = np.where(np.isfinite(A[:, win]), A[:, win], -1)
    imax = np.argmax(Aw, axis=1)
    rows = np.arange(len(A))
    lia_i = np.where(win)[0][imax]
    m = dict(A_rgi=A[:, it], L_rgi=L[:, it], z_rgi=Z[:, it], V_rgi=V[:, it],
             A_lia=A[rows, lia_i], L_lia=L[rows, lia_i], z_lia=Z[rows, lia_i],
             V_lia=V[rows, lia_i], yr_lia=t[lia_i],
             dA_0315=A[:, np.where(t == 2016)[0][0]] / A[:, np.where(t == 2004)[0][0]] - 1)
    m['dz'] = m['z_lia'] - m['z_rgi']
    m['dL'] = m['L_lia'] - m['L_rgi']
    if lec_end is not None:
        ie = np.where(t == lec_end)[0][0]
        m['retreat'] = L[:, ie] - np.nanmax(L[:, win], axis=1)
    pred, obs, err = ds.pred.values, ds.obs.values, ds.obs_err.values
    for k, n in enumerate(['mb', 'area', 'vol']):
        m[f'z_{n}'] = (pred[:, k] - obs[k]) / err[k]
    return m


def main(configs=None):
    lec = pd.read_csv(LEC)
    lec['rgi_id'] = lec.rgi_id.replace(BOSSONS_FIX)
    lec_obs = {}
    for (name, rid), d in lec.groupby(['name', 'rgi_id']):
        end = d[d.year <= 2010].sort_values('year').iloc[-1]
        lec_obs[rid] = (name, int(end.year), float(end.dL_rel))
    term = pd.read_csv(f'{HERE}/out/terminus_groups.csv', index_col=0)
    term = term.set_index('main_rgi')
    rows = []
    for f in sorted(glob.glob(f'{HERE}/calib/RGI60-11.*_*.nc')):
        rid, cfgname = os.path.basename(f)[:-3].split('_', 1)
        if configs and cfgname not in configs:
            continue
        with xr.open_dataset(f) as ds:
            ds = ds.load()
        name, end, ret_obs = lec_obs.get(rid, (rid, None, np.nan))
        m = particle_metrics(ds, end)
        w = ds.weight.values
        top = int(np.nanargmax(np.where(ds.error.values == '', w, 0)))
        r = dict(rgi_id=rid, name=name, config=cfgname, neff=1 / np.sum((w / w.sum()) ** 2),
                 melt_f=ds.melt_f.values[top], prcp_fac=ds.prcp_fac.values[top],
                 temp_bias=ds.temp_bias.values[top], retreat_obs=ret_obs, lec_end=end)
        for k, v in m.items():
            r[k] = v[top]
            r[f'{k}_med'] = wquant(np.asarray(v, float), w)
        if rid in term.index:
            tr = term.loc[rid]
            r.update(obs_A_lia_group=tr.obs_A_lia, obs_A_rgi_group=tr.obs_A_rgi,
                     obs_zmin_lia=tr.obs_zmin_lia, obs_zmin_rgi=tr.obs_zmin_rgi,
                     obs_dz=tr.obs_dz, n_rgi_group=tr.n_rgi)
        rows.append(r)
    df = pd.DataFrame(rows)
    df.to_csv(f'{HERE}/calib/lab_summary.csv', index=False)
    return df


def table(df):
    """Per config, medians over the glaciers (ratio model / obs where it makes sense)."""
    d = df.copy()
    d['fit3'] = (d.z_mb.abs() < 1) & (d.z_area.abs() < 1) & (d.z_vol.abs() < 1)
    d['dz_ratio'] = d.dz / d.obs_dz
    d['ret_ratio'] = d.retreat / d.retreat_obs
    d['zlia_err'] = d.z_lia - d.obs_zmin_lia
    g = d.groupby('config')
    out = pd.DataFrame({'n': g.size(), 'fit_all3': g.fit3.mean(),
                        'z_mb': g.z_mb.median(), 'z_area': g.z_area.median(),
                        'z_vol': g.z_vol.median(), 'dA_0315': g.dA_0315.median(),
                        'dz_ratio': g.dz_ratio.median(), 'ret_ratio': g.ret_ratio.median(),
                        'zlia_err_med': g.zlia_err.median(),
                        'A_lia_sum': g.A_lia.sum(), 'A_rgi_sum': g.A_rgi.sum(),
                        'melt_f': g.melt_f.median(), 'prcp_fac': g.prcp_fac.median(),
                        'temp_bias': g.temp_bias.median()})
    return out.sort_values('ret_ratio', ascending=False)


if __name__ == '__main__':
    df = main(sys.argv[1:] or None)
    pd.set_option('display.width', 250, 'display.max_columns', 40)
    print(table(df).round(2))


def plot_lengths(configs=('ref', 'vds2', 'lg2', 'pg10'), fname='lab_lengths'):
    """Length change relative to 2003 (top particle) vs Leclercq, one panel per glacier."""
    lec = pd.read_csv(LEC)
    lec['rgi_id'] = lec.rgi_id.replace(BOSSONS_FIX)
    ids = list(lec.rgi_id.unique())
    cols = ['#0b0b0b', '#2a78d6', '#eb6834', '#1baf7a', '#8a5cc2', '#c9a227']
    fig, axs = plt.subplots(3, 6, figsize=(17, 8.5), sharex=True)
    for ax, rid in zip(axs.flat, ids):
        o = lec.loc[lec.rgi_id == rid].sort_values('year')
        oref = np.interp(2003, o.year, o.dL)
        ax.plot(o.year, (o.dL - oref) / 1000, 'o-', ms=2.5, color=cols[0], lw=1, label='Leclercq')
        for c, col in zip(configs, cols[1:]):
            f = f'{HERE}/calib/{rid}_{c}.nc'
            if not os.path.exists(f):
                continue
            with xr.open_dataset(f) as ds:
                w = ds.weight.values
                top = int(np.nanargmax(np.where(ds.error.values == '', w, 0)))
                L = ds.length_m.isel(particle=top).to_series()
            ax.plot(L.index, (L - L.loc[2004]) / 1000, color=col, lw=1.2, label=c)
        ax.set_title(o.name.iloc[0], loc='left', fontsize=9)
        ax.set_xlim(1800, 2025)
    for ax in axs.flat[len(ids):]:
        ax.axis('off')
    axs.flat[0].legend(frameon=False, fontsize=8)
    fig.supylabel('length relative to 2003 (km)')
    fig.tight_layout()
    fig.savefig(f'{FIGS}/{fname}.png', dpi=130)
    plt.close(fig)


def plot_tradeoff(fname='lab_tradeoff'):
    """Per config: LIA reach (retreat ratio vs Leclercq) against LIA area (LIA / RGI,
    18 glaciers, from lab_hypso.csv), colour = share of glaciers fitting all 3 targets."""
    d = pd.read_csv(f'{HERE}/calib/lab_summary.csv')
    d['ret_ratio'] = d.retreat / d.retreat_obs
    d['fit3'] = (d.z_mb.abs() < 1) & (d.z_area.abs() < 1) & (d.z_vol.abs() < 1)
    g = d.groupby('config').agg(ret=('ret_ratio', 'median'), fit=('fit3', 'mean'))
    h = pd.read_csv(f'{HERE}/calib/lab_hypso.csv').groupby('config')[['A_lia', 'A_rgi']].sum()
    g['ratio'] = h.A_lia / h.A_rgi
    g = g.dropna()
    fig, ax = plt.subplots(figsize=(6.5, 4.8))
    sc = ax.scatter(g.ratio, g.ret, c=g.fit, cmap='viridis', vmin=0.2, vmax=0.85, s=60,
                    edgecolor=INK2, lw=0.5, zorder=3)
    for c, r in g.iterrows():
        ax.annotate(c, (r.ratio, r.ret), xytext=(4, 3), textcoords='offset points',
                    fontsize=8, color=INK2)
    ax.axhline(1, color=INK, lw=0.8, ls='--')
    ax.text(g.ratio.min(), 0.98, 'Leclercq', va='top', fontsize=8)
    # Observed LIA / RGI area: no exact equivalent (most outlines hold several RGI
    # glaciers): 1.25 over the 18 test glaciers' outline groups, 1.36 over the 5
    # single-glacier outlines (out/terminus_groups.csv)
    ax.axvspan(1.25, 1.36, color=GRID, alpha=0.6, zorder=0)
    ax.text(1.255, 0.42, 'outlines\n(groups 1.25,\nsingle 1.36)', fontsize=8, color=INK2)
    ax.set_xlabel('LIA / RGI-date area, 18 test glaciers (model)')
    ax.set_ylabel('retreat LIA max -> last obs, model / Leclercq (median)')
    fig.colorbar(sc, ax=ax, label='share of glaciers fitting dmdtda, area, volume (1σ)')
    ax.set_title('Lever configs after AdaPBS recalibration', loc='left')
    fig.tight_layout()
    fig.savefig(f'{FIGS}/{fname}.png', dpi=150)
    plt.close(fig)


def periods(configs=None, P=((1860, 1920), (1920, 1970), (1970, 2000))):
    """Median length change per period (top particle) vs Leclercq, glaciers with records
    spanning 1860-2000 -> calib/lab_periods.csv."""
    lec = pd.read_csv(LEC)
    lec['rgi_id'] = lec.rgi_id.replace(BOSSONS_FIX)
    rows = []
    for rid, o in lec.groupby('rgi_id'):
        o = o.sort_values('year')
        if o.year.min() > 1860 or o.year.max() < 2000:
            continue
        rows.append(dict(rgi_id=rid, config='obs', **{
            f'd{a}_{b}': np.interp(b, o.year, o.dL) - np.interp(a, o.year, o.dL)
            for a, b in P}))
        for f in sorted(glob.glob(f'{HERE}/calib/{rid}_*.nc')):
            c = os.path.basename(f)[:-3].split('_', 1)[1]
            if configs and c not in configs:
                continue
            with xr.open_dataset(f) as ds:
                w = ds.weight.values
                top = int(np.nanargmax(np.where(ds.error.values == '', w, 0)))
                L = ds.length_m.isel(particle=top).to_series()
            rows.append(dict(rgi_id=rid, config=c,
                             **{f'd{a}_{b}': L.loc[b] - L.loc[a] for a, b in P}))
    d = pd.DataFrame(rows)
    d.to_csv(f'{HERE}/calib/lab_periods.csv', index=False)
    return d.groupby('config').median(numeric_only=True)

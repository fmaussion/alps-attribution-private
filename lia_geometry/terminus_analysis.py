"""Valley reach at the LIA: terminus elevation and where the LIA area gain sits, model
against the Reinthaler & Paul outlines, per LIA outline group.

Reads out/geometry_*.pkl (extract_geometry.py). Groups: each 11-01 glacier goes to its
main LIA outline (is_main_lia, status 'modelled'), as round6/lia_validation (shared
outlines are not merged here: 59 outlines, 21.6 km2).

Per group, for the obs (DEM in the LIA outline / in the union of the group's RGI
outlines) and for the model (sum over the group's glaciers, elevation band flowlines;
RGI date and the LIA max year of each state over 1850-1875):
- zmin: lowest surface elevation (model: surface of the lowest grid point with
  thick > 2 m of any glacier of the group);
- dz = zmin(LIA) - zmin(RGI): how far down the valley the LIA glacier reached;
- the area gain A(LIA) - A(RGI), and the part of it below zmin(RGI) ("valley" gain)
  and above ("in place" gain: widening / thickening over the present-day glacier).

    $LOCAL_PY terminus_analysis.py
-> out/terminus_groups.csv, out/terminus_summary.csv, figs/terminus_*.png
"""
import glob
import os
import pickle

import numpy as np
import pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(f'{HERE}/..')
INV = f'{ROOT}/data/inventories'
OUT, FIGS = f'{HERE}/out', f'{HERE}/figs'
os.makedirs(FIGS, exist_ok=True)
STATES = ['ens023', 'ens007', 'ens083', 'ens169', 'ens118']
ZB = np.arange(500, 4900, 10)
ZC = (ZB[1:] + ZB[:-1]) / 2
SIZE_BINS = [0, 0.5, 1, 5, 20, np.inf]
SIZE_LBL = ['<0.5', '0.5-1', '1-5', '5-20', '>20']
INK, INK2, GRID = '#0b0b0b', '#52514e', '#e1e0d9'
C_OBS, C_MOD, C_MOD2 = '#0b0b0b', '#2a78d6', '#eb6834'
plt.rcParams.update({'axes.edgecolor': INK2, 'axes.labelcolor': INK, 'xtick.color': INK2,
                     'ytick.color': INK2, 'axes.grid': True, 'grid.color': GRID,
                     'grid.linewidth': 0.6, 'axes.axisbelow': True, 'font.size': 9,
                     'axes.spines.top': False, 'axes.spines.right': False})


def load():
    res = []
    for f in sorted(glob.glob(f'{OUT}/geometry_*.pkl')):
        with open(f, 'rb') as fh:
            res += pickle.load(fh)
    return {r['rgi_id']: r for r in res}


# Vertical reference of the model: VERT=rgi (default) puts every grid point at the
# RGI-date surface (== the valley floor downstream of the RGI glacier), like the obs,
# which use the ~2011-2015 DEM; VERT=own uses each state's own ice surface.
VERT = os.environ.get('VERT', 'rgi')
SFX = '' if VERT == 'rgi' else f'_{VERT}'


def _z(st, ref):
    return ref['surface_h'] if VERT == 'rgi' else st['surface_h']


def term_z(st, ref):
    i = np.where(st['area'] > 0)[0]
    return float(_z(st, ref)[i[-1]]) if len(i) else np.nan


def zhist(st, ref):
    h, _ = np.histogram(_z(st, ref), bins=ZB, weights=st['area'])
    return h


def gain_split(h_lia, h_rgi, zmin_rgi):
    """Area gain below and above zmin_rgi (km2)."""
    below = ZC < zmin_rgi
    d = h_lia - h_rgi
    return d[below].sum() / 1e6, d[~below].sum() / 1e6


def main():
    geo = load()
    s = pd.read_csv(f'{INV}/lia_outlines_summary.csv', index_col=0)
    links = pd.read_csv(f'{INV}/lia_rgi6_links.csv')
    main_ = links.loc[links.is_main_lia & (links.LIA_ID.map(s.status) == 'modelled')]
    main_ = main_.loc[main_.RGIId.isin(geo)]
    rows, hists = [], {}
    for lid, g in main_.groupby('LIA_ID'):
        ids = list(g.RGIId)
        holder = [i for i in ids if 'obs' in geo[i]]
        if not holder:
            continue
        o = geo[holder[0]]['obs']
        if o['lia'] is None or o['rgi'] is None:
            continue
        r = dict(LIA_ID=lid, n_rgi=len(ids), main_rgi=holder[0], cut=o['cut'],
                 lia_area_inv=s.loc[lid, 'lia_area_km2'], zmin_inv=s.loc[lid, 'MIN'],
                 obs_A_lia=o['lia']['area'] / 1e6, obs_A_rgi=o['rgi']['area'] / 1e6,
                 obs_zmin_lia=o['lia']['zmin'], obs_zmin_rgi=o['rgi']['zmin'],
                 obs_zmed_lia=o['lia']['zmed'], obs_zmed_rgi=o['rgi']['zmed'],
                 obs_rgi_outside_lia=o['rgi_outside_lia'] / 1e6)
        r['obs_dz'] = r['obs_zmin_lia'] - r['obs_zmin_rgi']
        hl, hr = o['lia']['hist'].astype(float), o['rgi']['hist'].astype(float)
        r['obs_gain_below'], r['obs_gain_above'] = gain_split(hl, hr, r['obs_zmin_rgi'])
        hists[lid] = dict(obs_lia=hl, obs_rgi=hr)
        # model
        glac = [geo[i] for i in ids]
        h_rgi = sum(zhist(x['rgi'], x['rgi']) for x in glac)
        r['mod_A_rgi'] = sum(x['rgi']['area'].sum() for x in glac) / 1e6
        r['mod_zmin_rgi'] = np.nanmin([term_z(x['rgi'], x['rgi']) for x in glac])
        hists[lid]['mod_rgi'] = h_rgi
        for m in STATES:
            k = f'{m}_liamax'
            if not all(k in x for x in glac):
                continue
            h = sum(zhist(x[k], x['rgi']) for x in glac)
            r[f'{m}_A_lia'] = sum(x[k]['area'].sum() for x in glac) / 1e6
            r[f'{m}_zmin_lia'] = np.nanmin([term_z(x[k], x['rgi']) for x in glac])
            r[f'{m}_dz'] = r[f'{m}_zmin_lia'] - r['mod_zmin_rgi']
            r[f'{m}_gain_below'], r[f'{m}_gain_above'] = gain_split(h, h_rgi,
                                                                      r['mod_zmin_rgi'])
            hists[lid][m] = h
        rows.append(r)
    df = pd.DataFrame(rows).set_index('LIA_ID')
    df['size'] = pd.cut(df.obs_A_lia, SIZE_BINS, labels=SIZE_LBL)
    df.to_csv(f'{OUT}/terminus_groups{SFX}.csv')
    with open(f'{OUT}/terminus_hists{SFX}.pkl', 'wb') as f:
        pickle.dump(dict(zc=ZC, hists=hists), f)
    return df, hists


def summary(df):
    out = []
    for lbl, d in [('all', df)] + [(c, df.loc[df['size'] == c]) for c in SIZE_LBL]:
        r = dict(size=lbl, n=len(d), obs_A_lia=d.obs_A_lia.sum(), obs_A_rgi=d.obs_A_rgi.sum(),
                 obs_dz_med=d.obs_dz.median(), obs_dz_areaw=np.average(d.obs_dz, weights=d.obs_A_lia),
                 obs_gain=(d.obs_gain_below + d.obs_gain_above).sum(),
                 obs_frac_below=d.obs_gain_below.sum() / (d.obs_gain_below + d.obs_gain_above).sum(),
                 mod_A_rgi=d.mod_A_rgi.sum(),
                 dzmin_rgi_mod_minus_obs_med=(d.mod_zmin_rgi - d.obs_zmin_rgi).median())
        for m in STATES:
            dd = d.dropna(subset=[f'{m}_dz'])
            g = dd[f'{m}_gain_below'] + dd[f'{m}_gain_above']
            r[f'{m}_A_lia'] = dd[f'{m}_A_lia'].sum()
            r[f'{m}_dz_med'] = dd[f'{m}_dz'].median()
            r[f'{m}_dz_areaw'] = np.average(dd[f'{m}_dz'], weights=dd.obs_A_lia)
            r[f'{m}_frac_below'] = dd[f'{m}_gain_below'].sum() / g.sum()
            r[f'{m}_zmin_lia_minus_obs_med'] = (dd[f'{m}_zmin_lia'] - dd.obs_zmin_lia).median()
        out.append(r)
    out = pd.DataFrame(out).set_index('size')
    out.to_csv(f'{OUT}/terminus_summary{SFX}.csv')
    return out


def plots(df, hists, m='ens118'):
    fig, axs = plt.subplots(1, 3, figsize=(14, 4.4))
    big = df.loc[df.obs_A_lia > 1]
    # (a) dz obs vs model
    ax = axs[0]
    sz = 6 + 4 * np.sqrt(big.obs_A_lia)
    ax.scatter(big.obs_dz, big[f'{m}_dz'], s=sz, c=C_MOD, alpha=0.5, lw=0)
    lim = [min(big.obs_dz.min(), big[f'{m}_dz'].min()) - 20, 50]
    ax.plot(lim, lim, color=INK2, lw=0.8)
    ax.set_xlim(lim), ax.set_ylim(lim)
    ax.set_xlabel('observed z_min(LIA) − z_min(RGI) (m)')
    ax.set_ylabel(f'model ({m}) z_min(LIA) − z_min(RGI) (m)')
    ax.set_title('(a) How far down the valley (LIA outlines > 1 km²)', loc='left')
    # (b) by size class: obs vs model dz median, frac below
    ax = axs[1]
    sm = summary(df)
    x = np.arange(len(SIZE_LBL))
    ax.bar(x - 0.2, sm.loc[SIZE_LBL, 'obs_dz_med'], 0.4, color=C_OBS, label='outlines')
    ax.bar(x + 0.2, sm.loc[SIZE_LBL, f'{m}_dz_med'], 0.4, color=C_MOD, label=f'model {m}')
    ax.set_xticks(x, [f'{c}\n(n={sm.loc[c, "n"]})' for c in SIZE_LBL])
    ax.set_xlabel('LIA outline area (km²)')
    ax.set_ylabel('median terminus lowering LIA − RGI (m)')
    ax.legend(frameon=False)
    ax.set_title('(b) Terminus lowering by size', loc='left')
    # (c) composite hypsometry of the area gain, relative to zmin(RGI), outlines > 5 km2
    ax = axs[2]
    rel = np.arange(-800, 1810, 20)
    rc = (rel[1:] + rel[:-1]) / 2
    for key, zref, col, lab in [('obs', 'obs_zmin_rgi', C_OBS, 'outlines'),
                                (m, 'mod_zmin_rgi', C_MOD, f'model {m}')]:
        acc = np.zeros(len(rc))
        for lid, r in df.loc[df.obs_A_lia > 5].iterrows():
            h = hists[lid]
            d = (h['obs_lia'] - h['obs_rgi']) if key == 'obs' else (h[m] - h['mod_rgi'])
            acc += np.histogram(ZC - r[zref], bins=rel, weights=d)[0]
        ax.plot(acc / 1e6 / np.diff(rel)[0] * 100, rc, color=col, label=lab)
    ax.axhline(0, color=INK2, lw=0.8)
    ax.axvline(0, color=INK2, lw=0.8)
    ax.set_xlabel('area gain LIA − RGI (km² per 100 m)')
    ax.set_ylabel('elevation above z_min(RGI) (m)')
    ax.legend(frameon=False)
    ax.set_title('(c) Where the area is gained (outlines > 5 km²)', loc='left')
    fig.tight_layout()
    fig.savefig(f'{FIGS}/terminus_{m}{SFX}.png', dpi=150)
    plt.close(fig)


if __name__ == '__main__':
    df, hists = main()
    sm = summary(df)
    pd.set_option('display.width', 250, 'display.max_columns', 40)
    cols = ['n', 'obs_A_lia', 'obs_A_rgi', 'mod_A_rgi', 'ens118_A_lia', 'ens083_A_lia',
            'obs_dz_med', 'ens083_dz_med', 'ens118_dz_med', 'obs_dz_areaw', 'ens118_dz_areaw',
            'obs_frac_below', 'ens083_frac_below', 'ens118_frac_below',
            'dzmin_rgi_mod_minus_obs_med', 'ens118_zmin_lia_minus_obs_med']
    print(sm[cols].round(3).T)
    plots(df, hists, 'ens118')
    plots(df, hists, 'ens083')

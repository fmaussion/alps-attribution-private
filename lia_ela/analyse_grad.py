"""Tables from gradient_configs.py (out/grad_wgms_particles.csv, out/grad_lever_particles.csv).

    $LOCAL_PY analyse_grad.py > out/analyse_grad.txt
"""
import os
import numpy as np
import pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
pd.set_option('display.width', 250)
pd.set_option('display.max_columns', 40)
pd.set_option('display.max_rows', 300)
ZFIT = 1.5     # a particle "fits today" if |z| <= ZFIT on dmdtda, area and volume


def fits(d):
    return (d[['z_dmdtda', 'z_area_km2', 'z_vol_km3']].abs() <= ZFIT).all(axis=1)


def wmean(x, w):
    ok = x.notna() & (w > 0)
    return np.average(x[ok], weights=w[ok]) if ok.any() else np.nan


# ---------------------------------------------------------------- A: WGMS particles
f = f'{HERE}/out/grad_wgms_particles.csv'
if os.path.exists(f):
    d = pd.read_csv(f)
    d['fit'] = fits(d)
    d = d.loc[d.n_wgms >= 10]
    rows = []
    for rid, g in d.groupby('rgi_id'):
        gf = g.loc[g.fit]
        r = dict(rgi_id=rid, name=g.name.iloc[0], n_years=g.n_wgms.iloc[0], n_fit=len(gf),
                 gobs=g.gabl_wgms_obs.iloc[0],
                 gpost=wmean(g.gabl_wgms_mod, g.weight),
                 dela_post=wmean(g.dela_wgms, g.weight),
                 glia_post=wmean(g.gabl_lia, g.weight),
                 mf_post=wmean(g.melt_f, g.weight), pf_post=wmean(g.prcp_fac, g.weight))
        if len(gf) >= 5:
            k = gf.gabl_wgms_mod.idxmax()
            r.update(gfit_min=gf.gabl_wgms_mod.min(), gfit_max=gf.gabl_wgms_mod.max(),
                     mf_steep=gf.melt_f[k], pf_steep=gf.prcp_fac[k], tb_steep=gf.temp_bias[k],
                     dela_steep=gf.dela_wgms[k], glia_steep=gf.gabl_lia[k],
                     # Spearman within the fitting particles
                     rho_mf=gf.gabl_wgms_mod.corr(gf.melt_f, method='spearman'),
                     rho_pf=gf.gabl_wgms_mod.corr(gf.prcp_fac, method='spearman'),
                     rho_tb=gf.gabl_wgms_mod.corr(gf.temp_bias, method='spearman'))
        rows.append(r)
    t = pd.DataFrame(rows).set_index('rgi_id')
    t['ratio_post'] = t.gpost / t.gobs
    t['ratio_steep'] = t.gfit_max / t.gobs
    t['ratio_flat'] = t.gfit_min / t.gobs
    t.to_csv(f'{HERE}/out/grad_wgms_summary.csv')
    print('=== A. AdaPBS particles on the WGMS glaciers (v8, pf3.5 prior). Gradient on the '
          'WGMS bands / years, m ice / m ===')
    print('fit = |z| <= 1.5 on all 3 targets; steep = steepest fitting particle')
    cols = ['name', 'n_years', 'n_fit', 'gobs', 'gpost', 'ratio_post', 'ratio_flat',
            'ratio_steep', 'mf_post', 'pf_post', 'mf_steep', 'pf_steep', 'tb_steep',
            'dela_post', 'dela_steep', 'rho_mf', 'rho_pf', 'rho_tb']
    print(t[cols].round(3).sort_values('ratio_post').to_string())
    ok = t.n_fit >= 5
    print(f'\nglaciers with >= 5 fitting particles: {ok.sum()} / {len(t)}')
    print('median ratio post / flattest fit / steepest fit:',
          t.loc[ok, ['ratio_post', 'ratio_flat', 'ratio_steep']].median().round(2).tolist())
    print('share of glaciers whose steepest fitting particle reaches 0.9 x obs:',
          round((t.loc[ok, 'ratio_steep'] >= 0.9).mean(), 2))
    print('median Spearman (gradient vs melt_f / prcp_fac / temp_bias, fitting particles):',
          t.loc[ok, ['rho_mf', 'rho_pf', 'rho_tb']].median().round(2).tolist())
    print('ELA bias post / steep (median, m):', t.loc[ok, ['dela_post', 'dela_steep']]
          .median().round(0).tolist())
    print('LIA gradient post / steep (median):', t.loc[ok, ['glia_post', 'glia_steep']]
          .median().round(4).tolist())
    # pooled: within-glacier standardised gradient vs parameters
    dd = d.loc[d.fit].copy()
    dd['g_rel'] = dd.gabl_wgms_mod / dd.groupby('rgi_id').gabl_wgms_obs.transform('first')
    print('\npooled fitting particles: ratio model / obs by melt_f bin (median over particles)')
    print(dd.groupby(pd.cut(dd.melt_f, [0, 3, 4, 5, 6, 8, 12]), observed=True)
          .agg(n=('g_rel', 'size'), ratio=('g_rel', 'median'), pf=('prcp_fac', 'median'),
               tb=('temp_bias', 'median')).round(2).to_string())
    print('by prcp_fac bin')
    print(dd.groupby(pd.cut(dd.prcp_fac, [0, 1.5, 2, 2.5, 3, 4, 8]), observed=True)
          .agg(n=('g_rel', 'size'), ratio=('g_rel', 'median'), mf=('melt_f', 'median'),
               tb=('temp_bias', 'median')).round(2).to_string())

# ---------------------------------------------------------------- B: lever configs
f = f'{HERE}/out/grad_lever_particles.csv'
if os.path.exists(f):
    d = pd.read_csv(f)
    d['fit'] = fits(d)
    rows = []
    for (rid, tag), g in d.groupby(['rgi_id', 'tag']):
        top = g.loc[g['rank'] == g['rank'].min()].iloc[0]
        r = dict(rgi_id=rid, tag=tag, fit_top=bool(top.fit),
                 glia_top=top.gabl_lia, gpd_top=top.gabl_pd,
                 glia_w=wmean(g.gabl_lia, g.weight), gpd_w=wmean(g.gabl_pd, g.weight),
                 ela_lia_w=wmean(g.ela_lia, g.weight), ela_pd_w=wmean(g.ela_pd, g.weight),
                 mf_w=wmean(g.melt_f, g.weight), pf_w=wmean(g.prcp_fac, g.weight),
                 tb_w=wmean(g.temp_bias, g.weight))
        if 'gabl_wgms_mod' in g and g.gabl_wgms_mod.notna().any():
            r.update(gw_w=wmean(g.gabl_wgms_mod, g.weight), gw_obs=g.gabl_wgms_obs.iloc[0],
                     dela_w=wmean(g.dela_wgms, g.weight))
        rows.append(r)
    t = pd.DataFrame(rows)
    ref = t.loc[t.tag == 'ref'].set_index('rgi_id')
    for c in ['glia_w', 'gpd_w', 'ela_lia_w', 'ela_pd_w']:
        t[f'{c}_vs_ref'] = (t[c] / t.rgi_id.map(ref[c]) if c.startswith('g')
                            else t[c] - t.rgi_id.map(ref[c]))
    t.to_csv(f'{HERE}/out/grad_lever_summary.csv', index=False)
    print('\n=== B. MB lever configs, 18 test glaciers (top 20 particles, weighted) ===')
    s = t.groupby('tag').agg(n=('rgi_id', 'size'), fit_top=('fit_top', 'mean'),
                             glia=('glia_w', 'median'), gpd=('gpd_w', 'median'),
                             glia_vs_ref=('glia_w_vs_ref', 'median'),
                             gpd_vs_ref=('gpd_w_vs_ref', 'median'),
                             dela_lia_vs_ref=('ela_lia_w_vs_ref', 'median'),
                             dela_pd_vs_ref=('ela_pd_w_vs_ref', 'median'),
                             mf=('mf_w', 'median'), pf=('pf_w', 'median'),
                             tb=('tb_w', 'median'))
    print(s.round(4).to_string())
    if 'gw_w' in t:
        w = t.loc[t.gw_w.notna()]
        w = w.assign(ratio=w.gw_w / w.gw_obs)
        print('\nWGMS glaciers among the 18: model / obs gradient (weighted)')
        print(w.pivot(index='rgi_id', columns='tag', values='ratio').round(2).to_string())
        print(w.pivot(index='rgi_id', columns='tag', values='dela_w').round(0)
              .add_prefix('dELA_').to_string())

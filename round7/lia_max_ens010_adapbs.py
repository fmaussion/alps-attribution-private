"""Minimal round 7 version of round6/talk/lia_max_{volume,area}_round6.png:
HIST ens010 with the AdaPBS calibrations (v8, LAPrec) against HIST ens010 of
round 5 (v7, random precip, dyn melt_f only), with the LIA outlines that the
model does not cover added back, as in round6/lia_validation (validate.py,
"additive" correction: model sum - LIA ice on remnant glaciers + the outlines
without a modelled glacier).

- round5 ens010: round6/lia_validation's own regional numbers (its M matrix,
  member ens010) and round5/output_ens/ens_pf3.5_mf5_lam12 for the series.
- AdaPBS ens010: the merged round7 ensemble runs of HIST ens010 from the L4
  gdirs (== the selected particle's run), one per AdaPBS round (RUNS):
  ens_v8_adapbs (area 5%, volume 30%, area target on `area`) and
  ens_v8_adapbs_a5v10 (area 5%, volume 10%, area target on area_min_h).
  Area = area_min_h (ice > 2 m) everywhere, as round 5 and validate.py.
  Glaciers without output (the 75 that failed at L3, ...) keep validate.py's
  filled values, as in round 5.
- Left panels: regional totals 1800-2025 on the glaciers common to all runs
  (raw, no correction), with the RGI area / inversion volume at the RGI date
  and Hugonnet's dV 2000-2020 through it. Middle: the present day, area
  change 2003-2015 (%) vs Paul et al. (2020, ESSD) and the specific mass
  balance 2000-2020 (m w.e. per year, per RGI area) vs Hugonnet (regional
  uncertainty). Right: the corrected sum of the per-glacier 1800-1875 maxima
  vs the outlines (Reinthaler & Paul regional 1 sigma).

    python lia_max_ens010_adapbs.py   -> figs/lia_max_ens010_adapbs.png (+ .csv)
    ROUNDS=2 python lia_max_ens010_adapbs.py   -> figs/lia_max_ens010_adapbs_r2.png (+ .csv),
                                                  AdaPBS round 2 only
"""
import os
import sys

import numpy as np
import pandas as pd
import xarray as xr
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
sys.path.insert(0, f'{ROOT}/round6/lia_validation')
import validate as V  # noqa: E402

OUT = f'{HERE}/figs'
os.makedirs(OUT, exist_ok=True)
R5 = f'{ROOT}/round5/output_ens/ens_pf3.5_mf5_lam12/lmr_mira_hist_ens010_reg11.nc'
INK, INK2, GRID, SURF = '#0b0b0b', '#52514e', '#e4e3df', '#fcfcfb'
ORANGE = '#eb6834'
# (dataset, label, short label, colour, line width)
RUNS = [('ens_v8_adapbs', 'AdaPBS round 1 (A 5%, V 30%)', 'AdaPBS 1', '#7fa9de', 1.6),
        ('ens_v8_adapbs_a5v10', 'AdaPBS round 2 (A 5%, V 10%, area_min_h)', 'AdaPBS 2',
         '#184e8f', 2.2)]
ROUNDS = os.environ.get('ROUNDS', '1 2').split()
RUNS = [r for r, k in zip(RUNS, ['1', '2']) if k in ROUNDS]
TAG = '' if len(RUNS) == 2 else '_r' + ''.join(ROUNDS)


def load_run(path):
    ds = xr.open_dataset(path).sel(time=slice(1800, 2025)).load()
    return ds.volume.to_pandas() * 1e-9, ds.area_min_h.to_pandas() * 1e-6


def lia_sums(vol, area, M, rem):
    """Per-glacier 1800-1875 max area (+ volume then), swapped into round5's M."""
    win = (area.index >= 1800) & (area.index <= 1875)
    valid = area.columns[area.loc[win].notnull().all()]
    aw = area.loc[win, valid]
    j = aw.values.argmax(axis=0)
    top = pd.DataFrame({'area': aw.max().values,
                        'vol': vol.loc[win, valid].values[j, np.arange(len(valid))]}, index=valid)
    out = {}
    for var in ['area', 'vol']:
        x = M[var].loc['ens010'].copy()          # round5 values, incl. the filled ones
        have = top.index.intersection(x.index)
        x.loc[have] = top.loc[have, var]
        out[f'{var} raw'] = x.sum()
        out[f'{var} rem'] = x[rem].sum()
    return out, len(have)


# --- LIA sums, corrected as in validate.py --------------------------------
s, links, without, st, M, filled, yamax = V.load()
g, main, main_status, nb = V.groups(s, links)
R, T, info = V.regional(s, without, st, M, main_status)
before = R['ens010']
rem = main_status.index[main_status == 'remnant'].intersection(st.index)
nm_a, nm_v = info['nm_a'], info['nm_v']
obs_a, obs_v = info['obs_a'], info['obs_v']
idx = ['LIA area model (km2)', '  minus on remnant glaciers', '  plus not-modelled outlines',
       'LIA area corrected', 'LIA vol model (km3)', '  minus on remnant glaciers',
       '  plus not-modelled outlines', 'LIA vol corrected']
cols = {'round5 ens010': [before['LIA area raw'], before['LIA area on remnant glaciers'], nm_a,
                          before['LIA area corr. additive'], before['LIA vol raw'],
                          before['LIA vol on remnant glaciers'], nm_v,
                          before['LIA vol corr. additive']]}
series = {}
for name, lab, short, _, _ in RUNS:
    v, a = load_run(f'{HERE}/output_ens/{name}/lmr_mira_hist_ens010_reg11.nc')
    series[name] = (v, a)
    o, n = lia_sums(v, a, M, rem)
    print(f'{name}: {n} glaciers with values, {len(st) - n} kept from round5 (filled)')
    cols[short] = [o['area raw'], o['area rem'], nm_a, o['area raw'] - o['area rem'] + nm_a,
                   o['vol raw'], o['vol rem'], nm_v, o['vol raw'] - o['vol rem'] + nm_v]
cols['obs'] = [obs_a, np.nan, np.nan, obs_a, obs_v, np.nan, np.nan, obs_v]
tab = pd.DataFrame(cols, index=idx)

# --- regional series on the common glaciers --------------------------------
r5v, r5a = load_run(R5)
ok = lambda v: v.columns[v.loc[1800].notnull() & v.loc[2020].notnull()]  # noqa: E731
common = ok(r5v)
for v, _ in series.values():
    common = common.intersection(ok(v))
print(f'series on {len(common)} common glaciers')

# --- present-day observations on the same glaciers (as round5/talk_common.py)
from oggm import cfg, utils  # noqa: E402
cfg.initialize(logging_level='CRITICAL')
st8 = pd.read_csv(f'{ROOT}/lmr_gdirs_v8_202610/exps/pf3.5_mf5_lam12/RGI62/b_240/L3/summary/'
                  'glacier_statistics_11.csv', index_col=0, low_memory=False)
inv_vol = float(st8.loc[common, 'inv_volume_km3'].sum())
rgi_area = float(st8.loc[common, 'rgi_area_km2'].sum())
hug = utils.get_geodetic_mb_dataframe()
hug = hug.loc[hug.period == '2000-01-01_2020-01-01'].reindex(common)
dvol = float((hug.dmdtda * hug.area).sum()) * 20 * 1000 / 900 * 1e-9      # km3 ice, 2000-2020
_reg = pd.read_csv(utils.file_downloader('https://cluster.klima.uni-bremen.de/~oggm/'
                                         'geodetic_ref_mb/hugonnet_2021_regional_avg.csv'))
_reg = _reg.loc[(_reg.reg == 11) & (_reg.period == '2000-01-01_2020-01-01')].iloc[0]
dvol_err = abs(dvol) * float(_reg.err_dmdtda / abs(_reg.dmdtda))
T_RGI = 2004      # the RGI date in OGGM's time (start of 2004), as the calibration

# Area change 2003 -> 2015 (Paul et al. 2020, ESSD 12, 1805, abstract): 1806 ± 60 km2 in
# 2015 (Sentinel-2), 14% (-1.2% per year) less than the 2100 km2 from Landsat in 2003. The
# ±60 km2 gives ±2.9 points; their comparable-sample change is -13.2%, -15% after
# accounting for missing 2003 area (Results). In OGGM's time the states are the start of
# 2004 (RGI date) and of 2016 (end of the 2015 summer).
PAUL_DA, PAUL_ERR = 100 * (1806 / 2100 - 1), 100 * 60 / 2100
T_2015 = 2016
# Specific mass balance 2000-2020 (m w.e. per year), per RGI area as Hugonnet and the
# calibration: obs = area-weighted Hugonnet, model = 0.9 x dV (ice) / RGI area / 20 yr
hug_mb = float((hug.dmdtda * hug.area).sum() / hug.area.sum())
hug_mb_err = abs(hug_mb) * float(_reg.err_dmdtda / abs(_reg.dmdtda))

# present-day rows of the table (common glaciers)
allv = {'round5 ens010': (r5v, r5a)}
allv.update({short: series[name] for name, _, short, _, _ in RUNS})
for k, (v, a) in allv.items():
    tab.loc['area RGI date (common)', k] = a.loc[T_RGI, common].sum()
    tab.loc['vol RGI date (common)', k] = v.loc[T_RGI, common].sum()
    dv = v.loc[2020, common].sum() - v.loc[2000, common].sum()
    tab.loc['dV 2000-2020 (common)', k] = dv
    tab.loc['dmdtda 2000-2020 (m w.e./yr)', k] = 0.9 * dv * 1e3 / rgi_area / 20
    tab.loc['dA 2003-2015 (%)', k] = 100 * (a.loc[T_2015, common].sum() / a.loc[T_RGI, common].sum() - 1)
tab.loc['area RGI date (common)', 'obs'] = rgi_area
tab.loc['vol RGI date (common)', 'obs'] = inv_vol
tab.loc['dV 2000-2020 (common)', 'obs'] = dvol
tab.loc['dmdtda 2000-2020 (m w.e./yr)', 'obs'] = hug_mb
tab.loc['dA 2003-2015 (%)', 'obs'] = PAUL_DA
tab.to_csv(f'{OUT}/lia_max_ens010_adapbs{TAG}.csv')
pd.set_option('display.width', 200)
print(tab.round(3).to_string())
print(f'Hugonnet 2000-2020 on the common glaciers: {hug_mb:.3f} ± {hug_mb_err:.3f} m w.e./yr '
      f'(dV {dvol:.1f} ± {dvol_err:.1f} km3); Paul 2020 dA {PAUL_DA:.1f} ± {PAUL_ERR:.1f}%')


def add_obs(ax, var):
    """RGI area / inversion volume at the RGI date; Hugonnet dV through it."""
    if var == 'area':
        ax.plot([T_RGI], [rgi_area], 'o', color=INK, ms=6, zorder=6, label='RGI 6 area (2003)')
        # Paul et al. 2020 (the RGI 7 inventory of the Alps, 2015): their relative change
        # 2003 -> 2015 applied to these glaciers' RGI 6 area
        a15 = rgi_area * (1 + PAUL_DA / 100)
        ax.errorbar([T_2015], [a15], yerr=[rgi_area * PAUL_ERR / 100], fmt='s', mfc=SURF,
                    mec=INK, ecolor=INK, ms=6, capsize=3, zorder=6,
                    label='2015 (Paul et al. 2020 / RGI 7: −14 ± 2.9% vs 2003)')
    else:
        ax.plot([T_RGI], [inv_vol], 'o', color=INK, ms=6, zorder=6,
                label='inversion volume (2003)')
        # from the 2000 volume of the current calibration (AdaPBS round 2), band growing
        # from 0 (regional uncertainty, Hugonnet's table)
        v0 = float(series[RUNS[-1][0]][0].loc[2000, common].sum())
        x = np.array([2000, 2020])
        y = v0 + dvol * (x - 2000) / 20
        e = dvol_err * (x - 2000) / 20
        ax.fill_between(x, y - e, y + e, color=INK, alpha=0.25, lw=0, zorder=5)
        ax.plot(x, y, ls=(0, (4, 2)), color=INK, lw=1.8, zorder=6,
                label=f'Hugonnet dV 2000–2020, from {RUNS[-1][2]} in 2000')


def style(x):
    x.set_facecolor(SURF)
    x.grid(color=GRID, lw=0.6)
    x.set_axisbelow(True)
    for sp in ['top', 'right']:
        x.spines[sp].set_visible(False)
    for sp in ['left', 'bottom']:
        x.spines[sp].set_color(INK2)
    x.tick_params(colors=INK2, labelsize=9)


def dots(ax, rowkey, ob, err, obs_label, fmt):
    """One dot per run + the observation with its error bar."""
    pts = [('round5 ens010', ORANGE)] + [(short, c) for _, _, short, c, _ in RUNS]
    for x, (key, c) in enumerate(pts):
        v = tab.loc[rowkey, key]
        ax.scatter([x], [v], s=70, color=c, edgecolor=SURF, zorder=3)
        ax.annotate(fmt.format(v), (x, v), xytext=(-8, 0), textcoords='offset points',
                    va='center', ha='right', fontsize=9, color=INK)
    xo = len(pts)
    ax.errorbar([xo], [ob], yerr=[err], fmt='D', ms=8, color=INK, capsize=5, elinewidth=1.5)
    ax.annotate(fmt.format(ob), (xo, ob), xytext=(8, 0), textcoords='offset points',
                va='center', fontsize=9, color=INK)
    ax.set_xticks(range(xo + 1))
    ax.set_xticklabels(['round5'] + [r[2] for r in RUNS] + [obs_label], fontsize=8.5,
                       rotation=25, ha='right')
    ax.set_xlim(-1.1, xo + 0.9)


fig, axs = plt.subplots(2, 3, figsize=(14.5, 8), facecolor=SURF,
                        gridspec_kw={'width_ratios': [3.6, 1.35, 1.35], 'wspace': 0.35,
                                     'hspace': 0.45})
for row, (var, lab, cl, ob, err) in enumerate([
        ('area', 'Total area (km²)', 'LIA area', obs_a, V.AREA_ERR * obs_a),
        ('volume', 'Total volume (km³)', 'LIA vol', obs_v, V.VOL_ERR * obs_v)]):
    k = 1 if var == 'area' else 0
    a, ap, ar = axs[row]
    for x in (a, ap, ar):
        style(x)
    a.axvspan(1800, 1875, color=GRID, alpha=0.6, lw=0, label='window of the per-glacier max')
    lines = [(allv['round5 ens010'][k][common].sum(axis=1), 'HIST ens010, round5 calibration',
              ORANGE, 2, '--')]
    lines += [(series[name][k][common].sum(axis=1), f'HIST ens010, {lab_}', c, lw, '-')
              for name, lab_, short, c, lw in RUNS]
    for y, l, c, lw, ls in lines:
        a.plot(y.index.astype(int), y.values, color=c, lw=lw, ls=ls, label=l)
    add_obs(a, var)
    a.set_xlim(1800, 2025)
    a.set_ylabel(lab, color=INK2, fontsize=10)
    a.set_title(f'({"ad"[row]}) regional total, {len(common)} glaciers, not corrected',
                loc='left', color=INK, fontsize=10)
    # middle: present day
    if var == 'area':
        dots(ap, 'dA 2003-2015 (%)', PAUL_DA, PAUL_ERR, 'Paul 2020', '{:.1f}')
        ap.set_title('(b) area change\n2003–2015 (%)', loc='left', color=INK, fontsize=10)
    else:
        dots(ap, 'dmdtda 2000-2020 (m w.e./yr)', hug_mb, hug_mb_err, 'Hugonnet', '{:.2f}')
        ap.set_title('(e) mass balance 2000–2020\n(m w.e. per year)', loc='left', color=INK,
                     fontsize=10)
    # right: corrected LIA sums vs outlines
    dots(ar, f'{cl} corrected', ob, err, 'outlines', '{:.0f}')
    ar.set_title(f'({"cf"[row]}) sum of per-glacier max\n1800–1875, + missing outlines',
                 loc='left', color=INK, fontsize=10)
# legends in the empty lower-left corners (the lines are high there before 1900)
axs[0, 0].legend(fontsize=8, frameon=False, loc='lower left')
axs[1, 0].legend(handles=axs[1, 0].get_legend_handles_labels()[0][-2:], fontsize=8,
                 frameon=False, loc='lower left')
fig.suptitle('Alps: HIST ens010, ' + ('AdaPBS rounds' if len(RUNS) == 2 else RUNS[0][1])
             + ' vs round5 calibration (present day and LIA)',
             color=INK, fontsize=12, x=0.01, ha='left')
fig.tight_layout()
fig.savefig(f'{OUT}/lia_max_ens010_adapbs{TAG}.png', dpi=150, facecolor=SURF)
print('saved', f'{OUT}/lia_max_ens010_adapbs{TAG}.png')

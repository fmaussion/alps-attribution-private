# Round 7 copy of round6/glaciers/photo_pairs.py (2026-11-02): perm_a5v10, default state ens118.
"""Before/after glacier photo pairs (data/inventories/
glacier_before_after_pairs_rgi6.csv, scraped from the web) through the
round 6 conditional detection / attribution, per glacier and per pair.

Pairs with an RGI6 link score >= MIN_SCORE (all in RGI 11, all in the
3784-glacier subset). Model: one 1850 state (default ens178, as the
per-glacier attribution), its HIST run and its 197 natural runs from the
same 1850 glaciers; natural runs held at their last 5-yr mean after they
end (as attribution.py), so every pair up to 2025 can be evaluated.

Per glacier (from detection.py / attribution.py of the same state):
detection year of the volume and length loss at the four IPCC levels,
anthropogenic share of the 1850-2025 volume loss (model state and
Reinthaler-emulated), Y100 (from when all further loss is anthropogenic).

Per pair, for the change between the two photo years Y0 -> Y1 (Y0 clipped
to 1850; undated "before" photos get the glacier-level numbers only), for
length, area and volume (annual values):
  loss_hist        X_hist(Y0) - X_hist(Y1)
  loss_nat_j       X_nat,j(Y0) - X_nat,j(Y1)          (197 natural climates)
  share            (loss_hist - median_j loss_nat_j) / loss_hist
                   = anthropogenic share of the change between the photos
                   (16-84% over j; > 100%: the glacier would have grown)
  p_nat            fraction of natural climates that lose at least as much
                   as HIST between the two years (detection of that change)
  snr              (loss_hist - median loss_nat) / std loss_nat
Pairs whose HIST change is not a loss (loss_hist <= 0) get NaN shares.

Outputs (figs/): photo_pairs_<TAG>.csv (one row per pair),
photo_glaciers_<TAG>.csv (one row per glacier), photo_pairs_time_{a,b}_*.png,
photo_pairs_ranked_*.png, photo_pairs_patterns_*.png.
Env: STATE (178), MIN_SCORE (0.7), HEAD_VAR (area).
"""
import os

import numpy as np
import pandas as pd
import matplotlib.pyplot as plt

from common import NAME, FIGS, load_cube, THRESH

STATE = os.environ.get('STATE', '118')
MIN_SCORE = float(os.environ.get('MIN_SCORE', 0.7))
# Headline variable: area (visible in a photo, continuous). The modelled length
# moves in grid steps (~0.13 km), which puts ~1/4 of the pairs at exactly 100%.
HEAD_VAR = os.environ.get('HEAD_VAR', 'area')
REF_YEAR, NAT_LAST = 2025, 5
QLO, QHI = 0.16, 0.84
TAG = f'{NAME}_state{STATE}'
VARS = {'length': 'length', 'area': 'area_min_h', 'volume': 'volume'}
UNIT = {'length': 'km', 'area': 'km2', 'volume': 'km3'}

inv = pd.read_csv(f'{FIGS}/../../../data/inventories/glacier_before_after_pairs_rgi6.csv')
inv = inv[inv.rgi60_score >= MIN_SCORE].copy()
ids = inv.rgi60_id.unique()
print(f'{len(inv)} pairs with score >= {MIN_SCORE}, {len(ids)} glaciers, '
      f'{inv.year_before.notnull().sum()} with a dated "before" photo')

cube = load_cube(STATE)
drop = [i for i in ids if i not in cube.rgi_id.values]   # round 7: Gauli (11.01275) is not in
if drop:                                                  # the common subset (one run lacks it)
    print('not in the subset, left out:', drop, 'pairs', int(inv.rgi60_id.isin(drop).sum()))
    inv = inv[~inv.rgi60_id.isin(drop)].copy()
    ids = inv.rgi60_id.unique()
cube = cube.sel(rgi_id=ids)
years = np.arange(1850, REF_YEAR + 1)


def held(nat):
    """Each natural run held at the mean of its last NAT_LAST years after it ends."""
    nat = nat.reindex(time=years)
    v = nat.values
    ok = np.isfinite(v)
    last = v.shape[1] - 1 - np.argmax(ok[:, ::-1, :], axis=1)
    lastmean = np.mean([np.take_along_axis(v, np.clip(last - k, 0, None)[:, None, :], 1)[:, 0, :]
                        for k in range(NAT_LAST)], axis=0)
    t_idx = np.arange(v.shape[1])[None, :, None]
    return nat.copy(data=np.where((t_idx > last[:, None, :]) & ~ok, lastmean[:, None, :], v))


NAT = {k: held(cube[f'nat_{v}']) for k, v in VARS.items()}
HIST = {k: cube[f'hist_{v}'].sel(time=years) for k, v in VARS.items()}

# --- glacier-level numbers from detection.py / attribution.py (same state)
det = pd.read_csv(f'{FIGS}/glaciers_detection_{NAME}_state{STATE}_w15.csv', index_col=0)
att = pd.read_csv(f'{FIGS}/glaciers_attribution_{NAME}_state{STATE}_ref{REF_YEAR}.csv', index_col=0)
g = pd.DataFrame(index=pd.Index(ids, name='rgi_id'))
g['name'] = inv.groupby('rgi60_id').glacier.first()
g['n_pairs'] = inv.groupby('rgi60_id').size()
for c in ['rgi_area_km2', 'slope_deg', 'dem_med_elev', 'cenlon', 'cenlat']:
    g[c] = det.loc[ids, c]
for v in ['volume', 'area', 'length']:
    for th, _, _ in THRESH:
        g[f'{v}_toe_{th:g}'] = det.loc[ids, f'{v}_toe_{th:g}']
    g[f'{v}_snr_2021'] = det.loc[ids, f'{v}_snr_2021']
g['share_1850_2025'] = att.loc[ids, 'share']
g['share_rt_1850_2025'] = att.loc[ids, 'share_rt']
g['y100'] = att.loc[ids, 'y100']
for k in VARS:     # HIST change since 1850 in % of 1850, for context
    h = HIST[k]
    g[f'{k}_hist_loss_pct_1850_2025'] = (100 * (h.sel(time=1850) - h.sel(time=REF_YEAR))
                                        / h.sel(time=1850)).to_series()

# --- pair-level numbers
rows = []
for i, r in inv.iterrows():
    row = dict(id=r['id'], rgi_id=r.rgi60_id)
    if np.isnan(r.year_before):
        rows.append(row)
        continue
    y0, y1 = int(max(r.year_before, 1850)), int(min(r.year_after, REF_YEAR))
    row.update(y0=y0, y1=y1)
    for k in VARS:
        h = HIST[k].sel(rgi_id=r.rgi60_id)
        n = NAT[k].sel(rgi_id=r.rgi60_id)
        lh = float(h.sel(time=y0) - h.sel(time=y1))
        ln = (n.sel(time=y0) - n.sel(time=y1)).values
        x0 = float(h.sel(time=y0))
        row[f'{k}_loss_hist'] = lh
        row[f'{k}_loss_hist_pct'] = 100 * lh / x0 if x0 > 0 else np.nan
        row[f'{k}_loss_nat_median'] = np.median(ln)
        if lh > 0:
            sh = (lh - ln) / lh
            row[f'{k}_share'] = np.median(sh)
            row[f'{k}_share_plo'], row[f'{k}_share_phi'] = np.quantile(sh, [QLO, QHI])
        row[f'{k}_p_nat'] = np.mean(ln >= lh)
        sd = np.std(ln, ddof=1)
        row[f'{k}_snr'] = (lh - np.median(ln)) / sd if sd > 0 else np.nan
    rows.append(row)
p = pd.DataFrame(rows).set_index('id')
keep = ['glacier', 'country', 'year_before', 'before_qualifier', 'year_after', 'years_span',
        'source_collection', 'url', 'rgi60_score']
p = inv.set_index('id')[keep].join(p).join(g[['rgi_area_km2', 'slope_deg', 'y100', 'share_1850_2025',
                                                'share_rt_1850_2025', 'volume_toe_2', 'area_toe_2',
                                                'length_toe_2']], on='rgi_id')
p['before_after_y100'] = p.y0 >= p.y100
p.to_csv(f'{FIGS}/photo_pairs_{TAG}.csv')
g.to_csv(f'{FIGS}/photo_glaciers_{TAG}.csv')

# --- summary
d = p[p.y0.notnull()]
hv = HEAD_VAR
s = d[f'{hv}_share']
print(f'\n{len(d)} dated pairs ({d.rgi_id.nunique()} glaciers); {HEAD_VAR}, change between the photos:')
print(f'  HIST loses {HEAD_VAR} in {int((d[f"{hv}_loss_hist"] > 0).sum())} pairs; '
      f'anthropogenic share median {100 * s.median():.0f}% '
      f'(16-84% of pairs {100 * s.quantile(QLO):.0f}-{100 * s.quantile(QHI):.0f}%)')
for lo, hi in [(-np.inf, 0.5), (0.5, 0.8), (0.8, 1.0), (1.0, np.inf)]:
    print(f'  share in [{lo}, {hi}): {int(((s >= lo) & (s < hi)).sum())} pairs')
print(f'  p_nat < 5% (change beyond natural variability): {int((d[f"{hv}_p_nat"] < 0.05).sum())} pairs; '
      f'"before" photo at or after the glacier\'s Y100: {int(d.before_after_y100.sum())} pairs')
for v in VARS:
    print(f'  {v}: share median {100 * d[f"{v}_share"].median():.0f}%, '
          f'Spearman with year_before {d[f"{v}_share"].corr(d.y0, method="spearman"):.2f}, '
          f'with log area {d[f"{v}_share"].corr(np.log(d.rgi_area_km2), method="spearman"):.2f}, '
          f'with span {d[f"{v}_share"].corr(d.y1 - d.y0, method="spearman"):.2f}')
print('\nby period of the "before" photo (median share, % / n):')
bins = pd.cut(d.y0, [1849, 1900, 1930, 1960, 1990, 2025])
print((100 * d.groupby(bins, observed=True)[[f'{v}_share' for v in VARS]].median()).round(0)
      .assign(n=d.groupby(bins, observed=True).size(),
              p_nat_lt5=d.groupby(bins, observed=True)[f'{hv}_p_nat'].apply(lambda x: (x < 0.05).mean() * 100).round(0)))
cols = ['glacier', 'y0', 'y1', 'rgi_area_km2', f'{hv}_loss_hist_pct', f'{hv}_share',
        f'{hv}_share_plo', f'{hv}_share_phi', f'{hv}_p_nat', 'y100', 'source_collection']
with pd.option_context('display.width', 250, 'display.max_colwidth', 32):
    print(f'\nlowest anthropogenic share of the {hv} change between the photos:')
    print(d.sort_values(f'{hv}_share')[cols].head(12).round(2).to_string())
    print(f'\nhighest (and detected, p_nat < 5%):')
    print(d[d[f'{hv}_p_nat'] < 0.05].sort_values(f'{hv}_share', ascending=False)[cols].head(12)
          .round(2).to_string())

# --- figure 1a: the pairs in time (tall, standalone)
order = d.sort_values(['y0', 'y1'])
yy = np.arange(len(order))
sh = 100 * order[f'{hv}_share']
cmap = plt.get_cmap('RdYlBu_r')
col = cmap(np.clip((sh.fillna(0) - 20) / 100, 0, 1))
fig, ax = plt.subplots(figsize=(9, 16))
ax.hlines(yy, order.y0, order.y1, colors=col, lw=2.4, zorder=2)
ax.scatter(order.y100, yy, marker='|', color='k', s=45, lw=1.4, zorder=4,
           label='Y100 of the glacier (from then on all loss is anthropogenic)')
ax.scatter(order[f'{hv}_toe_2'], yy, marker='x', color='k', s=16, lw=1, zorder=5,
           label=f'{hv} loss detected (SNR > 2 for good)')
ax.set_yticks([])
ax.set_ylim(-1, len(order))
ax.set_xlabel('year')
ax.set_xlim(1845, 2027)
ax.grid(axis='x', alpha=0.3)
ax.set_title(f'{len(order)} dated photo pairs, from the "before" to the "after" photo,\n'
             f'coloured by the anthropogenic share of the {hv} change between them', loc='left',
             fontsize=11)
sm = plt.cm.ScalarMappable(cmap=cmap, norm=plt.Normalize(20, 120))
plt.colorbar(sm, ax=ax, label=f'anthropogenic share of the {hv} change (%)', shrink=0.4, pad=0.02)
ax.legend(loc='upper left', fontsize=9, frameon=True, framealpha=0.9, edgecolor='none')
fig.savefig(f'{FIGS}/photo_pairs_time_a_{TAG}.png', dpi=150, bbox_inches='tight')
plt.close(fig)

# --- figure 1b: share vs the year of the "before" photo (standalone)
fig, ax = plt.subplots(figsize=(10, 7))
sc = ax.scatter(d.y0, 100 * d[f'{hv}_share'], c=np.log10(d.rgi_area_km2), cmap='viridis',
                s=18 + 1.2 * (d.y1 - d.y0), alpha=0.8, edgecolor='k', lw=0.3, zorder=3)
plt.colorbar(sc, ax=ax, label='log10 RGI area (km$^2$)')
ax.axhline(100, color='0.3', ls='--', lw=1)
ax.axhline(50, color='0.6', ls=':', lw=1)
ax.axvspan(np.nanquantile(g.y100, QLO), np.nanquantile(g.y100, QHI), color='0.85', alpha=0.6, lw=0,
           label='Y100 of these glaciers (16–84%)')
# overall median and its 16-84% range across the pairs
m_all, lo_all, hi_all = (100 * s.median(), 100 * s.quantile(QLO), 100 * s.quantile(QHI))
ax.axhspan(lo_all, hi_all, color='#c0392b', alpha=0.07, lw=0)
ax.axhline(m_all, color='#c0392b', lw=1.8, zorder=2,
           label=f'median of all pairs: {m_all:.0f}% (16–84%: {lo_all:.0f}–{hi_all:.0f}%)')
# median and 16-84% per period of the "before" photo
PER = [1850, 1900, 1930, 1960, 1990, 2025]
grp = d.groupby(pd.cut(d.y0, PER, include_lowest=True), observed=True)[f'{hv}_share']
xm = [(a_ + b_) / 2 for a_, b_ in zip(PER[:-1], PER[1:])]
med_p, lo_p, hi_p = (100 * grp.median(), 100 * grp.quantile(QLO), 100 * grp.quantile(QHI))
ax.errorbar(xm[:len(med_p)], med_p, yerr=[med_p - lo_p, hi_p - med_p], fmt='s', color='k', ms=7,
            mfc='white', mew=1.6, elinewidth=1.6, capsize=4, zorder=5,
            label='median per period of the "before" photo (16–84%)')
for x_, m_, n_ in zip(xm, med_p, grp.size()):
    ax.annotate(f'{m_:.0f}%\nn={n_}', (x_, m_), xytext=(9, -4), textcoords='offset points',
                fontsize=8, va='top', zorder=6,
                bbox=dict(boxstyle='round,pad=0.2', facecolor='white', edgecolor='none', alpha=0.85))
pre = d.y0 < d.y100
txt = (f'{len(d)} dated pairs, {d.rgi_id.nunique()} glaciers\n'
       f'change beyond natural variability: {int((d[f"{hv}_p_nat"] < 0.05).sum())} pairs\n'
       f'"before" photo before the glacier\'s Y100: median {100 * s[pre].median():.0f}% (n={int(pre.sum())})\n'
       f'"before" photo after Y100: median {100 * s[~pre].median():.0f}% (n={int((~pre).sum())})\n'
       f'share < 80%: {int((s < 0.8).sum())} pairs; ≥ 100%: {int((s >= 1).sum())} pairs')
ax.text(0.02, 0.03, txt, transform=ax.transAxes, fontsize=8.5, va='bottom', ha='left',
        bbox=dict(boxstyle='round', facecolor='white', edgecolor='0.7', alpha=0.9), zorder=7)
ax.set_xlabel('year of the "before" photo (≥ 1850)')
ax.set_ylabel(f'anthropogenic share of the {hv} change between the photos (%)')
ax.set_ylim(min(-10, 100 * s.min() - 5), max(130, 100 * s.max() + 5))
ax.set_title(f'The earlier the "before" photo, the more of the change is natural\n'
             f'(marker size: years between the photos; Spearman {s.corr(d.y0, method="spearman"):.2f})',
             loc='left', fontsize=10.5)
ax.legend(loc='upper left', fontsize=8.5, frameon=True, framealpha=0.9, edgecolor='none')
ax.grid(alpha=0.3)
fig.savefig(f'{FIGS}/photo_pairs_time_b_{TAG}.png', dpi=150, bbox_inches='tight')
plt.close(fig)

# --- figure 2: ranked pairs, share with 16-84% across the natural climates
o = d.dropna(subset=[f'{hv}_share']).sort_values(f'{hv}_share')
fig, ax = plt.subplots(figsize=(9, 0.12 * len(o) + 1.5))
y = np.arange(len(o))
det_ = o[f'{hv}_p_nat'] < 0.05
ax.hlines(y, 100 * o[f'{hv}_share_plo'], 100 * o[f'{hv}_share_phi'], color='0.6', lw=1)
ax.scatter(100 * o[f'{hv}_share'][det_], y[det_.values], s=12, color='#c0392b',
           label='change beyond natural variability (p$_{nat}$ < 5%)')
ax.scatter(100 * o[f'{hv}_share'][~det_], y[~det_.values], s=12, facecolor='white',
           edgecolor='#c0392b', label='not beyond natural variability')
ax.set_yticks(y)
ax.set_yticklabels([f'{n[:28]} {a:.0f}–{b:.0f}' for n, a, b in zip(o.glacier, o.y0, o.y1)], fontsize=5.5)
ax.axvline(100, color='0.3', ls='--', lw=1)
ax.axvline(50, color='0.6', ls=':', lw=1)
ax.set_xlabel(f'anthropogenic share of the {hv} change between the photos (%), 16–84% over the '
              f'natural climates')
ax.set_xlim(-50, 200)
ax.legend(loc='lower right', fontsize=8, frameon=True)
ax.set_title(f'Photo pairs ranked ({len(o)} with a modelled {hv} loss), HIST ens{STATE}', loc='left',
             fontsize=10.5)
ax.grid(axis='x', alpha=0.3)
fig.savefig(f'{FIGS}/photo_pairs_ranked_{TAG}.png', dpi=150, bbox_inches='tight')
plt.close(fig)

# --- figure 3: patterns
fig, axs = plt.subplots(1, 3, figsize=(17, 4.8))
for ax, (x, xl, logx) in zip(axs, [(d.rgi_area_km2, 'RGI area (km$^2$)', True),
                                    (d.y1 - d.y0, 'years between the photos', False),
                                    (d.y0 - d.y100, '"before" photo year minus the glacier\'s Y100',
                                     False)]):
    for v, c in zip(VARS, ['#1f618d', '#641e16', '#c0392b']):
        ax.scatter(x, 100 * d[f'{v}_share'], s=10, color=c, alpha=0.5, label=v)
    if logx:
        ax.set_xscale('log')
    ax.axhline(100, color='0.3', ls='--', lw=1)
    ax.axhline(50, color='0.6', ls=':', lw=1)
    ax.set_ylim(-50, 200)
    ax.set_xlabel(xl)
    rr = d[f'{hv}_share'].corr(np.log(x) if logx else x, method='spearman')
    ax.set_title(f'{hv}: Spearman r = {rr:.2f}', loc='left', fontsize=10.5)
    ax.grid(alpha=0.3)
axs[2].axvline(0, color='k', lw=0.8)
axs[0].set_ylabel('anthropogenic share of the change between the photos (%)')
axs[0].legend(fontsize=8.5, frameon=False, loc='lower right')
fig.tight_layout()
fig.savefig(f'{FIGS}/photo_pairs_patterns_{TAG}.png', dpi=150, bbox_inches='tight')
plt.close(fig)
print('\nfigures in', FIGS)

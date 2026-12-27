# Round 7 copy of round6/glaciers/attribution.py (2026-11-02): perm_a5v10, v8 gdirs, default state ens118
# (largest 1850 volume, as ens178 in round 6), check state ens083 (median).
"""Per-glacier attribution of the volume loss since 1850, round 6 conditional
set-up (one 1850 state, default ens178: see STATE below), same definitions as the regional
round6/attribution/attr_fraction_conditional.py, per glacier g and natural
climate j (annual values):
  total loss         L_g(t)  = V_g(1850) - V_hist,g(t)
  anthropogenic loss A_gj(t) = V_nat,gj(t) - V_hist,g(t)
  share              f_g(t)  = median_j A_gj(t) / L_g(t)     (L_g is the same for all j)
Natural runs that end before REF_YEAR are held at the mean of their last 5
years (as the regional ref2025 figure).

Reinthaler-emulated share: Reinthaler & Paul (2025) only give the regional
LIA -> 2015 volume change (-180 ± 39 km3), not per glacier. Emulation: every
glacier's model loss 1850 -> 2015 is scaled by the same factor
k = 180 / (regional model loss 1850 -> 2015), i.e. the model's spatial
pattern of LIA loss is kept and its total is rescaled:
  V_RT,g(1850) = V_hist,g(2015) + k (V_g(1850) - V_hist,g(2015))
  f_RT,g(t)    = median_j A_gj(t) / (V_RT,g(1850) - V_hist,g(t))
The sum over the glaciers reproduces the regional Reinthaler anchoring
(V(1850) = model 2015 + 180). A_g barely depends on the 1850 state (checked
here against ens178, the largest of the 197), so this mainly rescales L_g.

"100% anthropogenic from" (Y100_g): the first year Y in which the natural
median volume m_g (median over the natural runs, 15-yr centred running mean)
has come down to its REF_YEAR level, m_g(Y) <= m_g(REF_YEAR): the natural
runs lose nothing from Y to REF_YEAR (on the median), so all of the HIST loss
since Y is anthropogenic (period share >= 100%). The smoothing removes
short natural dips (e.g. after the warm 1870s, which put 4% of the glaciers
at ~1882 without it); with 11 or 31 yr instead the median Y100 moves by
<= 1 yr. A definition with "stays at or below its present level" is not
used: the natural median keeps fluctuating around its plateau, and that
date depends entirely on the tolerance.

Glaciers with L_g(REF_YEAR) <= MIN_LOSS * V_g(1850) (grew or hardly changed:
the share is meaningless) are left out of the share statistics.

Outputs (figs/): glaciers_attribution_<TAG>.csv, attr_share_<TAG>.png,
attr_y100_<TAG>.png, attr_states_<TAG>.png
Env: NAME, STATE (178), REF_YEAR (2025), STATE2 (010, for the check).
"""
import os

import numpy as np
import pandas as pd
import matplotlib.pyplot as plt

from common import NAME, FIGS, load_cube, attributes

REF_YEAR = int(os.environ.get('REF_YEAR', 2025))
# Default state: ens178, the largest 1850 volume of the 197 (P99, 258 km3),
# the smallest Reinthaler correction (k = 1.13; ens010: 1.40), on the
# assumption that the largest model LIA state is the closest to reality.
STATE = os.environ.get('STATE', '118')
STATE2 = os.environ.get('STATE2', '083')
ANCHOR, RT_DV = 2015, 180. - 9.88   # round 7: minus the not-modelled outlines (validate.py), as attr_fraction.py
NAT_LAST = 5
MIN_LOSS = 0.1
QLO, QHI = 0.16, 0.84
TAG = f'{NAME}_state{STATE}_ref{REF_YEAR}'
EXAMPLES = {'RGI60-11.01450': 'Great Aletsch', 'RGI60-11.00897': 'Hintereisferner'}


def held(cube):
    """Natural volumes 1850..REF_YEAR, each run held at its last NAT_LAST-yr mean after it ends."""
    nat = cube['nat_volume'].reindex(time=np.arange(1850, max(REF_YEAR, 2021) + 1))
    v = nat.values                                   # member, time, rgi
    ok = np.isfinite(v)
    last = ok.shape[1] - 1 - np.argmax(ok[:, ::-1, :], axis=1)      # member, rgi
    t_idx = np.arange(v.shape[1])[None, :, None]
    lastmean = np.full(last.shape, np.nan, dtype='float32')
    for k in range(NAT_LAST):
        idx = np.clip(last - k, 0, None)
        lastmean = np.nansum([lastmean, np.take_along_axis(v, idx[:, None, :], 1)[:, 0, :]],
                             axis=0) if k else np.take_along_axis(v, idx[:, None, :], 1)[:, 0, :]
    lastmean = lastmean / NAT_LAST
    fill = (t_idx > last[:, None, :]) & ~ok
    v = np.where(fill, lastmean[:, None, :], v)
    return nat.copy(data=v)


def analyse(state):
    cube = load_cube(state)
    nat = held(cube)
    hist = cube['hist_volume'].sel(time=slice(1850, REF_YEAR))
    v0 = hist.sel(time=1850)
    med = nat.median('member')
    A = nat - hist                                   # member, time, rgi
    A_med = A.median('member')
    return dict(cube=cube, nat=nat, hist=hist, v0=v0, med=med, A=A, A_med=A_med)


r = analyse(STATE)
ids = r['hist'].rgi_id.values
att = attributes(ids)
w = att.rgi_area_km2
hist, v0, med, A, A_med = r['hist'], r['v0'], r['med'], r['A'], r['A_med']
vh_ref, vh_anc = hist.sel(time=REF_YEAR), hist.sel(time=ANCHOR)
L = (v0 - vh_ref).to_series()
k = RT_DV / float((v0 - vh_anc).sum())
v0_rt = vh_anc + k * (v0 - vh_anc)
L_rt = (v0_rt - vh_ref).to_series()
Aref = A.sel(time=REF_YEAR)
a_med = A_med.sel(time=REF_YEAR).to_series()
valid = L > MIN_LOSS * v0.to_series()
g = pd.DataFrame({
    'V1850': v0.to_series(), f'V_hist_{REF_YEAR}': vh_ref.to_series(),
    f'V_nat_median_{REF_YEAR}': med.sel(time=REF_YEAR).to_series(),
    'total_loss': L, 'anthro_loss_median': a_med,
    'anthro_loss_plo': Aref.quantile(QLO, 'member').to_series().drop('quantile', errors='ignore'),
    'anthro_loss_phi': Aref.quantile(QHI, 'member').to_series().drop('quantile', errors='ignore'),
    'share': a_med / L, 'share_rt': a_med / L_rt, 'valid': valid,
    'V1850_rt': v0_rt.to_series(),
})
g['share_plo'] = g.anthro_loss_plo / L
g['share_phi'] = g.anthro_loss_phi / L
# Y100: first year with natural median <= its REF_YEAR value
Y100_SMOOTH = 15
m = med.sel(time=slice(1850, REF_YEAR)).rolling(time=Y100_SMOOTH, center=True, min_periods=1).mean()
below = (m <= m.sel(time=REF_YEAR) + 1e-9).values
g['y100'] = m.time.values[below.argmax(axis=0)]
g = pd.concat([att, g], axis=1)
g.index.name = 'rgi_id'

# Regional numbers from the same cube (sums over glaciers)
reg_nat = r['nat'].sum('rgi_id')
reg_h = hist.sum('rgi_id')
reg_med = reg_nat.median('member')
reg_f = float((reg_nat.sel(time=REF_YEAR) - reg_h.sel(time=REF_YEAR)).median()
              / (reg_h.sel(time=1850) - reg_h.sel(time=REF_YEAR)))
reg_f_rt = float((reg_nat.sel(time=REF_YEAR) - reg_h.sel(time=REF_YEAR)).median()
                 / (reg_h.sel(time=ANCHOR) + RT_DV - reg_h.sel(time=REF_YEAR)))
mr = reg_med.sel(time=slice(1850, REF_YEAR)).rolling(time=Y100_SMOOTH, center=True, min_periods=1).mean()
reg_y100 = int(mr.time[(mr <= mr.sel(time=REF_YEAR)).values.argmax()])
v = g[g.valid]
lw = v.total_loss / v.total_loss.sum()
print(f'ens{STATE}, {REF_YEAR}: k (Reinthaler scaling of the 1850->2015 loss) = {k:.2f}')
print(f'regional share {100 * reg_f:.0f}% (Reinthaler-anchored {100 * reg_f_rt:.0f}%); '
      f'regional Y100 {reg_y100}')
print(f'glaciers with a valid share: {len(v)} of {len(g)} ({100 * w[v.index].sum() / w.sum():.1f}% '
      f'of the area); left out: {len(g) - len(v)} (loss <= {100 * MIN_LOSS:.0f}% of V1850)')
print(f'share, per glacier: median {100 * v.share.median():.0f}% '
      f'(16-84% {100 * v.share.quantile(QLO):.0f}-{100 * v.share.quantile(QHI):.0f}), '
      f'loss-weighted mean {100 * (lw * v.share).sum():.0f}%, '
      f'{100 * (v.share > 1).mean():.0f}% of glaciers > 100%')
print(f'share, Reinthaler-emulated: median {100 * v.share_rt.median():.0f}% '
      f'(16-84% {100 * v.share_rt.quantile(QLO):.0f}-{100 * v.share_rt.quantile(QHI):.0f}), '
      f'{100 * (v.share_rt > 1).mean():.0f}% > 100%')
for col in ['rgi_area_km2', 'slope_deg', 'dem_med_elev']:
    x = np.log(v[col]) if col == 'rgi_area_km2' else v[col]
    print(f'  Spearman r(share, {col}) = {v.share.corr(x, method="spearman"):.2f}, '
          f'r(Y100, {col}) = {g.y100.corr(np.log(g[col]) if col == "rgi_area_km2" else g[col], method="spearman"):.2f}')
print(f'Y100 per glacier: median {g.y100.median():.0f}, area-weighted median '
      f'{g.y100.sort_values().index.map(w).to_series().cumsum().pipe(lambda c: g.y100.sort_values().values[(c / c.iloc[-1] >= 0.5).values.argmax()])}, '
      f'{100 * (g.y100 == 1850).mean():.0f}% of glaciers from 1850 (natural never loses)')

# State check: anthropogenic loss with ens178's 1850 glaciers
r2 = analyse(STATE2)
a2 = r2['A_med'].sel(time=REF_YEAR).to_series()
L2 = (r2['v0'] - r2['hist'].sel(time=REF_YEAR)).to_series()
g['anthro_loss_median_state2'] = a2
g['share_state2'] = a2 / L2
ok = g.valid & (L2 > MIN_LOSS * r2['v0'].to_series())
print(f'check vs ens{STATE2}: regional A_med {a_med.sum():.1f} vs {a2.sum():.1f} km3; per glacier '
      f'r(A) = {a_med.corr(a2):.3f}, median |dA|/A = {((a2 - a_med).abs() / a_med.abs()).median():.3f}; '
      f'median share {100 * g.share[ok].median():.0f}% vs {100 * g.share_state2[ok].median():.0f}%')
g.to_csv(f'{FIGS}/glaciers_attribution_{TAG}.csv')

# --- figure 1: the share
fig, axs = plt.subplots(2, 2, figsize=(13, 9.5))
ax = axs[0, 0]
bins = np.arange(0, 152.5, 2.5)
axw = ax.twinx()
for col, c, lab in [('share', '#c0392b', f'model 1850 state (ens{STATE})'),
                    ('share_rt', '#7d3c98', f'Reinthaler-emulated (k = {k:.2f})')]:
    x = 100 * v[col].clip(0, 149)
    ax.hist(x, bins=bins, color=c, alpha=0.45, label=f'{lab}: median {x.median():.0f}%')
    axw.hist(x, bins=bins, weights=100 * lw, histtype='step', color=c, lw=1.6)
axw.set_ylabel('% of the total loss (step)')
ax.axvline(100, color='0.3', ls='--', lw=1)
ax.axvline(100 * reg_f, color='#c0392b', lw=2)
ax.axvline(100 * reg_f_rt, color='#7d3c98', lw=2)
ax.text(100 * reg_f_rt, ax.get_ylim()[1] * 0.6, f' regional\n {100 * reg_f_rt:.0f}%', color='#7d3c98',
        fontsize=8, va='top', ha='right')
ax.text(100 * reg_f, ax.get_ylim()[1] * 0.6, f' regional\n {100 * reg_f:.0f}%', color='#c0392b',
        fontsize=8, va='top')
ax.set_xlabel(f'Anthropogenic share of the 1850–{REF_YEAR} loss (%, clipped to [0, 150])')
ax.set_ylabel('number of glaciers (filled)')
ax.set_title(f'(a) {len(v)} glaciers (loss > {100 * MIN_LOSS:.0f}% of their 1850 volume)',
             loc='left', fontsize=10.5)
ax.legend(fontsize=8.5, frameon=False, loc='upper left')
ax.grid(alpha=0.3)
for ax, col, xl, logx, lab in [(axs[0, 1], 'rgi_area_km2', 'RGI area (km$^2$)', True, 'b'),
                               (axs[1, 0], 'slope_deg', 'mean flowline slope (°)', False, 'c'),
                               (axs[1, 1], 'dem_med_elev', 'median elevation (m)', False, 'd')]:
    x = v[col]
    ax.scatter(x, 100 * v.share.clip(0, 149), s=4, alpha=0.3, color='#c0392b', lw=0)
    q = pd.qcut(np.log(x) if logx else x, 12)
    for scol, c in [('share', '#c0392b'), ('share_rt', '#7d3c98')]:
        b = pd.DataFrame({'x': x, 'f': 100 * v[scol]}).groupby(q, observed=True)
        ax.plot(b.x.median(), b.f.median(), 'o-', color=c, lw=2, ms=4,
                label=f'median per bin ({"model" if scol == "share" else "Reinthaler-emul."})')
        if scol == 'share':
            ax.fill_between(b.x.median(), b.f.quantile(QLO), b.f.quantile(QHI), color=c,
                            alpha=0.15, lw=0, label='16–84% per bin (model)')
    if logx:
        ax.set_xscale('log')
    ax.axhline(100, color='0.3', ls='--', lw=1)
    ax.set_ylim(0, 150)
    ax.set_xlabel(xl)
    ax.set_ylabel('anthropogenic share (%)')
    rr = v.share.corr(np.log(x) if logx else x, method='spearman')
    ax.set_title(f'({lab}) vs {xl.split(" (")[0]}: Spearman r = {rr:.2f}', loc='left', fontsize=10.5)
    ax.legend(fontsize=8, frameon=False, loc='upper right')
    ax.grid(alpha=0.3)
fig.suptitle(f'Per-glacier anthropogenic share of the volume loss 1850–{REF_YEAR}, HIST ens{STATE} '
             f'vs its 197 natural climates', y=0.995)
fig.tight_layout()
fig.savefig(f'{FIGS}/attr_share_{TAG}.png', dpi=150, bbox_inches='tight')
plt.close(fig)

# --- figure 2: from when is the loss 100% anthropogenic?
fig, axs = plt.subplots(2, 2, figsize=(13, 9.5))
ax = axs[0, 0]
yy = np.arange(1850, REF_YEAR + 1)
nat_q = r['nat'].quantile([QLO, 0.5, QHI], 'member')
for (rid, nm), c, off in zip(EXAMPLES.items(), ['#1b4f72', '#117a65'], [(6, -16), (8, 10)]):
    if rid not in ids:
        continue
    n0 = float(v0.sel(rgi_id=rid))
    qq = (nat_q.sel(rgi_id=rid) / n0).rolling(time=Y100_SMOOTH, center=True, min_periods=1).mean()
    ax.fill_between(yy, qq.sel(quantile=QLO), qq.sel(quantile=QHI), color=c, alpha=0.15, lw=0)
    ax.plot(yy, qq.sel(quantile=0.5), color=c, lw=2, label=f'{nm}: natural median, 16–84%')
    ax.plot(yy, hist.sel(rgi_id=rid) / n0, color=c, lw=2, ls='--', label=f'{nm}: historical')
    y1 = int(g.loc[rid, 'y100'])
    ax.plot(y1, float(qq.sel(quantile=0.5, time=y1)), 'o', color=c, ms=8, mec='k', zorder=5)
    ax.axhline(float(qq.sel(quantile=0.5, time=REF_YEAR)), color=c, lw=0.8, ls=':')
    ax.annotate(f'Y100 = {y1}', (y1, float(qq.sel(quantile=0.5, time=y1))), xytext=off,
                textcoords='offset points', fontsize=9, color=c)
ax.set_xlim(1850, REF_YEAR)
ax.set_ylabel('volume / 1850 volume')
ax.set_title(f'(a) Y100: the natural median ({Y100_SMOOTH}-yr mean) reaches its present level\n'
             '(dotted): after that, all the historical loss is anthropogenic', loc='left', fontsize=10.5)
ax.legend(fontsize=8, frameon=False, loc='lower left')
ax.grid(alpha=0.3)
ax = axs[0, 1]
bins = np.arange(1850, REF_YEAR + 6, 5)
ax.hist(g.y100, bins=bins, color='#2e86c1', alpha=0.8, edgecolor='white')
ax2 = ax.twinx()
h, _ = np.histogram(g.y100, bins=bins, weights=w[g.index])
ax2.step(bins[:-1], 100 * h / w.sum(), where='post', color='k', lw=1.5)
ax2.set_ylabel('% of RGI area (black)')
ax.axvline(reg_y100, color='#c0392b', lw=2)
ax.text(reg_y100 + 1, ax.get_ylim()[1] * 0.95, f'regional: {reg_y100}', color='#c0392b', fontsize=9, va='top')
ax.set_xlabel(f'Y100 (first year with natural median ≤ its {REF_YEAR} level)')
ax.set_ylabel('number of glaciers')
ax.set_title(f'(b) Distribution ({len(g)} glaciers)', loc='left', fontsize=10.5)
ax.grid(alpha=0.3)
for ax, col, xl, logx, lab in [(axs[1, 0], 'rgi_area_km2', 'RGI area (km$^2$)', True, 'c'),
                               (axs[1, 1], 'slope_deg', 'mean flowline slope (°)', False, 'd')]:
    x = g[col]
    ax.scatter(x, g.y100, s=4, alpha=0.3, color='#2e86c1', lw=0)
    q = pd.qcut(np.log(x) if logx else x, 12)
    b = pd.DataFrame({'x': x, 'y': g.y100}).groupby(q, observed=True)
    ax.plot(b.x.median(), b.y.median(), 'ko-', lw=2, ms=4, label='median per bin')
    ax.fill_between(b.x.median(), b.y.quantile(QLO), b.y.quantile(QHI), color='k', alpha=0.1, lw=0,
                    label='16–84% per bin')
    if logx:
        ax.set_xscale('log')
    ax.axhline(reg_y100, color='#c0392b', lw=1.2)
    ax.set_xlabel(xl)
    ax.set_ylabel('Y100')
    rr = g.y100.corr(np.log(x) if logx else x, method='spearman')
    ax.set_title(f'({lab}) vs {xl.split(" (")[0]}: Spearman r = {rr:.2f}', loc='left', fontsize=10.5)
    ax.legend(fontsize=8, frameon=False, loc='lower right')
    ax.grid(alpha=0.3)
fig.suptitle(f'From when is all the loss anthropogenic? HIST ens{STATE}, natural runs held after '
             f'their end, up to {REF_YEAR}', y=0.995)
fig.tight_layout()
fig.savefig(f'{FIGS}/attr_y100_{TAG}.png', dpi=150, bbox_inches='tight')
plt.close(fig)

# --- figure 3: does the 1850 state matter at the glacier scale?
fig, axs = plt.subplots(1, 2, figsize=(12, 5))
ax = axs[0]
ax.scatter(a_med, a2, s=5, alpha=0.4, lw=0)
lim = [min(a_med.min(), a2.min()), max(a_med.max(), a2.max())]
ax.plot(lim, lim, 'k-', lw=0.8)
ax.set_xscale('symlog', linthresh=1e-3)
ax.set_yscale('symlog', linthresh=1e-3)
ax.set_xlabel(f'anthropogenic loss {REF_YEAR}, ens{STATE} (km$^3$)')
ax.set_ylabel(f'anthropogenic loss {REF_YEAR}, ens{STATE2} (km$^3$)')
ax.set_title(f'(a) Anthropogenic loss per glacier: r = {a_med.corr(a2):.3f}', loc='left', fontsize=10.5)
ax.grid(alpha=0.3)
ax = axs[1]
ax.scatter(100 * g.share[ok].clip(-49, 199), 100 * g.share_state2[ok].clip(-49, 199), s=5, alpha=0.4, lw=0)
ax.plot([-50, 200], [-50, 200], 'k-', lw=0.8)
ax.set_xlabel(f'share ens{STATE} (%)')
ax.set_ylabel(f'share ens{STATE2} (%)')
ax.set_title(f'(b) Share: median {100 * g.share[ok].median():.0f}% vs '
             f'{100 * g.share_state2[ok].median():.0f}% (larger LIA state, larger total loss)',
             loc='left', fontsize=10.5)
ax.grid(alpha=0.3)
fig.tight_layout()
fig.savefig(f'{FIGS}/attr_states_{TAG}.png', dpi=150, bbox_inches='tight')
plt.close(fig)
print('figures in', FIGS)

# Round 7 copy of round6/glaciers/detection.py (2026-11-02): perm_a5v10, v8 gdirs, default state ens118
# (largest 1850 volume, as ens178 in round 6), check state ens083 (median).
"""Per-glacier detection, round 6 conditional set-up (one 1850 state, default
ens010): for every glacier, its HIST run against its 197 natural runs from
the same 1850 glaciers. Same SNR as the regional figures:
  SNR(t) = (natural median - HIST) / natural std of the W-yr trailing means
  ending at t (volume, area, length: > 0 = less ice than natural).
The 1820-1850 baseline is shared by HIST and all natural runs, so it is not
needed. Windows ending before 1864 include the shared pre-1850 history.
Glaciers whose natural std is 0 (e.g. gone in all runs) get NaN.

Outputs (figs/):
  glaciers_detection_<NAME>_state<S>_w<W>.csv   per glacier: attributes,
      SNR in 1900/1950/1975/2000/2021, detection year per variable and level
  det_hist_2021_*.png    histograms of the 2021 SNR (vol / area / length)
  det_time_*.png         % of glaciers and of RGI area above each level, every year,
                         one panel per variable (_from1940: from 1940)
  det_time_vars_*.png    the same, one panel per level, the three variables together
  det_toe_*.png          detection year (SNR > 2 for good): distribution,
                         vs glacier area and slope, map
"""
import numpy as np
import pandas as pd
import xarray as xr
import matplotlib.pyplot as plt

from common import (NAME, STATE, WINDOW, T_END, FIGS, THRESH, VARS, load_cube,
                    attributes, toe)

TAG = f'{NAME}_state{STATE}_w{WINDOW}'
SNAPS = [1900, 1950, 1975, 2000, T_END]
cube = load_cube()
ids = cube.rgi_id.values
att = attributes(ids)
yrs = np.arange(1851, T_END + 1)


def snr_of(v):
    hist = cube[f'hist_{v}'].sel(time=slice(None, T_END))
    pre = hist.sel(time=slice(None, 1849))
    nat = xr.concat([pre.expand_dims(member=cube.member.values),
                     cube[f'nat_{v}'].sel(time=slice(1850, T_END))], dim='time')
    rn = nat.rolling(time=WINDOW, min_periods=WINDOW).mean().sel(time=yrs)
    rh = hist.rolling(time=WINDOW, min_periods=WINDOW).mean().sel(time=yrs)
    med, sd = rn.median('member'), rn.std('member', ddof=1)
    return ((med - rh) / sd).where(sd > 0), nat, hist


res, snr = {}, {}
for name, v in VARS.items():
    s, nat, hist = snr_of(v)
    snr[name] = s
    if name == 'volume':     # check against the regional CSV
        reg = pd.read_csv(f'{FIGS}/../../perm/filtered/{NAME}/volume_km3_perm_reg11.csv', index_col=0)
        d = abs(hist.sel(time=2000).sum().item() - reg.loc[2000, f'state{STATE}_hist'])
        print(f'check: regional HIST volume 2000 from the cube vs CSV: |diff| {d:.4f} km3')
    for y in SNAPS:
        res[f'{name}_snr_{y}'] = s.sel(time=y).to_series()
    for th, lab, _ in THRESH:
        res[f'{name}_toe_{th:g}'] = toe(s, th)
glac = pd.concat([att, pd.DataFrame(res)], axis=1)
glac.index.name = 'rgi_id'
glac.to_csv(f'{FIGS}/glaciers_detection_{TAG}.csv')
w = glac.rgi_area_km2

# --- summary table
rows = []
for name in VARS:
    s = glac[f'{name}_snr_{T_END}']
    ok = s.notnull()
    r = dict(var=name, n_glaciers=int(ok.sum()), median_snr_2021=s.median())
    for th, lab, _ in THRESH:
        t = glac[f'{name}_toe_{th:g}']
        r[f'% glaciers > {th:g} (2021)'] = 100 * (s[ok] > th).mean()
        r[f'% area > {th:g} (2021)'] = 100 * w[ok & (s > th)].sum() / w[ok].sum()
        r[f'median ToE {th:g}'] = t.median()
        # area-weighted median detection year
        tt = t.dropna().sort_values()
        cw = w[tt.index].cumsum() / w[tt.index].sum()
        r[f'area-w. median ToE {th:g}'] = tt[cw >= 0.5].iloc[0] if len(tt) else np.nan
        r[f'% glaciers never {th:g}'] = 100 * (t[ok].isnull()).mean()
    rows.append(r)
summ = pd.DataFrame(rows).set_index('var').T
with pd.option_context('display.width', 200, 'display.precision', 1):
    print(summ)
summ.to_csv(f'{FIGS}/det_summary_{TAG}.csv')

# --- figure 1: histograms of the 2021 SNR
fig, axes = plt.subplots(1, 3, figsize=(17, 5))
for ax, name, c in zip(axes, VARS, ['steelblue', 'coral', 'seagreen']):
    s = glac[f'{name}_snr_{T_END}'].dropna()
    ax.hist(s.clip(-2, 10), bins=np.linspace(-2, 10, 97), color=c, alpha=0.8,
            edgecolor='white', lw=0.4)
    for th, lab, lc in THRESH:
        ax.axvline(th, color=lc, ls='--', lw=1.8,
                   label=f'{lab} ({th:g}): {100 * (s > th).mean():.0f}% of glaciers, '
                         f'{100 * w[s.index][s > th].sum() / w[s.index].sum():.0f}% of area')
    ax.axvline(s.median(), color='purple', lw=2, label=f'median {s.median():.2f}')
    ax.set_title(f'{name}', fontsize=13, fontweight='bold')
    ax.set_xlabel('SNR (clipped to [−2, 10])')
    ax.legend(fontsize=8.5, frameon=False, loc='upper right')
    ax.grid(alpha=0.3)
axes[0].set_ylabel('number of glaciers')
fig.suptitle(f'Per-glacier SNR, {T_END - WINDOW + 1}–{T_END} mean: HIST ens{STATE} vs its 197 '
             f'natural climates from the same 1850 glaciers ({len(s)} glaciers)', fontsize=12)
fig.savefig(f'{FIGS}/det_hist_2021_{TAG}.png', dpi=150, bbox_inches='tight')
plt.close(fig)

# --- figure 2: % of glaciers / area above the levels, every year
# full period and from 1940; (a) one panel per variable, (b) one panel per
# level with the three variables together
wa = xr.DataArray(w.values, dims='rgi_id', coords={'rgi_id': ids})
pct = {}
for name in VARS:
    s = snr[name]
    ok = s.notnull()
    for th, _, _ in THRESH:
        pct[(name, th)] = (100 * ((s > th) & ok).sum('rgi_id') / ok.sum('rgi_id'),
                           100 * (wa * ((s > th) & ok)).sum('rgi_id') / (wa * ok).sum('rgi_id'))
VAR_C = {'volume': '#c0392b', 'area': '#641e16', 'length': '#1f618d'}
for x0, suf in [(yrs[0], ''), (1940, '_from1940')]:
    fig, axes = plt.subplots(1, 3, figsize=(17, 4.5), sharey=True)
    for ax, name in zip(axes, VARS):
        for th, lab, lc in THRESH:
            pg, pa = pct[(name, th)]
            ax.plot(yrs, pg, color=lc, lw=2, label=f'{lab} ({th:g})')
            ax.plot(yrs, pa, color=lc, lw=1.3, ls=':')
        ax.set_title(name, fontweight='bold')
        ax.set_xlim(x0, yrs[-1])
        ax.set_ylim(0, 100)
        ax.set_xlabel(f'Year (end of the {WINDOW}-yr window)')
        ax.grid(alpha=0.3)
    axes[0].set_ylabel('% of glaciers (solid) / of RGI area (dotted)')
    axes[0].legend(fontsize=9, frameon=False, loc='upper left')
    fig.suptitle(f'Share of glaciers with SNR above each level, HIST ens{STATE} (conditional)', y=1.01)
    fig.savefig(f'{FIGS}/det_time_{TAG}{suf}.png', dpi=150, bbox_inches='tight')
    plt.close(fig)

    fig, axes = plt.subplots(1, 4, figsize=(19, 4.5), sharey=True)
    for ax, (th, lab, lc) in zip(axes, THRESH):
        for name in VARS:
            pg, pa = pct[(name, th)]
            ax.plot(yrs, pg, color=VAR_C[name], lw=2, label=name)
            ax.plot(yrs, pa, color=VAR_C[name], lw=1.3, ls=':')
        ax.set_title(f'{lab} (SNR > {th:g})', color=lc, fontweight='bold')
        ax.set_xlim(x0, yrs[-1])
        ax.set_ylim(0, 100)
        ax.set_xlabel(f'Year (end of the {WINDOW}-yr window)')
        ax.grid(alpha=0.3)
    axes[0].set_ylabel('% of glaciers (solid) / of RGI area (dotted)')
    axes[1].legend(fontsize=9, frameon=False, loc='upper left')     # empty corner
    fig.suptitle(f'Share of glaciers with SNR above each level, HIST ens{STATE} (conditional): '
                 f'volume, area and length', y=1.01)
    fig.savefig(f'{FIGS}/det_time_vars_{TAG}{suf}.png', dpi=150, bbox_inches='tight')
    plt.close(fig)

# --- figure 3: detection year (volume, SNR > 2 for good)
t = glac['volume_toe_2']
fig, axs = plt.subplots(2, 2, figsize=(13, 9.5))
ax = axs[0, 0]
bins = np.arange(1850, T_END + 6, 5)
ax.hist(t.dropna(), bins=bins, color='#c0392b', alpha=0.8, edgecolor='white', label='glaciers')
ax2 = ax.twinx()
h, _ = np.histogram(t.dropna(), bins=bins, weights=w[t.dropna().index])
ax2.step(bins[:-1], 100 * h / w[glac.volume_snr_2021.notnull()].sum(), where='post',
         color='k', lw=1.5, label='% of RGI area')
ax2.set_ylabel('% of RGI area (black)')
ax.set_xlabel('Detection year (volume SNR > 2 for good)')
ax.set_ylabel('number of glaciers')
ax.set_title(f'(a) Detection year: {100 * t.isnull().mean():.0f}% of the glaciers not detected '
             f'by {T_END}', loc='left', fontsize=10.5)
ax.grid(alpha=0.3)
for ax, col, xl, logx in [(axs[0, 1], 'rgi_area_km2', 'RGI area (km$^2$)', True),
                          (axs[1, 0], 'slope_deg', 'mean flowline slope (°)', False)]:
    x = glac[col]
    tt = t.fillna(T_END + 8)            # not detected: on top
    ax.scatter(x, tt, s=5, alpha=0.35, color='#c0392b', lw=0)
    q = pd.qcut(np.log(x) if logx else x, 12)
    med = pd.DataFrame({'x': x, 't': tt}).groupby(q, observed=True).median()
    ax.plot(med.x, med.t, 'ko-', lw=2, ms=5, label='median per bin (12 bins)')
    if logx:
        ax.set_xscale('log')
    ax.axhline(T_END + 4, color='0.5', lw=0.8)
    ax.text(0.01, (T_END + 8 - 1850) / (T_END + 12 - 1850), 'not detected', transform=ax.transAxes,
            fontsize=8, color='0.4', va='center')
    ax.set_ylim(1850, T_END + 12)
    ax.set_xlabel(xl)
    ax.set_ylabel('detection year')
    ax.legend(loc='lower right', fontsize=8.5, frameon=False)
    ax.grid(alpha=0.3)
    r = pd.Series(t).corr(np.log(x) if logx else x, method='spearman')
    ax.set_title(f'({"b" if logx else "c"}) vs {xl.split(" (")[0]}: Spearman r = {r:.2f} '
                 f'(detected glaciers)', loc='left', fontsize=10.5)
ax = axs[1, 1]
sc = ax.scatter(glac.cenlon, glac.cenlat, c=t.fillna(T_END + 8), s=4 + 3 * np.sqrt(w),
                cmap='viridis_r', vmin=1950, vmax=T_END + 8, lw=0)
plt.colorbar(sc, ax=ax, label=f'detection year (> {T_END}: not detected)')
ax.set_title('(d) Map', loc='left', fontsize=10.5)
ax.set_xlabel('lon')
ax.set_ylabel('lat')
fig.suptitle(f'Per-glacier detection of the volume loss, HIST ens{STATE} vs its 197 natural '
             f'climates ({WINDOW}-yr means)', y=0.99)
fig.tight_layout()
fig.savefig(f'{FIGS}/det_toe_{TAG}.png', dpi=150, bbox_inches='tight')
plt.close(fig)
print('figures in', FIGS)

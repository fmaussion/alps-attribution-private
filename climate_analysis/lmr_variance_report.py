"""Low-frequency spread of the forcing ensemble vs LMR's own uncertainty (report for Mira /
Gerard, 2026-11-04; doc "LMR ensemble variance and the Alpine LIA").

Across-member standard deviation of n-yr means, n = 1, 11, 31, 51, 101, median over
non-overlapping-start windows, for:
- members: the 197 newnat NAT members (== HIST strands before 1850), JJAS, Alps
  glacier-weighted (series/nat_jjas_glacw_newnat_r7.csv), 1500-1849;
- LMR v2.1: the 20 MC runs (ensemble means), annual, Alps glacier-weighted
  (series/lmr_v2.1_annual_mcruns.csv), 1500-1849;
- LMR Seasonal members: the posterior members over the Alps (glacier-weighted JJA, from
  lmr_seas_members_alps.py; as many as downloaded so far, up to 800), 1500-1849. (The
  global-mean GMT ensemble, GMT_ens.nc, was used in a first version: same white shape.)
- GCM NAT: the same 197 NAT members after the blend, 1901-2000 (one 100-yr window).
Plus the across-member spread of 31- and 32-yr running means through time, 1750-1950 (the
1850-1900 blend).

    $LOCAL_PY lmr_variance_report.py
-> series/lmr_variance_by_window.csv, series/lmr_variance_blend.csv,
   figs/lmr_variance_by_window.png, figs/lmr_variance_blend.png
"""
import os

import numpy as np
import pandas as pd
import xarray as xr
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

HERE = os.path.dirname(os.path.abspath(__file__))
NS = [1, 11, 31, 51, 101]
PRE = (1500, 1849)


def spread_by_window(df, a, b, ns=NS):
    """Median over window positions of the across-member std of n-yr means."""
    d = df.loc[a:b]
    out = {}
    for n in ns:
        if n > len(d):
            out[n] = np.nan
            continue
        m = d.rolling(n).mean().iloc[n - 1::max(1, n // 2)]   # half-overlapping windows
        out[n] = float(m.std(axis=1).median())
    return pd.Series(out)


def main():
    nat = pd.read_csv(f'{HERE}/series/nat_jjas_glacw_newnat_r7.csv', index_col=0)
    nat.index = nat.index.astype(int)
    nat = nat.drop(columns=['hist'], errors='ignore')
    mc = pd.read_csv(f'{HERE}/series/lmr_v2.1_annual_mcruns.csv', index_col=0)
    lj = pd.read_csv(f'{HERE}/series/lmr_seas_members_alps_jja.csv', index_col=0)
    lj.index = lj.index.astype(int)
    rows = {
        'members (Alps JJAS, 197)': spread_by_window(nat, *PRE),
        'LMR v2.1 MC runs (Alps annual, 20)': spread_by_window(mc, *PRE),
        f'LMR Seasonal members (Alps JJA, {lj.shape[1]})': spread_by_window(lj, *PRE),
        'GCM NAT after the blend (Alps JJAS, 1901-2000)':
            spread_by_window(nat.loc[1901:2000].dropna(axis=1), 1901, 2000,
                             ns=[1, 11, 31, 51, 100]).rename({100: 101}),
    }
    t = pd.DataFrame(rows).T
    t['ratio_101_11'] = t[101] / t[11]
    t['white_noise_ratio'] = np.sqrt(11 / 101)
    t.to_csv(f'{HERE}/series/lmr_variance_by_window.csv')

    # blend: across-member std of running means through time
    bl = pd.DataFrame({f'std_{w}yr': nat.rolling(w, center=True).mean().std(axis=1)
                       for w in [31, 32]}).loc[1750:1950]
    bl.to_csv(f'{HERE}/series/lmr_variance_blend.csv')

    # figures
    fig, ax = plt.subplots(figsize=(7.5, 4.5))
    for (name, r), c, m in zip(t[NS].iterrows(),
                               ['#2a78d6', '#eb6834', '#1baf7a', '#8a5cc2'],
                               ['o', 's', '^', 'D']):
        ax.plot(NS, r.values, marker=m, color=c, label=name,
                ls='--' if 'annual, 800' in name else '-')
    w0 = t.loc['members (Alps JJAS, 197)', 11]
    ax.plot(NS[1:], w0 * np.sqrt(11 / np.array(NS[1:])), color='0.6', lw=0.8, ls=':',
            label='white noise (1/√n from the members at 11 yr)')
    ax.set_xscale('log')
    ax.set_xticks(NS, [str(n) for n in NS])
    ax.set_xlabel('averaging window (years)')
    ax.set_ylabel('spread across members (K, 1σ)')
    ax.set_title('Spread of n-yr means across ensemble members, 1500–1849', loc='left')
    ax.legend(frameon=False, fontsize=7.5)
    ax.grid(alpha=0.3)
    fig.tight_layout()
    fig.savefig(f'{HERE}/figs/lmr_variance_by_window.png', dpi=150)
    plt.close(fig)

    fig, ax = plt.subplots(figsize=(7.5, 3.8))
    ax.plot(bl.index, bl.std_32yr, color='k')
    for y in (1850, 1900):
        ax.axvline(y, color='0.5', ls=':')
    ax.set_ylim(bottom=0)
    ax.set_ylabel('K (1σ)')
    ax.set_title('Across-member spread of 32-yr running means (Alps JJAS, NAT members)',
                 loc='left', fontsize=10)
    ax.grid(alpha=0.3)
    fig.tight_layout()
    fig.savefig(f'{HERE}/figs/lmr_variance_blend.png', dpi=150)
    plt.close(fig)

    pd.set_option('display.width', 200)
    print(t.round(3))
    print('blend, 32-yr std: 1800-1849 median %.3f, min %.3f at %d, 1901-1950 median %.3f' % (
        bl.std_32yr.loc[1800:1834].median(), bl.std_32yr.loc[1840:1900].min(),
        bl.std_32yr.loc[1840:1900].idxmin(), bl.std_32yr.loc[1916:1950].median()))


if __name__ == '__main__':
    main()

"""Alpine glacier length records (Leclercq et al. 2014, OGGM sample data)
that start before 1850, on one plot.

Each record's dL has its own arbitrary zero. Here every record is shifted so
that 0 = its maximum length over REF_WIN (the "1850" LIA maximum): a positive
value before 1840 means the glacier was longer than at its 1850s maximum.

Outputs (next to this script):
- leclercq_alps_pre1850.csv           all data points, raw and shifted
- leclercq_alps_pre1850_summary.csv   per glacier: max in earlier windows
- figs/leclercq_alps_pre1850.png      (a) all records, (b) per-glacier summary
- figs/leclercq_alps_pre1850_multiples.png   one panel per glacier
"""
import os
import netCDF4 as nc
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from oggm.utils import get_demo_file

HERE = os.path.dirname(os.path.abspath(__file__))
FIGS = os.path.join(HERE, 'figs')
os.makedirs(FIGS, exist_ok=True)

REF_WIN = (1840, 1875)   # the "1850" maximum (Forni 1863, Unteraar 1871)
# Earlier windows for the summary
WINDOWS = {'1590–1660': (1590, 1660), '1760–1800': (1760, 1800),
           '1810–1835': (1810, 1835)}

# Sub-regions (by longitude / massif)
REGION = {}
for n in ['Argentiere', 'Bossons', 'Mer de Glace', 'Pre de Bard']:
    REGION[n] = 'Mont Blanc'
for n in ['Ob Grindelwald', 'U Grindelwald', 'Rhone', 'Unteraar',
          'Rosenlaui', 'Gries']:
    REGION[n] = 'Central (Swiss)'
for n in ['Gepatsch', 'Hintereis', 'Rotmoos', 'Pasterze', 'Oedenwinkel',
          'Wurten', 'Forni']:
    REGION[n] = 'Eastern'
COLORS = {'Mont Blanc': '#2a78d6', 'Central (Swiss)': '#eb6834',
          'Eastern': '#1baf7a'}
MARKERS = ['o', 's', '^', 'D', 'v', 'P', 'X']
INK, INK2, GRID = '#0b0b0b', '#52514e', '#e4e3df'


def read_records():
    f_nc = get_demo_file('Glacier_Lengths_Leclercq.nc')
    links = pd.read_csv(get_demo_file('rgi_leclercq_links_2014_RGIV6.csv'))
    links = links.set_index('LID')
    d = nc.Dataset(f_nc)
    # Group k holds the record whose LID is index[k-1] (as in OGGM's
    # GlacierDirectory.get_ref_length_data). The group's own 'index'
    # attribute is just k, not the LID.
    lids = d.variables['index'][:]
    out = []
    for k, g in d.groups.items():
        lid = int(lids[int(k) - 1])
        if lid not in links.index:
            continue
        rgi = links.loc[lid, 'RGI_ID']
        if not rgi.startswith('RGI60-11'):
            continue
        y = np.asarray(g.variables['years'][:])
        if y.min() >= 1850:
            continue
        df = pd.DataFrame({'year': y,
                           'dL': np.asarray(g.variables['dL'][:], float),
                           'source_cat': np.asarray(g.variables['source_cat'][:])})
        df['name'] = g.glacier_name
        df['rgi_id'] = rgi
        df['lon'] = links.loc[lid, 'LON']
        df['lat'] = links.loc[lid, 'LAT']
        out.append(df)
    d.close()
    df = pd.concat(out, ignore_index=True)
    df['region'] = df['name'].map(REGION)
    assert df['region'].notna().all(), df.loc[df.region.isna(), 'name'].unique()
    ref = (df[df.year.between(*REF_WIN)].groupby('name').dL.max()
           .rename('dL_ref'))
    df = df.join(ref, on='name')
    df['dL_rel'] = df['dL'] - df['dL_ref']
    return df


def summarise(df):
    rows = []
    for name, g in df.groupby('name', sort=False):
        r = {'name': name, 'region': g.region.iloc[0],
             'rgi_id': g.rgi_id.iloc[0], 'first_year': g.year.min(),
             'n_pre1840': int((g.year < REF_WIN[0]).sum()),
             'ref_year': int(g.loc[g.year.between(*REF_WIN)]
                             .sort_values('dL').year.iloc[-1])}
        for w, (a, b) in WINDOWS.items():
            s = g[g.year.between(a, b)]
            r[f'max_{w}'] = s.dL_rel.max() if len(s) else np.nan
            r[f'n_{w}'] = len(s)
        pre = g[g.year < REF_WIN[0]]
        r['max_pre1840'] = pre.dL_rel.max() if len(pre) else np.nan
        r['year_max_pre1840'] = (int(pre.sort_values('dL_rel').year.iloc[-1])
                                 if len(pre) else np.nan)
        rows.append(r)
    return pd.DataFrame(rows)


MIN_PRE = 5  # "significant" pre-1850 data: at least this many observations


def crossings(df):
    """When does each glacier get shorter than its shortest pre-1850 length?

    min_pre1850: the shortest observed length before 1850 (all data), and
    min_1600_1849 the same from 1600 on (leaves out the pre-LIA 16th c.).
    first_below: first observation >= 1850 below that length.
    stays_below: first observation from which all later ones stay below.
    """
    rows = []
    for name, g in df.groupby('name', sort=False):
        g = g.sort_values('year')
        pre, post = g[g.year < 1850], g[g.year >= 1850]
        r = {'name': name, 'region': g.region.iloc[0],
             'n_pre1850': len(pre), 'last_year': int(g.year.max())}
        for key, sel in [('pre1850', pre),
                         ('1600_1849', pre[pre.year >= 1600])]:
            if len(sel) == 0:
                r[f'min_{key}_rel'] = r[f'year_min_{key}'] = np.nan
                r[f'first_below_{key}'] = r[f'stays_below_{key}'] = np.nan
                continue
            i = sel.dL_rel.idxmin()
            vmin = sel.loc[i, 'dL_rel']
            r[f'min_{key}_rel'] = vmin
            r[f'year_min_{key}'] = int(sel.loc[i, 'year'])
            below = (post.dL_rel < vmin).values
            yrs = post.year.values
            r[f'first_below_{key}'] = yrs[below][0] if below.any() else np.nan
            # stays below: first index after the last obs that is not below
            if below.any() and below[-1]:
                not_below = np.where(~below)[0]
                j = not_below[-1] + 1 if len(not_below) else 0
                r[f'stays_below_{key}'] = yrs[j]
            else:
                r[f'stays_below_{key}'] = np.nan
        rows.append(r)
    out = pd.DataFrame(rows)
    # short names used in the figure
    out['min_pre1850_rel'] = out['min_pre1850_rel']
    out['first_below'] = out['first_below_pre1850']
    return out


def style(ax):
    ax.grid(axis='y', color=GRID, lw=0.8)
    ax.set_axisbelow(True)
    for s in ['top', 'right']:
        ax.spines[s].set_visible(False)
    for s in ['left', 'bottom']:
        ax.spines[s].set_color(INK2)
    ax.tick_params(colors=INK2, labelsize=9)


def main():
    df = read_records()
    df.to_csv(os.path.join(HERE, 'leclercq_alps_pre1850.csv'), index=False)
    summ = summarise(df)
    summ.to_csv(os.path.join(HERE, 'leclercq_alps_pre1850_summary.csv'),
                index=False)

    order = (summ.sort_values(['region', 'first_year'])['name'].tolist())

    # ---- Figure 1: (a) all records, (b) summary --------------------------
    fig, (ax, bx) = plt.subplots(
        1, 2, figsize=(15, 7), gridspec_kw={'width_ratios': [2.1, 1]})
    ax.axvspan(*REF_WIN, color='#f0efec', zorder=0)
    ax.axhline(0, color=INK2, lw=1, zorder=1)
    i_reg = {r: 0 for r in COLORS}
    for name in order:
        g = df[df.name == name].sort_values('year')
        reg = g.region.iloc[0]
        m = MARKERS[i_reg[reg] % len(MARKERS)]
        i_reg[reg] += 1
        g = g[g.year <= 1950]
        ax.plot(g.year, g.dL_rel, color=COLORS[reg], lw=1.3, alpha=0.85,
                marker=m, ms=4.5, mec='white', mew=0.6,
                label=f'{name} ({g.year.min()})')
    ax.set_xlim(1525, 1950)
    ax.set_ylim(-2600, 1300)
    ax.set_xlabel('Year', color=INK)
    ax.set_ylabel(f'Length relative to the {REF_WIN[0]}–{REF_WIN[1]} '
                  'maximum (m)', color=INK)
    ax.text(np.mean(REF_WIN), 1230, '"1850"\nmax', ha='center', va='top',
            fontsize=8.5, color=INK2)
    ax.set_title('(a) Alpine length records starting before 1850 '
                 f'(n={len(order)}, Leclercq et al. 2014)',
                 loc='left', fontsize=11, color=INK)
    style(ax)
    ax.legend(ncol=3, fontsize=7.5, frameon=False, loc='lower left',
              title='colour: Mont Blanc (blue), Central Swiss (orange), '
                    'Eastern (green)', title_fontsize=8)

    # (b) per glacier: max extent in earlier windows, relative to 1850s max
    wcol = {'1590–1660': '#6250d6', '1760–1800': '#eda100',
            '1810–1835': '#e34948'}
    ypos = np.arange(len(order))[::-1]
    bx.axvline(0, color=INK2, lw=1)
    for yi, name in zip(ypos, order):
        r = summ.set_index('name').loc[name]
        bx.axhline(yi, color=GRID, lw=0.6, zorder=0)
        for j, w in enumerate(WINDOWS):
            v = r[f'max_{w}']
            if np.isfinite(v):
                bx.plot(v, yi + (j - 1) * 0.22, 'o', color=wcol[w], ms=7,
                        mec='white', mew=0.8,
                        )
    # legend with all windows regardless of the first row's coverage
    for w in WINDOWS:
        bx.plot([], [], 'o', color=wcol[w], ms=7, label=f'max in {w}')
    h, l = bx.get_legend_handles_labels()
    keep = [i for i, t in enumerate(l) if t.startswith('max in')]
    bx.legend([h[i] for i in keep], [l[i] for i in keep], fontsize=8,
              frameon=False, loc='lower left')
    bx.set_yticks(ypos)
    bx.set_yticklabels(order, fontsize=9)
    for t, name in zip(bx.get_yticklabels(), order):
        t.set_color(COLORS[REGION[name]])
    bx.set_xlabel('Max length in window minus "1850" max (m)', color=INK)
    bx.set_title('(b) Earlier maxima vs the "1850" maximum\n'
                 '> 0: longer than in 1850', loc='left', fontsize=11,
                 color=INK)
    bx.set_xlim(-1400, 900)
    style(bx)
    bx.grid(False)
    fig.tight_layout()
    fig.savefig(os.path.join(FIGS, 'leclercq_alps_pre1850.png'), dpi=150)
    plt.close(fig)

    # ---- Retreat beyond the shortest pre-1850 length ----------------------
    cross = crossings(df).set_index('name')
    cross.to_csv(os.path.join(HERE, 'leclercq_alps_pre1850_crossing.csv'))

    # ---- Figure 2: small multiples ---------------------------------------
    fig, axs = plt.subplots(3, 6, figsize=(20, 9.5), sharex=True)
    for a, name in zip(axs.flat, order):
        g = df[df.name == name].sort_values('year')
        reg = g.region.iloc[0]
        c = cross.loc[name]
        a.axvspan(*REF_WIN, color='#f0efec', zorder=0)
        a.axhline(0, color=INK2, lw=0.8)
        a.plot(g.year, g.dL_rel, color=COLORS[reg], lw=1.3, marker='o',
               ms=3.5, mec='white', mew=0.4)
        if c.n_pre1850 >= MIN_PRE:
            a.axhline(c.min_pre1850_rel, color=INK, lw=0.9, ls='--')
            if np.isfinite(c.first_below):
                a.axvline(c.first_below, color=INK, lw=0.9, ls=':')
                a.text(c.first_below, 1, f' {int(c.first_below)}',
                       transform=a.get_xaxis_transform(), fontsize=8.5,
                       color=INK, va='top')
        a.set_title(f'{name}  ({g.rgi_id.iloc[0][-8:]}, '
                    f'n<1850={int(c.n_pre1850)})', fontsize=9.5,
                    color=INK, loc='left')
        a.set_xlim(1525, 2015)
        style(a)
    for a in axs.flat[len(order):]:
        a.set_visible(False)
    for a in axs[:, 0]:
        a.set_ylabel('m vs "1850" max', fontsize=9, color=INK)
    leg = [plt.Line2D([], [], color=COLORS[r], lw=2, label=r) for r in COLORS]
    leg += [plt.Line2D([], [], color=INK, lw=0.9, ls='--',
                       label=f'shortest pre-1850 length (n<1850 ≥ {MIN_PRE})'),
            plt.Line2D([], [], color=INK, lw=0.9, ls=':',
                       label='first year shorter than that')]
    axs.flat[-1].set_visible(True)
    axs.flat[-1].axis('off')
    axs.flat[-1].legend(handles=leg, loc='center', frameon=False, fontsize=9,
                        title='Sub-region', title_fontsize=9.5)
    fig.suptitle('Leclercq length records, Alps, starting before 1850 '
                 f'(0 = max over {REF_WIN[0]}–{REF_WIN[1]}, shaded)',
                 fontsize=12, color=INK)
    fig.tight_layout()
    fig.savefig(os.path.join(FIGS, 'leclercq_alps_pre1850_multiples.png'),
                dpi=130)
    plt.close(fig)

    pd.set_option('display.width', 200)
    print(summ.round(0).to_string(index=False))


if __name__ == '__main__':
    main()

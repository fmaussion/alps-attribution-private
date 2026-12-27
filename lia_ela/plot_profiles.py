"""OGGM mean MB profile at the LIA vs the Henz et al. 2025 linear profile, 45 glaciers.

OGGM: mean annual MB 1800-1849 (LIA_CLIM of ela_henz.py) of the main RGI glacier of each
LIA outline group, a5v10 top particle, members 118 and 010 (out/profiles.pkl).
Henz: their profile (0.005 / 0.009 m ice per m, accumulation capped at 2 m ice) at their
ELA of that outline. Both in m ice / yr. Elevation range: Henz LIA surface min-max.

    $LOCAL_PY plot_profiles.py -> figs/lia_mb_profiles_45.png, figs/lia_mb_profiles_summary.png,
                                  out/mb_profile_gradients.csv
"""
import os
import pickle
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

HERE = os.path.dirname(os.path.abspath(__file__))
C_HZ, C_OG, C_OG2, INK, MUTED, GRID = ('#2a78d6', '#eb6834', '#f2a27f', '#1f1f1d', '#6b6b66',
                                      '#e6e6e2')
HENZ_ACC, HENZ_ABL, HENZ_CAP = 0.005, 0.009, 2.0
P = '1800_1849'
WIN = 500.   # gradient windows: ELA-500..ELA (ablation), ELA..ELA+500 (accumulation)

pk = pickle.load(open(f'{HERE}/out/profiles.pkl', 'rb'))
Z, prof = pk['Z'], pk['prof']
d = pd.read_csv(f'{HERE}/out/ela_henz.csv')
names = {}
for l in open(f'{HERE}/ids.txt'):
    if '#' in l and l.startswith('RGI'):
        names[l.split('#')[0].strip()] = l.split('#')[1].split('(')[0].strip()
os.environ.setdefault('OGGM_DOWNLOAD_CACHE', '/home/data/download')
os.environ.setdefault('OGGM_DOWNLOAD_CACHE_RO', '1')
from oggm import utils, cfg
cfg.initialize(logging_level='WARNING')
import geopandas as gpd
_rgi = gpd.read_file(utils.get_rgi_region_file('11', version='62')).set_index('RGIId')
for k in d.rgi_id.unique():
    nm = _rgi.loc[k, 'Name']
    if k not in names:   # RGI name without the inventory code, else the id
        names[k] = (nm.split(' ', 1)[-1] if isinstance(nm, str) and ' ' in nm
                    else (nm or k[6:]))


def henz_b(z, ela):
    dz = z - ela
    return np.where(dz > 0, np.minimum(HENZ_ACC * dz, HENZ_CAP), HENZ_ABL * dz)


def zero_cross(z, b):
    i = np.where(np.diff(np.sign(b)) > 0)[0]
    if len(i) == 0:
        return np.nan
    i = i[0]
    return z[i] + (z[i + 1] - z[i]) * (-b[i]) / (b[i + 1] - b[i])


def grad(z, b, lo, hi):
    ok = (z >= lo) & (z <= hi) & np.isfinite(b)
    return np.polyfit(z[ok], b[ok], 1)[0] if ok.sum() >= 3 else np.nan


# per glacier gradients, within the glacier's LIA elevation range
rows = []
for m in [118, 10]:
    for _, r in d.loc[d.member == m].iterrows():
        b = prof[(r.rgi_id, m, P)]
        e = zero_cross(Z, b)
        rows.append(dict(rgi_id=r.rgi_id, member=m, name=names.get(r.rgi_id, r.rgi_id),
                         henz_area=r.henz_area, henz_ela=r.henz_ela, ela=e,
                         g_abl=grad(Z, b, max(e - WIN, r.henz_zmin), e),
                         g_acc=grad(Z, b, e, min(e + WIN, r.henz_zmax)),
                         g_abl_full=grad(Z, b, r.henz_zmin, e),
                         b_zmin=np.interp(r.henz_zmin, Z, b),
                         henz_b_zmin=float(henz_b(r.henz_zmin, r.henz_ela)),
                         b_zmax=np.interp(r.henz_zmax, Z, b),
                         henz_b_zmax=float(henz_b(r.henz_zmax, r.henz_ela))))
g = pd.DataFrame(rows)
g.to_csv(f'{HERE}/out/mb_profile_gradients.csv', index=False)
g118 = g.loc[g.member == 118]
wt = g118.henz_area
print('ens118, 45 glaciers: median / area-weighted')
for c in ['g_abl', 'g_acc', 'g_abl_full', 'b_zmin', 'henz_b_zmin', 'b_zmax', 'henz_b_zmax']:
    print(f'{c:12s} {g118[c].median():8.4f} {np.average(g118[c], weights=wt):8.4f}')
print('ratio g_abl / 0.009 median', round((g118.g_abl / HENZ_ABL).median(), 2),
      'g_acc / 0.005 median', round((g118.g_acc / HENZ_ACC).median(), 2))


def style(ax):
    ax.grid(color=GRID, lw=0.6)
    ax.set_axisbelow(True)
    for sp in ['top', 'right']:
        ax.spines[sp].set_visible(False)
    ax.tick_params(colors=MUTED, labelsize=7)


# --- figure 1: 45 small multiples, sorted by LIA area
dd = d.loc[d.member == 118].sort_values('henz_area', ascending=False)
nc = 9
nr = int(np.ceil(len(dd) / nc))
fig, axs = plt.subplots(nr, nc, figsize=(18, 2.6 * nr), sharex=True)
for ax, (_, r) in zip(axs.flat, dd.iterrows()):
    zz = (Z >= r.henz_zmin) & (Z <= r.henz_zmax)
    ax.axvline(0, color=MUTED, lw=0.6)
    ax.plot(henz_b(Z[zz], r.henz_ela), Z[zz], color=C_HZ, lw=2, label='Henz linear')
    ax.plot(prof[(r.rgi_id, 10, P)][zz], Z[zz], color=C_OG2, lw=1.2, label='OGGM ens010')
    ax.plot(prof[(r.rgi_id, 118, P)][zz], Z[zz], color=C_OG, lw=2, label='OGGM ens118')
    ax.axhline(r.henz_ela, color=C_HZ, lw=0.8, ls='--')
    e = g118.loc[g118.rgi_id == r.rgi_id, 'ela'].iloc[0]
    ax.axhline(e, color=C_OG, lw=0.8, ls='--')
    ga = g118.loc[g118.rgi_id == r.rgi_id, 'g_abl'].iloc[0]
    ax.set_title(f'{names.get(r.rgi_id, r.rgi_id)[:20]}  {r.henz_area:.1f} km²'
                 + (f' ({r.n_rgi} RGI)' if r.n_rgi > 1 else ''), fontsize=7.5, color=INK,
                 loc='left')
    ax.text(0.97, 0.04, f'ΔELA {e - r.henz_ela:+.0f} m\ndb/dz abl {ga * 1e3:.1f}',
            transform=ax.transAxes, ha='right', va='bottom', fontsize=6.5, color=INK)
    ax.set_xlim(-12, 3)
    style(ax)
for ax in axs.flat[len(dd):]:
    ax.set_visible(False)
axs.flat[0].legend(fontsize=6.5, frameon=False, loc='upper left')
for ax in axs[:, 0]:
    ax.set_ylabel('elevation (m)', color=MUTED, fontsize=8)
for ax in axs[-1, :]:
    ax.set_xlabel('MB (m ice / yr)', color=MUTED, fontsize=8)
fig.suptitle('Mean annual MB 1800–1849 (OGGM, main RGI glacier of each LIA outline) vs the '
             'Henz et al. 2025 linear profile at their ELA; over the Henz LIA elevation range. '
             'db/dz abl in mm ice / m (Henz 9)', fontsize=10, color=INK, x=0.01, ha='left')
fig.tight_layout(rect=(0, 0, 1, 0.985))
fig.savefig(f'{HERE}/figs/lia_mb_profiles_45.png', dpi=110)
plt.close(fig)

# --- figure 2: summary
fig, axs = plt.subplots(1, 3, figsize=(14, 4.8), gridspec_kw=dict(width_ratios=[1.2, 1, 1]))
ax = axs[0]
dz = np.arange(-1500, 1300, 10.)
for _, r in dd.iterrows():
    b = prof[(r.rgi_id, 118, P)]
    e = g118.loc[g118.rgi_id == r.rgi_id, 'ela'].iloc[0]
    zz = (Z >= r.henz_zmin) & (Z <= r.henz_zmax)
    ax.plot(b[zz], Z[zz] - e, color=C_OG, lw=0.8, alpha=0.45)
ax.plot([], [], color=C_OG, lw=1.5, label='OGGM ens118, 45 glaciers')
ax.plot(henz_b(dz, 0), dz, color=C_HZ, lw=2.5, label='Henz et al. (all glaciers)')
ax.axvline(0, color=MUTED, lw=0.6)
ax.axhline(0, color=MUTED, lw=0.6)
ax.set_xlim(-14, 3)
ax.set_ylim(-1500, 1300)
ax.set_xlabel('MB 1800–1849 (m ice / yr)', color=MUTED)
ax.set_ylabel('elevation above own ELA (m)', color=MUTED)
ax.set_title('Profiles relative to the ELA', fontsize=9, color=INK, loc='left')
ax.legend(fontsize=8, frameon=False, loc='upper left')

for ax, c, ref, lab in [(axs[1], 'g_abl', HENZ_ABL, 'ablation (500 m below the ELA)'),
                        (axs[2], 'g_acc', HENZ_ACC, 'accumulation (500 m above the ELA)')]:
    x = g118
    ax.scatter(x.henz_area, x[c] * 1e3, s=28, color=C_OG, edgecolor='white', lw=0.8,
               label='OGGM ens118', zorder=3)
    x = g.loc[g.member == 10]
    ax.scatter(x.henz_area, x[c] * 1e3, s=14, color=C_OG2, edgecolor='white', lw=0.5,
               label='OGGM ens010', zorder=2)
    ax.axhline(ref * 1e3, color=C_HZ, lw=2, label=f'Henz {ref * 1e3:.0f}')
    ax.set_xscale('log')
    ax.set_xlabel('LIA area (km²)', color=MUTED)
    ax.set_ylabel('db/dz (mm ice / m)', color=MUTED)
    ax.set_title(f'MB gradient, {lab}', fontsize=9, color=INK, loc='left')
    ax.legend(fontsize=8, frameon=False)
    ax.set_ylim(0, 15)
for ax in axs:
    style(ax)
    ax.tick_params(labelsize=8)
fig.tight_layout()
fig.savefig(f'{HERE}/figs/lia_mb_profiles_summary.png', dpi=150)
print('ok')

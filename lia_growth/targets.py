"""Glacier sample and targets for the growth experiments.

Sample: single-glacier LIA outlines (one main RGI glacier, other overlaps < 5%),
stratified by LIA area, + the 18 lia_geometry test outlines (groups: every RGI glacier
whose main LIA outline it is).

Per outline: LIA area (R&P), Henz volume / ELA / LIA surface min and hypsometry.
Per RGI glacier: OGGM RGI-date area and volume (the inversion reference), and the Henz
present-day volume: their bed (LIA surface - LIA thickness, i.e. AW3D30 - Cook et al.
2023 under today's ice) under the gdir's DEM (COPDEM) in the RGI mask. So the
volume change LIA -> today in Henz's frame can be put on top of OGGM's own volume.

    $LOCAL_PY targets.py  -> ids.txt, out/targets_outlines.csv, out/targets_rgi.csv,
                             out/henz_hyps.pkl
"""
import os
import sys
import pickle

import numpy as np
import pandas as pd
import geopandas as gpd
import rasterio
from rasterio import windows
from pyproj import Transformer

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(f'{HERE}/..')
sys.path.insert(0, f'{ROOT}/lia_ela')
sys.path.insert(0, HERE)
from ela_henz import HZ_CSV, HZ_SFC, HZ_THK, LIA_SHP, LINKS, hyps_henz  # noqa: E402

CLASSES = [0.1, 0.5, 1, 2, 5, 10, 200]
N_PER_CLASS = 8
SEED = 11


def sample():
    links = pd.read_csv(LINKS)
    main = links.loc[links.is_main_lia]
    hz = pd.read_csv(HZ_CSV).set_index('LIA_ID')
    n_main = main.groupby('LIA_ID').RGIId.count()
    # one RGI glacier has this outline as its main LIA outline, and the other RGI
    # glaciers overlapping it cover < 5% of that one's overlap
    ov = links.groupby(['LIA_ID', 'is_main_lia']).overlap_km2.sum().unstack().fillna(0)
    ok = (ov[False] < 0.05 * ov[True]) & (n_main.reindex(ov.index) == 1)
    strict = ov.index[ok]
    s = hz.loc[hz.index.intersection(strict)].copy()
    s['cls'] = pd.cut(s.Area_LIA, CLASSES)
    pick = (s.groupby('cls', observed=True, group_keys=False)
            .apply(lambda g: g.sample(min(len(g), N_PER_CLASS), random_state=SEED)))
    out = pd.DataFrame({'LIA_ID': pick.index, 'set': 'single'})
    test = [l.strip() for l in open(f'{ROOT}/lia_geometry/test_ids.txt') if l.strip()]
    tl = main.set_index('RGIId').LIA_ID.reindex(test).values
    out = pd.concat([out.loc[~out.LIA_ID.isin(tl)],
                     pd.DataFrame({'LIA_ID': tl, 'set': 'test18'})])
    members = main.loc[main.LIA_ID.isin(out.LIA_ID), ['LIA_ID', 'RGIId']]
    return out.merge(members, on='LIA_ID'), hz


def henz_today(gdir):
    """Henz present-day volume (km3): Henz bed under the gdir DEM in the RGI mask."""
    from oggm import utils
    with utils.ncDataset(gdir.get_filepath('gridded_data')) as nc:
        topo = nc.variables['topo'][:].astype(float)
        mask = nc.variables['glacier_mask'][:].astype(bool)
    xx, yy = gdir.grid.xy_coordinates
    tr = Transformer.from_crs(gdir.grid.proj.srs, 'EPSG:32632', always_xy=True)
    X, Y = tr.transform(xx[mask], yy[mask])
    pad = 200
    b = (X.min() - pad, Y.min() - pad, X.max() + pad, Y.max() + pad)
    arrs = []
    for f in (HZ_SFC, HZ_THK):
        with rasterio.open(f) as s:
            w = windows.from_bounds(*b, transform=s.transform).round_offsets().round_lengths()
            arrs.append(s.read(1, window=w, boundless=True, fill_value=np.nan).astype(float))
            t = s.window_transform(w)
    sfc, thk = arrs
    bed = sfc - np.where(np.isfinite(thk), thk, 0)
    col, row = ~t * (X, Y)
    row = np.clip(np.floor(row).astype(int), 0, bed.shape[0] - 1)
    col = np.clip(np.floor(col).astype(int), 0, bed.shape[1] - 1)
    h = np.clip(topo[mask] - bed[row, col], 0, None)
    ok = np.isfinite(h)
    return float(np.sum(h[ok]) * gdir.grid.dx ** 2 * 1e-9), float(ok.mean())


if __name__ == '__main__':
    sys.path.insert(0, f'{ROOT}/lia_geometry')
    import glacier_lab as lab
    s, hz = sample()
    os.makedirs(f'{HERE}/out', exist_ok=True)
    with open(f'{HERE}/ids.txt', 'w') as f:
        f.write('\n'.join(sorted(s.RGIId.unique())) + '\n')
    gdirs = {g.rgi_id: g for g in lab.setup(sorted(s.RGIId.unique()))}
    rows = []
    for rid, g in gdirs.items():
        v, cov = henz_today(g)
        rows.append(dict(RGIId=rid, rgi_area_km2=g.rgi_area_km2,
                         oggm_vol_km3=g.observations['ref_volume_m3']['value'] * 1e-9,
                         henz_today_km3=v, henz_cov=cov))
    r = s.merge(pd.DataFrame(rows), on='RGIId')
    r.to_csv(f'{HERE}/out/targets_rgi.csv', index=False)
    shp = gpd.read_file(LIA_SHP).to_crs('EPSG:32632').set_index('LIA_ID')
    orows, hyps = [], {}
    for lid, g in r.groupby('LIA_ID'):
        z, a, info = hyps_henz(lid, shp.loc[lid].geometry)
        hyps[lid] = (z, a)
        h = hz.loc[lid]
        orows.append(dict(LIA_ID=lid, set=g['set'].iloc[0], n_rgi=len(g),
                          A_obs=h.Area_LIA, V_henz=h.volume, ela_henz=h.ela,
                          zmin_henz=np.min(z), zmed_henz=np.median(z),
                          A_rgi=g.rgi_area_km2.sum(), V_oggm_rgi=g.oggm_vol_km3.sum(),
                          V_henz_today=g.henz_today_km3.sum(), **info))
    o = pd.DataFrame(orows)
    # LIA target volume anchored on OGGM's own RGI-date volume (the standing rule:
    # compare volume changes, not absolute volumes)
    o['V_anch'] = o.V_oggm_rgi + (o.V_henz - o.V_henz_today)
    o.to_csv(f'{HERE}/out/targets_outlines.csv', index=False)
    with open(f'{HERE}/out/henz_hyps.pkl', 'wb') as f:
        pickle.dump(hyps, f)
    pd.set_option('display.width', 200)
    print(o.round(3).to_string())
    print(o[['A_obs', 'V_henz', 'A_rgi', 'V_oggm_rgi', 'V_henz_today', 'V_anch']].sum().round(2))

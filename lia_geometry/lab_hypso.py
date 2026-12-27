"""Where each lever config gains its LIA area: rerun the top particle of each test glacier
with geometry, and split the area gain LIA (max-area year 1800-1875) - RGI date into the
part below the RGI-date terminus elevation (down the valley) and above it (in place),
with every grid point at its RGI-date surface (as terminus_analysis.py, VERT=rgi).
Observed: the same split from out/terminus_groups.csv (only groups with one RGI glacier,
where glacier == outline).

    PYTHONPATH=oggm_adapbs $LOCAL_PY lab_hypso.py cfg1 cfg2 ...
-> calib/lab_hypso.csv
"""
import os
import sys

import numpy as np
import pandas as pd
import xarray as xr

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import glacier_lab as lab  # noqa: E402
from oggm.core.flowline import FileModel  # noqa: E402

LEVERS = {'ref': {}, 'vds2': dict(lam_ds=2), 'vds4': dict(lam_ds=4), 'vds6': dict(lam_ds=6),
          'lg2': dict(lam_gl=2), 'lg4': dict(lam_gl=4), 'lg6': dict(lam_gl=6),
          'snow': dict(snow=1), 'pg10': dict(pgrad=0.10), 'tg80': dict(temp_grad=-0.008),
          'glena05': dict(glen_a_fac=0.5), 'glena2': dict(glen_a_fac=2),
          'tg50': dict(temp_grad=-0.005), 'pg05': dict(pgrad=0.05),
          'ad02': dict(adapt=0.2), 'ad02v4': dict(adapt=0.2, lam_ds=4),
          'ad02v2': dict(adapt=0.2, lam_ds=2), 'ad02l6': dict(adapt=0.2, lam_gl=6)}


def split(gdir, cfg, ds):
    w = ds.weight.values
    top = int(np.nanargmax(np.where(ds.error.values == '', w, 0)))
    p = {k: float(ds[k].values[top]) for k in ['melt_f', 'prcp_fac', 'temp_bias']}
    sfx = f'_hyp_{cfg}'
    import ast
    levers = ast.literal_eval(ds.attrs['levers']) if 'levers' in ds.attrs else LEVERS[cfg]
    lab.run(gdir, suffix=sfx, store_geom=True, **p, **levers)
    ty = int(ds.attrs['state_year'])
    with FileModel(gdir.get_filepath('model_geometry', filesuffix=sfx)) as fm:
        fm.run_until(ty)
        fl = fm.fls[-1]
        z = fl.surface_h.copy()          # RGI-date surface: the vertical reference
        a_rgi = np.where(fl.thick > lab.HMIN, fl.widths_m, 0) * fl.dx_meter
        best, a_lia, ybest = -1, None, None
        for yr in range(1800, 1876):
            fm.run_until(yr)
            f = fm.fls[-1]
            a = np.where(f.thick > lab.HMIN, f.widths_m, 0) * f.dx_meter
            if a.sum() > best:
                best, a_lia, ybest = a.sum(), a, yr
    zmin = z[a_rgi > 0].min()
    d = a_lia - a_rgi
    return dict(A_rgi=a_rgi.sum() / 1e6, A_lia=a_lia.sum() / 1e6, yr=ybest,
                gain_below=d[z < zmin].sum() / 1e6, gain_above=d[z >= zmin].sum() / 1e6)


if __name__ == '__main__':
    cfgs = sys.argv[1:] or ['ref', 'vds4', 'lg2']
    ids = [l.strip() for l in open(f'{HERE}/test_ids.txt') if l.strip()]
    gdirs = lab.setup(ids)
    term = pd.read_csv(f'{HERE}/out/terminus_groups.csv', index_col=0).set_index('main_rgi')
    rows = []
    for gd in gdirs:
        r0 = dict(rgi_id=gd.rgi_id)
        if gd.rgi_id in term.index:
            t = term.loc[gd.rgi_id]
            r0.update(obs_n_rgi=t.n_rgi, obs_A_rgi=t.obs_A_rgi, obs_A_lia=t.obs_A_lia,
                      obs_gain_below=t.obs_gain_below, obs_gain_above=t.obs_gain_above)
        for c in cfgs:
            f = f'{HERE}/calib/{gd.rgi_id}_{c}.nc'
            if not os.path.exists(f):
                continue
            with xr.open_dataset(f) as ds:
                ds = ds.load()
            try:
                r = split(gd, c, ds)
            except Exception as e:
                print(gd.rgi_id, c, e)
                continue
            rows.append(dict(r0, config=c, **r))
            print(gd.rgi_id, c, {k: round(v, 2) for k, v in r.items()}, flush=True)
    df = pd.DataFrame(rows)
    fo = f'{HERE}/calib/lab_hypso.csv'
    if os.path.exists(fo):
        old = pd.read_csv(fo)
        df = pd.concat([old.loc[~old.config.isin(cfgs)], df])
    df.to_csv(fo, index=False)

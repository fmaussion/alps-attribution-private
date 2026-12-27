# Round 7 copy of round6/glaciers/common.py (2026-11-02): perm_a5v10, v8 gdirs, default state ens118
# (largest 1850 volume, as ens178 in round 6), check state ens083 (median).
"""Shared inputs of the round 6 per-glacier analysis (detection.py,
attribution.py): the cube of one state (extract_cube.py) and the glacier
attributes (v7 gdirs, glacier_statistics)."""
import os

import numpy as np
import pandas as pd
import xarray as xr

HERE = os.path.dirname(os.path.abspath(__file__))
NAME = os.environ.get('NAME', 'perm_a5v10')
GDIR_EXP = os.environ.get('GDIR_EXP', 'pf3.5_mf5_lam12')
STATE = os.environ.get('STATE', '118')
WINDOW = int(os.environ.get('WINDOW', 15))
T_END = 2021            # last year of the natural runs
FIGS = f'{HERE}/figs'
os.makedirs(FIGS, exist_ok=True)
THRESH = [(1, 'likely', '#f5b041'), (1.65, 'very likely', '#e67e22'),
          (2, 'extremely likely', '#c0392b'), (2.58, 'virtually certain', '#7b241c')]
VARS = {'volume': 'volume', 'area': 'area_min_h', 'length': 'length'}


def load_cube(state=STATE):
    ds = xr.open_dataset(f'{HERE}/cube_{NAME}_state{state}.nc').load()
    ds = ds.reset_coords(drop=True)     # hydro_year etc. from the OGGM files
    ds['time'] = ds.time.astype(int)
    return ds


def attributes(ids):
    st = pd.read_csv(f'{HERE}/../../lmr_gdirs_v8_202610/exps/{GDIR_EXP}/RGI62/b_240/L3/'
                     'summary/glacier_statistics_11.csv', index_col=0, low_memory=False)
    a = st.loc[ids, ['cenlon', 'cenlat', 'rgi_area_km2', 'inv_volume_km3', 'dem_med_elev',
                     'dem_min_elev', 'dem_max_elev', 'flowline_avg_slope', 'main_flowline_length']]
    a['slope_deg'] = np.rad2deg(a.pop('flowline_avg_slope'))
    return a


def toe(snr, th):
    """First year after which snr (time, rgi_id) stays > th until the last year (NaN if not)."""
    above = (snr > th).values[::-1]
    stays = np.cumprod(above, axis=0)[::-1].astype(bool)     # above from t to the end
    first = stays.argmax(axis=0)
    t = snr.time.values
    return pd.Series(np.where(stays[-1], t[first], np.nan), index=snr.rgi_id.values)

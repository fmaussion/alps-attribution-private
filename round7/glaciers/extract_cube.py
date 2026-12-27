# Round 7 copy of round6/glaciers/extract_cube.py (2026-11-02): perm_a5v10, v8 gdirs, default state ens118
# (largest 1850 volume, as ens178 in round 6), check state ens083 (median).
"""Per-glacier cube of one round 6 state: its HIST run and its 197 natural
runs from the same 1850 glaciers, on the round 5 common subset (3784
glaciers), plus the state's own history 1835-1849 (round 5 ensemble NAT run
of the member, identical to HIST before 1850).

    python extract_cube.py <state> [vars]     (e.g. 010, or 178 volume)

-> cube_<NAME>_state<state>.nc with
   nat_<var>  (member, time 1850-2021, rgi_id)  NaN after each run's end
   hist_<var> (time 1835-2025, rgi_id)          pre-1850 history + L5 HIST
   units: volume km3, area_min_h km2, length km
"""
import glob
import os
import re
import sys
from concurrent.futures import ProcessPoolExecutor

import numpy as np
import pandas as pd
import xarray as xr

HERE = os.path.dirname(os.path.abspath(__file__))
NAME = os.environ.get('NAME', 'perm_a5v10')
ENS = os.environ.get('ENS', 'ens_v8_adapbs_a5v10')
STATE = sys.argv[1]
VARS = sys.argv[2].split(',') if len(sys.argv) > 2 else ['volume', 'area_min_h', 'length']
SCALE = {'volume': 1e-9, 'area_min_h': 1e-6, 'length': 1e-3}
DATA = f'{HERE}/../perm/output/{NAME}'
IDS = pd.read_csv(f'{HERE}/../filtered_ens/{ENS}/glacier_statistics_reg11.csv',
                  index_col=0).index.values
T_NAT = np.arange(1850, 2022)


def load(f):
    with xr.open_dataset(f) as ds:
        ds = ds[VARS].sel(rgi_id=IDS).load()
    ds['time'] = ds.time.astype(int)
    return ds


if __name__ == '__main__':
    files = sorted(glob.glob(f'{DATA}/perm_state{STATE}_nat_ens*_reg11.nc'))
    members = [re.search(r'nat_(ens\d{3})', f).group(1) for f in files]
    print(f'state {STATE}: {len(files)} natural runs, {len(IDS)} glaciers, vars {VARS}')
    with ProcessPoolExecutor(int(os.environ.get('N_JOBS', 8))) as ex:
        nat = list(ex.map(load, files))
    nat = xr.concat([d.reindex(time=T_NAT) for d in nat], dim=pd.Index(members, name='member'))
    hist = load(f'{DATA}/perm_state{STATE}_hist_reg11.nc')
    with xr.open_dataset(f'{HERE}/../output_ens/{ENS}/lmr_mira_nat_ens{STATE}_reg11.nc') as ds:
        pre = ds[VARS].sel(rgi_id=IDS, time=slice(1835, 1849)).load()
    pre['time'] = pre.time.astype(int)
    hist = xr.concat([pre, hist], dim='time')
    # outer join on time: NAT 1850-2021, HIST 1835-2025 (a plain Dataset
    # assignment would cut HIST to the NAT years)
    out = xr.merge([(nat[v] * SCALE[v]).astype('float32').rename(f'nat_{v}') for v in VARS]
                   + [(hist[v] * SCALE[v]).astype('float32').rename(f'hist_{v}') for v in VARS],
                   join='outer', compat='override')
    out = out.reset_coords(drop=True)
    assert int(out[f'hist_{VARS[0]}'].dropna('time', how='all').time.max()) == 2025
    assert int(out[f'hist_{VARS[0]}'].dropna('time', how='all').time.min()) == 1835
    # check: 1850 state shared by HIST and all natural runs
    d = float(np.nanmax(np.abs(out[f'nat_{VARS[0]}'].sel(time=1850)
                               - out[f'hist_{VARS[0]}'].sel(time=1850))))
    print(f'max |NAT - HIST| in 1850 ({VARS[0]}): {d:.2e}')
    fout = f'{HERE}/cube_{NAME}_state{STATE}.nc'
    out.to_netcdf(fout)
    print(f'wrote {fout} ({os.path.getsize(fout) / 1e9:.2f} GB)')

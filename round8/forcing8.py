"""Round 8 climate: an LMR member (years 1-1849) followed by the single HIST series (1850-).

Like lmr_gdirs_v8_202610/lmr_forcing.process_mira_data (nearest grid point, T in K, P in
kg m-2 s-1 -> kg m-2 month-1, elevation from the server's elev.nc), but the T and P series
are the concatenation of the LMR member and HIST files (data/build_lmr_ens.py).
"""
import logging

import numpy as np
import xarray as xr

from oggm import utils, entity_task

log = logging.getLogger(__name__)
TC = xr.coders.CFDatetimeCoder(use_cftime=True)


def _read(f_temp, f_pcp, lon, lat):
    with xr.open_dataset(f_temp, decode_times=TC) as ds:
        yrs = ds['time.year'].data
        ds = ds.sel(lon=lon, lat=lat, method='nearest')
        temp = ds['tas'].data.astype(np.float64) - 273.15
        time = ds.time.data
        ref = float(ds['lon']), float(ds['lat'])
    with xr.open_dataset(f_pcp, decode_times=TC) as ds:
        ds = ds.sel(time=slice(f'{yrs[0]:04d}-01-01', f'{yrs[-1]:04d}-12-01'))
        ds = ds.sel(lon=lon, lat=lat, method='nearest')
        prcp = (ds['pr'] * ds['time.daysinmonth'] * 24 * 60 * 60).load()
    assert len(prcp) == len(temp)
    return time, temp, prcp.values, ref


@entity_task(log, writes=['climate_historical'])
def process_lmr_hist(gdir, member=None, lmr_server=None, hist_server=None,
                     output_filesuffix=''):
    """Write the climate of LMR member `member` (< 1850) + HIST (1850 -) for this glacier."""
    lon, lat = gdir.cenlon, gdir.cenlat
    t1, T1, P1, ref = _read(utils.file_downloader(f'{lmr_server}/ensemble/tp_monthly_ens{member:03d}.nc'),
                            utils.file_downloader(f'{lmr_server}/ensemble/p_monthly_ens{member:03d}.nc'),
                            lon, lat)
    t2, T2, P2, ref2 = _read(utils.file_downloader(f'{hist_server}/tp_monthly.nc'),
                             utils.file_downloader(f'{hist_server}/p_monthly.nc'), lon, lat)
    assert ref == ref2
    assert t1[-1].year + 1 == t2[0].year and t1[-1].month == 12 and t2[0].month == 1
    with xr.open_dataset(utils.file_downloader(f'{lmr_server}/elev.nc')) as ds:
        hgt = ds.sel(lon=lon, lat=lat, method='nearest')['elevation'].data
    time = np.concatenate([t1, t2])
    ref_lon = ref[0] - 360 if ref[0] > 180 else ref[0]
    gdir.write_climate_file(time, np.concatenate([P1, P2]), np.concatenate([T1, T2]), hgt,
                            ref_lon, ref[1], filesuffix=output_filesuffix, source='lmr_mira')   # the calibration's source name

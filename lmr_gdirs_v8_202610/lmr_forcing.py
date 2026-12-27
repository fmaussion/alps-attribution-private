import logging

# External libs
import xarray as xr

# Optional libs
try:
    import salem
except ImportError:
    pass

# Locals
from oggm import utils
from oggm import entity_task

# Module logger
log = logging.getLogger(__name__)

time_coder = xr.coders.CFDatetimeCoder(use_cftime=True)


@entity_task(log, writes=['climate_historical'])
def process_mira_data(gdir, output_filesuffix='', ens_member=None, server=None,
                      temp_var='tp_monthly', temp_server=None,
                      prcp_shared_member=None, prcp_shared_from=1850):
    """Processes and writes the baseline climate data for this glacier.

    Extracts the nearest timeseries and writes everything to a NetCDF file.
    Same as round3/mira_forcing.py, but for OGGM >= 1.7 (write_climate_file).

    Parameters
    ----------
    output_filesuffix : str
        this add a suffix to the output file (useful to avoid overwriting
        previous experiments)
    ens_member : int or None
        if set to a number, use the corresponding ensemble member files
        (e.g. 1 -> '..._ens001.nc') instead of the single non-ensemble ones
    server : str
        base url of the unstacked round, e.g. .../lmr_seas_fullsplit_oldBE
    temp_var : str
        basename of the ensemble temperature file to use, e.g.
        'tp_monthly' (historical forcing) or 'tp_nat_monthly' (natural
        forcing). Only used if ens_member is set.
    temp_server : str or None
        base url to fetch the ensemble temperature file from, if it lives
        under a different location than `server` (e.g. the
        jjas_hists_v20261005 subfolder). Defaults to `server`. Only used
        if ens_member is set.
    prcp_shared_member : int or None
        if set (ensemble path only), the precipitation from the year
        prcp_shared_from on is that of this member instead of ens_member's:
        the shared HIST precipitation (round5, 2026-10-24; identical to the
        files of data/build_shared_precip.py).
    prcp_shared_from : int
        first year of the shared precipitation
    """
    # Use xarray to read the data
    lon = gdir.cenlon
    lat = gdir.cenlat

    # Files
    if ens_member is not None:
        f_pcp = utils.file_downloader(server + f'/ensemble/p_monthly_ens{ens_member:03d}.nc')
        f_temp = utils.file_downloader((temp_server or server) +
                                       f'/ensemble/{temp_var}_ens{ens_member:03d}.nc')
    else:
        f_temp = utils.file_downloader(server + '/tp_monthly.nc')
        f_pcp = utils.file_downloader(server + '/p_monthly.nc')
    f_h = utils.file_downloader(server + '/elev.nc')

    with xr.open_dataset(f_temp, decode_times=time_coder) as ds:
        yrs = ds['time.year'].data
        y0 = yrs[0]
        y1 = yrs[-1]
        ds = ds.sel(lon=lon, lat=lat, method='nearest')
        temp = ds['tas'].data - 273.15
        time = ds.time.data
        ref_lon = float(ds['lon'])
        ref_lon = ref_lon - 360 if ref_lon > 180 else ref_lon
        ref_lat = float(ds['lat'])
    def read_prcp(f):
        with xr.open_dataset(f, decode_times=time_coder) as ds:
            ds = ds.sel(time=slice(f'{y0:04d}-01-01', f'{y1:04d}-12-01'))
            ds = ds.sel(lon=lon, lat=lat, method='nearest')
            # 'kg m-2 s-1' to 'kg m-2 month'
            return (ds['pr'] * ds['time.daysinmonth'] * 24 * 60 * 60).load()

    prcp = read_prcp(f_pcp)
    if ens_member is not None and prcp_shared_member is not None:
        f_sh = utils.file_downloader(server + f'/ensemble/p_monthly_ens'
                                     f'{prcp_shared_member:03d}.nc')
        prcp_sh = read_prcp(f_sh)
        assert (prcp_sh.time.values == prcp.time.values).all()
        prcp = prcp.where(prcp['time.year'] < prcp_shared_from, prcp_sh)
    with xr.open_dataset(f_h) as ds:
        ds = ds.sel(lon=lon, lat=lat, method='nearest')
        hgt = ds['elevation'].data

    # OK, ready to write
    gdir.write_climate_file(time, prcp, temp, hgt, ref_lon, ref_lat,
                            filesuffix=output_filesuffix,
                            source='lmr_mira')

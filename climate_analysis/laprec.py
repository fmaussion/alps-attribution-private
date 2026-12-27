"""Reader for LAPrec1871 v1.3 (data/orig/laprec/LAPrec1871.v1.3.nc).

LAPrec (MeteoSwiss / ZAMG, Copernicus): monthly precipitation sums (mm),
5 km ETRS-LAEA grid, 1871-2023, built from a station set that is constant in
time (the "1871" variant), for temporal consistency. 2018-2023 are flagged
preliminary in the file.

The -999 fill value is masked here by hand (xarray's decoding of the int16
variable with an int32 _FillValue does not produce NaNs).
"""
import os

import numpy as np
import xarray as xr

HERE = os.path.dirname(os.path.abspath(__file__))
FILE = os.path.join(os.path.dirname(HERE), 'data', 'orig', 'laprec', 'LAPrec1871.v1.3.nc')
Y0, Y1 = 1871, 2023


def load():
    """(data (year, month, Y, X) float32 mm with NaN, lon2d, lat2d, years)."""
    with xr.open_dataset(FILE, mask_and_scale=False) as ds:
        raw = ds.LAPrec1871.values
        lon = ds.lon.values.astype(float)
        lat = ds.lat.values.astype(float)
        t = ds.time.values
    assert str(t[0])[:7] == f'{Y0}-01' and str(t[-1])[:7] == f'{Y1}-12'
    a = raw.astype(np.float32)
    a[raw == -999] = np.nan
    nyr = Y1 - Y0 + 1
    return a.reshape(nyr, 12, *a.shape[1:]), lon, lat, np.arange(Y0, Y1 + 1)


def box_series(data, lon, lat, clat, clon, half=0.125):
    """Mean over the 5 km cells inside each 0.25 deg box, (box, year, month).

    Cells with any missing month are left out of the box (none in practice
    over the glacier boxes). Raises if a box is empty.
    """
    valid = np.isfinite(data).all(axis=(0, 1))
    out = []
    for la, lo in zip(clat, clon):
        m = valid & (np.abs(lat - la) <= half) & (np.abs(lon - lo) <= half)
        assert m.sum() > 0, (la, lo)
        out.append(data[:, :, m].mean(axis=-1))
    return np.stack(out)


def nearest_series(data, lon, lat, plat, plon):
    """Series of the nearest valid 5 km cell to each point, (point, year, month)."""
    valid = np.isfinite(data).all(axis=(0, 1))
    iy, ix = np.where(valid)
    vlat, vlon = lat[iy, ix], lon[iy, ix]
    out = []
    for la, lo in zip(plat, plon):
        d = (vlat - la) ** 2 + ((vlon - lo) * np.cos(np.deg2rad(la))) ** 2
        k = d.argmin()
        out.append(data[:, :, iy[k], ix[k]])
    return np.stack(out)

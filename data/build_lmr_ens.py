"""Our own LMR ensemble before 1850 (Mira's characteristics, our seed) + low-frequency offsets.

User, 2026-11-05: a wider LMR ensemble, built here rather than by Mira, in a cleaner
structure:
    LMR ensemble  years 1-1849 (any number of members)
    NAT ensemble  from 1850 (Mira's newnat GCM members, LAPrec-resampled precip)
    HIST          one series from 1850 (the shared BE_on_all series, LAPrec precip)
The LMR and NAT members are not paired: any LMR member (an 1850 glacier state) can be
continued with HIST or with any NAT member.

Temperature of LMR member i, every cell c, year y, month m (K):

    T_i(y, m, c) = C(y, m, c) + e_i(y, c) + s * d_i(y)

- C: Mira's central series = the mean of her 197 newnat members (== the BE_on_all
  strands before 1850): the 1961-1990 monthly climatology + the low-pass LMR Seasonal JJA
  anomaly (flat before 850). Its residual white noise is 0.043 K (= 0.605 / sqrt(197)).
- e_i: Gaussian noise with the covariance of Mira's member noise (members minus their
  mean, all 112 cells, years 1-1849; 0.605 K per cell, the spatial covariance of BE's
  interannual variability), white in time, one value per year for all 12 months, as in
  hers. Drawn as V sqrt(L) xi with the eigenvectors V / eigenvalues L of that covariance.
- d_i: a slow offset, the same in all cells and months: a random combination of the 20
  LMR v2.1 MC-run deviations from their mean (Alps, glacier-weighted annual,
  climate_analysis/series/lmr_v2.1_annual_mcruns.csv), each low-passed (Butterworth, 4th
  order, 30 yr, filtfilt over years 0-2000):  d_i = sum_k a_ik dlp_k / sqrt(19), a_ik ~
  N(0, 1). So d_i samples the MC runs' own covariance in time (mostly a level offset per
  run, std of 31-yr means ~0.13 K in 1600-1849, ~0.09-0.10 K before 1000).
- s: the scale of the offsets, one folder per scale (SCALES). The noise and the offset
  draws are the same in every folder: only s differs.

Precipitation of LMR member i (years 1-1849): whole LAPrec years drawn within the tercile
of the member's interannual JJAS temperature (laprec_generator), with the temperature of
the s = 0 member (so the precipitation is the same for every s) and our own seed.

Steps (run in this order):
    python build_lmr_ens.py stats              # central field, noise covariance, offsets
    python build_lmr_ens.py temp               # the T files of every scale
    python build_lmr_ens.py precip <m> [<m> ...]
    python build_lmr_ens.py natcut <m> [<m> ...]
    python build_lmr_ens.py hist
    python build_lmr_ens.py check              # statistics -> OUT/checks/

Output: unstacked/lmr_ens_v20261105/ (see the README.md there).
"""
import os
import sys

import numpy as np
import pandas as pd
import xarray as xr
from scipy.signal import butter, filtfilt

import laprec_generator as g

ROOT = g.ROOT
U = g.U
OUT = f'{U}/lmr_ens_v20261105'
PARAMS = f'{OUT}/params.nc'
NAT_T = f'{U}/lmr_seas_fullsplit_oldBE_newnat/ensemble/tp_nat_monthly_ens{{:03d}}.nc'
NAT_P = f'{g.OUT}/nat/ensemble/p_monthly_ens{{:03d}}.nc'
HIST_T = f'{U}/lmr_seas_fullsplit_oldBE_BE_on_all/ensemble/tp_monthly_ens010.nc'
HIST_P = f'{g.OUT}/ensemble/p_monthly_ens010.nc'
ELEV = f'{U}/lmr_seas_fullsplit_oldBE_BE_on_all/elev.nc'
MC_CSV = f'{ROOT}/climate_analysis/series/lmr_v2.1_annual_mcruns.csv'
MIRA_MEMBERS = f'{g.OUT}/members_nat.txt'

N_MEMBERS = 200
Y1 = 1849                      # last year of the LMR ensemble
SPLIT = 1850                   # first year of NAT / HIST
SCALES = [0.0, 1.0, 1.5]
SEED_T = 20261105
SEED_P = 20261106
LOWPASS_YR = 30
TC = xr.coders.CFDatetimeCoder(use_cftime=True)


def scale_dir(s):
    return f'{OUT}/lmr_mc{s:.1f}'


def nat_members():
    with open(MIRA_MEMBERS) as f:
        return [int(line.split()[-1]) for line in f if line.strip()]


def lowpass(x, axis=0):
    b, a = butter(4, 1. / LOWPASS_YR, fs=1.)
    return filtfilt(b, a, x, axis=axis)


# ---------------------------------------------------------------------- stats

def stats():
    mems = nat_members()
    S = None
    J = []
    for m in mems:
        with xr.open_dataset(NAT_T.format(m), decode_times=TC) as ds:
            assert ds['time.year'].values[0] == 1
            t = ds.tas.isel(time=slice(0, Y1 * 12)).transpose('lat', 'lon', 'time')
            lat, lon = ds.lat.values, ds.lon.values
            t = t.values.astype(np.float64)
        S = t if S is None else S + t
        J.append(t[:, :, 6::12])                     # one anomaly per year: take July
    n = len(mems)
    C = S / n                                        # (lat, lon, month time)
    J = np.stack(J)                                  # (member, lat, lon, year)
    e = J - C[None, :, :, 6::12]
    # one value per year: check that member - mean is the same in all 12 months
    with xr.open_dataset(NAT_T.format(mems[0]), decode_times=TC) as ds:
        t0 = ds.tas.isel(time=slice(0, Y1 * 12)).transpose('lat', 'lon', 'time').values
    d0 = (t0 - C).reshape(len(lat), len(lon), Y1, 12)
    assert np.abs(d0 - d0[..., 6:7]).max() < 1e-3
    ny, nx = len(lat), len(lon)
    E = e.transpose(0, 3, 1, 2).reshape(-1, ny * nx)
    cov = E.T @ E / E.shape[0] * n / (n - 1)
    lam, V = np.linalg.eigh(cov)
    lam = np.clip(lam, 0, None)
    # offsets: low-passed MC-run deviations
    mc = pd.read_csv(MC_CSV, index_col=0)
    dev = mc.sub(mc.mean(axis=1), axis=0)
    dlp = pd.DataFrame(lowpass(dev.values, axis=0), index=dev.index, columns=dev.columns)
    years = np.arange(1, Y1 + 1)
    dlp = dlp.loc[years]
    k = dlp.shape[1]
    a = np.stack([np.random.default_rng([SEED_T, 1, i]).standard_normal(k)
                  for i in range(1, N_MEMBERS + 1)])
    delta = a @ dlp.values.T / np.sqrt(k - 1)        # (member, year)
    ds = xr.Dataset(
        {'central': (('lat', 'lon', 'time'), C),
         'noise_cov': (('cell', 'cell2'), cov),
         'eof': (('cell', 'mode'), V),
         'eigval': (('mode',), lam),
         'mc_dev_lowpass': (('year', 'mcrun'), dlp.values),
         'mc_coef': (('member', 'mcrun'), a),
         'delta': (('member', 'year'), delta)},
        coords={'lat': lat, 'lon': lon, 'time': np.arange(Y1 * 12),
                'year': years, 'member': np.arange(1, N_MEMBERS + 1),
                'mcrun': list(dlp.columns)})
    ds.attrs['description'] = (
        f'central = mean of the {n} newnat NAT members, years 1-{Y1} (time = month index '
        f'from 0001-01); noise_cov = covariance of their deviations from it (one per year, '
        f'cells = lat x lon flattened, C order), x n/(n-1); eof / eigval its eigen-'
        f'decomposition; mc_dev_lowpass = LMR v2.1 MC-run deviations from their mean '
        f'(Alps glacier-weighted annual), low-passed {LOWPASS_YR} yr; delta = offsets of '
        f'scale 1 = mc_coef @ mc_dev_lowpass.T / sqrt(19). data/build_lmr_ens.py')
    os.makedirs(OUT, exist_ok=True)
    ds.to_netcdf(PARAMS + '.tmp')
    os.replace(PARAMS + '.tmp', PARAMS)
    pd.DataFrame(delta.T, index=pd.Index(years, name='year'),
                 columns=[f'ens{i:03d}' for i in range(1, N_MEMBERS + 1)]).round(5).to_csv(
        f'{OUT}/delta_scale1.csv')
    print(f'central from {n} members; noise std per cell median '
          f'{np.median(np.sqrt(np.diag(cov))):.3f} K; EOF var fractions '
          f'{np.round(lam[::-1][:4] / lam.sum(), 3)}')
    print(f'delta (scale 1): std over members, 31-yr means centred 1830: '
          f'{pd.DataFrame(delta.T, index=years).rolling(31, center=True).mean().loc[1830].std():.3f} K')


# ----------------------------------------------------------------------- temp

def member_noise(i, eof, eigval, ny_years):
    rng = np.random.default_rng([SEED_T, 2, i])
    xi = rng.standard_normal((ny_years, len(eigval)))
    return (xi * np.sqrt(eigval)) @ eof.T            # (year, cell)


def write_t(f, tas, lat, lon, years, description):
    import cftime
    time = [cftime.DatetimeNoLeap(int(y), m, 1, has_year_zero=True)
            for y in years for m in range(1, 13)]
    ds = xr.Dataset({'tas': (('lat', 'lon', 'time'), tas.astype(np.float32))},
                    coords={'lat': lat.astype(np.float32), 'lon': lon.astype(np.float32),
                            'time': time})
    ds.tas.attrs = {'units': 'K', 'description': description}
    ds.time.encoding = {'units': 'days since 0001-01-01 00:00:00.000000', 'calendar': 'noleap'}
    ds.to_netcdf(f + '.tmp')
    os.replace(f + '.tmp', f)


def temp():
    p = xr.open_dataset(PARAMS).load()
    C = p.central.values
    lat, lon = p.lat.values, p.lon.values
    ny, nx = len(lat), len(lon)
    years = p.year.values
    for s in SCALES:
        d = scale_dir(s)
        os.makedirs(f'{d}/ensemble', exist_ok=True)
        if not os.path.lexists(f'{d}/elev.nc'):
            os.symlink(ELEV, f'{d}/elev.nc')
    for i in p.member.values:
        e = member_noise(int(i), p.eof.values, p.eigval.values, len(years))
        e = e.reshape(len(years), ny, nx).transpose(1, 2, 0)            # (lat, lon, year)
        e = np.repeat(e, 12, axis=2)
        dl = np.repeat(p.delta.sel(member=i).values, 12)
        for s in SCALES:
            desc = (f'LMR member ens{i:03d}, years 1-{Y1}: Mira central (mean of her 197 '
                    f'newnat members) + noise with her noise covariance (seed {SEED_T}) + '
                    f'{s:.1f} x low-frequency offset from the LMR v2.1 MC-run covariance; '
                    f'one anomaly per year for all 12 months. data/build_lmr_ens.py')
            f = f'{scale_dir(s)}/ensemble/tp_monthly_ens{i:03d}.nc'
            write_t(f, C + e + s * dl[None, None, :], lat, lon, years, desc)
            # precipitation: one file for all scales
            fp = f'{scale_dir(s)}/ensemble/p_monthly_ens{i:03d}.nc'
            if not os.path.lexists(fp):
                os.symlink(f'{OUT}/precip/p_monthly_ens{i:03d}.nc', fp)
        if i % 20 == 0:
            print('temp: written member', i)


# --------------------------------------------------------------------- precip

def precip(members):
    pool = g.load_pool()
    os.makedirs(f'{OUT}/precip', exist_ok=True)
    for m in members:
        t = g.jjas_glacier_weighted(f'{scale_dir(0.0)}/ensemble/tp_monthly_ens{m:03d}.nc')
        assert t.index.max() == Y1
        cls = g.classes(g.interannual(t, split=SPLIT))
        draws = {}
        py, pc = pool.pool_year.values, pool.pool_class.values
        for y, c in cls.items():
            rng = np.random.default_rng([SEED_P, int(m), int(y)])
            draws[y] = int(rng.choice(py[pc == c]))
        draws = pd.Series(draws)
        p = g.generated(draws, pool)
        hist = (f'LMR member ens{m:03d}, years 1-{Y1}: whole LAPrec years (1900-2023) drawn '
                f'within the terciles of its interannual JJAS temperature (scale-0 member), '
                f'seeded by ({SEED_P}, member, year). data/build_lmr_ens.py')
        ds = g.to_dataset(p, draws.index.values, pool, hist)
        f = f'{OUT}/precip/p_monthly_ens{m:03d}.nc'
        ds.to_netcdf(f + '.tmp')
        os.replace(f + '.tmp', f)
        pd.DataFrame({'pool_year': draws, 't_class': cls}).rename_axis('year').to_csv(
            f'{OUT}/precip/draws_ens{m:03d}.csv')
        print('precip: written', f)


# ---------------------------------------------------------------- NAT, HIST

def cut_from(fin, fout, y0=SPLIT):
    with xr.open_dataset(fin, decode_times=TC) as ds:
        enc = {v: {k: ds[v].encoding[k] for k in ('dtype', 'units', 'calendar')
                   if k in ds[v].encoding} for v in ds.variables}
        out = ds.sel(time=ds['time.year'] >= y0).load()
    for v in out.variables:
        out[v].encoding = enc.get(v, {})
    out.attrs['history'] = f'years >= {y0} of {fin} (data/build_lmr_ens.py)'
    out.to_netcdf(fout + '.tmp')
    os.replace(fout + '.tmp', fout)


def natcut(members):
    d = f'{OUT}/nat'
    os.makedirs(f'{d}/ensemble', exist_ok=True)
    if not os.path.lexists(f'{d}/elev.nc'):
        os.symlink(ELEV, f'{d}/elev.nc')
    for m in members:
        cut_from(NAT_T.format(m), f'{d}/ensemble/tp_nat_monthly_ens{m:03d}.nc')
        cut_from(NAT_P.format(m), f'{d}/ensemble/p_monthly_ens{m:03d}.nc')
        print('nat: written', m)


def hist():
    d = f'{OUT}/hist'
    os.makedirs(d, exist_ok=True)
    if not os.path.lexists(f'{d}/elev.nc'):
        os.symlink(ELEV, f'{d}/elev.nc')
    cut_from(HIST_T, f'{d}/tp_monthly.nc')
    cut_from(HIST_P, f'{d}/p_monthly.nc')
    print('hist: written')


if __name__ == '__main__':
    step = sys.argv[1]
    args = [int(a) for a in sys.argv[2:]]
    if step == 'stats':
        stats()
    elif step == 'temp':
        temp()
    elif step == 'precip':
        precip(args)
    elif step == 'natcut':
        natcut(args)
    elif step == 'hist':
        hist()
    elif step == 'check':
        import check_lmr_ens
        check_lmr_ens.main()
    else:
        raise ValueError(step)

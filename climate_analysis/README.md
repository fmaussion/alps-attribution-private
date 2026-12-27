# climate_analysis

Comparison of climate datasets over the Alps, glacier-area weighted
(RGI6.2 11-01, 3892 glaciers, 2089 km²; 11-02 excluded).

Python: `/home/users/fmaussion/.miniforge3/envs/oggm_env/bin/python`.

## Pipeline

1. `extract.py [name ...]` (~30 s for all): for each dataset, each glacier
   is assigned to its nearest valid grid point. Writes `flat_<name>.nc`
   (dims `time, points`; `tas`, `weight` = glacier area in km², `n_glaciers`,
   `lon`, `lat`) and the column `pt_<name>` in `glaciers_rgi62_1101.csv`
   (point index of each glacier, for re-weighting subsets later).
2. `regional.py`: area-weighted regional series in `series/` (monthly,
   annual, JJAS; absolute and anomaly to 1961–1990; LMR per MC run).
3. `plot_tas_anomaly.py [annual|jjas] [start] [window]` -> `figs/`.

## Datasets (temperature)

| name | source | grid | period | points |
|---|---|---|---|---|
| lmr_v2.1 | `~/www_oggm/climate/lmr/LMRv2.1/air_MCruns_ensemble_mean_LMRv2.1.nc` | 2°, **annual only**, 20 MC runs | 0–2000 | 11 |
| lmr_seas | `.../lmr/LMR_Seasonal/tas_mean.nc` (Meng et al. 2025; behind the rounds 3–4 forcing) | 2°, **4 seasons per year** (DJF, MAM, JJA, SON; stamps = middle month, checked against BE) | 800–2000 | 7 |
| berkeley-earth | `.../berkeley-earth/Complete_TAVG_LatLong1.nc` (anomaly + 1951–80 climatology) | 1° | 1750–2024 | 21 |
| histalp | `.../histalp/hr/HISTALP_temperature_1780-2014.nc.bz2` (decompressed on the fly) | 5′ | 1780–2014 | 446 |
| gswp3-w5e5 | `.../gswp3-w5e5/flattened/2025.11.25/monthly/` (already flat) | 0.5° | 1901–2019 | 49 |
| cru | CRU TS 4.04 from the OGGM download cache (`~/tmp/` uncompressed copy if present) | 0.5° | 1901–2019 | 49 |

- `~/www_oggm/climate/cru/` only holds the CRU CL2 climatology, hence the
  CRU TS 4.04 from `/home/data/download`.
- Berkeley Earth is missing 1752-09, so 1752 has no annual value.
- LMR Seasonal: annual = mean of its 4 seasons (Dec of the year before to
  Nov); in the JJAS series its column is JJA.
- Absolute levels differ a lot between datasets (grid elevation): compare
  anomalies.

## BE + LMR forcing for OGGM (`build_be_lmr_forcing.py`)

Writes `data/unstacked/be_lmr21_v20261009/` (`tp_monthly.nc`, `elev.nc`,
`p_monthly.nc` -> symlink to oldBE `ensemble/p_monthly_ens183.nc`), same
layout as `lmr_seas_fullsplit_oldBE`, readable by
`lmr_forcing.process_mira_data(ens_member=None, server=...)`. Method in the
script docstring:
- oldBE 1961–1990 climatology and `elev.nc`, plus anomalies vs 1961–1990.
- BE monthly from 1750.
- Before that, LMR v2.1 annual, with time-dependent variance inflation of
  the deviations from the 31-yr mean, and analog-year BE monthly residuals.
- No blending.

Variants for the level mismatch at 1750 (`python build_be_lmr_forcing.py
[OFFSET_PERIOD]`): the whole LMR part is shifted by the glacier-weighted
BE − LMR mean over that period. They are identical from 1750 on.

| folder | LMR shift | 31-yr step at 1750 |
|---|---|---|
| `be_lmr21_v20261009` | none | −0.37 K |
| `be_lmr21_off1750-2000_v20261009` | −0.14 K (full overlap) | −0.23 K |
| `be_lmr21_off1750-1779_v20261009` | −0.38 K (first 30 yr) | +0.01 K |

Checks: `check_be_lmr_forcing.py [OFFSET_PERIOD]` -> `figs/<folder>.png`.

## Central value of Mira's pre-1850 ensemble (`lmr_ens_baseline.py`, 2026-10-26)

Ensemble mean of the 197 newnat NAT members (years 1–1849, == the
BE_on_all HIST strands) minus the HIST 1961–1990 monthly climatology,
glacier-weighted over the 20 glacier cells, vs LMR Seasonal regridded
bilinearly to the same 1° cells. ~10 s.
- Before 1850 every member has **one anomaly per year, identical in all 12
  months** (within-year std < 1e-4 K). So its JJAS mean = that anomaly.
- That anomaly is LMR Seasonal **JJA** (the only summer season LMR has):
  31-yr means r = 0.998, residual std 0.023 K (900–1849). Fits with DJF /
  MAM / SON or ¾JJA+¼SON are much worse (std 0.06–0.25 K).
- Offset: ens mean = LMR JJA re-referenced to its own 1961–1990 mean
  − 0.04 K (−0.02 to −0.05 depending on the reference period assumed; the
  same in every cell). LMR Seasonal as delivered is centred on ~1900–1999,
  but in JJA that is only 0.02 K from 1961–1990.
- Years 1–849: flat at −0.20 K (≈ LMR 850–900 mean − 0.04), blend 850–900.
- The 197-member mean removes the noise (31-yr std 0.006 K in the flat
  part), so this is the central value: JJAS 1820–1849 −0.55 K, 1800–1849
  −0.50 K vs obs 1961–1990.
- **The shared HIST series 1850–1899 = linear 1850->1900 blend of the
  central LMR JJA into BE** (decadal means within 0.06 K, see
  `series/lmr_ens_baseline_blend.csv`). Its cold 1850s–1870s vs BE
  (−0.30 to −0.40 K) is LMR's level, not something specific to strand 124.

## ERA5-based HIST precip, first attempt (`era5_precip_check.py`, 2026-10-30)

Mira's `data/orig/era5_precip/P_monthly_ERA.nc` (same grid/layout as the
member precip, years 0–2025, m/month) is meant to be the HIST precip from
1940 on. Compared with the 197 member precip series
(`lmr_seas_fullsplit_oldBE/P_monthly_ens###.nc`, used by NAT and by HIST
before 1940), glacier-weighted over the 115 glacier cells (0.25°), and with
real ERA5 (OGGM flattened monthly `tp` v2026.01.14). ~2 min (member cache in
`series/era5_precip_members_cache.npz`). Outputs:
`figs/era5_precip_check.png`, `series/era5_precip_check_{stats,clim}.csv`.

- **Structure:** the whole file is `clim(cell, month) + a(cell, year)`, one
  additive anomaly per year in all 12 months (max deviation 6e-5 mm), also
  after 1940. The members are built the same way.
- **Means and seasonality: identical to the members.** Climatology 0.4%
  below the member median in every cell (0.993–0.999), seasonal shape
  within 0.02 %-points, amplitude 52.6 mm in all, wettest Aug, driest Feb,
  JJAS share 36.9%. Annual mean 1551 mm (members 1532–1582, P5–P95).
- **Annual totals:** interannual std 149 (members P50 148, P5–P95
  128–164), lag-1 −0.10 (−0.19..0.17), skew 0.15 (−0.41..0.34). Inside the
  member range.
- **Low frequency is weaker:** std of 11-yr means 28 mm (members P50 41,
  P5 26; white noise ≈ 149/√11 = 45). Because the 1940+ part is ERA5's
  **high-pass** annual anomaly: r with ERA5 0.998 after an 11-yr high-pass,
  r 0.09 for the 11-yr means; ERA5's own trend (+376 mm/century,
  1940–2025) and decadal variability are removed, nothing replaces them.
- **Pre-1940 part** (the random series): same statistics as the members,
  but it is **none of the 197 member series in any year**.
- Real ERA5, for comparison: 1524 mm/yr, std 193, std of 11-yr means 97,
  lag-1 0.32, monthly std 37–65 mm (file and members: 12.4 mm in every
  month), seasonal amplitude 61 mm, JJAS 38.5%. So neither the file nor the
  members carry observed within-year variability or the observed seasonal
  shape.

### Does the precip choice help against WGMS? (`precip_wgms.py`, `precip_wgms_plot.py`, 2026-10-30)

Fixed-geometry test on the 24 WGMS glaciers of 11-01 with ≥ 30 annual
balances in 1953–2020 (18 with winter/summer balances). v5 `lam8_jjas`
gdirs (complete L3, readable by the local OGGM; the incremental v7 ones are
not), whose temperature == the current shared HIST from 1900. Only the
precip of the climate file is swapped: ens148 (current shared random),
Mira's file, real ERA5 monthly, and 20 other random members. Each is
recalibrated (melt_f, prcp_fac and temp_bias of the gdir kept) to Hugonnet
2000–2020. Monthly MB summed into WGMS years (params.cfg has
`hydro_month_nh = 10`, so OGGM years are Oct–Sep already). ~12 min. Outputs:
`precip_wgms/{stats,mb,calib,summary}.csv`, `figs/precip_wgms{,_series}.png`;
gdirs in `_wd_precip_wgms/`.

Median over glaciers of r of the linearly detrended series:

| | ens148 | Mira | real ERA5 | 20 random members |
|---|---|---|---|---|
| annual (24) | 0.59 | 0.59 | 0.60 | 0.42–0.61 |
| winter (18) | 0.00 | 0.01 | 0.20 | −0.17–0.00 |
| summer (18) | 0.67 | 0.69 | 0.53 | 0.60–0.69 |

- **Annual balance: no gain from Mira's file** (better than ens148 at 16/24
  glaciers, median +0.045, but ens148 is one of the better random draws;
  vs a typical random member +0.06). Even real ERA5 does not improve it.
  RMSE is the same for all (median ~740–780 mm w.e.).
- **Winter balance cannot be validated with this forcing:** the HIST
  temperature puts the JJAS anomaly into all 12 months, so the model's
  Oct–Apr balance follows the summer heat (2003: about −2000 mm) and is
  ~1200 mm below WGMS on average. Only real ERA5 gives any skill (r 0.20,
  better at 18/18 glaciers).
- Summer: real ERA5 is worse (0.53), likely its real summer precip
  variability on top of a temperature without within-year variability.
- Conclusion: Mira's file adds nothing measurable for WGMS validation;
  keeping a random shared precip loses nothing.

## LAPrec vs ERA5 vs Mira vs the random members (`laprec.py`, `laprec_compare.py`, 2026-10-31)

`data/orig/laprec/LAPrec1871.v1.3.nc` (MeteoSwiss/ZAMG, monthly, 5 km LAEA,
1871–2023, constant station set; 2018–2023 preliminary). `laprec.py` reads
it (masks the −999 fill by hand) and samples it either as the mean of the
5 km cells in each 0.25° forcing cell or as the 5 km cell nearest a glacier.
`laprec_compare.py` (~1 min) -> `figs/laprec_compare.png`,
`series/laprec_compare_{stats,corr,clim}.csv`. Glacier-weighted, 1940–2023:

| | LAPrec 0.25° | LAPrec 5 km | ERA5 | Mira | members P50 (P5–P95) |
|---|---|---|---|---|---|
| annual mean (mm) | 1315 | 1465 | 1521 | 1549 | 1558 |
| CV annual (%) | 12.6 | 12.3 | 12.7 | 9.6 | 9.5 (8.2–10.6) |
| CV DJF / JJA (%) | 31 / 19 | 31 / 18 | 30 / 16 | 8 / 8 | 8 / 8 |
| CV single month (%) | 47 | 46 | 41 | 10 | 10 |
| std of 11-yr means (%) | 2.9 | 2.9 | 6.4 | 1.9 | 2.6 |
| trend (% per century) | +6.8 | +6.6 | +25 | −0.9 | ~0 |
| JJAS share (%) | 39.2 | 39.1 | 38.4 | 36.9 | 36.9 |
| r with LAPrec 0.25°: annual / DJF / JJA / monthly | | 1.00 | 0.81 / 0.94 / 0.76 / 0.93 | 0.88 / 0.36 / 0.26 / 0.25 | ~0 |

- **Mira's random members are white noise around ERA5's 1961–1990
  climatology** (their climatology == ERA5 1961–1990 to a few mm), with one
  anomaly per year in all 12 months. No LMR hydroclimate signal: the
  ensemble mean is flat (1554–1557 mm per century), the 31-yr ensemble-mean
  std equals pure noise, members are uncorrelated (r 0.00).
- So against observations they have **~25% too little interannual
  variability** (CV 9.5 vs 12.6%) and **4–5× too little seasonal/monthly
  variability**. Their seasonal shape is ERA5's, not LAPrec's.
- ERA5's interannual variability is real (r 0.93 monthly with LAPrec), but
  its trend is not: +25%/century vs +7% (ERA5 starts ~−19% in the 1940s).
- LAPrec is 14% drier than ERA5 at 0.25° (gauges, no undercatch
  correction); 4% at 5 km.
- LAPrec 1871–1900 has a very different seasonal cycle (Jan 65 / Oct 135 mm
  vs 90 / 104 in 1961–1990): real or early winter undercatch, unchecked.
- Coupling to temperature (LAPrec × BE, 1871–2023): JJA r −0.26, monthly
  JJAS anomalies −0.35, DJF +0.25 (HISTALP −0.01).

WGMS test (`precip_wgms.py` now also has `laprec` and `laprec5k`): detrended
r, median of the glaciers, annual / winter / summer: ens148 0.59 / 0.00 /
0.67; LAPrec 0.25° 0.59 / 0.23 / 0.48; LAPrec 5 km 0.60 / 0.28 / 0.50; ERA5
0.60 / 0.20 / 0.53. LAPrec improves the winter balance at 18/18 glaciers
and worsens the summer one at 17/18, like ERA5: with the JJAS-type
temperature, observed precip does not help the annual balance.

## NAT spread over the Alps and shifted NAT (`nat_spread_alps.py`, 2026-11-02)

The Alps-wide, glacier-area weighted version of `nat_spread_for_mira/nat_spread_hef.py`
(weights: round 7 subset, `ens_v8_adapbs_a5v10`). 197 newnat NAT members + the shared HIST
from 1850. Cache `series/nat_jjas_glacw_newnat_r7.csv` (~3 min to build).
- `figs/nat_spread_alps.png`: 31-yr mean range and across-member std (as the HEF figure:
  ~0.11 K before 1850, dip to ~0.05 K around 1870, ~0.20 K after 1950).
- `figs/nat_shift_alps.png` (1000–2005) and `nat_shift_alps_1750.png` (zoom): NAT shifted
  0.2 and 0.5 K cooler from 1850 (linear ramp 1850–1900, `DELTAS` env var), the forcing of
  the round 7 `perm_a5v10_shift-*` runs (built by `data/build_nat_shift.py` into
  `data/unstacked/lmr_seas_fullsplit_oldBE_newnat_shift-<d>/`; bit-identical to newnat
  before 1850). 0.2 K = 1.0× the post-1950 across-member std of the 31-yr mean, 0.5 K = 2.5×.

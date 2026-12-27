# lmr_gdirs_v8_202610

Region 11 L3 gdirs, the same set-up as v7 `sw_pf3.5_mf5_lam12` (elev
bands, λ12, border 240, consensus, prcp_fac 3.5, melt_f prior 5, OGGM master
`5e9f1332`, incremental gdirs on OGGM's `elev_bands_lambda12` L2), with
**LAPrec-based precipitation**. Static calibration only (informed three-step
with its own temp bias run); a transient calibration (AdaPBS) comes later.
Scripts are v7's (`common.sh`, `submit.sh`, `run_prepro.sh`,
`lmr_forcing.py` unchanged), see [../lmr_gdirs_v7_202610/README.md](../lmr_gdirs_v7_202610/README.md).

## Forcing: `data/unstacked/lmr_BE_on_all_laprec_v20261031/`

Made by `data/laprec_generator.py` (pool file) and
`data/build_laprec_precip.py <member>` (one HIST file per member).
- Temperature: Mira's BE_on_all strand (symlink), HIST **ens010**.
- Elevation: oldBE `elev.nc` (symlink).
- Precipitation, on Mira's 0.25° grid (mm/month -> kg m-2 s-1, noleap):
  - **1900–2023: LAPrec1871 v1.3**, mean of the 5 km cells in each 0.25°
    cell. Before 1900 LAPrec has a dry-winter seasonal cycle (DJF 16–17% of
    the annual total in the 1870s–1890s vs 18–23% later): not used.
  - **2024–2025: ERA5**, as ratio to its 1991–2020 climatology times the
    LAPrec 1991–2020 climatology.
  - **Before 1900: resampled LAPrec years.** Each year is a whole LAPrec
    calendar year of 1900–2023 (all months, all cells), as ratio to the
    1900–2023 climatology. It is drawn among the pool years in the same
    tercile of interannual JJAS temperature (glacier weighted, minus its
    31-yr centred mean, computed separately before / from 1850). Seeded by
    (member, year). The member's own draws before 1850 (== its NAT), one
    shared series (id 0, from the shared HIST temperature) in 1850–1899.
  - `ensemble/draws_hist_ens###.csv`: the source and pool year of every year.
- Cells without LAPrec take the nearest covered cell; all 3892 RGI 11-01
  glaciers are in covered cells (and in cells with an ERA5 point).

Checks (ens010, glacier-weighted, `build_laprec_precip.py` prints them):

| | generated 1–1849 | generated 1850–1899 | LAPrec 1900–2023 |
|---|---|---|---|
| annual mean (mm) | 1306 | 1298 | 1313 |
| CV annual / DJF / JJA / month (%) | 13.2 / 31.2 / 18.8 / 45.7 | 12.9 / 30.4 / 17.9 / 44.4 | 12.9 / 31.9 / 18.5 / 46.2 |
| JJAS share (%) | 38.9 | 39.6 | 38.8 |

- r(JJA P, interannual JJAS T): generated −0.32, LAPrec −0.40.
- All 124 pool years used before 1850 (6–26 times each, mean 15).
- NAT ens010 (generated with its NAT temperature) == HIST ens010 before
  1850, bit for bit.
- Calendar-year blocks (not Oct–Sep) so that HIST == NAT holds up to
  1849-12; cost: Oct–Dec and the next Jan–Apr are drawn independently
  (observed r −0.13; Oct–Apr CV 19.7% -> ≤ 21.2%).
- Smoke test (4 glaciers, 589409–589411): HEF climate == ens010 temperature
  exactly, precipitation == the forcing file (3e-6 mm) and == LAPrec over
  1900–2023 exactly.

## Experiment

| exp | tb / build1 / build2 |
|---|---|
| `pf3.5_mf5_lam12` | 589415 / 589416 / 589417 (submitted 2026-10-31) |

**DONE (2026-10-31):** all jobs COMPLETED (tb 5.5 min, build 2 + 8 min).
`compare_v7.py` -> `compare_v7.csv`, against v7 `sw_pf3.5_mf5_lam12` (11-01):

| | v8 LAPrec | v7 random (ens148 from 1850) |
|---|---|---|
| failed | 75 (5.6 km²; 73 init_present_time_glacier, 2 masks) | identical |
| prcp_fac, area-weighted / median | 3.35 / 3.57 | 3.39 / 3.59 |
| prcp_fac at the ±20% bound (% area) | 59 | 60 |
| melt_f, area-weighted / median | 5.55 / 5.0 | 5.44 / 5.0 |
| temp_bias, area-weighted / median | −0.39 / −0.36 | +0.21 / +0.17 |
| temp bias file, area-weighted | −0.06 | +0.46 |
| inversion volume (km³) | 127.7 | 127.8 |

- Per glacier, v8 − v7: temp_bias −0.60 area-weighted (P10/P90 −0.85 /
  −0.31); prcp_fac and melt_f unchanged in the median.
- So LAPrec's lower precipitation (14% below ERA5 / Mira at 0.25°) goes
  entirely into a ~0.6 K colder temp_bias: prcp_fac is pinned at 3.5 ± 20%
  and melt_f mostly at its prior.

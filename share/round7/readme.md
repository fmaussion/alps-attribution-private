# OGGM Alps runs, round 7: regional volume and area

Regional glacier volume (km³) and area (km²) of the European Alps (RGI 11-01), simulated
with OGGM and forced by the LMR-based HIST and NAT temperature ensembles. Prepared
2026-11-06 by Fabien Maussion.

## Download

```bash
wget -r -np -nH --cut-dirs=4 -R "index.html*" \
     https://cluster.klima.uni-bremen.de/~fmaussion/runs/lmr_2025/share/round7/
```

This creates a local `round7/` folder with the files below, about 3 MB in total.

## Files

All files are plain CSV. The first column is `year`, and there is one column per run.
Volumes are in km³ (3 decimals), areas in km² (2 decimals). Empty cells mean that the run
has already ended. Member ids have gaps: 033–036 and 047–050 do not exist.

| file | runs | years |
|---|---|---|
| `nat_volume_km3.csv`, `nat_area_km2.csv` | NAT ensemble, 197 members (`ens001`–`ens205`) | 1500 to the end of each member |
| `hist_volume_km3.csv`, `hist_area_km2.csv` | HIST strands, 192 members (the NAT ids without 201–205) | 1850–2025 |
| `conditional/state###_volume_km3.csv`, `conditional/state###_area_km2.csv` | conditional runs from one 1850 state: `hist` + `nat_ens001` … `nat_ens205` (198 columns) | 1850 to the end of each run |
| `conditional/states.csv` | the 5 states: 1850 quantile, 1850 and 2025 HIST values | |

## The runs

- **Start in 1500**, not 1000. The model starts from the present-day (RGI) glacier geometry,
  so treat **1500–1650 as spin-up** and do not use it.
- **Year convention:** the value for year Y is the glacier state on 1 January of Y, after
  the climate of year Y−1. HIST temperature ends in December 2024, so the last HIST value
  is 2025. Each NAT member stops one year after its GCM run ends (2005–2020), so the last
  NAT value falls between 2006 and 2021.
- **NAT ensemble** (`nat_*.csv`): each member is run from 1500 with its own temperature.
  Before 1850 a NAT member is identical to the HIST strand with the same number (same
  climate, same glaciers). The pre-1850 history of HIST strand `ens###` is therefore the
  `ens###` column of the NAT files before 1850.
- **HIST strands** (`hist_*.csv`): the same runs as the NAT members up to 1850, then the
  shared HIST climate after 1850. They differ after 1850 only through the glacier state
  each one inherits from its own pre-1850 history. They are cut to 1850–2025 here.
  Strands 201–205 arrived after these runs and are not included yet.
- **Conditional runs** (`conditional/`): 5 glacier states in 1850, taken from the HIST
  strands at the quantiles of the 1850 NAT volume. Each state is restarted in 1850 once
  with the HIST climate (`hist`) and once with each of the 197 NAT climates from 1850 on
  (`nat_ens###`). Within a file all columns are equal in 1850.

  | state | 1850 NAT volume quantile | volume 1850 (km³) | area 1850 (km²) |
  |---|---|---|---|
  | ens023 | min | 165.6 | 2831 |
  | ens007 | P25 | 180.6 | 3096 |
  | ens083 | median | 187.3 | 3147 |
  | ens169 | P75 | 194.9 | 3343 |
  | ens118 | max | 220.6 | 3735 |

## Model and forcing

- OGGM (`fmaussion/oggm@50c97b88`), RGI 6.0, mass balance calibrated per glacier with
  AdaPBS to Hugonnet et al. 2021 (2000–2020), RGI area and the inversion volume. The same
  calibration is used for all members.
- Temperature: HIST = the LMR "BE_on_all" strands (LMR before 1850, one shared series
  from 1850, equal to Berkeley Earth from 1900). NAT = the "newnat" members.
- Precipitation: LAPrec from 1900 and ERA5 for 2024–2025. Before 1900, and for the NAT
  members, years are resampled from LAPrec according to the member's temperature.
- **Glacier subset:** the 3814 glaciers that ran in every member (out of 3892 in 11-01),
  i.e. 99.1% of the RGI area (2070 of 2089 km²). All files use the same subset.
- **Area** is the area of the grid points with ice thicker than 2 m (OGGM's
  `area_min_h`), not OGGM's default `area`, which counts thin ice remnants.
- **Not corrected** for glaciers missing from the model. Compared with the Little Ice Age
  outlines we add +410 km² / +9.9 km³ for LIA outlines that have no RGI equivalent. These numbers
  are raw model output (not corrected).

## Read in Python

```python
import pandas as pd
nat = pd.read_csv('round7/nat_volume_km3.csv', index_col='year')
cond = pd.read_csv('round7/conditional/state083_volume_km3.csv', index_col='year')
```

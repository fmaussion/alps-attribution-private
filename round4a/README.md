# round4a

Runs from the [v6 gdirs](../lmr_gdirs_v6_202610/README.md): region 11, λ8,
forced by the **BE (1750–2024) + inflated LMR v2.1 (1–1749)** temperature
(`climate_analysis/build_be_lmr_forcing.py`). The same relation as round4 to
the v5 gdirs, but on the v6 OGGM (`fmaussion/oggm@80039cc`, no patch), hence
a folder of its own.

Per experiment: a per-glacier dynamic melt_f calibration
(`run_dynamic_melt_f_calibration` with the plain `dynamic_melt_f_run`: no
dynamic spinup, so no spinup cold bias; runs from 1000, Hugonnet 2000–2020
within 0.2 × its error, maxiter 40), then a run from year 1 to 2025 with the
calibrated melt_f. The climate is the one already in the gdirs.

## Runs

One per forcing variant. They differ only before 1750, by a constant shift
of the LMR part:

| output | forcing (`data/unstacked/`) | LMR shift |
|---|---|---|
| `output/lam8_be_lmr21_dyn` | `be_lmr21_v20261009` | none |
| `output/lam8_be_lmr21_off1750-2000_dyn` | `be_lmr21_off1750-2000_v20261009` | −0.14 K |
| `output/lam8_be_lmr21_off1750-1779_dyn` | `be_lmr21_off1750-1779_v20261009` | −0.38 K |

Each holds `lmr_mira_hist_reg11.nc` (per-glacier annual run, years 1–2025),
`dyn_calib_reg11.csv` (per-glacier calibration table, with the stop reason)
and `chunks/`. Same layout as `round4/sensitivity/output`.

## Layout

```
common.sh          settings (sources the v6 common.sh: same OGGM)
submit.sh          dyn array (40 chunks of 100) + merge, per experiment
run_dyn_slurm.sh   the array task
run_dyn.py         one chunk (a copy of round4/run_hist.py)
merge_chunks.py    chunk files -> one file (round4's)
compare.py         -> compare.csv, figs/volume_area.png
output/<exp>_dyn/
_logs/<exp>/       test_run/  _logs_test/
```

```
./submit.sh lam8_be_lmr21              # or several experiments
./submit.sh --test lam8_be_lmr21       # 4 glaciers, from the exp's test_run/ gdirs
AFTER=<jobid> ./submit.sh <exp>        # after the gdir build
python compare.py
```

## Results (2026-10-09)

`compare.py`: the three runs against round4's `lam8_jjas_dyn` (the
attribution run) and Reinthaler, on the 3666 glaciers which ran in all four
(99.3% of the area). LIA = per-glacier max over 1800–1875, summed.

| | no shift | −0.14 K | −0.38 K | lam8_jjas_dyn | observed |
|---|---|---|---|---|---|
| LIA area (km²) | 3011 | 3082 | 3228 | 3646 | 4211 |
| LIA volume (km³) | 191 | 195 | 204 | 237 | 281 |
| volume 1749 (km³) | 181 | 200 | 236 | 203 | |
| volume 1850 (km³) | 180 | 184 | 189 | 218 | |
| area 2003 (km²) | 2305 | 2317 | 2335 | 2266 | 2075 |
| dM 2000–2020 (Gt) | −35.1 | −35.3 | −35.7 | −35.6 | −33.5 |

- The LMR shift matters a lot before 1750 but is mostly forgotten by 1850.
- The LIA is smaller than in lam8_jjas_dyn because BE's JJAS of 1750–1899
  is ~0.25 K warmer than the LMR Seasonal based HIST forcing.
- Dyn calibration: ~70% of the area is a full success, median 7 iterations.

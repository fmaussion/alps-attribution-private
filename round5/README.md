# round5

Dynamic melt_f calibration of every v7 sensitivity config
([../lmr_gdirs_v7_202610](../lmr_gdirs_v7_202610/README.md)), so that all
configs match Hugonnet 2000–2020 and are compared on the same footing.

- OGGM `run_dynamic_melt_f_calibration` with the plain `dynamic_melt_f_run`
  (no dynamic spinup): runs from 1000 to 2025, from the RGI-date flowlines,
  maxiter 40, tolerance 0.2 × the glacier's Hugonnet error, OGGM's default
  min step 0.1. Only melt_f changes.
- **The calibration run itself is kept** (`hist_dyn_calib_reg11.nc`,
  1000–2025, final melt_f). Every iteration writes under the same suffix,
  and the last write is always the final melt_f run (also part successes and
  fallbacks). Checked: its 2000–2020 dmdtda (mass, over the RGI area, as
  OGGM computes it) == reference + mismatch of `dyn_calib_reg11.csv`
  exactly.
- No year-1 run by default (`RUN_YS=` in `common.sh`). Set it for configs
  that go into the attribution ensemble.

## Runs

`<run>` = a v7 experiment, optionally `_hugp` / `_hugm`: every glacier's
Hugonnet target shifted by ±108 kg m⁻² yr⁻¹ (the regional 2000–2020 σ of
RGI 11, `hugonnet_2021_regional_avg.csv`: −0.864 ± 0.108 m w.e. yr⁻¹);
hugp = less mass loss. The glacier's own error (the tolerance) is unchanged.

```
./submit.sh <run> [<run> ...]          # e.g. default default_hugp pf1.5
./submit.sh --test <run>               # 4 test glaciers, from test_run/ gdirs
AFTER=<jobid> ./submit.sh <run>        # wait for the gdir build
DYN_CHUNKS=3,17 ./submit.sh <run>      # redo chunks, then the merge
ONLY=merge ./submit.sh <run>
```

Output: `output/<run>/{hist_dyn_calib_reg11.nc, dyn_calib_reg11.csv,
chunks/}`.

## Notes

- Master's run output has `volume_ice` / `volume_firn` / `mass_kg`. Without
  the snow model the firn is 0 and mass = 900 × volume.

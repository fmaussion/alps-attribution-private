# round4

Historical runs (not gdirs) from the
[v5 gdirs](../lmr_gdirs_v5_202610/README.md): lmr_seas_fullsplit_oldBE, HIST
ens183, region 11. Each run starts from the model flowlines at the RGI date,
in year 1 of the forcing (year 0 is dropped in `data/unstacked`), and runs to
2025. The first centuries are a spinup, to be discarded.

The climate is not re-processed: the v5 gdirs already hold the ens183 HIST
forcing they were calibrated with (`climate_historical`). This was verified
against the source files.

Unlike round3, the runs are chunked: 40 chunks of 100 glaciers per
experiment, one array job each, then a merge job.

## Studies

- `sensitivity/`: one run per v5 experiment (default, pf1.5, pf3.5, mf3,
  mf7, mf9, centerlines, lambda6).

## Layout

```
common.sh          settings (sources the v5 common.sh: same OGGM + patch)
run_hist.py        one chunk: init from the v5 L3 gdirs, run_from_climate_data
run_slurm.sh       the array task
merge_chunks.py    chunk files -> one file, round3 layout
submit.sh          submits run + merge per experiment
preprocess_mira.py round3's, unchanged
<study>/output/<exp>/chunks/lmr_mira_hist_reg11_chunk###.nc
<study>/output/<exp>/lmr_mira_hist_reg11.nc
<study>/filtered/<exp>/*.csv      (preprocess_mira.py)
```

## Running it

```
./submit.sh sensitivity --test default     # chunk 39 only, into sensitivity/test_run/
./submit.sh sensitivity                    # all experiments
./submit.sh sensitivity mf7 lambda6        # or some
cd sensitivity && python ../preprocess_mira.py
```

## Notes

- Centerlines runs use `evolution_model = FluxBased`. This is set in
  `run_slurm.sh` from the v5 config, because oggm_prepro sets it at run time
  and does not store it in the gdirs.
- Expected: some tiny glaciers with very low melt_f grow out of their domain
  in the early centuries ("Glacier exceeds domain boundaries") and have no
  output. In the local test this was 5 of the 28 glaciers in chunk 39
  (0.18 km² in total). preprocess_mira.py keeps only glaciers with output and
  asserts > 99% area coverage, as in round3.

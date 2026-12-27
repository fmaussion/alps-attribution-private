# lmr_gdirs_v5_202610

Sensitivity set of RGI62 region 11 glacier directories (L3, border 160),
forced by `lmr_seas_fullsplit_oldBE`, HIST realisation **ens183**
(`monthly_hists_v20261001/ensemble/tp_monthly_ens183.nc` +
`ensemble/p_monthly_ens183.nc`). Each experiment is a delta from the default,
not a full matrix.

## Experiments

| exp | prcp_fac | melt_f | other | start |
|---|---|---|---|---|
| `default` | 2.5 | 5 | | L2 |
| `pf1.5` | **1.5** | 5 | | L2 |
| `pf3.5` | **3.5** | 5 | | L2 |
| `mf3` | 2.5 | **3** | | L2 |
| `mf7` | 2.5 | **7** | | L2 |
| `mf9` | 2.5 | **9** | | L2 |
| `centerlines` | 2.5 | 5 | **centerlines** | L2 |
| `lambda6` | 2.5 | 5 | **trapezoid_lambdas 6** | **L1** |

Every experiment is two runs, made from the same `config.sh` and
`params.cfg` (see `set_mode` in `common.sh`):

1. **temp bias run** (`temp_melt`, prcp_fac and melt_f fixed at the
   `params.cfg` values): L3 glacier statistics only, then `oggm_temp_bias`
   writes `<exp>/temp_bias/temp_bias.csv`.
2. **build** (`informed_threestep` with that file): L3 gdirs in
   `<exp>/RGI62/b_160/L3`.

So every config gets its own temp bias file. With the patch (see below),
`informed_threestep` uses the preset `prcp_fac` (free within ±20%), then
`melt_f` from its preset, then `temp_bias`.

`lambda6` starts from L1, so that the flowlines are rebuilt with the new
lambdas. Its L1 -> L2 step runs with OGGM master, while the other
experiments use the 2025.6 L2 files.

## Layout

```
common.sh        everything shared: forcing, levels, OGGM commit + patch, cpus
run_prepro.sh    the slurm stage script (one oggm_prepro call, + oggm_temp_bias)
submit.sh        submits one experiment
lmr_forcing.py   the custom climate task (round3/mira_forcing.py, OGGM 1.7 API)
oggm_informed_fixed_prcp_fac.patch
exps/<exp>/      config.sh params.cfg
  temp_bias/     RGI62/b_160/L3/summary, temp_bias.csv, temp_bias_summary.txt
  RGI62/b_160/   L3a (scratch), L3
  _logs/
```

## Running it

```
./submit.sh exps/default --test      # smoke test, into exps/default/test_run/
./submit.sh exps/default             # temp bias run, then the build after it
ONLY=tb ./submit.sh exps/default     # one of the two only
ONLY=build ./submit.sh exps/default
```

A temp bias run is one ~6 min job. A build is `START->3a` (4 chunks of 1000,
~3 min) then `3a->3` (~10 min). Once a build is done,
`exps/*/RGI62/b_160/L3a` is scratch and can be deleted.

## Differences from v4

- Stops at L3 (L4/L5 are not used), border 160 for both runs.
- OGGM upstream master (`e62389d4`) plus a patch instead of the
  `fmaussion/oggm@7a50398` fork. The patch has two hunks:
  - Upstream still refuses a preset `prcp_fac` with `informed_threestep`.
    This is the same fix as the fork, ported to `gdir.settings`.
  - A crash in `prepro_levels`: `get_lock` was only imported for RGI7C.
- The chunked prepro system (`--chunk-idx`, half level 3a).
- `oggm_temp_bias` replaces `decide_bias_mira.ipynb`. It reproduces the v4
  CSV exactly on the v4 statistics. Only 11-01 is used, because 11-02 is
  outside the LMR grid. Those ~35 glaciers fail calibration, as in v4.
- `lmr_forcing.py` calls `write_climate_file` (renamed in master).

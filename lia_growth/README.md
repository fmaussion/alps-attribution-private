# lia_growth: idealised LIA growth, OGGM bed geometry / Glen A vs Henz et al. 2025

Started 2026-11-06. Log and results: [../notes/lia_growth.md](../notes/lia_growth.md).

No LMR forcing, no calibration: each glacier starts from its RGI-date flowline (round 7 L5
gdir, a5v10 top particle) and grows under a slowly lowered steady MB (quasi steady state,
as Henz et al. did with IGM). The trajectory V(A) is compared with the LIA outline area
(R&P) and the Henz LIA volume, per outline (group sums for multi-glacier outlines).

Python (login node): `/home/users/fmaussion/.miniforge3/envs/oggm_env/bin/python` with
`PYTHONPATH=../lia_geometry/oggm_adapbs:../lia_geometry`,
`OGGM_DOWNLOAD_CACHE=/home/data/download OGGM_DOWNLOAD_CACHE_RO=1`,
`PROJ_DATA=/home/users/fmaussion/.miniforge3/envs/oggm_env/share/proj`,
`LAB_WD=/tmp/claude-10006/growth_wd`.

| file | what |
|---|---|
| `growth_lab.py` | configs (`CONFIGS`), per-point-λ inversion (`invert`), valley trapezoid (`valley`), `build` (RGI-date flowline + forward glen_a of a config), MB models (`lin`: Henz profile, control = ELA; `cmb`: OGGM MonthlyTIModel mean 1991–2020, control = dT), `grow` (lockstep group run, hold + ramp, stop rules, snapshots) |
| `targets.py` | sample (41 single-glacier outlines stratified by size + the 18 lia_geometry test outlines; 115 RGI glaciers) and targets -> `ids.txt`, `out/targets_outlines.csv`, `out/targets_rgi.csv`, `out/henz_hyps.pkl` (~1 min) |
| `run_growth.py <LIA_ID\|@file\|all> [--kinds] [--configs] [--nproc]` | one outline per worker -> `out/runs/<LIA_ID>.pkl` (`{'meta', (kind, config): {RGI: (yearly df, snapshots)}}`) |
| `run_slurm.sh <run_growth args>` | the same on a compute node (32 cpus, container + OGGM adapbs pip-installed) |
| `analyse.py` | metrics per outline (volume at the outline area vs the anchored target, ΔV from the end of the hold vs Henz ΔV, area at the target volume, AAR, gain beyond the RGI terminus and terminus elevation vs `lia_geometry/out/terminus_groups.csv`, ...) -> `out/metrics.csv`, `out/summary.csv`, `out/analyse.txt` (needs the gdirs for dx) |
| `plot.py` | `figs/summary.png` (rV and rdV per config), `figs/trajectories_{lin,cmb}.png` (V(A) of 6 outlines) |

Targets: `A_obs` = R&P outline area; `V_henz` = Henz volume; `V_anch` = OGGM RGI-date
volume + (Henz LIA − Henz today), Henz today = their bed (AW3D30 − Cook 2023 thickness)
under the gdir's COPDEM in the RGI mask (the standing rule: volume changes, not absolute
volumes).

Gotchas:
- A forward-only glen_a change thickens / thins today's glacier during the hold: compare
  configs with rdV (gain from the end of the hold), not only with the volume at the area.
- `run_growth.py` merges into an existing `out/runs/<LIA_ID>.pkl`, so extra configs can be
  added later (`--configs`).
- A group's members run in lockstep (same control each year), starting at the control that
  balances the group's RGI-date flowlines; one member leaving its domain stops the group.
- The `cmb` ELA needs ~−3 to −4 K below today's balance to reach Henz ELA − 350 m: the
  runs stop on the targets (1.5 × A_obs and 1.5 × the larger volume target) instead.
- OGGM's elevation-band inversion with λ12 makes ~60% of HEF's points rectangles (λ 0);
  `alpha` replaces them with a trapezoid of bottom width α·w; glen_a is refit to the same
  volume, so every config starts with the same RGI-date volume and area.

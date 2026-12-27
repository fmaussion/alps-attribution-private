# round8: our own LMR ensemble (wider low-frequency spread), conditional attribution

Round 7's set-up (AdaPBS round 2 L4 tree `pf3.5_mf5_lam12_adapbs_a5v10`, OGGM
`fmaussion/oggm@50c97b88`, runs from 1500) with the forcing of
`data/unstacked/lmr_ens_v20261105/` (README there):
- LMR: 200 members, years 1–1849, per offset scale `lmr_mc0.0` (Mira's characteristics, our
  seed: the acceptance test), `lmr_mc1.0` (+ low-frequency offsets from the LMR v2.1 MC-run
  covariance), `lmr_mc1.5`;
- HIST: one series from 1850; NAT: Mira's 197 members from 1850.
The OGGM bed-geometry changes (notes/lia_geometry.md) are not in: to redo when they are.

## Scripts

| | |
|---|---|
| `common.sh` | round 7's + the round 8 forcing (`LMR_SCALE`, default 1.0) |
| `forcing8.py` | `process_lmr_hist`: LMR member (< 1850) + HIST, one climate file (source name `lmr_mira`, the calibration's) |
| `submit_ens.sh`, `run_ens_slurm.sh`, `run_ens.py` | ensemble: every LMR member + HIST from 1500 -> `output_ens/lmr_mc<s>/lmr_mira_hist_ens###_reg11.nc` (round 7 names: `round7/merge_ens.py`, `preprocess_ens.py` work unchanged) |
| `preprocess_ens.py` | copy of round 7's -> `filtered_ens/lmr_mc<s>/` (HIST CSVs only; the NAT ones are empty) |
| `pick_states.py` | the 5 states: min / P25 / median / P75 / max of the 1850 volume of the LMR members |
| `states/` | `submit_states.sh`, `build_states.py` (copy of v8's with forcing8): L5 state tree `states/mc<s>_1850` |
| `perm/` | `submit_perm.sh`, `run_perm_slurm.sh` (round 7's `run_perm.py`, NAT from `lmr_ens_v20261105/nat`), `preprocess_perm.py` (copy; subset + pre-1850 from round 8) |
| `attribution/attr_fraction.py` | copy of round 7's: states from the LMR members, NAT always the permutation runs -> `attribution/figs/attr_fraction_lmr_mc<s>_perm_mc<s>_ref2025.*` |
| `plot_lia_max.py` | round 7's LIA figure per scale (`NAME=lmr_mc<s>`), common y axis -> `figs/lia_max_{volume,area}_<NAME>.png` |
| `plot_forcing_spread.py` | 31-yr running mean NAT / HIST trajectories, all scales, + std over time -> `figs/forcing_spread_alps{,_1700}.png` |
| `run_all.sh` | the whole chain for one scale, from the login node (`LMR_SCALE=1.0 nohup ./run_all.sh > _logs/run_all_mc1.0.log 2>&1 &`; `START=2/3` to skip done steps) |

## Smoke tests (2026-11-05, chunk 8, 4 glaciers incl. HEF)

- Forcing: the HIST part of the concatenated climate == round 7's HIST ens010 from 1850, T
  and P bit for bit.
- Ensemble (members 001, 002 of mc1.0): runs 1500–2025, no NaN; 2000 / 2025 volume equals round
  7 ens010's (1.243 / 0.691 km³ on the 4 glaciers), 1850 1.81 / 1.92 (ens010 1.93).
- States: run to 1850 and HIST from the state == the ensemble run (0.0).
- Permutation: states 001 / 002 × NAT 023 / 118 run 1850 -> NAT end (2013 / 2015).

## Runs (submitted 2026-11-05 ~01:15, three `run_all.sh` chains)

| scale | ensemble | states | perm | log |
|---|---|---|---|---|
| mc1.0 | 593692 | 594364 (142 192 113 145 129) | 594972 | `_logs/run_all_mc1.0.log` |
| mc0.0 | 593909 | 594815 (051 102 077 039 101) | 595117 | `_logs/run_all_mc0.0.log` |
| mc1.5 | 593910 | 595206 (142 182 086 084 129) | 595812 | `_logs/run_all_mc1.5.log` |

`attr_fraction.py` forces `WINDOW=1800_1875` before importing round 6's `validate.py`: GNU
screen sets `WINDOW=0` in the login shell, and the first mc1.0 attribution died on it
(`area_max_0`). Rerun by hand on 2026-11-05.

## Results

| scale | conditional share 2025, Reinthaler + NAT combined: median (16–84%) |
|---|---|
| round 7 (`perm_a5v10`) | 52% (41–69) |
| mc0.0 | 53% (41–69) |
| mc1.0 | 53% (41–70) |
| mc1.5 | 53% (41–70) |

LIA spread, per-state shares and discussion: `notes/round8.md`.

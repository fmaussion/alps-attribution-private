# round6: NAT permutation runs (conditional NAT ensembles)

Each 1850 glacier state of a state tree
([../lmr_gdirs_v7_202610/states](../lmr_gdirs_v7_202610/states/README.md))
is restarted with every NAT climate, so that each state gets its own natural
counterfactual: 197 runs from the same 1850 glaciers. The HIST strand of
each state (the L5 run, same restart) is copied next to them. See CLAUDE.md,
"NAT permutation experiment".

## `output/perm_pf3.5_mf5_lam12/`

- Gdirs: the L4 state tree `sw_pf3.5_mf5_lam12_1850` (on `exps/
  sw_pf3.5_mf5_lam12` L3; dyn melt_f of `round5/output/
  sw_pf3.5_mf5_lam12_ys1500`). OGGM 5e9f1332, as v7.
- States (start of 1850): ens123 / 023 / 117 / 054 / 178 (min / P25 /
  median / P75 / max of the 1850 volume in the 197 NAT runs of
  `round5/output_ens/ens_pf3.5_mf5_lam12`), ens010 (calibration member),
  ens041.
- NAT climates: all 197 newnat members (T `lmr_seas_fullsplit_oldBE_newnat`,
  own P `lmr_seas_fullsplit_oldBE`), as the round5 ensemble. The runs end
  with their climate (2006 / 2010 / 2013 / 2015 / 2021).
- Files:
  - `perm_state###_nat_ens###_reg11.nc`: state ### + NAT climate ###,
    1850 -> end (volume, volume_bsl, area, area_min_h, length; 3892
    glaciers, the 11-01 ids as round5).
  - `perm_state###_hist_reg11.nc`: the HIST strand of the state, 1850–2025
    (copied from the state tree's `runs/`; its yearly geometry for
    committed-loss runs is in the L5 of the state tree).
  - `members.txt`: the NAT climates.
- **Use these HIST files (not the round5 ensemble HIST) against the
  permutation runs**: they start from the same restart. The restart differs
  from the continuous round5 runs for ~40–50 tiny glaciers per member
  (regionally ≤ 0.0085 km³).

## Usage

```
./submit_perm.sh <v7 exp> <state tree> <name> [--test]
./submit_perm.sh sw_pf3.5_mf5_lam12 sw_pf3.5_mf5_lam12_1850 perm_pf3.5_mf5_lam12
```

Then the merge, on the login node (printed by submit_perm.sh):
`round5/merge_ens.py <out> 40` + `collect_hist.py <out> <state tree dir>`.
A slurm merge job (`MERGE_JOB=1`) sat > 20 min without merging a single
file in the test; on the login node the test merged in 10 s.
`check_perm.py <out>`: the twin runs (state i + NAT i) vs the round5
ensemble NAT, plus a per-state summary.

One array task = one chunk of 100 glaciers × a batch of 20 NAT climates;
each climate is written once and run from all 7 states (140 runs / task).
400 tasks for 197 NAT. `TASKS=ids` reruns tasks, `MEMBERS=file` a subset.

## Checks

Smoke test (`--test`: chunk 8, 4 glaciers incl. HEF, NAT 010 and 041 × 7
states, 2026-10-26): runs in 1 min; the twin runs (state010 + NAT010,
state041 + NAT041) == the round5 ensemble NAT (no glacier > 1e-4).

## Analysis

- `preprocess_perm.py <name>` -> `filtered/<name>/{volume_km3,area_km2}_
  perm_reg11.csv` (regional volume / area_min_h on the round5 common subset,
  one column per run), `n_missing_reg11.csv`. ~1 min.
- `attribution/regional_conditional.py` (NAME, ENS, WINDOW) -> per state
  `figs/regional_{volume,area}_conditional_state###_<NAME>_w15.png`, the
  summary `figs/regional_snr_conditional_<NAME>_w15.png` and
  `figs/snr_conditional_<NAME>_w15.csv`. Result (2026-10-26): the
  conditional SNR is the same for all 7 states (volume ToE 1997, SNR 2021
  4.72–4.77), unlike the current method (ToE 1948–2007, SNR 2021 3.5–5.7).
  See CLAUDE.md.

## Committed loss of the HIST strands (`submit_commit.sh`, `run_commit.py`)

From the L5 geometry of each HIST strand in 2025 (start of the year), OGGM's
`run_random_climate` on the strand's HIST climate, years 2004–2024 (y0 2014,
halfsize 10; the climate ends in 2024), `unique_samples=True` (each year
once per 21-yr cycle; not OGGM's default), 150 years, seeds 0–4 (one seed =
the same year sequence for all glaciers). Output
`output/commit_pf3.5_mf5_lam12/commit2025_state###_seed#_reg11.nc`
(years 2025–2175). Merge on the login node; `check_commit.py <out> <perm
dataset>` checks the start volume against the HIST strand and prints the
volume after 50 / 100 / 150 years. `COMMIT_START`, `COMMIT_Y0`, ... change
the set-up (see the script header). The first run (job 588434) did all 7
strands; the default is now ens010 only (`STATES=` for more): the strands
are identical to < 0.1% in the smoke test.

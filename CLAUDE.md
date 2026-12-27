# lmr_2025

OGGM glacier runs over the Alps (RGI 11-01) forced by Mira's LMR-based HIST / NAT
temperature ensembles, for detection and attribution of glacier loss since the LIA.
Paper theme: when anthropogenic loss emerges vs the total industrial-era attribution.

**This file holds instructions only. The project log is in `notes/`** (table at the end):
what was run, results, job ids, and the reasoning behind each decision.
- Before working on an older round, a gdir version or a past result, read its note.
- New progress, results and job ids go into the matching note (or a new one, added to the
  table), not here. Only a new standing rule or a change to the current pipeline goes
  into this file, and the Status section is kept to a few lines.

## Environment

- Python: call `/home/users/fmaussion/.miniforge3/envs/oggm_env/bin/python` directly
  (`goconda` / `mamba activate` do not work in a non-interactive shell).
- Heavy runs go through slurm, in the containers in `~/images/`. Each `submit*.sh`
  prints its job ids and the follow-up command.
- Merge on the login node, not in a slurm job: python imports over NFS on the compute
  nodes take minutes per process.
- `_sample_data/` holds the salem / OGGM sample data. The run scripts symlink it into each
  job's fake `$HOME`. Update it when the OGGM commit or the container changes.
- Gdirs are read from disk through a cache link
  (`wd/cache/cluster.klima.uni-bremen.de/~fmaussion -> /home/www/fmaussion`) plus
  `OGGM_DOWNLOAD_CACHE=/home/data/download`.

## data/

- `data/orig/<round>/`: netCDF files as delivered (`(lon, lat, month, year)` grid,
  members as `<base>_ens###.nc`).
- `data/unstacked/<round>/`: `(lat, lon, time)` files with fixed units, made by
  `data/unstack.py <in> <out>`. Year 0 is dropped. Variable mappings are config only
  (`VARIABLES` / `STATIC_VARIABLES` at the top of the script).
- Current forcing:
  - HIST T: `lmr_seas_fullsplit_oldBE_BE_on_all/ensemble/tp_monthly_ens###.nc` (205
    strands; 197 are used, the 8 without NAT are not: `members_hist.txt`). Each
    strand is its own NAT member before 1850 and one shared series from 1850 (== BE
    from 1900). JJAS type: one anomaly for all 12 months.
  - NAT T: `lmr_seas_fullsplit_oldBE_newnat/ensemble/tp_nat_monthly_ens###.nc`
    (197 members; they end in 2005–2020, the GCM run lengths).
  - Precip: `lmr_BE_on_all_laprec_v20261031/` (HIST: LAPrec from 1900, ERA5 2024–25,
    resampled LAPrec years before; NAT in `nat/`, resampled). NAT == HIST before 1850.
  - Shifted NAT: `lmr_seas_fullsplit_oldBE_newnat_shift-<d>/` (`data/build_nat_shift.py`).
  - **Round 8 forcing (not the paper forcing, see the standing rules)** `lmr_ens_v20261105/` (`data/build_lmr_ens.py`, README there): our own
    LMR ensemble to 1849 (200 members, Mira's central + her noise structure with our seed +
    low-frequency offsets from the LMR v2.1 MC runs, scales `lmr_mc0.0/1.0/1.5`), `nat/` (her
    197 from 1850), `hist/` (one series from 1850). LMR and NAT members are not paired.
- How Mira builds the forcing is from a paper in prep: do not distribute.

## Current pipeline (round 7)

1. `lmr_gdirs_v8_202610/exps/pf3.5_mf5_lam12`: L3, static calibration on ens010 T +
   LAPrec, λ12, border 240, consensus volume, OGGM 5e9f1332.
2. `adapbs/`: AdaPBS calibration (melt_f, prcp_fac, temp_bias) to Hugonnet 2000–2020,
   RGI area (5%, `area_min_h`) and inversion volume (10%). Results in
   `adapbs/out_region_v8_a5v10/`, with every particle kept. L4 tree with the top particle:
   `lmr_gdirs_v8_202610/adapbs/pf3.5_mf5_lam12_adapbs_a5v10/`.
3. `round7/`: 192 HIST + 197 NAT from the L4, from 1500 (dev only; paper runs will start
   ~1000). OGGM `fmaussion/oggm@50c97b88`. `output_ens/<name>/`, `filtered_ens/<name>/`.
4. Conditional attribution: L5 state tree `lmr_gdirs_v8_202610/states/a5v10_1850/`
   (1850 glaciers + HIST run per state), then `round7/perm/`: each state × every NAT
   climate from 1850. Then `round7/attribution/attr_fraction.py` (`PERM` env var).
5. `round8/` (2026-11-05): the same gdirs with the round 8 forcing: LMR member + HIST from
   1500, states = 1850 volume quantiles of the LMR members, permutation runs (`run_all.sh`).

See `round7/README.md`, `round8/README.md`, `lmr_gdirs_v8_202610/README.md`, `adapbs/README.md`.

## Standing rules (user decisions)

- **Mira's series are the authoritative forcing of the paper (2026-12-27)**, also before
  1850: the current HIST / NAT sets above. Our own LMR ensemble (round 8) is at most a
  sensitivity analysis. Two known issues are accepted and go into the paper's narrative,
  not fixed in the data: before 1850 the members are one central LMR summer series plus
  independent year-to-year noise (not a true uncertainty), and the variability changes
  over the 1850–1900 blending period. No open question to Mira (`notes/forcing_history.md`).
- **Round 9 is a fresh start (2026-12-27)**: new gdirs with the latest OGGM, cleaner code.
  Rounds 1–8 are frozen: do not repair or extend them, use them as the reference only.
  New code imports nothing from them. Shared methods live in `alps_attr/` (one place per
  method, with tests against round 7: `.cluster_env/run.sh python -m pytest alps_attr -q`).
  Exploration goes into its own dated folders, never imported by the pipeline. When
  round 9 stands, rounds 1–8 and gdirs v1–v8 move to `_archive/` in one step.
- **The attribution is always conditional** (permutation runs), never against the full
  NAT ensemble. Use 5 states, the 1850 NAT volume quantiles: ens023 / 007 / 083 / 169 / 118.
- Each config gets its own temp bias file; never share one between configs.
- 11-02 (Pyrenees) is excluded.
- LIA comparisons:
  - Use the per-glacier max over 1800–1875, summed, with `area_min_h` (> 2 m), not
    OGGM's `area`.
  - Use the additive outline correction of `round6/lia_validation/validate.py`: minus
    the ice on remnant glaciers, plus the not-modelled outlines (+410 km² / +9.9 km³).
  - Reference: 4248 ± 217 km² / 285 ± 44 km³.
  - **LIA volume reference (2026-11-05): Henz et al. 2025** (`data/LIA_IGM_thicknesses/`,
    IGM to the R&P outlines, 283 ± 42 km³, per outline by LIA_ID, plus ELAs). Compare per
    outline / size class (`lia_ela/volume_by_size.py`).
- Rank configs by LIA area, ΔV LIA -> 2015 (Reinthaler −180 ± 39 km³) and the area
  ratio. Never rank by absolute LIA volume or the Reinthaler 2015 volume. In
  absolute-volume plots, anchor the reference on the run's own volume.
- Attribution share uses Reinthaler ΔV minus the missing outlines (170.1 ± 39 km³). Give
  ranges as 16–84%.
- Present-day references:
  - Hugonnet regional uncertainty from `hugonnet_2021_regional_avg.csv` (12.5%, not
    independent); the Hugonnet line is anchored on the modelled 2000 volume.
  - Paul et al. 2020: area 2003 -> 2015, −14.0 ± 2.9%.
- Plots start in 1650 (spin-up from the 1500 start). LIA plots show HIST only: NAT
  after 1850 is misleading there.
- Dynamic / AdaPBS calibration: parameters may deviate from the static calibration.
  The LIA area deficit (~−11%) is accepted for now.
- Not done yet: the volume of vanished glaciers in the outline correction.

## Status (2026-11-05, updated 2026-12-27)

- `perm_a5v10` done: conditional share 2025 = 52% (16–84% 41–69).
- Shifted-NAT test (NAT cooler from 1850, ramp to 1900): share 2025 52 / 65 / 86% for
  0 / 0.2 / 0.5 K (`perm_a5v10_shift-<d>`). The hypothesis holds: ~+7 points per 0.1 K.
  Figures: `round7/attribution/figs/nat_shift_effect.png`,
  `climate_analysis/figs/nat_shift_alps*.png`.
- Next: commitment runs from the L5 HIST geometries; paper runs from ~1000.
- Round 8 (2026-11-05, `notes/round8.md`): our own LMR ensemble. mc0.0 reproduces round 7.
  The offsets widen the LIA spread (mc1.0 area P5–P95 2893–4126 km²), but the share stays
  53% (41–70) for every scale.
- LIA ELA (2026-11-05, `notes/lia_ELA.md`): OGGM's LIA ELA matches Henz et al. within
  ~30 m and ΔELA to 1971–90 matches WGMS. The LIA geometry is wrong: AAR 0.60 vs 0.69,
  13–18% too thin. The ablation gradient is too flat vs WGMS on glaciers > 3 km² (~0.65), but
  steepening it (precip gradient, lapse rate, snow model) does not fix the LIA volume (ΔV shrinks).
  Alps-wide (1741 outlines, 2026-11-09): level OK (−44 / −11 m median / area-wt), per-glacier
  pattern is geometry only; regional contrast ×1.3 and small glaciers ~100 m too low.
- LIA growth (2026-11-06, `notes/lia_growth.md`): pure geometry test. At the outline area OGGM
  (ref) has 0.72 × the target volume and 0.56–0.60 × Henz's ΔV; 95% of its area gain is beyond
  today's terminus (outlines 43%). Best: no rectangle + valley λ4 (ΔV 0.74–0.89, terminus
  ±30 m). Glen A: right shape but the extra volume is in today's glacier. > 10 km² stay at ~0.5–0.6.
- HIST strands 201–205 are in the forcing since 2026-12-27 (197 HIST = 197 NAT). Rounds 7
  and 8 were run with 192 HIST members; the next ensemble takes 197.
- The folder is a git repository since 2026-12-27 (text files only, see `.gitignore`;
  remote `fmaussion/alps-attribution-private`). `.cluster_env/run.sh` exists.
- `alps_attr/attribution.py` (2026-12-27): conditional share, share with the observed LIA
  state, SNR, time of emergence. Reproduces round 7 (7 tests). Not rewritten yet: the LIA
  outline comparison (`round6/lia_validation/validate.py`), merging of run outputs, figures.
- The forcing build scripts in `data/` no longer read the old forcing round or round 5
  (`glacier_weights.csv` and `elev.nc` are in the forcing folders). They still import
  `climate_analysis/laprec.py`.

## notes/: the project log (moved verbatim from this file on 2026-11-02)

| file | content |
|---|---|
| `notes/rounds3-4_v5.md` | round 3 HIST realisations, v5 sensitivity gdirs, round 4 (dyn calibration, the OGGM step bug, lam8_jjas_dyn attribution, crew meeting 2026-10-19), round4/validation (HEF) |
| `notes/forcing_history.md` | climate_analysis (BE+LMR, ERA5, LAPrec precip decisions), v6 / round4a, the newnat NAT, the BE_on_all strands, the open question on the 1850–1885 shared series |
| `notes/rounds5-6_v7.md` | v7 sweep and calibration-member saga, the talk plan, the round 6 permutation experiment and its results (shares, committed loss), round6/glaciers, round6/lia_validation |
| `notes/adapbs_v8_round7.md` | AdaPBS handover and cluster runs, WGMS tests, v8 gdirs, the regional AdaPBS rounds 1 and 2, round 7 (ensembles, LIA figures, attribution, shifted NAT) |
| `notes/round8.md` | round 8: our own LMR ensemble (scales 0 / 1 / 1.5), LIA spread, conditional shares, choices to review |
| `notes/lia_geometry.md` | OGGM geometry at the LIA: valley reach (terminus elevation vs the outlines), model levers (valley / glacier λ, rectangular fallback, Glen A, lapse rate, precip gradient, snow model, centerlines) on 18 glaciers and a 370-glacier sample with AdaPBS recalibration (`lia_geometry/`) |
| `notes/lia_forcing.md` | LIA climate experiments from `lia_geometry/`: bigger LIA state, member lengths vs Leclercq, pre-1850 cooling and LMR MC anomalies (Alps-wide forcing set v1), ELA; led to round 8 |
| `notes/lia_growth.md` | idealised LIA growth (no LMR, slow MB ramp from the RGI-date glacier, Henz linear MB and OGGM 1991–2020 MB): bed geometry / Glen A configs (no rectangle, λ per elevation, valley λ, bed depth) vs the outline area and Henz volume on 58 outlines (`lia_growth/`) |
| `notes/lia_ELA.md` | OGGM LIA ELAs vs Henz et al. 2025 (steady-state ELAs), balanced-budget ELAs per geometry / MB profile, hypsometry (AAR), MB gradients and ELAs vs WGMS profiles, ΔELA, round 7 LIA volume vs Henz by size class (`lia_ela/`) |

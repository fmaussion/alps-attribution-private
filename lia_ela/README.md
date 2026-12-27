# lia_ela: OGGM ELAs at the LIA vs Henz et al. 2025, and MB gradients vs WGMS

Started 2026-11-05. Log and results: [../notes/lia_ELA.md](../notes/lia_ELA.md).

Python: `/home/users/fmaussion/.miniforge3/envs/oggm_env/bin/python` with
`PYTHONPATH=../lia_geometry/oggm_adapbs:../lia_geometry`,
`OGGM_DOWNLOAD_CACHE=/home/data/download OGGM_DOWNLOAD_CACHE_RO=1`,
`PROJ_DATA=/home/users/fmaussion/.miniforge3/envs/oggm_env/share/proj`,
`LAB_WD=/tmp/claude-10006/ela_henz_wd` (if a run dies mid-extraction, delete its
`per_glacier/`).

| script | what |
|---|---|
| `ela_henz.py [nproc]` | per glacier of `ids.txt` (LIA outline group): Henz ELA, OGGM climatic ELAs by period, balanced-budget ELAs (Henz / OGGM profile × Henz / OGGM LIA geometry), WGMS yearly ELA + ablation gradient vs OGGM. 45 glaciers in ~1 min -> `out/ela_henz.csv`, `out/wgms_ela.csv`, `out/profiles.pkl` |
| `analyse.py` | tables -> `out/analyse.txt` (stdout), `out/summary_lia.csv`, `out/summary_wgms.csv` |
| `volume_by_size.py [member]` | round 7 LIA area / volume per LIA outline group vs Henz, by size class -> `out/volume_by_size_ens<m>.csv` |
| `plot_hyps.py` | `figs/lia_hyps_ela.png`: HEF / Aletsch hypsometry (Henz, OGGM LIA, OGGM RGI date) + ELA scatter |

Inputs: `data/LIA_IGM_thicknesses/` (Henz CSV + rasters, same LIA_ID as the Reinthaler
outlines), `data/inventories/lia_rgi6_links.csv`, `lia_geometry/out/geometry_*.pkl`
(round 7 L5 geometry; its volumes are width × thickness, ~35% too high, so don't use
them), WGMS profiles from the OGGM sample data (`wgms/mb_profiles`).

Step 2 (gradient levers):

| script | what |
|---|---|
| `gradient_configs.py wgms [nproc]` | every particle of `adapbs/out_wgms_v8_pf35` (32 WGMS glaciers): gradient / ELA on the WGMS bands, LIA and 2000–19 gradients, target z-scores -> `out/grad_wgms_particles.csv` (~45 min on 8 procs) |
| `gradient_configs.py levers [nproc]` | top 20 particles of the MB lever calibrations (`lia_geometry/calib`, ref / tg50 / tg80 / pg05 / pg10 / snow / wide), 18 test glaciers -> `out/grad_lever_particles.csv` (~3 min) |
| `analyse_grad.py` | tables -> `out/analyse_grad.txt`, `out/grad_wgms_summary.csv`, `out/grad_lever_summary.csv` |
| `lia_volume_levers.py` | LIA area / volume / thickness and ΔV LIA -> 2003 per lever config (from the stored calibration series) vs ref and Henz -> `out/lia_volume_levers.csv` |

Gotchas: the lapse rate of an existing MonthlyTIModel is `mb.grad` (set at init from the
settings); changing `temp_default_gradient` afterwards does nothing. The snow model is
evaluated on a dummy rectangular flowline over the height grid, years in sequence.

Step 3 (2026-11-09, profiles and Alps-wide ELA):

| script | what |
|---|---|
| `plot_profiles.py` | OGGM 1800–1849 MB profiles (ens118 / ens010) vs the Henz linear profile, 45 glaciers -> `figs/lia_mb_profiles_45.png`, `figs/lia_mb_profiles_summary.png`, `out/mb_profile_gradients.csv` |
| `ela_all.py [nproc]` | climatic ELA per period + LIA gradients for every RGI glacier of the L5 state tree (members 010 + 5 states; the files are pulled through the L5 -> L1 delta chain into a temp dir, `ELA_TMP`) -> `out/ela_all_rgi.csv` (~8 min on 8 procs) |
| `analyse_all.py` | confident LIA outlines (≥ 90% of the RGI group inside, ≤ 10% leak), RGI-area-weighted OGGM ELA vs Henz: stats, regions, sun angle, size, geometric-ELA benchmark -> `out/analyse_all.txt`, `out/ela_all_lia.csv`, `out/ela_all_lia_ens118_confident.csv`, `figs/lia_ela_alps.png` |

Step 4 (2026-11-09, WGMS profiles):

| script | what |
|---|---|
| `wgms_gradients.py` | every Alpine WGMS glacier with ≥ 10 profile years (36; 11-02 excluded): OGGM (ens010) on the same bands and years, yearly + mean-profile ablation / accumulation gradients -> `out/wgms_grad_years.csv`, `out/wgms_grad_glaciers.csv`, `out/wgms_mean_profiles.pkl` (13 s) |
| `plot_wgms_grad.py` | `figs/wgms_profiles.png` (mean profiles, 36 panels), `figs/wgms_gradients.png` (ablation scatter, ratio vs size, accumulation) -> `out/wgms_gradients.txt` |

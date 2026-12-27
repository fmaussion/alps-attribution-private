# lia_geometry: valley reach at the LIA and OGGM model levers

Started 2026-11-03. Log, results and job ids: [../notes/lia_geometry.md](../notes/lia_geometry.md).

Python: `/home/users/fmaussion/.miniforge3/envs/oggm_env/bin/python` with
`PYTHONPATH=oggm_adapbs` (clone of fmaussion/oggm@adapbs, 6af974ca; the installed OGGM
can't read the delta gdir trees), plus
`OGGM_DOWNLOAD_CACHE=/home/data/download OGGM_DOWNLOAD_CACHE_RO=1`
`PROJ_DATA=/home/users/fmaussion/.miniforge3/envs/oggm_env/share/proj`.

## Region-wide: terminus elevation and area gain vs the LIA outlines

| script | what |
|---|---|
| `extract_geometry.py [nproc]` | reads the L5 state tree (states/a5v10_1850) for all 11-01 glaciers: flowline at the RGI date, 1850 and the 1850–1875 max-area year of the 5 states; LIA outline + group RGI outlines on the gdir DEM. ~40 min -> `out/geometry_<bundle>.pkl` |
| `terminus_analysis.py` | per LIA group: terminus lowering LIA − RGI, area gain below / above the RGI terminus elevation, obs vs model. `VERT=rgi` (default, like for like) or `own` -> `out/terminus_*.csv`, `figs/terminus_<state>[_own].png` |

## Single glaciers: levers + AdaPBS recalibration

| script | what |
|---|---|
| `glacier_lab.py <RGI> [lever=value ...]` | one forward run 1500–2025 from the AdaPBS a5v10 L4 (top particle, ens010) with levers: `lam_ds`, `w0_min` (valley trapezoid), `lam_gl` (glacier λ, re-inversion), `adapt` (no rectangular fallback: near-V trapezoid), `glen_a_fac`, `temp_grad`, `pgrad`, `snow`, `melt_f / prcp_fac / temp_bias` |
| `lab_calib.py <RGI> <tag> [lever=value ...]` | AdaPBS with the a5v10 options and those levers -> `calib/<RGI>_<tag>.nc` |
| `run_lab_slurm.sh "<ids>" <tag> [levers]`, `submit_lab.sh [config ...]` | slurm: the configs (table in submit_lab.sh) × `test_ids.txt` (17 Leclercq glaciers + Aletsch), 2 jobs per config |
| `lab_analyse.py [config ...]` | fit, LIA terminus / area, retreat vs Leclercq per config -> `calib/lab_summary.csv`; `plot_lengths()` -> `figs/lab_lengths.png` |
| `lab_hypso.py cfg ...` | reruns the top particles with geometry: LIA area gain below / above the RGI terminus elevation -> `calib/lab_hypso.csv` |
| `member_lengths.py` | Leclercq length changes of all 192 round 7 HIST members (no runs) -> `members/` |

More levers in `glacier_lab.py`: `member` (state climates of the L5 tree), `tpert`
(pre-1850 temperature perturbation series), `cl` (centerlines, `setup_centerlines()`),
`vol_fac` (inversion volume factor). `lab_calib.py` also takes `--mf_range --pf_range
--tb_range` (prior widths), and `run_lab_slurm.sh "@<id_file>"` in an array job.

## Forcing tests and the bigger sample

Results: the forcing tests (`make_tpert`, `lf_*`, `ela_check`, `member_lengths`) are in
`notes/lia_forcing.md`; the geometry ones in `notes/lia_geometry.md` (split 2026-11-05).

| script | what |
|---|---|
| `make_tpert.py` | `forcing/cool01..03` (blanket pre-1850 cooling), `forcing/lfmc00..19` (LMR MC-run low-frequency anomalies), ramped out 1850–1900 |
| `lf_regional.py`, `run_lf_slurm.sh` | Alps-wide forward runs (a5v10 params, no recalibration) for member × perturbation experiments -> `regional/<tag>/chunk*.nc` |
| `lf_analyse.py [tag]` | corrected LIA area / volume, ΔV, present day, Leclercq, single outlines, terminus lowering -> `regional/<tag>/summary.csv`, `figs/lf_<tag>.png` |
| `sample_forward.py`, `run_fwd_slurm.sh` | calibrated configs rerun with ens010 / ens118 ± cool02 -> `forward/<tag>/` |
| `sample_analyse.py [tag]` | -> `forward/<tag>/summary.csv` |
| `ela_check.py [id_file]` | model ELA by period (MB = 0 on a height grid) -> `out/ela_<ids>.csv` |
| `single_ids.txt`, `sample_ids.txt` | the 357 single-RGI-glacier LIA outlines > 1 km²; + the 18 test glaciers (370, shuffled) |

Gotchas:
- Jobs copy the scripts to node-local `/work`: paths must not be relative to the
  script (glacier_lab uses `LMR_ROOT`, default the project folder).
- `lam_gl` / `adapt` redo the inversion: done once in the main process before the
  worker pool (8 workers doing it at once corrupted the settings files).
- `temp_grad` must also go into `mb_global_params`, or OGGM's calibration check fails.

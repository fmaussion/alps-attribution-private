# lmr_ens_v20261105: our own LMR ensemble before 1850 + NAT / HIST from 1850

Built 2026-11-05 by `data/build_lmr_ens.py` (steps `stats`, `temp` on the login node;
`precip`, `natcut`, `hist`, `check` via `data/submit_lmr_ens.sh`). Checks:
`data/check_lmr_ens.py` -> `checks/`. Mira's method is from a paper in prep: do not distribute.

The user's structure (2026-11-05): the LMR and NAT members are not paired.

| folder | what | years | members |
|---|---|---|---|
| `lmr_mc<s>/ensemble/tp_monthly_ens###.nc`, `p_monthly_ens###.nc`, `elev.nc` | LMR ensemble, offset scale s = 0.0 / 1.0 / 1.5 | 1–1849 | 001–200 |
| `nat/ensemble/tp_nat_monthly_ens###.nc`, `p_monthly_ens###.nc`, `elev.nc` | Mira's newnat NAT T + our LAPrec-resampled NAT P (`lmr_BE_on_all_laprec_v20261031/nat`), cut | 1850–2005/2020 | Mira's 197 (`members_nat.txt` of the laprec round) |
| `hist/tp_monthly.nc`, `p_monthly.nc`, `elev.nc` | the single HIST: the shared BE_on_all series (== BE from 1900) + LAPrec HIST P (shared resampled 1850–1899, LAPrec 1900–2023, ERA5 2024–2025), cut from ens010 | 1850–2024 (P to 2025) | 1 |
| `precip/` | the LMR precipitation (the `p_monthly` files of every `lmr_mc<s>` are symlinks here) + draw tables | 1–1849 | 001–200 |
| `params.nc`, `delta_scale1.csv` | central field, noise covariance + EOFs, MC-run deviations, offsets | | |

NAT and HIST files are bit-identical to their sources from 1850 (checked for all).

## LMR member i (years 1–1849)

T_i(y, m, c) = C(y, m, c) + e_i(y, c) + s · d_i(y), in K, one anomaly per year for all 12 months:
- **C**: the mean of Mira's 197 newnat members (== the BE_on_all strands before 1850): her
  1961–1990 climatology + low-pass LMR Seasonal JJA (flat before 850).
- **e_i**: Gaussian, white in time, with the covariance of Mira's member noise (members minus
  their mean, 112 cells, years 1–1849), seed 20261105. Same structure as hers (checks:
  0.606 K per cell, cross-cell r 0.79, EOFs 79 / 10.5 / 6%, lag-1 0).
- **d_i**: a slow offset, uniform in space: a random combination of the 20 LMR v2.1 MC-run
  deviations from their mean (Alps glacier-weighted annual), each low-passed 30 yr,
  d_i = Σ_k a_ik dlp_k / √19. It samples the MC runs' covariance in time (mostly a level
  offset per run). The same e_i and d_i in every scale folder: only s differs.
- Precipitation: whole LAPrec years drawn within the tercile of the member's interannual
  JJAS temperature (`laprec_generator`), from the s = 0 temperature (so the same P for every
  s), seed 20261106.

Across-member std of n-yr JJAS means, glacier-weighted, 1500–1849 (K):

| window | Mira | mc0.0 | mc1.0 | mc1.5 | LMR v2.1 MC runs |
|---|---|---|---|---|---|
| 1 | 0.614 | 0.612 | 0.629 | 0.650 | 0.187 |
| 11 | 0.184 | 0.186 | 0.230 | 0.277 | 0.145 |
| 31 | 0.109 | 0.110 | 0.167 | 0.222 | 0.131 |
| 101 | 0.062 | 0.060 | 0.136 | 0.194 | 0.122 |

Members' 1800–1849 JJAS mean: P1–P99 range 0.36 K (Mira, mc0.0), 0.75 K (mc1.0), 1.02 K
(mc1.5). Precip 1500–1849: annual CV 0.127 (Mira-based 0.130), r(JJAS T, JJA P) −0.31 (−0.31).

## Use (round8/)

An LMR member runs up to 1850 and continues with HIST (`round8/forcing8.process_lmr_hist`
concatenates the two), or its 1850 state restarts with any NAT member
(`lmr_forcing.process_mira_data` with server = temp_server = `nat`, temp_var
`tp_nat_monthly`).
- **Step at 1850:** the offsets end at 1849 (no ramp). Each member jumps onto the shared
  HIST / its NAT climate at 1850, as before (the old jumps were already +0.19 ± 0.11 K).

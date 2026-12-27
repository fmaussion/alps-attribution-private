# lam8_jjas_dyn — OGGM Alps ensemble (attribution dataset, 2026-10-07)

OGGM runs of the European Alps (RGI6 region 11-01, 3892 glaciers), forced by
the LMR reconstruction `lmr_seas_fullsplit_oldBE` (Mira Berdahl), version
`jjas_hists_v20261005` (HIST temperatures blended with Berkeley Earth JJAS
anomalies from 1850, fully observational from 1900).

## Files

- `lmr_mira_hist_ens###_reg11.nc` — 6 HIST members (053 123 124 153 178 183)
- `lmr_mira_nat_ens###_reg11.nc` — 197 NAT (natural-forcing) members
- `lmr_mira_hist_reg11.nc` — link to `lmr_mira_hist_ens183_reg11.nc`, the
  member the model was calibrated with
- `members.txt` — all members

Each file: per-glacier annual OGGM output (`compile_run_output`), dims
(time, rgi_id), years 1–2025 (HIST) / 1 – end of forcing (NAT: 127 members to
2021, others to 2006, 2010, 2013 or 2015). Variables include `volume` (m³),
`area` and `area_min_h` (m², ice > 2 m thick; the one used in our plots),
`length` (m), `volume_bsl`. Glaciers without output (NaN) failed or grew out
of their map domain; use the common subset below.

## Regional sums

`../../filtered/lam8_jjas_dyn/` (made by `round4/preprocess_mira.py`):
`volume_km3_{hist,hist_ens,nat_ens}_reg11.csv`, `area_km2_*`, summed over
the 3660 glaciers that ran in every member (99.4% of the area, ids in
`glacier_statistics_reg11.csv`). `lia_max_members.csv`: per member, the sum
of per-glacier maxima over 1800–1875, 1800–1900 and 1800–1975.

## Design notes for attribution

- HIST ens### and NAT ens### share the same forcing before 1850 and the
  same precipitation throughout: their runs are **identical before 1850**,
  so HIST − NAT of a member isolates the effect of the post-1850 forcing
  (temperature only).
- The HIST members' temperatures are identical to each other from 1900; in
  1850–1899 they blend linearly from each member's LMR series into BE.
- One calibration for all members: OGGM informed 3-step on HIST ens183
  (2000–2020, Hugonnet et al. 2021), trapezoidal bed λ = 8, consensus ice
  volume, then a per-glacier dynamic melt_f calibration (runs 1000–2025)
  against Hugonnet. Only ens183 is calibrated, so other HIST members lose
  somewhat more mass in 2000–2020.
- Runs start in year 1 from the RGI-date glacier geometry; the first
  centuries are spin-up and should be discarded.

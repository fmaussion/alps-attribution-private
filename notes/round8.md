# Round 8: our own LMR ensemble, full runs (2026-11-05)

Forcing: `data/unstacked/lmr_ens_v20261105/` (construction and checks in
`notes/forcing_history.md`, section "Our own LMR ensemble", and the README there). Runs:
`round8/` (README there), same gdirs as round 7 (L4 AdaPBS `pf3.5_mf5_lam12_adapbs_a5v10`,
OGGM `fmaussion/oggm@50c97b88`, from 1500). The OGGM bed-geometry changes
(`notes/lia_geometry.md`) are not in: redo when they are.

## Choices made without the user (overnight, to review)

- 200 LMR members per scale; offset scales s = 0.0 (Mira's characteristics, our seed: the
  acceptance test), 1.0, 1.5. Same noise and offset draws in every scale.
- Low-frequency offset uniform in space (one series per member, from the Alps
  glacier-weighted LMR v2.1 MC runs), no extra time scaling before 1500.
- The offsets stop at 1849: a step onto HIST / NAT at 1850, no ramp.
- LMR precipitation resampled from the s = 0 temperature (the same P for every s).
- States: the 1850 volume quantiles (min / P25 / median / P75 / max) of each scale's own LMR
  members, not round 7's ens023 / 007 / 083 / 169 / 118 (that rule is for round 7).

## Jobs

| scale | ensemble | states (members) | perm |
|---|---|---|---|
| mc1.0 | 593692 | 594364 (142 192 113 145 129) | 594972 |
| mc0.0 | 593909 | 594815 (051 102 077 039 101) | 595117 |
| mc1.5 | 593910 | 595206 (142 182 086 084 129) | 595812 |

All 400 ensemble tasks per scale completed. The common subset is 3814 glaciers (99.72% of
the area). The first mc1.0 `attr_fraction` failed on `WINDOW=0` from GNU screen. The
script now forces `WINDOW=1800_1875`, and mc1.0 was rerun by hand.

## Results

LIA: raw `area_min_h`-type per-glacier max 1800–1875, summed. No outline correction. Round 7
uses its 192 HIST members only.

| | LIA area P5 / P50 / P95 (km²) | min–max | LIA vol P5 / P50 / P95 (km³) | V1850 P5 / P50 / P95 | V2025 P5 / P50 / P95 |
|---|---|---|---|---|---|
| round 7 | 3172 / 3393 / 3712 | –3884 | 186 / 197 / 215 | 172.9 / 187.5 / 205.3 | 70.0 / 70.5 / 71.9 |
| mc0.0 | 3148 / 3395 / 3706 | 2942–3900 | 185 / 198 / 215 | 172.3 / 187.5 / 206.4 | 70.5 / 70.9 / 72.0 |
| mc1.0 | 2893 / 3432 / 4126 | 2670–4968 | 172 / 199 / 238 | 156.1 / 187.1 / 232.3 | 70.1 / 70.8 / 74.3 |
| mc1.5 | 2742 / 3445 / 4449 | 2492–5700 | 162 / 199 / 257 | 145.4 / 187.0 / 250.6 | 69.9 / 70.9 / 74.9 |

- **Acceptance test passed:** mc0.0 reproduces round 7 (LIA area, V1850, V2025 within a few
  km² / km³). Our seed and generator give the same ensemble characteristics as Mira's.
- The offsets widen the LIA spread symmetrically around the same median. The upper tail
  reaches the Reinthaler & Paul area (4248 ± 217 km²; minus the +410 km² of
  not-modelled outlines, ~3840 km² before the remnant-ice term) in more members. The ensemble median keeps the ~−11% area deficit.
- The 2025 volume spread widens a little (memory of the 1850 state: up to +4 km³ at P95).

Conditional attribution, share of the 2025 loss (Reinthaler + NAT combined), median
(16–84%):

| | share 2025 | A = anthropogenic loss (km³), states range | per-state median share, smallest -> largest V1850 |
|---|---|---|---|
| round 7 `perm_a5v10` | 52% (41–69) | | |
| mc0.0 | 53% (41–69) | 104.1 (100.2–106.3) | 1.12 / 0.93 / 0.91 / 0.85 / 0.72 |
| mc1.0 | 53% (41–70) | 105.1 (98.5–112.1) | 1.30 / 1.00 / 0.89 / 0.84 / 0.55 |
| mc1.5 | 53% (41–70) | 105.7 (96.9–113.1) | 1.65 / 1.06 / 0.93 / 0.84 / 0.46 |

- **The headline share does not depend on the pre-1850 spread.** The combined estimate
  anchors ΔV on Reinthaler (170.1 ± 39 km³). The anthropogenic loss A (NAT median − HIST)
  barely changes with the 1850 state (A rises with V1850, but only by ~15 km³ across
  ~190 km³ of state range in mc1.5). The NAT range and the Reinthaler error dominate the
  16–84% interval.
- The wider ensemble matters for the per-state shares, i.e. the model-only fraction
  A / (V1850 − V2025). For the smallest states, the NAT glaciers grow after 1850 (share
  > 1). In other words, the model's own total loss depends strongly on the LIA state;
  the anthropogenic part does not.
- Figures: `round8/attribution/figs/attr_fraction_lmr_mc<s>_perm_mc<s>_ref2025.{png,csv}`.

## Open

- LIA numbers with the outline correction (`plot_lia_max` / `validate.py`) for the three scales.
- Which scale to keep. The MC-run covariance says s = 1. s = 1.5 is the "wider than LMR
  says" sensitivity.
- Rerun with the OGGM bed-geometry changes.

## LIA figures and forcing spread (2026-11-05, user request)

`round8/plot_lia_max.py` (copy of round 7's; the 5 highlighted members are the permutation
states; common y axis over the three scales) -> `round8/figs/lia_max_{volume,area}_lmr_mc<s>.png`
(+ `lia_max_corrected_lmr_mc<s>.csv`). Per-glacier max 1800–1875 with the outline
correction, all members:

| | area P5 / P16 / P50 / P84 / P95 (km²) | members in 4248 ± 217 | vol P5 / P16 / P50 / P84 / P95 (km³) |
|---|---|---|---|
| round 7 (192 HIST) | 3599 / 3686 / 3813 / 3997 / 4124 | 12% | 197 / 202 / 209 / 219 / 225 |
| mc0.0 | 3560 / 3667 / 3802 / 3969 / 4103 | 10% | 195 / 200 / 208 / 217 / 225 |
| mc1.0 | 3311 / 3460 / 3838 / 4226 / 4513 | 22% | 182 / 190 / 209 / 231 / 247 |
| mc1.5 | 3163 / 3355 / 3850 / 4446 / 4832 | 20% (36% ≥ 4031) | 173 / 184 / 209 / 244 / 265 |

Reference: 4248 ± 217 km², 285 ± 44 km³. Same median, wider tails; the volume stays below
the reference in all but the top members.

`round8/plot_forcing_spread.py` -> `round8/figs/forcing_spread_alps{,_1700}.png`,
`forcing_spread_alps_std31.csv`: 31-yr running mean of the glacier-weighted JJAS T. NAT
trajectory i = LMR member i + Mira's NAT member k(i) from 1850 (an arbitrary pairing: they
are independent); HIST = LMR member + the shared series. Std across members of the 31-yr mean (K):

| | 1700–1834 | min 1835–1900 (year) | 1920–1990 |
|---|---|---|---|
| Mira's newnat (round 7) | 0.107 | 0.046 (1865) | 0.209 |
| mc0.0 | 0.110 | 0.047 (1865) | 0.209 |
| mc1.0 | 0.173 | 0.047 (1865) | 0.209 |
| mc1.5 | 0.231 | 0.047 (1865) | 0.209 |

- **The dip is in Mira's NAT 1850–1885, not in the blend with LMR:** every scale has it,
  because after 1850 our NAT is hers. Her NAT members keep the interannual std there
  (0.62 K, inter-member r 0.02). But their deviations from the ensemble mean are
  anti-correlated in time (lag-1 −0.09, lag-2 −0.08). So their 31-yr means scatter by
  0.046 K, against 0.112 K for white noise, as before 1850. It looks like high-passed
  noise around one shared low-frequency curve until ~1885, then the GCM low frequency
  ramps in (std 0.15 by 1900, 0.21 after 1920).
- With the offsets, the drop at 1850 is steeper: from 0.17 (mc1.0) or 0.23 (mc1.5) to 0.05
  within ~30 yr.
- **Spread bump 1820–1849 in mc1.0 / 1.5 (31-yr std up to 0.22 / 0.30, centred ~1834):** this is
  real in the LMR v2.1 MC runs. The std of their 20-yr mean deviations is 0.19 K in
  1820–1849, against 0.11–0.13 in 1700–1819 and 1850–1900. It is not a filter edge effect:
  the low-pass runs over years 0–2000.

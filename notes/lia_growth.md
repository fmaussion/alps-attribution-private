# lia_growth: idealised LIA growth, OGGM bed geometry / Glen A vs Henz et al. 2025 (started 2026-11-06)

Folder `lia_growth/` (README there). Follows notes/lia_ELA.md.

## Why (user, 2026-11-06)

The ELA / hypsometry analysis (lia_ELA.md) says OGGM gains its LIA area in the wrong
place: too much in the lower glacier, not enough in the mid / upper glacier (AAR 0.60 vs
0.69 at the Henz ELA, 13–18% too thin). What OGGM should do better: limit the area gain
in the lower part (lower λ), more in the mid / upper parts, plus the downstream bed
shape (lia_geometry.md).

The test: let glaciers (or groups) grow under a steady MB up to the expected volume,
without the LMR data. That's a pure glacier response.
- **Improvement** = a smaller mismatch between area and volume. Prefer a glacier with
  less area when the volume isn't met over one that meets the area but not the volume.
- Perfection isn't the goal.
- Scope: bed geometry and Glen A only. Precipitation (e.g. linear MB models with another
  slope above the ELA) comes later.
- Levers: Glen A, λ per elevation, the inversion fix (keep λ > 0 where the chosen λ has no
  solution), the downstream (valley) fix.

**OGGM code changes:** not needed before the experiments. The inversion fix (`adapt` /
`alpha`) and the valley λ (`lam_ds`) exist as lab levers. The per-point-λ inversion is new
in `growth_lab.invert`. The experiments decide which variant goes into OGGM.

## Design

- **Start:** the RGI-date flowline of the round 7 L5 gdirs (a5v10 top particle).
- **Hold, then ramp:** hold for 100 yr at the control that balances the group's RGI-date
  flowlines, then lower the MB slowly (quasi steady state, like Henz's IGM runs, which
  lowered the ELA by 0.125–0.25 m/yr from an ice-free start).
- **Two MB models:**
  - `lin`: the Henz profile (0.005 / 0.009 m ice per m, accumulation capped at 2 m/yr),
    ELA lowered by 0.25 m/yr. Same MB as IGM, so the differences are bed + dynamics.
  - `cmb`: OGGM's calibrated MonthlyTIModel, mean of 1991–2020 (= ConstantMassBalance,
    BE + LAPrec, no LMR), dT lowered by 0.002 K/yr.
- **Groups:** multi-glacier outlines run their members in lockstep; the volumes and areas
  are group sums.
- **Stop:** when the group area > 1.5 × the outline area and the volume > 1.5 × the
  target.
- **Targets per outline:**
  - A_obs: R&P outline area.
  - V_henz: Henz volume.
  - V_anch = OGGM RGI-date volume + (Henz LIA − Henz today), where Henz today = their bed
    under COPDEM in the RGI mask. This follows the standing rule: compare ΔV, not
    absolute volumes.
  - Sample sums: Henz today 31.6 km³ vs OGGM 37.3 km³ (+18%), so V_anch is 69.2 vs
    V_henz 63.5 km³.
- **Sample:** 59 outlines (115 RGI glaciers):
  - 41 single-glacier outlines (one main RGI glacier, other overlaps < 5%), stratified
    8 per class 0.1–0.5 / 0.5–1 / 1–2 / 2–5 km², 6 at 5–10, 3 > 10;
  - the 18 lia_geometry test outlines (groups, Aletsch = 11 glaciers).
- **Metrics:**
  - rV = volume when the group reaches A_obs / target;
  - rA = area when it reaches the target volume / A_obs;
  - at the area match: AAR at the Henz ELA, mean surface elevation − Henz, share of the
    area beyond the RGI terminus, lowest ice surface − Henz;
  - lin only: area and volume when the ELA passes Henz's ELA.

Configs (`growth_lab.CONFIGS`). Every config keeps the RGI-date volume (glen_a refit):

| config | what |
|---|---|
| ref | OGGM: λ12, rectangular fallback (λ 0) where the trapezoid has no solution, valley λ12 with w0 ≥ 50 m |
| gA025 / gA05 / gA2 | glen_a × 0.25 / 0.5 / 2 in the forward run (bed unchanged) |
| vf08 / vf12 | inversion volume × 0.8 / 1.2 (shallower / deeper bed) |
| nr02 / nr005 | no rectangle: bottom width 0.2 / 0.05 × w, own λ |
| v4 / v2 | valley λ 4 / 2, w0 refit to the terrain |
| el4_12 / el2_12 / el4_20 / el12_20 | λ linear in the normalised RGI-date elevation along the flowline (terminus -> top), + nr02 |
| nr02v4 / el4_20v4 | combinations |
| ref_r05 | ref with half the ramp rate (quasi steady state check) |

HEF outline test (1307, 4 glaciers): at the outline area (15.3 km²) ref has 1.24 km³
(lin) vs Henz 1.82 / anchored 2.14; v4 1.41.

Runs: slurm job 596354 (59 outlines, 17 configs × lin / cmb, 32 cpus).

## Results

Runs:
- Slurm 596357 (all 17 configs). The earlier attempts 596354–596356 crashed or were
  cancelled:
  - the workers re-extracted gdirs that other workers were reading;
  - 3 tiny glaciers have no model flowline in the L5 tree (outline 1158 drops out, 2
    members of 1980);
  - edge cases in the per-point inversion: zero flux at the top, one-point flowlines,
    zero bottom width after the filter.
- Slurm 596358: the combined configs gA05v4 / gA05nr02v4 / gA025nr02v4, merged into the
  same files.
- 58 outlines. Medians are over the "common" outlines that every config of the MB kind
  grows to: 58 cmb, 52 lin. The other lin runs hit the domain edge or Henz ELA − 350 m first.
- Analysis: `lia_growth/out/analyse.txt`, `out/metrics.csv`, `out/summary.csv`.
- Figures: `figs/summary.png`, `figs/trajectories_{lin,cmb}.png`.

Two volume metrics:
- rV = volume at the outline area / anchored target (OGGM start volume + Henz ΔV).
- rdV = (volume at the outline area − volume at the end of the 100-yr hold) / Henz ΔV
  (LIA − today), i.e. the gain from the run's own adjusted present-day state.
- They differ for Glen A: a forward-only A change thickens today's glacier during the hold
  (×0.5: +15%, ×0.25: +38% lin), which the present-day volume target of the real calibration
  would not allow. **rdV is the fair metric** (the standing rule: compare ΔV).

### Results (lin / cmb, medians over the common outlines)

| config | rV | rdV | area at target V | AAR at Henz ELA (Henz 0.62) | gain beyond RGI terminus (obs 0.43) | terminus − obs LIA zmin (m) |
|---|---|---|---|---|---|---|
| ref | 0.72 / 0.72 | 0.56 / 0.60 | 1.29 / 1.32 | 0.55 / 0.53 | 0.96 / 0.95 | +40 / +11 |
| ref_r05 (half ramp) | 0.72 / 0.70 | 0.56 / 0.61 | 1.29 / 1.32 | 0.54 / 0.52 | 0.96 / 0.95 | +40 / +9 |
| gA2 | 0.64 / 0.65 | 0.55 / 0.60 | 1.41 / 1.42 | 0.51 / 0.47 | 1.00 / 1.00 | +28 / −13 |
| gA05 | 0.80 / 0.80 | 0.57 / 0.62 | 1.20 / 1.21 | 0.59 / 0.58 | 0.88 / 0.85 | +93 / +54 |
| gA025 | 0.87 / 0.89 | 0.58 / 0.66 | 1.11 / 1.11 | 0.63 / 0.61 | 0.77 / 0.74 | +140 / +85 |
| vf08 (bed −20%) | 0.64 / 0.62 | 0.46 / 0.52 | 1.45 / 1.44 | 0.53 / 0.50 | 0.96 / 0.94 | +23 / −17 |
| vf12 (bed +20%) | 0.80 / 0.81 | 0.64 / 0.71 | 1.21 / 1.21 | 0.55 / 0.53 | 0.97 / 0.96 | +65 / +33 |
| nr02 (no rectangle) | 0.75 / 0.77 | 0.62 / 0.66 | 1.26 / 1.24 | 0.57 / 0.55 | 0.81 / 0.80 | +110 / +67 |
| nr005 | 0.75 / 0.78 | 0.66 / 0.70 | 1.24 / 1.22 | 0.57 / 0.56 | 0.78 / 0.77 | +132 / +72 |
| el4_12 (λ 4 -> 12 up the flowline, + nr02) | 0.74 / 0.74 | 0.60 / 0.65 | 1.28 / 1.28 | 0.54 / 0.53 | 0.86 / 0.85 | +92 / +46 |
| el2_12 | 0.73 / 0.75 | 0.60 / 0.65 | 1.28 / 1.30 | 0.54 / 0.51 | 0.89 / 0.87 | +82 / +39 |
| el4_20 | 0.76 / 0.77 | 0.64 / 0.67 | 1.25 / 1.26 | 0.55 / 0.54 | 0.84 / 0.82 | +92 / +62 |
| el12_20 | 0.76 / 0.78 | 0.65 / 0.69 | 1.23 / 1.22 | 0.56 / 0.55 | 0.79 / 0.78 | +114 / +69 |
| v4 (valley λ4) | 0.84 / 0.87 | 0.72 / 0.82 | 1.09 / 1.11 | 0.53 / 0.52 | 0.95 / 0.94 | −57 / −83 |
| v2 | 0.91 / 0.95 | 0.84 / 0.97 | 1.02 / 1.03 | 0.52 / 0.52 | 0.95 / 0.94 | −105 / −147 |
| nr02v4 | 0.85 / 0.91 | 0.74 / 0.86 | 1.08 / 1.07 | 0.57 / 0.56 | 0.77 / 0.76 | +18 / −23 |
| el4_20v4 | 0.85 / 0.91 | 0.77 / 0.89 | 1.07 / 1.07 | 0.54 / 0.53 | 0.81 / 0.79 | +12 / −31 |
| gA05v4 | 0.91 / 0.96 | 0.72 / 0.84 | 1.06 / 1.03 | 0.58 / 0.56 | 0.87 / 0.84 | +7 / −36 |
| gA05nr02v4 | 0.92 / 0.98 | 0.69 / 0.83 | 1.07 / 1.03 | 0.63 / 0.59 | 0.63 / 0.58 | +80 / +47 |
| gA025nr02v4 | 0.99 / 1.05 | 0.69 / 0.79 | 1.01 / 0.98 | 0.69 / 0.66 | 0.47 / 0.40 | +166 / +96 |

rdV by size class (lin / cmb):

| config | < 0.5 km² | 0.5–2 | 2–10 | > 10 |
|---|---|---|---|---|
| ref | 0.67 / 0.70 | 0.58 / 0.62 | 0.56 / 0.59 | 0.40 / 0.48 |
| v4 | 0.85 / 0.95 | 0.81 / 0.88 | 0.72 / 0.81 | 0.54 / 0.61 |
| nr02v4 | 1.14 / 1.22 | 1.00 / 0.98 | 0.72 / 0.85 | 0.47 / 0.59 |
| el4_20v4 | 1.14 / 1.22 | 0.99 / 0.99 | 0.74 / 0.87 | 0.50 / 0.60 |
| gA05v4 | 0.94 / 1.05 | 0.89 / 0.95 | 0.72 / 0.86 | 0.47 / 0.64 |

Single-glacier outlines vs the test18 groups, rV (lin): ref 0.74 / 0.66, nr02v4 0.93 / 0.78,
el4_20v4 0.93 / 0.79.

Like for like with IGM (lin, same MB as Henz):
- At Henz's ELA, the OGGM glaciers (ref) reach only 0.78 × the outline area and
  0.63 × the Henz volume.
- To reach the outline area they need an ELA 110 m lower. That matches the step-1 balance
  check (Henz profile on the OGGM LIA geometry: −156 m).

### Interpretation

1. **The volume deficit is a pure geometry / dynamics property of OGGM.**
   - No forcing is involved. ref at the outline area has 0.72 × the anchored target
     (0.83 × Henz absolute): the same as round 7 ens118 (0.82 × Henz).
   - Its ΔV from present day is only 0.56–0.60 × Henz's.
   - To hold the target volume it needs 1.3 × the outline area.
   - The half ramp rate changes nothing: the runs are quasi-steady.
2. **OGGM gains almost all its area beyond today's terminus.**
   - ref: 95% of the gain, vs 43% in the outlines (17% for > 10 km²).
   - The tongue rectangles (λ 0) can't widen. The upper glacier thickens too little to widen
     much.
   - So the AAR at the Henz ELA is 0.53–0.55 vs 0.62, and the mean surface is 70–86 m too low.
3. **Removing the rectangular fallback (nr02 / nr005) is the in-place lever.**
   - The beyond-terminus share drops to 0.77–0.81, the AAR goes up by +0.02, and the
     volume by +0.03–0.05.
   - On its own, the terminus ends too high (+70 to +130 m).
4. **λ per elevation adds little beyond removing the rectangles.**
   - Low λ at the tongue (el2_12, el4_12) is slightly worse: it moves the gain back down
     the valley.
   - High λ up-glacier (el12_20, el4_20) is slightly better (rdV +0.02–0.03 vs nr02).
   - The upper glacier barely thickens in OGGM, so a wider trapezoid there has little
     thickening to work with.
5. **The narrow valley (v4 / v2) is the biggest single volume lever.**
   - rdV 0.72–0.97, area at the target volume 1.02–1.11.
   - But it overshoots the terminus by 60–150 m.
   - The gain is still ~95% down-valley, and the AAR gets worse (0.52).
   - Right volume, partly for the wrong reason.
6. **No rectangle + valley λ4 (nr02v4, el4_20v4) is the best pure-geometry set-up.**
   - rV 0.85–0.91, rdV 0.74–0.89, area at the target volume 1.07.
   - Terminus within ~±30 m of the outline, AAR 0.53–0.57.
   - The two effects cancel on the terminus and add up on the volume.
7. **Glen A is not a free lever under the present-day volume constraint.**
   - Stiffer ice gives the right shape: gA025 has AAR 0.61–0.63, a mean surface within
     5–12 m of Henz's, and gains more in place.
   - But most of the extra volume is already in the present-day glacier (end of hold
     +15–38%), so rdV barely moves (0.57–0.66 vs 0.56–0.60).
   - Combined with nr02v4, gA05 gets the AAR right (0.59–0.63) and the in-place share
     closer to the outlines (0.58–0.63). But it costs the terminus (+50–80 m) and present-day
     consistency.
   - The consistent version would be the A / sliding partition: the same present-day volume
     with more sliding thickens more per unit of extra flux (h ∝ q^(1/n) vs q^(1/(n+2))). Not
     tested yet.
8. **Bed depth (vf): little.**
   - +20% bed gives rdV +0.08–0.11. −20% gives −0.10.
   - Henz's present-day bed (Cook) holds 18% less ice than OGGM's on this sample, and
     their LIA glacier still has 1.4 × OGGM's ΔV: the shallow-bed explanation doesn't hold.
9. **Large glaciers and groups are the hard case.**
   - > 10 km²: rdV 0.40–0.48 (ref) and at best ~0.6 (v2, gA05v4, el4_20v4).
   - test18 groups ~0.1–0.15 below the single outlines.
   - Elevation-band flowlines run tributaries separately (no confluence thickening), and
     Aletsch / Hintereis / Rhône keep their upper basins thin.
   - Small glaciers overshoot with nr02v4 (< 0.5 km²: 1.13–1.22).
10. lin and cmb agree, so the MB profile shape is not the issue here. cmb is slightly
    better for the big glaciers.

**Candidates for OGGM:**
- No rectangular fallback: a near-V trapezoid, α ~0.2.
- A valley λ of its own (~4, bottom width refit).
- Elevation-dependent λ: not worth it on its own.
- Glen A: not on its own. Next is the A / sliding partition at a fixed present-day volume.

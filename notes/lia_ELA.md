# LIA ELA: OGGM vs Henz et al. 2025 (2026-11-05)

Code and outputs: `lia_ela/` (README there). The geometry side of the LIA work is in
`notes/lia_geometry.md`, the forcing side in `notes/lia_forcing.md`.

## The question (user, 2026-11-05)

- Round 7 ens118 matches the LIA area (`round7/figs/lia_max_area_ens_v8_adapbs_a5v10`)
  but its volume is too low (`lia_max_volume_...`). The user's reading: **we hit the area
  for the wrong reasons**. The goal is area *and* volume.
- New dataset: Henz et al. 2025, TC 19, 5913 (`data/LIA_IGM_thicknesses/`). IGM (3D,
  higher order, 50 m) run to the Reinthaler & Paul LIA outlines: 283 ± 42 km³ (R&P:
  280 ± 43), per-outline volume and ELA, LIA surface and thickness rasters. It confirms
  the R&P volumes, and **is the LIA volume reference from now on** (user decision).
- The LIA is a max state over a window (1800–1875 here), not the year 1850.
- Plan: ELAs first, then the geometry options.

## What their ELA is (from the paper)

- One linear MB profile everywhere: db/dz 0.005 (above the ELA) / 0.009 (below) m ice per
  m, accumulation capped at 2 m ice. One ELA per region, lowered very slowly
  (0.125–0.25 m/yr, quasi steady state). Each glacier's ELA is read at the time its tongue
  reaches the end of the mapped flowline.
- So it is a **steady-state ELA**: the balanced-budget ELA (ELA0) of their LIA geometry
  under their profile. It is not a climatic ELA of any period. They say it is likely
  higher than the ELA of a short LIA-max excursion. With faster lowering (×4), the ELAs
  come out lower and the volume +3%.
- Their volume sensitivity: gradients ×0.6 (0.003/0.005) -> −11%, ×1.6 -> +9%; Glen A ×5
  -> −14%, ×0.2 -> +12%. The ELA hardly moves (< 30 m, within their profile family).
- No present-day ELAs in the paper: ΔELA needs another source (WGMS, below).

## Method (`lia_ela/ela_henz.py`, `analyse.py`)

45 glaciers: the 18 test glaciers of lia_geometry + 27 with WGMS MB profiles
(`ids.txt`). One row per LIA outline, with the RGI glaciers whose main LIA outline it is
summed (HEF = 4 RGI glaciers, outline 1307). The a5v10 top particle and the round 7 LIA
geometry: the L5 state run, year of max area 1850–1875 (`lia_geometry/out/geometry_*.pkl`),
ens118 state with ens118 climate, ens083 state with ens010 climate (ens010 is not a
state).

- **OGGM climatic ELA**: mean annual MB = 0 on a height grid, by period (as
  `ela_check.py`).
- **ELA0** = the ELA of the profile that gives zero balance on a hypsometry. Profiles:
  Henz (linear, shifted in z) or OGGM (the 1800–1849 climate shifted by a dT). Geometries:
  Henz (their LIA surface inside the outline, from the rasters) or OGGM LIA max.
  `dT_henzgeom` is the dT that balances the Henz geometry under OGGM's MB (> 0: the
  model's LIA climate is colder than that geometry needs).
- **WGMS** (OGGM sample data `wgms/mb_profiles`): the yearly ELA (zero crossing of the
  band profile, capped at the top band) and the ablation gradient (fit over the 500 m
  below the ELA). The same on the same bands and years for OGGM ens010. 30 glaciers with
  ≥ 10 years (Claridenfirn dropped: its gradient is not usable).
- Check: Henz profile on Henz geometry -> their ELA within +3 m area-weighted (median
  +23 m; HEF 2964 vs 2954, Aletsch 2892 vs 2894). The extraction is right.
- The volumes in the geometry pkl (width × thickness) are ~35% too high (trapezoid
  sections). Volumes come from the round 7 output instead (`volume_by_size.py`).

## Results

Medians / area-weighted means over the 45 glaciers, ens118 (ens010 in brackets).
Elevations in m. `out/analyse.txt` has every glacier.

| quantity | median | area-wt |
|---|---|---|
| Henz ELA | 2773 | 2824 |
| OGGM climatic ELA 1800–1849 − Henz ELA | −16 (+7) | −29 (−2) |
| OGGM climatic ELA 1850–1875 − Henz ELA | +39 | +18 |
| ELA0, OGGM profile − Henz profile, both on the Henz geometry | +52 | +93 |
| dT that balances the Henz geometry under OGGM MB (K) | +0.54 (+0.45) | +0.82 (+0.65) |
| dT that balances OGGM's own LIA geometry (K) | +0.10 | +0.10 |
| ELA0 (Henz profile): OGGM geometry − Henz geometry | −83 | −156 |
| AAR at the Henz ELA: Henz / OGGM geometry | 0.70 / 0.60 | 0.69 / 0.60 |
| mean surface elevation, OGGM − Henz | −75 | −94 |
| area OGGM / Henz | 1.02 | 1.01 |
| ablation gradient 1800–1849 (m ice / m; Henz 0.009) | 0.006 | 0.0066 |

Per glacier, OGGM climatic ELA − Henz ELA: P16–P84 −95 to +60 m (ens118); 10 of 45
glaciers differ by more than 100 m. Figure: `lia_ela/figs/lia_hyps_ela.png` (HEF and
Aletsch hypsometries, ELA scatter).

**1. The ELA level agrees.** The model's LIA climate puts the ELA where Henz's
reconstruction puts it, within ~30 m Alps-wide (ens010 −2 m, ens118 −29 m area-weighted).
The per-glacier scatter (±80 m) is the size of their aspect effect (200–300 m between
N- and S-facing neighbours, which OGGM doesn't have). There is no sign of a model LIA
climate that is too warm, in ELA terms.

**2. The geometry does not.** At the same area and nearly the same ELA, the OGGM LIA
glacier has its area lower: AAR 0.60 vs 0.69, mean surface 75–95 m lower. HEF: OGGM
doubles the area at 2400–2700 m (fat tongue) and has half of Henz's area at
3000–3200 m (AAR 0.47 vs 0.66). Aletsch: excess at 1700–2100 m, deficit at 2900–3600 m
(AAR 0.59 vs 0.72). This is the in-place thickening deficit of lia_geometry.md (gain
below / above the RGI terminus, λ12 rectangular tongue), seen through hypsometry.
- Under OGGM's own MB, the observed LIA geometry would be far from balance. It would
  keep growing in the 1800–1849 climate: balancing it needs +0.5 to +0.8 K. OGGM's own
  LIA geometry is near balance (+0.1 K, as expected for a max state). So the model
  climate is cold enough. The model just builds a different equilibrium shape from it:
  long and low instead of thick and high.

**3. The MB profile is too flat.** At balance, a flatter ablation gradient means more
ablation area per unit accumulation: a low AAR and a fat tongue, as in point 2.
- At the LIA, OGGM's ablation gradient is 0.0066 m ice / m (area-weighted) against
  Henz's 0.009. On the Henz geometry, OGGM's profile needs a +50 to +95 m higher ELA0
  than theirs.
- **The present-day WGMS profiles say the same, independently** (not a calibration
  target): area-weighted 0.0058 (model) vs 0.0072 (obs) m ice / m. Median ratio
  model / obs 0.97 over all 30, but 0.70 for the 15 with ≥ 30 years and 0.6–0.7 on the
  large ones: HEF 0.64, Vernagt 0.49, Kesselwand 0.32, Silvretta 0.68, Gietro 0.62,
  Findelen 0.57, Schwarzberg 0.70, Rhone 0.80. Small glaciers scatter around 1–1.5.
- The present-day ELA is fine: model − WGMS median +27 m (all years), −35 m in 1971–90
  (n 14), +62 m in 2000–19 (n 27).

**4. ΔELA (WGMS − Henz vs model).** Medians, m:

| | LIA -> 1971–90 | LIA -> 2000–19 |
|---|---|---|
| obs: WGMS − Henz ELA | +125 (n 14) | +258 (n 27) |
| model, climatic: ELA(period) − ELA(1800–49), ens118 / ens010 | +125 / +100 | +323 / +295 |
| model, vs its steady-state ELA0 of the Henz geometry | +35 | +244 |

- The obs value mixes a steady-state LIA ELA with transient present-day ELAs. The
  model's transient-to-transient ΔELA is the closest like-for-like.
- To 1971–90 they agree: ens118 +125, ens010 a bit low at +100. The ~+100 m of the
  literature (Maisch; Zemp et al. 2007) agrees too.
- To 2000–19 the model is 40–65 m too high. That is the +62 m present-day ELA offset,
  not the LIA.
- So ΔELA does not point to a missing LIA cooling either (cf. lia_forcing.md).

**5. Volume, round 7 vs Henz** (`volume_by_size.py`; 2189 outlines with a modelled RGI
group, no outline correction; year of max group area 1800–1875):

| LIA area class (km²) | n | area ratio ens118 (ens010) | volume ratio ens118 (ens010) | mean thickness Henz / ens118 (m) |
|---|---|---|---|---|
| < 0.5 | 892 | 1.66 (1.22) | 1.45 (0.98) | 31 / 27 |
| 0.5–1 | 479 | 1.02 (0.78) | 0.88 (0.63) | 38 / 33 |
| 1–2 | 389 | 0.87 (0.70) | 0.74 (0.57) | 44 / 37 |
| 2–5 | 280 | 0.90 (0.78) | 0.77 (0.65) | 55 / 47 |
| 5–10 | 88 | 0.92 (0.84) | 0.81 (0.73) | 70 / 61 |
| 10–20 | 46 | 0.98 (0.92) | 0.85 (0.78) | 88 / 76 |
| > 20 | 15 | 0.98 (0.93) | 0.80 (0.75) | 143 / 117 |
| all | 2189 | 0.98 (0.85) | 0.82 (0.72) | 71 / 60 |

- ens118 gets the area right in total only because small glaciers overgrow (×1.66)
  while the 1–10 km² ones fall short (0.87–0.92). It is 13–18% too thin in every class
  above 0.5 km². The volume deficit is systematic, not a few big glaciers.
- OGGM's present-day volume (consensus) is larger than Henz's bed implies (Cook et al.
  2023, ~100 km³). The LIA–today ice difference is short by more than the LIA volume
  alone. Anchoring on the model's own present-day volume makes it worse, not better.

## Interpretation

- **The user's reading holds.** ens118 hits the LIA area with the right ELA, but with the
  wrong shape: too much low, thin tongue and small-glacier overgrowth, too little thick
  upper glacier. The climate (ELA) side is consistent with the reconstruction. **The
  problem is the geometry the model builds from that climate**, so more cooling would
  just add more of the wrong shape.
- Two candidate causes, both on the model side:
  1. **Geometry**: in-place thickening and widening above today's terminus is
     suppressed (λ12, rectangular tongue; lia_geometry.md). `adapt` fixed the in-place
     area gain but cost reach and present-day fit.
  2. **MB gradient**: OGGM's ablation gradient is ~20% too flat area-weighted, 30–40% on
     the large WGMS glaciers. A flatter gradient means a lower equilibrium AAR (longer,
     lower glacier) and less mass turnover (thinner ice). From Henz's sensitivity
     (gradient ×0.6 -> −11% volume), this may explain a third of the −18%. Caveat: OGGM
     refits Glen A to the present-day volume, which absorbs part of a flux error, so the
     effect on the LIA / today ratio must be tested, not assumed.
- lia_geometry.md ruled out lapse rate and the snow model as levers, but on reach and
  area only. Their effect on the MB gradient, the AAR at the LIA and the volume was never
  checked. The WGMS profiles are a new, independent constraint on the MB model
  structure, not yet used.

## Next (to discuss)

1. Gradient diagnostics per MB config on the 18 test glaciers + WGMS glaciers: ablation
   gradient vs WGMS for `tg80`, `snow`, `pg10` (already calibrated in
   `lia_geometry/calib/`), and a melt_f / prcp_fac-ridge test (AdaPBS particles with
   higher melt_f give a steeper gradient?). Cheap: no new forward runs needed for the
   gradient itself.
2. For the configs that steepen the gradient: LIA AAR, hypsometry and volume vs Henz
   (lab_hypso-style rerun), with recalibration.
3. Add Henz's per-outline volume to the LIA comparison scripts (`round6/lia_validation`,
   `lf_analyse.py`), by size class as above.
4. Optional: write the climatic ELA out of the round 7 / round 8 runs for all glaciers
   (the MB model alone is enough: no rerun of the dynamics), then the Alps-wide map of
   OGGM − Henz ELA (aspect, region patterns).

## Step 2: what steepens the gradient, and does it help the LIA volume? (2026-11-05 evening)

The user: the gradient can also be steepened with the lapse rate (a bit odd to increase
it) and with prcp_fac. Precip-gradient strategies could be implemented later. Go ahead
with the gradient diagnostics. Scripts: `lia_ela/gradient_configs.py wgms|levers`,
`analyse_grad.py` (-> `out/analyse_grad.txt`), `lia_volume_levers.py`. No new forward
runs: the MB model is evaluated for stored particles, and the LIA area / volume comes
from the series stored in the calibration files.

**A. The calibration ridge, 32 WGMS glaciers** (all 15556 particles of
`adapbs/out_wgms_v8_pf35`). Gradient on the WGMS bands and years, as in step 1. "Fitting"
means |z| ≤ 1.5 on all 3 targets. 25 glaciers have ≥ 10 profile years; 18 of them have
≥ 5 fitting particles. Claridenfirn's obs gradient is unusable.
- Posterior / obs median 0.92. Within the fitting particles the gradient only spans
  0.81–1.01 × obs (flattest–steepest, medians). **The present-day targets leave little
  room.**
- melt_f is the main lever (Spearman 0.69), then prcp_fac (0.34). temp_bias has none
  (0.0), because along the ridge it compensates.
- The bias depends on glacier size. Glaciers 3–10 km²: obs 0.0081, model 0.0055 (ratio
  0.65). Below 3 km²: ratio 1.0–1.1, and some small ones are far too steep (Goldberg 2.9,
  Fontana Bianca 3.6, Limmern 1.9). The model gradient barely varies between glaciers
  (0.004–0.008); the obs one spans 0.002–0.013.
- Even the steepest fitting particle stays too flat on the large, long-record glaciers:
  Vernagt 0.51, Gietro 0.67, HEF 0.73, Silvretta 0.71, Schwarzberg 0.68. Kesselwand and
  Hohlaub have no fitting particle.
- The ELA bias stays ~0 along the ridge (median −1 / 0 m), so the ELA doesn't constrain
  the gradient.

**B. Structural MB levers, 18 test glaciers** (`lia_geometry/calib/<RGI>_<tag>.nc`,
recalibrated with AdaPBS; top 20 particles, weight-averaged; medians over glaciers):

| config | gradient vs ref (LIA / 2000–19) | top particle fits today | LIA area vs ref | LIA volume vs ref | LIA thickness vs ref | ΔV LIA -> 2003 vs ref | LIA thickness / Henz (5 single outlines) |
|---|---|---|---|---|---|---|---|
| ref | 1 / 1 | 78% | 1 | 1 | 1 | 1 | 0.86 |
| tg50 (−0.005 K/m) | 0.73 / 0.73 | 72% | 1.02 | 0.99 | 0.97 | 1.11 | 0.83 |
| tg80 (−0.008 K/m) | 1.51 / 1.50 | 72% | 0.96 | 1.00 | 1.02 | 0.83 | 0.89 |
| pg05 (5%/100 m) | 1.14 / 1.18 | 89% | 0.99 | 1.01 | 1.02 | 0.95 | 0.88 |
| pg10 (10%/100 m) | 1.27 / 1.33 | 89% | 0.98 | 1.00 | 1.03 | 0.92 | 0.89 |
| snow (SfcTypeTIModel) | 1.10 / 1.11 | 78% | 0.96 | 1.03 | 1.07 | 0.91 | 0.90 |
| wide (wider priors) | 1.01 / 1.00 | 94% | 1.00 | 1.00 | 1.00 | 0.99 | 0.86 |

- The precip gradient steepens the ablation gradient by 15–30% and fits today better than
  ref. tg80 gives +50% but fits worse. The snow model gives +10%.
- A uniform steepening can't fit WGMS everywhere: on the 5 WGMS glaciers among the 18,
  tg80 brings HEF from 0.63 to 0.90, but Pasterze goes to 1.51 and Gries to 1.39.
- **None of them fixes the LIA volume.** With the present-day area and volume pinned by
  the calibration, a steeper gradient makes the LIA glacier slightly smaller (area
  −2 to −4%), only slightly thicker (+2 to +7%), and **reduces ΔV LIA -> 2003** (−8 to
  −17%). A steeper profile responds less to the same climate change. Henz's
  volume-gradient sensitivity doesn't carry over: their volume isn't tied to a
  present-day state.
- The single-outline LIA thickness stays at 0.83–0.90 × Henz in every config.

**Conclusion of step 2.**
- The flat gradient is real for glaciers > 3 km². It is a model-structure bias (the TI
  model's gradient is nearly the same for every glacier), and the calibration ridge can't
  fix it.
- A precip gradient is the most benign fix (pg05–pg10: better present-day fit, gradient
  +15–30%). Worth keeping for realism, possibly size- or elevation-range-dependent, since
  small glaciers are already too steep.
- **It is not the cause of the LIA volume deficit.** With today pinned, a steeper gradient
  shrinks ΔV LIA -> today. The volume / AAR problem stays on the geometry side: in-place
  thickening, the tongue shape, small-glacier overgrowth (lia_geometry.md). Or it comes
  from a larger LIA−today MB difference than the forcing gives (lia_forcing.md). The ELA
  check (step 1) argues against the latter in ELA terms.

## Step 3: MB profiles vs Henz, and the Alps-wide ELA comparison (2026-11-09)

The user: pick up the ELA story again. Henz et al. say little about ELA *changes*, and
their ELA is that of a linear model, but can we still learn about model performance?
(1) OGGM MB profiles vs Henz's for the glaciers already checked; (2) every LIA outline
with a confident 1 LIA <-> N RGI link: RGI-area-weighted OGGM ELA vs Henz, patterns across
the Alps. Henz's ELA has no period (steady state). We compare with OGGM's climatic ELA
1800–1849, as in step 1.

Scripts: `plot_profiles.py` (from `out/profiles.pkl`), `ela_all.py` (every RGI glacier of
the L5 state tree, MB model only, ~8 min on 8 procs; 3890 glaciers, 37 not in L5),
`analyse_all.py` -> `out/analyse_all.txt`, `out/ela_all_lia*.csv`.
Figures: `figs/lia_mb_profiles_45.png`, `figs/lia_mb_profiles_summary.png`,
`figs/lia_ela_alps.png`.

**1. Profiles (45 glaciers, ens118, 1800–1849, over the Henz LIA elevation range).**
- Ablation gradient (500 m below the ELA): median 0.0057, area-weighted 0.0066 m ice / m
  vs Henz 0.009 (ratio 0.64). Over the whole ablation zone 0.0075 (area-wt): OGGM's
  profile steepens downwards, Henz's is straight.
- Accumulation gradient (500 m above): 0.0051 / 0.0056 ≈ Henz 0.005. But OGGM has no cap:
  at the glacier top it reaches 2.9 (median) / 3.9 (area-wt) m ice vs Henz's 2.0 cap.
- MB at the LIA terminus: OGGM −3.9 m ice (median) vs Henz −6.2.
- The same as step 1, now visible per glacier: same ELA, flatter below it, more
  accumulation at the top.

**2. Alps-wide ELA.** Links (`lia_rgi6_links`, main outline): ≥ 90% of the group's RGI area
inside the outline, and other-main RGI glaciers ≤ 10% of the overlap. 1889 of 2355 outlines
confident, 1741 with a Henz ELA and every RGI glacier modelled: 3497 of 4203 km² LIA area.
The strict variant (every glacier ≥ 80% inside) changes nothing.

| OGGM ELA 1800–49 − Henz (m) | median | area-wt | P16–P84 | r | within ±100 m |
|---|---|---|---|---|---|
| ens118 | −44 | −11 | −138 to +57 | 0.90 | 66% |
| ens118, LIA ≥ 1 km² (n 749) | −12 | −5 | −85 to +82 | 0.89 | 78% |
| ens010 | −20 | +12 | −117 to +79 | 0.89 | 69% |
| mean of the 5 states | 0 | +32 | −91 to +99 | 0.90 | 70% |
| ens118, 1850–1875 | +5 | +36 | −90 to +102 | 0.89 | 70% |

- **The level is right**, as found on the 45 glaciers: within ~±40 m Alps-wide, whichever
  member or LIA period is used.
- `figs/lia_ela_alps.png` is ens118, the coldest of the 6 members. The member is almost a
  uniform shift: median bias −44 (118), −20 (010), −4 to +4 (169 / 007 / 083), +43 m (023).
  After removing each member's Alps-wide offset, the per-glacier differences between
  members have a std of 10 m. r, the debiased RMSE, the regional contrast and the
  size trend (< 0.5 km² vs ≥ 2 km²: −80 to −90 m) are the same for every member.
- **Per-glacier pattern: right, but it carries no information.** r = 0.90 overall, 0.85
  within regions. OGGM even has Henz's sun-exposure effect (shaded glaciers higher ELA
  than the regional median: −4.9 vs Henz −3.7 m per degree of sun incidence), although
  OGGM has no aspect. But the geometric ELAs of the LIA outlines in Henz's CSV (THAR, AAR
  0.67, AABR) do better: AABR r 0.95, debiased RMSE 79 m (OGGM 113), sun effect −3.6.
  Partial r(Henz, OGGM | AABR) = −0.05. Henz's per-glacier ELA *is* the glacier's
  position, and OGGM inherits the position through the per-glacier calibration (its
  present-day ELA sits on today's glacier). This is not a test of the MB model.
- **Regional pattern: right ordering, too much contrast.** Regional medians r 0.95, but the
  OGGM range is 764 m vs 531 m (slope 1.33; the geometric methods 1.09–1.11). The large
  regions are within −65 to +15 m (Pennine, Graian, Bernese, Rhaetian, Tauern). The
  low-ELA, small-glacier regions are too low: Glarus −83, Savoy Prealps −121, Northeastern
  −75, Dolomites/Julian −258 m (medians).
- **Size dependence is the OGGM-specific signal.** OGGM − Henz by LIA area: < 0.5 km² −95 m,
  0.5–1 −36, 1–2 −19, ≥ 2 km² −8 to +6. AABR − Henz shows no such trend (+4 for < 0.5).
  Spearman ΔELA vs LIA area +0.43, vs prcp_fac −0.41 (the high-prcp_fac glaciers have the
  low ELA). It matches the small-glacier LIA overgrowth (area ×1.66 for < 0.5 km², step 1
  item 5): a too-low ELA on small glaciers is a candidate cause. Not tested yet: is it the
  calibration of small glaciers (Hugonnet noise, prcp_fac), their forcing, or both?
- Today: OGGM 1971–90 / 2000–19 ELA − Henz LIA ELA = +75 / +277 m (median), as in step 1.

**Conclusion.** Henz's ELA tests the ELA *level* and the regional contrast, not
glacier-to-glacier skill: the latter is geometry, for them and for us. The level agrees
(the LIA climate is not too warm). Two new model issues: the regional contrast is
exaggerated (×1.3, mostly the small-glacier regions), and small glaciers have a LIA ELA
~100 m too low, consistent with their LIA overgrowth.

## Step 4: OGGM vs WGMS MB profiles, all glaciers with ≥ 10 years (2026-11-09)

The user: before tweaking OGGM, show OGGM's MB gradients vs WGMS over the observation
period for every glacier with > 10 years of data. Step 1 had 30 of them (ablation gradient
only). Now there are 36: Adler, Lunga, Tsanfleuron, Ries occ. and Stubacher Sonnblick
(1964–80) were missing from `ids.txt`. Maladeta is 11-02 (excluded) and Venediger has 8
years. Claridenfirn's profile is unusable (gradient 0.05, mean −4.9 m ice), so 35 remain.
OGGM: the a5v10 top particle, ens010 climate (all members are the same series after 1850),
on the same bands and years. Scripts: `wgms_gradients.py` (13 s), `plot_wgms_grad.py`.
Output: `out/wgms_gradients.txt`. Figures: `figs/wgms_profiles.png` (mean profiles),
`figs/wgms_gradients.png`.

| ablation gradient (500 m below the obs ELA), mm ice / m | n | WGMS | OGGM | ratio median | area-wt |
|---|---|---|---|---|---|
| all | 35 | 6.3 | 5.4 | 0.98 | 0.81 |
| ≥ 3 km² | 13 | 7.7 | 5.5 | 0.80 | 0.80 |
| < 3 km² | 22 | 6.1 | 5.4 | 1.05 | 0.87 |
| ≥ 30 years | 15 | 7.3 | 5.4 | 0.70 | 0.74 |

- **OGGM's gradient doesn't vary between glaciers** (P10–P90 4.5–7.2 vs obs 3.8–9.5
  mm/m). Across glaciers it is uncorrelated with the obs (Spearman −0.21). It is too flat
  on the large / long-record glaciers (Vernagt 0.49, Kesselwand 0.32, HEF 0.64,
  Findelen 0.57, Gietro 0.62, Hallstätter 0.31) and too steep on some small ones
  (Fontana Bianca 3.2, Goldberg 2.8, Limmern 1.7). As in step 1.
- **New, and the bigger error: the accumulation zone.** The observed profiles are concave:
  nearly flat above the ELA. Accumulation gradient 1.3 (obs) vs 5.0 (OGGM) mm/m, 28
  glaciers. MB of the top band, median: obs +0.08, OGGM +0.78 m ice; glaciers ≥ 3 km²
  +0.09 vs **+1.65**. OGGM's profile is nearly linear up to the top (HEF, Vernagt,
  Findelen, Allalin, Hohlaub, Adler, Kesselwand all show it). The lowest band is close
  (≥ 3 km²: −3.5 obs, −3.2 OGGM). On the large glaciers, the "too flat" gradient is
  mostly a profile that is too high at the top, less so one that is too weak on the tongue.
- Henz's profile (0.005, capped at 2 m ice) is not WGMS-like above the ELA either.
- Caveats: WGMS accumulation-zone values rest on few stakes / pits and are often
  extrapolated. The band-mean MB (unweighted) is less negative in OGGM by +0.25 m ice in
  2000–2020 and +0.45 before. That is the profile shape plus glaciological vs geodetic
  calibration, not a separate bias.
- OGGM's precipitation does not change with height (only the solid fraction). So the
  accumulation-zone gradient comes from melt decreasing with height. The top-band excess
  points to too little high-elevation melt or too much solid precipitation there
  (prcp_fac 2.5–3.5). A precip gradient (pg05 / pg10, step 2) would make it worse. The
  observed profiles argue for a profile that is flat at the top and steep on the tongue,
  which the TI model with a constant lapse rate can't produce. To discuss before tweaking.

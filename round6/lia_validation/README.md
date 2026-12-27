# round6/lia_validation: OGGM LIA state against the Reinthaler & Paul outlines

The simulated Little Ice Age (LIA) state is compared with the Reinthaler &
Paul (2024) LIA outlines of the Alps (4448 outlines, 4248 km², 284.8 km³).
The comparison is done regionally and per outline. The model is the round 5
ensemble `ens_pf3.5_mf5_lam12`: 192 HIST members, 1000–2025, all 3892 11-01
glaciers. Before 1850, HIST == NAT of the same member.

Their volume is a reconstruction (area × mean thickness on their own bed),
so the volume comparison is model to model; area is the firmer target.

Run with the oggm_env python from this folder:

1. `extract_lia.py` (~20 s) -> `lia_model_hist.nc`, per member and glacier:
   - the max area_min_h over 1800–1875 and 1820–1860, the volume in the year
     of that max, and the year;
   - area / volume in 1850, 2003 and 2015.
2. `validate.py` (~30 s; `WINDOW=1820_1860` for the check), Steps 1–2 and
   the variance decomposition. Outputs:
   - `lia_regional_<W>.csv`;
   - `lia_per_outline_<W>.csv`: one row per `modelled` / `shared` outline,
     joinable on `LIA_ID`. Group values are in the `group_*`, `mod_*` and
     `lr_*` columns, frac_of_rgi weighting in the `frac_*` columns;
   - `lia_variance_<W>.csv`, `lia_worst20_<W>.csv`;
   - `figs/lia_{regional,distributions,breakdown_area,breakdown_vol,spread,map,shrinkage}_<W>.png`.
3. `calibration_options.py` (~40 s), Step 3:
   - `leclercq_lia_<W>.csv`: Leclercq length records against the outline
     mismatch;
   - `calib_options_<W>.csv`: the attribution share under each calibration
     option;
   - `figs/lia_calibration_<W>.png`.

## Choices

- **LIA state** = the sum of per-glacier maxima of area over **1800–1875**
  (project default), with the volume in the year of each glacier's maximum
  area. A 1820–1860 window gives the same numbers within 10 km² / 0.6 km³:
  the model peaks in the 1850s everywhere (see Timing).
- **Runs:**
  - `ens010`: the calibration member, P54 of the 1820–1850 NAT volumes;
  - `ens178`: the round 6 attribution state, the largest 1850 volume;
  - the 192 HIST members for the spread.
- **Missing output:** ~104 glaciers per member (6.6 km² of RGI area) have no
  output.
  - Glaciers with output in other members get their median over those
    members.
  - The 102 glaciers that never have output get the median LIA / RGI ratio
    of their size class. Their simulated LIA area is ~31 km² (ens010).
- **Groups:** each RGI glacier goes to its `is_main_lia` outline.
  - The 59 `shared` outlines are **merged** into the neighbour holding the
    RGI ice that covers them: 53 groups, 21.6 km².
  - Dropping them instead, or spreading each glacier over its outlines by
    `frac_of_rgi`, changes the median log ratio by < 0.05.
  - Under frac weighting the shared outlines themselves come out too small
    (median ×0.67): they only get the slivers.
  - So: 2244 groups, 3838 km² / 274.9 km³ observed.
- **Remnant outlines (not in the brief):** 118 RGI glaciers have a `remnant`
  outline as their main outline. They are simulated, and their outlines are
  also in the not-modelled correction.
  - Their simulated LIA state (46 km² / 1.7 km³, ens010) is therefore
    removed from the model total when the not-modelled outlines are added
    back. Otherwise it would be counted twice.
  - They are not in the per-outline comparison.

## Step 1: regional validation (1800–1875)

Not-modelled outlines (`no_rgi`, `remnant`, `sliver_only`): 2145 outlines,
410.3 km² (9.66%) and 9.88 km³ (3.47%). They are added to the model, either
additively or multiplicatively.

| | ens010 | ens178 | members P50 (P5–P95) | obs (±1σ) |
|---|---|---|---|---|
| area, model as is | 3959 | 4455 | 3870 (3547–4254) | 4248 ± 217 |
| **area, + not modelled (additive)** | **4323 (+1.8%)** | 4807 (+13%) | 4234 (3921–4606) | 4248 ± 217 |
| area, ÷ (1 − 0.0966) | 4331 | 4867 | 4232 (3886–4645) | |
| volume, model as is | 236 | 266 | 230 (210–254) | 285 ± 44 |
| **volume, + not modelled (additive)** | **244 (−14%)** | 274 (−4%) | 238 (219–262) | 285 ± 44 |
| volume, ÷ (1 − 0.0347) | 243 | 274 | 236 (217–261) | |
| area in 1850, additive | 4171 | 4673 | 4024 (3685–4459) | |
| volume in 1850, additive | 236 | 267 | 226 (204–252) | |
| ΔV LIA -> 2015, corrected | 146 | 176 | 140 (122–164) | 180 ± 39 |
| area ratio LIA / 2015, corrected | 2.50 | 2.78 | 2.45 (2.30–2.66) | 2.35 |

- **The additive / multiplicative choice hardly matters:** 8 km² and
  1.5 km³ for ens010, < 1.3% for every run.
  - The correction itself matters a lot for area: it is +364 km² against a
    raw deficit of −289 km² (ens010).
  - For volume it is small (+8 km³).
- **After the correction, the area of the calibration member and of the
  member median is within 2% of the observed.**
  - ens178 is 13% too large, outside 1σ.
  - The volume is 4–16% low, within the 15% (1σ) of the reconstruction for
    ens178 and the upper members.
  - So the model's LIA glaciers are thinner than Reinthaler's: mean
    thickness 56 m (ens010) against 67 m. That is consistent with the
    present-day inversion (consensus) being thinner than their bed.
- **Glaciers without an LIA outline:** 315 Alpine RGI6 glaciers, 10.8 km²
  of RGI area. In the model they grow to **100 km² / 3.3 km³** at the LIA
  (ens010; ens178 124 km² / 4.0 km³), i.e. about 9× their RGI area. They are
  kept in the totals as asked. Without them ens010 is 4223 km² / 241 km³.
  This is the small-glacier overgrowth again (see Step 2).
- **ΔV LIA -> 2015** (assuming the not-modelled ice is gone by 2015):
  146 km³ (ens010) to 176 km³ (ens178), against 180 ± 39. The area ratio is
  2.45–2.78, against 2.35. The model's 2015 area is 1729 km² (obs 1806).
- **Timing:** the area-weighted mean year of the maximum is 1852–1858 in
  every subregion (ens010), and 81% of the RGI area peaks in 1851–1860.
  - The model has no west-east gradient (observed: 1820s in the west,
    1850–60s in the east).
  - Reason: all HIST members share one climate from 1850, with cold 1850s,
    and before 1850 the members are a shared central LMR plus white noise.
  - The regional numbers barely depend on the window (1820–1860: within
    10 km²); the 1850 snapshot is ~150 km² smaller.

## Step 2: per outline (2244 groups)

Mismatch = ln(model / obs). Distributions are in
`figs/lia_distributions_*`, breakdowns in `figs/lia_breakdown_{area,vol}_*`.

| | median | P16–P84 | within ×1.5 |
|---|---|---|---|
| area ens010 | ×1.06 | ×0.60–2.16 | 50% |
| area ens178 | ×1.27 | ×0.73–2.69 | 47% |
| area, member median | ×1.04 | ×0.58–2.08 | 51% |
| volume ens010 | ×0.97 | ×0.50–2.66 | 41% |
| volume ens178 | ×1.22 | ×0.61–3.42 | 41% |

**Breakdown (ens010, area):**
- **Size:**
  - LIA outlines < 0.1 km² are ~3.7× too large (median; their summed area
    ×4.5), and 0.1–0.5 km² ×1.3.
  - Above 1 km² the median is ×0.85–1.1, with no bias in the sum.
  - The regional sums hide this. Small glaciers add +150 km² (ens010);
    the 1–20 km² class loses −160 km², and in volume it loses 36 km³
    (figure `lia_regional`, panels c and d).
- **Minimum elevation > 2900 m:** ×3.2. Median elevation > 3200 m: ×2.1.
  These are the same small, high glaciers.
- **RGI / LIA area > 0.75** (glaciers that hardly shrank): ×2.4. Glaciers
  that shrank most (< 0.1) are ×0.7.
- **Source inventory:** Maisch (CH) ×1.27, Gardent (FR) ×1.0, Fischer (AT)
  ×0.81, Knoll (S. Tyrol) ×0.72, Zanoner (Trentino) ×0.79.
- **Subregions:** the eastern ones (reg_ID 12 ×0.62; 10–11 ×0.9) are too
  small, the central-west ones too large (2, 4, 6, 7: ×1.3–1.6). This is
  partly the inventory difference, because inventories follow borders.
- **Map** (`lia_map`): 0.5° cells between 11.5 and 13.5°E are at
  Σmodel / Σobs 0.6–0.8; Valais and Bernese Oberland at 1.0–1.2.
- **Shrinkage** (`lia_shrinkage`, a/b): the model gets the glacier-to-glacier
  pattern of how much each glacier shrank only partly. The ln-ln slope is
  0.73 area-weighted (0.56 unweighted), r = 0.50.

**Ensemble spread** (`lia_spread`): the spread across members, σ(ln model),
is 0.24 (rms), against a mismatch sd of 0.77 (area) and 1.14 (volume).
- The median |mismatch| is **4.1× the member spread**.
- The observed area is inside the member P5–P95 for only 23% of the
  outlines (17% of the area); 6% for < 0.1 km², 14% for 5–20 km².
- Picking the closest member per outline gives a median |ln ratio| of 0.13,
  but an rms of 0.58.
- So the per-outline mismatch is far larger than what the pre-1850 climate
  ensemble can explain. It is a model (or inventory) error, not climate
  noise.

**20 worst outlines** (|Δarea|, ens010; `lia_worst20_*.csv`):

| LIA_ID | main glacier (RGI60-11., n glaciers) | inventory | obs km² | model km² (P5–P95) | ln ratio | vol obs / model km³ | 2003: RGI / model km² |
|---|---|---|---|---|---|---|---|
| 3860 | Aletsch (01450, 11) | Maisch | 105.6 | 85.7 (82.1–87.7) | −0.21 | 19.23 / 9.51 | 90.9 / 68.8 |
| 4021 | Gorner (02822, 5) | Maisch | 65.5 | 77.4 (76.0–79.2) | +0.17 | 7.69 / 10.63 | 58.2 / 68.1 |
| 1465 | Gepatsch (00746, 1) | Fischer | 22.2 | 11.5 (10.5–12.3) | −0.66 | 2.46 / 0.88 | 16.6 / 6.1 |
| 2510 | Plaine Morte (02072, 1) | Maisch | 11.5 | 1.0 (0.6–1.4) | −2.40 | 1.55 / 0.03 | 7.7 / 0.1 |
| 3213 | Trift, Gadmental (01198, 4) | Maisch | 19.6 | 29.3 (27.7–29.7) | +0.40 | 1.79 / 2.82 | 15.9 / 23.6 |
| 3830 | Unterer Grindelwald (01346, 7) | Maisch | 23.3 | 31.6 (30.4–32.4) | +0.31 | 2.35 / 2.75 | 19.9 / 26.5 |
| 4276 | (02064, 8) | Reinthaler | 10.5 | 18.7 (15.1–21.2) | +0.57 | 0.62 / 1.31 | 4.7 / 10.2 |
| 4047 | (02914, 2) | GlaRiskAlp | 8.3 | 2.1 (1.8–2.2) | −1.39 | 0.84 / 0.08 | 1.2 / 0.8 |
| 2844 | (01827, 11) | Maisch | 26.7 | 32.6 (29.0–33.4) | +0.20 | 3.07 / 3.29 | 20.5 / 25.8 |
| 4025 | (02801, 14) | Maisch | 24.9 | 19.5 (18.1–21.6) | −0.24 | 2.70 / 1.66 | 15.4 / 12.8 |
| 1118 | (03039, 9) | Gardent | 16.6 | 21.9 (20.4–23.1) | +0.28 | 1.45 / 1.80 | 9.9 / 16.3 |
| 1840 | Findelen (02773, 4) | Maisch | 21.9 | 16.5 (14.9–17.2) | −0.28 | 1.97 / 1.05 | 17.0 / 8.0 |
| 2686 | Rhone (01238, 3) | Maisch | 20.0 | 14.8 (14.2–15.4) | −0.30 | 2.52 / 1.54 | 15.9 / 10.9 |
| 1185 | (03164, 3) | Gardent | 8.5 | 3.4 (3.0–3.9) | −0.93 | 0.37 / 0.15 | 2.2 / 1.5 |
| 3435 | (02507, 5) | Maisch | 15.1 | 10.1 (9.0–10.4) | −0.41 | 1.18 / 0.60 | 11.4 / 5.5 |
| 4020 | Furgg (02819, 2) | Maisch | 12.3 | 17.2 (16.7–18.0) | +0.34 | 0.94 / 1.55 | 6.8 / 13.6 |
| 1980 | Unteraar (01328, 15) | Maisch | 33.4 | 38.3 (36.9–41.7) | +0.14 | 5.49 / 5.18 | 26.6 / 28.8 |
| 1430 | (00632, 2) | Fischer | 3.3 | 8.2 (7.8–8.7) | +0.91 | 0.23 / 0.66 | 0.7 / 6.3 |
| 3390 | (01889, 1) | Maisch | 0.7 | 5.5 (5.1–5.9) | +2.00 | 0.06 / 0.45 | 0.2 / 3.6 |
| 3699 | (02746, 4) | Maisch | 8.0 | 12.7 (11.8–13.6) | +0.47 | 0.58 / 1.07 | 6.0 / 8.3 |

**In all 20, the sign of the LIA mismatch is the sign of the model's own
2003 area misfit against RGI** (last column). The model starts from the RGI
geometry in year 1000. The dynamic calibration matches only the 2000–2020
mass balance, not the RGI-date state.
- Aletsch is at 69 of 91 km² in 2003 (4.5 of 13.2 km³ inversion volume).
- Plaine Morte has almost vanished by 2003 (a flat plateau glacier).
- Gorner, Trift and Unterer Grindelwald are too large.
- Aletsch's LIA volume of 9.5 km³ (obs 19.2) is below its own 2003
  inversion volume.

## Step 3: should we calibrate glacier by glacier to the LIA state?

### Systematic vs scatter

R² of ln(model / obs), area, ens010 (`lia_variance_*.csv`; 5-fold CV R²
within 0.02 of these):

| predictors (parameters) | R² | R² area-weighted |
|---|---|---|
| size (3) | 0.44 | 0.04 |
| elevation, median + min (3) | 0.21 | 0.02 |
| RGI / LIA area (2) | 0.17 | 0.13 |
| subregion (14) | 0.15 | 0.09 |
| inventory (10) | 0.11 | 0.08 |
| subregion + inventory (23) | 0.18 | 0.12 |
| size + elevation + subregion + inventory (27) | 0.53 | 0.16 |
| + RGI / LIA area (28) | 0.58 | 0.28 |
| **model 2003 area / RGI area alone (2)** | 0.27 | **0.47** |
| all + 2003 misfit (29) | 0.83 | 0.81 |

- **By count, the mismatch is mostly systematic:** small and high glaciers
  are too large. A size correction removes 44% of the variance.
- **By area, it is mostly not systematic:** size, elevation, subregion and
  inventory together explain 16%.
- **What is left is mostly the model's own present-day misfit.**
  - The 2003 area misfit alone explains 47% (r = 0.84 for outlines
    > 5 km²), and with the others 81%.
  - 53% of the LIA area sits on outlines whose model area in 2003 is
    > 25% off RGI.
- A subregional correction would remove ≤ 12% of the area-weighted
  variance. It is not worth it, apart from noting the eastern deficit.

### Degrees of freedom

- Each glacier already has one free parameter (melt_f), fitted to one
  target (Hugonnet 2000–2020).
- Fitting the LIA state as well needs a second per-glacier parameter
  (temp_bias or prcp_fac): 2 parameters for 2 targets, with nothing left to
  validate against.
- The LIA targets are also noisy for exactly the glaciers that would move
  most:
  - small outlines, where digitisation and inventory differences dominate;
  - inventories with different ice divides (the Maisch / Fischer contrast).
  - The per-outline k of the emulation below has to be clipped to [0.2, 5]
    for 21% of the groups.

### Circularity with attribution and emergence

In the round 6 conditional set-up the LIA state enters attribution only
through the total loss L = V(1850) − V_hist:
- The anthropogenic loss A and the detection year do not depend on the 1850
  state across the 197 members:
  - A per glacier ens010 vs ens178: r = 0.999 (round6/glaciers);
  - **volume detection year (SNR > 2) identical for 96% of the glaciers,
    within 2 yr for 99%**;
  - median 2000 for both states.
- So "LIA sets emergence" does not hold here. Using the observed LIA in L
  is not circular: it is the Reinthaler anchoring, done regionally already.

Emulation (state ens178, 2025; `calib_options_*.csv`, figure
`lia_calibration` c):
- V(1850) is rescaled around the 2015 volume:
  V(1850)' = V2015 + k (V(1850) − V2015).
- k comes from the outlines, either area-based, V_target = V_mod
  (A_obs / A_mod)^1.375, or volume-based, V_target = V_obs.
- A is kept fixed.

| option | target | regional share | median share (P16–P84) | Spearman(share, size) |
|---|---|---|---|---|
| none | | 67% | 54% (39–68) | 0.73 |
| uniform, Reinthaler ΔV 180 | | 61% | 48% (34–61) | 0.73 |
| uniform, from the outlines | area | 79% | 65% (47–81) | 0.72 |
| | volume | 63% | 50% (36–64) | 0.73 |
| per subregion | area | 79% | 66% (44–89) | 0.50 |
| per LIA size class (6 k) | area | 79% | 76% (52–129) | 0.14 |
| | volume | 62% | 63% (41–111) | 0.13 |
| per outline | area | 76% | 70% (35–172) | 0.05 |
| | volume | 61% | 57% (30–145) | 0.08 |

- **The regional share is set by the target, not by the spatial detail of
  the calibration.**
  - Area-based targets give 76–79%: the area says ens178 is too large,
    k = 0.82.
  - Volume-based targets give 61–63%: Reinthaler's thicker bed says
    ens178 is about right, k = 1.08.
  - A finer calibration then moves the regional share by < 3 points.
- **The per-glacier share and its size dependence do change.** A size-class
  correction alone removes most of the "share rises with size" result
  (Spearman 0.73 -> 0.14).
- **But that emulation is not trustworthy for small glaciers.** A cannot
  stay fixed when the mismatch is a model bias rather than 1850 climate
  noise, and it is 4× the member spread.
  - An overgrown glacier is also overgrown in its natural runs, so its A is
    inflated as much as its L.
  - Shares > 100% (P84 1.1–1.7) are the symptom.
  - So the size dependence of the per-glacier share sits on glaciers whose
    LIA state is 1.3–3.7× too large. Treat it as unconfirmed.
- A parameter-based recalibration (melt_f / temp_bias per glacier to hit the
  LIA) would change the glacier's sensitivity, hence A itself. That is where
  circularity would enter, and it cannot be quantified without new runs.
  - The v7 sweep shows the trade-off regionally: melt_f prior 7 gains
    300–500 km² of LIA area, but worsens the 2000–2020 mismatch (−177 ->
    −256 kg m⁻² yr⁻¹) and the 2003–2015 area loss.

### Independent check: Leclercq lengths

17 records; Bossons is RGI60-11.03646, not 03648 (Bionnassay). Note that
`climate_analysis/leclercq_alps/` still uses 03648. The check is the
retreat from the LIA maximum to the last observation, 1978–2010
(`leclercq_lia_*.csv`, figure `lia_calibration` a/b):
- **The model retreats too little:** median ×0.77 of the observed.
  - Hintereis ×0.36, Unterer Grindelwald ×0.38, Wurten ×0.46, Gepatsch
    ×0.55, Ob. Grindelwald ×0.60.
  - Within ±20%: Argentière, Bossons, Forni, Rotmoos, Pré de Bard,
    Rosenlaui, Rhône, Pasterze.
- **The length error does not follow the outline area error** (r = −0.43,
  the wrong sign for a common cause).
  - Unterer Grindelwald and Wurten are too large in area but retreat too
    little. Hintereis is close in area (×0.86) but has a third of the
    retreat.
  - So the length deficit is a flowline-geometry issue: elevation bands put
    the area change at all elevations, not at the snout. The LIA area does
    not constrain it.

## Recommendation

**No per-glacier calibration to the LIA state, and no subregional
correction.** Instead:

1. **Use the regional comparison as the validation.** After correcting for
   the unmodelled outlines:
   - the calibration member and the ensemble median match the LIA area
     within 2%;
   - the volume is 14–16% low, within the reconstruction's 15% (1σ), and
     consistent with a thinner present-day bed;
   - ens178, the attribution state, is 13% too large in area. That is worth
     a sentence, because the share depends on the target: 61% volume-based
     vs 76–79% area-based.
2. **Per glacier, the dominant error is the present-day state, not the LIA.**
   - The model is 25% off its RGI area in 2003 on outlines holding half of
     the LIA area.
   - The present-day state can be constrained without touching the LIA:
     add the RGI-date area or volume to the dynamic calibration (OGGM's
     dynamic spinup + melt_f, or the V(RGI date) tolerance idea of
     2026-10-24).
   - Then rerun this validation: the LIA outlines become an independent
     test instead of a target.
3. **Paper:**
   - Report the regional numbers above.
   - Mention the size-dependent overgrowth of small glaciers (< 0.5 km²) at
     the LIA, and its consequence: the per-glacier share's dependence on
     size is not robust.
   - Keep the conditional framework. Detection does not depend on the LIA
     state, and the share does only through L, which the regional
     Reinthaler anchoring handles.

Evidence against per-glacier LIA calibration:
- the area-weighted mismatch is mostly the present-day misfit (R² 0.47),
  not something an LIA target should absorb;
- no degrees of freedom are left to validate;
- noisy small-outline targets (21% clipped k);
- inventory-dependent ice divides;
- the length records do not support the outline errors;
- it changes the per-glacier shares mostly through glaciers where the model
  is structurally wrong.

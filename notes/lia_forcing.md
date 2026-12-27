# LIA forcing experiments: does a bigger LIA state help? (2026-11-03/04)

The climate side of the LIA work. It was split out of `notes/lia_geometry.md` on 2026-11-05:
the geometry levers stay there, and the two are separate questions. The code lives in the
same folder, `lia_geometry/` (README there): `member_lengths.py`, `make_tpert.py`,
`lf_regional.py`, `lf_analyse.py`, `ela_check.py`, and the `tpert` lever of
`glacier_lab.py`. Runs use the a5v10 parameters (round 7 gdirs), with no recalibration
unless stated.

**Follow-up:** option (i) below became round 8: our own LMR ensemble with MC-run offsets
(`notes/round8.md`, forcing in `notes/forcing_history.md`).

## The question (user, 2026-11-03 ~15:00)

- The user's framing: ens118 being closest to the LIA obs is a feature, not a bug. The LIA
  may be a "freak event" that only a few LMR members reach, so there is no need to bring
  the median member to the obs.
- Climate alone can't explain the LIA (GRL 2022, doi 10.1029/2022GL100363). ens118 gives a
  bigger LIA and an early, sustained retreat.
- Options discussed (the user decides):
  - (i) more low-frequency variance in the LMR members;
  - (ii) a blanket pre-1850 cooling of all members, ramped out. NAT == HIST before 1850
    keeps it in both. Recalibrate AdaPBS on it. The share will drop because L grows and A
    hardly changes.
- Region-wide, ens118 matches the LIA area: LIA / RGI 1.83 = obs 1.83 over 2212 outlines,
  and 1.28 vs 1.25 on the 18 test outline groups (`terminus_analysis.py`, see
  lia_geometry.md step 1).

## Member lengths vs Leclercq, no new runs (`member_lengths.py`)

Output: `members/member_lengths_ens_v8_adapbs_a5v10.csv`. 15 glaciers, the 192 HIST
members of round 7, median length change (m):

| | 1860–1920 | 1920–1970 | 1970–2000 | retreat ratio (LIA max -> last obs) |
|---|---|---|---|---|
| obs | −614 | −679 | −211 | 1 |
| ens023 / 083 / 010 | −70 / −114 / −160 | −300 / −312 / −300 | −264 / −336 / −336 | 0.53 / 0.53 / 0.57 |
| ens118 | −350 | −396 | −264 | 0.65 |
| members P5–P95 | −342 to −104 | −396 to −268 | | 0.47–0.61 |

- Across members, the 1860–1920 retreat scales with the corrected LIA area: −43 m per
  100 km² (r −0.81). The retreat ratio rises by +0.021 per 100 km² (r 0.72). At the
  observed 4248 km² that gives −388 m and 0.62. Matching −614 m would need ~4770 km² (+12%
  over the outlines). **A bigger state alone can't match both the LIA area and the
  retreat: it needs geometry that turns the extra ice into length** (lia_geometry.md,
  round B).
- 1920–1970 is also half the observed in every member: the "fine after 1925" assumption
  does not hold with the current model. The lag persists, and 1970–2000 retreats too much
  (the 1970s–80s readvance is missed).
- Forcing in 1860–1920 (from the round A timing finding, lia_geometry.md): no sustained
  warming. HEF ens010 JJAS vs 1961–1990: 1840–59 −0.66 K, 1860–79 −0.32, 1880–99 −0.43,
  1900–19 −0.52; winter P flat.

## Share of the post-1850 retreat in 1850–1900, per member (2026-11-09)

`climate_analysis/leclercq_alps/retreat_fraction_1850_1900.py` (~1.5 min). It is relative
only: per glacier, a = first obs ≥ 1850, b = obs closest to 1900, e = last obs (2000–2010),
and f = ΔL(a→b) / ΔL(a→e). The model uses the same glacier and years. 21 Leclercq glaciers
in 11-01, 192 round 7 HIST members (a5v10). The dates are in `*_glaciers.csv` and the member
scores in `*_members.csv`.
- Obs: median f 0.31, aggregate (Σ a→b / Σ a→e) 0.295.
- Members: aggregate P5–P50–P95 0.03 / 0.12 / 0.21, median f 0.10. **None reaches the
  obs.** The best is ens027 (aggregate 0.25, median f 0.25, median |Δf| 0.09). Then ens111 /
  074 / 126 / 052 (0.22–0.23); 16 members ≥ 0.20. The ranking by median |Δf| agrees
  (Spearman 0.92).
- State members (median |Δf| rank out of 192): ens007 65, ens169 74, ens118 83, ens083 148,
  ens023 153, ens010 160.
- A bigger LIA (corrected area) gives an earlier retreat: r 0.60 with the aggregate f.
- Per glacier, the model median is at or below 0 for Gepatsch, Gurgler, Hintereis, Roseg
  and Unteraar: they still advance or hold until ~1900. Only Argentière and Wurten (obs f
  0.03) are matched or exceeded by most members.
- **Cutoff 1925** (`B_YEAR=1925`; files `retreat_fraction_1850_<B_YEAR>_*`) discriminates
  better. Obs aggregate 0.35 (glacier bootstrap 16–84% 0.32–0.39). Members: P50 0.17, max
  0.30 (ens073 / 003 / 085), so none is in the obs band.
  - Share vs LIA area: r 0.77, +3.6 points per 100 km². The fit reaches the obs at
    4376 km², inside the obs LIA area 4248 ± 217. With 1900: r 0.60, +2.2 points, 4634 km².
  - LIA-area terciles: median share 0.10 (smallest third) vs 0.22 (largest third).
  - State ranks (median |Δf|): ens169 26, ens118 45, ens010 128, ens007 135, ens083 152,
    ens023 169.
  - ens118 is well below the fit (−7 points at both cutoffs): its LIA is large, but its
    retreat is late.
  - Figures: `plot_retreat_fraction.py` -> `figs/retreat_fraction_1850_{1900,1925}_*.png`.
    (a) members: share vs LIA area. (b) glaciers: model vs obs share, by LIA-area tercile.
  - Reading: the timing of retreat is evidence for members with a bigger LIA, consistent
    with the LIA-area evidence. No member gets both, and a structural lag remains (lia_geometry).

## Tools (overnight 2026-11-03/04)

- `glacier_lab.py` lever `tpert=<name>`: a yearly dT from `forcing/<name>.csv`, added to
  every month (`TPertTIModel`).
- `make_tpert.py` writes two sets:
  - `forcing/cool01..03`: −0.1..−0.3 K before 1850, ramped to 0 at 1900;
  - `forcing/lfmc00..19`: the LMR v2.1 MC-run deviation from the MC mean, 31-yr mean, same
    ramp. 1800–1849 mean spread: std 0.15 K, range ±0.24 K.
- `lf_regional.py` + `run_lf_slurm.sh`: Alps-wide forward runs with the a5v10 params and no
  recalibration (as round 7). `base010` == round 7 ens010 exactly (checked).
  `lf_analyse.py` -> `regional/<tag>/summary.csv`, `figs/lf_<tag>.png`.
- `ela_check.py`: the model ELA (MB = 0 on a height grid, a5v10 particle) over the periods
  1820–49 / 1850–79 / 1971–90 / 2000–19 -> `out/ela_<ids>.csv`.
- HEF checks (a5v10 particle, no recalibration), LIA area / terminus / length gain:
  - ens010: 10.9 km² / 2352 m / +1.2 km;
  - ens010 −0.2 K: 11.9 / 2334 / +1.6;
  - ens118 −0.2 K: 13.0 / 2302 / +2.0;
  - obs group: 15.3 km², 2243 m, Leclercq ~+2.9 km.

Job: the Alps-wide forcing set `v1` (27 exps: base010, base118, ens010 cool01/02/03, ens118
cool01/02, ens010 + lfmc00..19) is 593317 (40 chunks).

## ELA (done 2026-11-04)

Median model ELA rise from 1820–49 to 1971–90 / 2000–19, on the 18 test glaciers:

| forcing | to 1971–90 | to 2000–19 |
|---|---|---|
| ens010 | +76 m | +283 m |
| ens118 | +121 m | +324 m |
| ens010 −0.2 K | +107 m | +314 m |
| ens118 −0.2 K | +152 m | +355 m |

On the 370-glacier sample, the rise to 1971–90 is +79 / +118 / +110 / +149 m in the same
order. To compare with the literature (not checked here): ~+100 m from the LIA to 1971–90
is the figure I recall (Maisch, Zemp et al. 2007). ens010 is low; ens118 is at or above it.

## Result: Alps-wide forcing set v1 (job 593317, done 2026-11-03 ~23:30)

- Coverage: 3815 glaciers (2 dropped for a failed run in some exp, 20 failed runs of
  103k), a5v10 params, no recalibration. `lf_analyse.py v1` -> `regional/v1/summary.csv`,
  `figs/lf_v1.png`.
- LIA area and volume are corrected as in round 7 (ens010 corrected + the raw difference).
- The terminus lowering is from the length and the RGI-date surface, for outlines > 1 km²
  (obs −293 m; −324 m for outlines > 5 km²).

| exp | LIA area (4248 ± 217) | LIA vol (285 ± 44) | ΔV LIA -> 2015 (180 ± 39) | A 2003 (RGI 2082) | dV 2000–20 (km³) | retreat ratio | Δlength 1860–1920 / 1920–70 / 1970–2000 (−614 / −679 / −211) | single outlines LIA/RGI (1.78) | terminus lowering > 1 / > 5 km² |
|---|---|---|---|---|---|---|---|---|---|
| base010 | 3797 | 208 | 113 | 2084 | −39.6 | 0.57 | −160 / −300 / −336 | 1.45 | −143 / −148 |
| base118 | 4307 | 237 | 138 | 2148 | −41.3 | 0.65 | −350 / −396 / −264 | 1.56 | −205 / −177 |
| ens010 −0.1 K | 4162 | 228 | 129 | 2165 | −41.7 | 0.56 | −268 / −414 / −264 | 1.52 | −187 / −169 |
| ens010 −0.2 K | 4531 | 248 | 146 | 2207 | −42.8 | 0.67 | −312 / −528 / −264 | 1.60 | −225 / −193 |
| ens010 −0.3 K | 4883 | 267 | 164 | 2229 | −43.3 | 0.73 | −416 / −528 / −336 | 1.67 | −263 / −221 |
| ens118 −0.1 K | 4703 | 258 | 156 | 2202 | −42.7 | 0.70 | −420 / −528 / −264 | 1.64 | −250 / −198 |
| ens118 −0.2 K | 5078 | 279 | 175 | 2228 | −43.3 | 0.76 | −468 / −528 / −264 | 1.73 | −284 / −230 |
| ens010 + LMR MC anomalies (20) | 3246–4731 (median ~3800) | 178–259 | 84–156 | | | 0.39–0.70 | 0 to −350 / | 1.30–1.65 | |

The terminus lowering here is measured along each glacier's own flowline, from the length
and the RGI-date surface. `terminus_analysis.py`'s −250 m for ens118 used the 1850–1875
state geometry instead. The method is the same across exps, so compare within this table.

- **LIA area is linear in the pre-1850 offset: ~+370 km² per 0.1 K** (ens010). The
  observed 4248 needs ens010 −0.12 K. ens118 is already there (its own noise ≈ −0.14 K).
- **LMR's own low-frequency uncertainty spans the observed LIA.** Of the 20 MC-run
  anomalies on ens010, 3 exceed 4248 (mc09 4435, mc10 4543, mc19 4731). 5 reach the obs
  1σ range (≥ 4031: + mc01 4100, mc18 4104; corrected 2026-11-04, was "4 more within
  1σ"). Round 7 members: 2 of 192 ≥ 4248, 24 within 1σ (rechecked 2026-11-05 from
  `round7/figs/lia_max_corrected_*.csv`). So the observed LIA is a ~15% event under LMR
  uncertainty: the user's "freak event" is plausible without changing the central
  reconstruction.
- Volume and ΔV need more. The obs ΔV LIA -> 2015 (180 ± 39) is reached only from about
  −0.2 K on ens118 (175) or −0.3 K on ens010 (164), where the area overshoots (5078 /
  4883). The model's LIA glaciers are thinner than Reinthaler's (known).
- 1860–1920 retreat: best −468 m (ens118 −0.2 K) vs −614. Timing matters. At the same LIA
  area, ens118 retreats more than ens010 + cooling: its cold is concentrated just before
  1850, so 1850 is further out of balance.
- **The size distribution stays wrong.** Even where the regional area overshoots, the
  single-glacier outlines > 1 km² stay below the obs (1.67–1.73 vs 1.78). The large
  outlines' terminus lowering also stays short (−230 vs −324 m for > 5 km²). Small-glacier
  overgrowth props up the regional total. That part is structural (geometry): see
  lia_geometry.md.
- With no recalibration, a pre-1850 cooling leaves the glaciers too large in 2003 (A
  +3–7%) and losing too much in 2000–20 (−42 to −43 vs −39.6 km³ for the base; obs
  ~−37 ± 5). Any adopted forcing change needs AdaPBS rerun on it.

The same forcings were also combined with the geometry configs on the 370-glacier sample
(`forward/s1`). Result: the forcing is the area lever and the geometry is the length
lever (lia_geometry.md, "sample forward runs").

## Summary (2026-11-04)

1. LIA area is linear in a pre-1850 offset (~+370 km² per 0.1 K, Alps-wide).
2. LMR's own low-frequency uncertainty (20 MC runs) spans the observed LIA area (3 of 20
   above 4248). The "freak event" reading is plausible without changing the central
   reconstruction.
3. ens118 −0.2 K matches the single-glacier outline area and the LIA terminus with the
   round 7 geometry. ΔV LIA -> 2015 needs about that much too (175 vs 180).
4. ELA: the model's LIA -> 1971–90 snowline rise is +79 m (ens010) to +149 m (ens118 −0.2 K).
5. The 1860–1920 retreat stays short with every forcing (best −468 m vs −614).
6. Any adopted forcing change needs AdaPBS rerun on it.

**Consistency with round 8 (2026-11-05):** the 20 MC-run anomalies on ens010 put 5 of 20
(25%) at ≥ 4031 km². The round 8 mc1.0 ensemble (200 members with offsets sampled from the
same MC-run covariance, on top of Mira's noise) puts 28% there, and round 7 12%
(`notes/round8.md`).

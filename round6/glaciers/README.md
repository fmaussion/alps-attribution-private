# round6/glaciers: per-glacier detection and attribution

Round 6 conditional set-up at the glacier scale: one 1850 state (default
ens010), its HIST run and its 197 natural runs from the same 1850 glaciers,
on the round 5 common subset (3784 glaciers). Run with the oggm_env python
from this folder.

1. `extract_cube.py <state> [vars]` -> `cube_<NAME>_state<state>.nc`
   (volume / area_min_h / length in km3 / km2 / km; NAT 1850-2021, HIST
   1835-2025 incl. the state's pre-1850 history). ~30 s. Done for 010 (all
   vars, 1.7 GB) and 178 (volume, for the state check).
2. `detection.py` -> `figs/glaciers_detection_*.csv`, `det_summary_*.csv`,
   `det_hist_2021_*`, `det_time_*`, `det_toe_*` (.png). Conditional SNR of
   15-yr trailing means, as the regional figures; detection year = SNR above
   the level for good until 2021.
3. `attribution.py` (STATE 178 by default, REF_YEAR 2025) -> `figs/glaciers_attribution_*.csv`,
   `attr_share_*`, `attr_y100_*`, `attr_states_*` (.png). Definitions in the
   docstring:
   - share = median_j(V_nat - V_hist) / (V(1850) - V_hist);
   - Reinthaler-emulated share: each glacier's 1850 -> 2015 model loss
     scaled by k = 180 / regional model loss (1.13 for ens178, 1.40 for
     ens010);
   - Y100 = first year the natural median (15-yr centred mean) is down to its
     2025 level: all HIST loss after Y100 is anthropogenic.

Shared settings in `common.py` (NAME, STATE, WINDOW, thresholds, glacier
attributes from the v7 `sw_pf3.5_mf5_lam12` gdirs).

## Results (ens010, 2026-10-28)

Detection (volume, SNR > 2 for good): median detection year 2000 (area-weighted
1998; regional 1997); 80% of the glaciers / 98% of the area detected by 2021.
Small glaciers are detected later (< 0.05 km2: 2006, SNR 2021 2.3; > 5 km2:
1997, SNR 6.1); slope does not matter (Spearman 0.06). Length: 99% detected.

Attribution 1850-2025: per-glacier share median 71% (16-84% 59-81); the
loss-weighted mean is the regional 81%. Reinthaler-emulated: median 51%
(regional 61%). It rises with size (Spearman 0.59: < 0.05 km2 64%, > 5 km2
84%), not with elevation. Most glaciers < 1 km2 are gone in HIST by 2025, so
their share is 1 - their natural loss fraction: they would have lost 36% of
their 1850 volume naturally (> 5 km2: 9%).
The 1850 state does not matter for the anthropogenic loss (ens178 vs ens010:
r = 0.999 per glacier, regional 126.4 vs 126.8 km3); only the total loss,
hence the share, changes (median 54% vs 71%).

Y100: median 1934 (16-84% 1928-1955; regional 1940), earlier for steep and
high glaciers (Spearman slope -0.44, elevation -0.48), weakly with size
(-0.21); ~6% only reach their present natural level at the end (still
losing naturally).

**Default attribution state: ens178** (user, 2026-10-28): the largest 1850
volume (258 km3, P99), so the smallest Reinthaler correction (k 1.13),
assuming the largest model LIA state is the closest to reality. ens178,
2025: share median 54% (16-84% 39-68; loss-weighted = regional 67%),
Reinthaler-emulated median 48% (34-61; regional 61%), Spearman with size
0.73. By size class, Reinthaler-emulated, ens178 / ens010: < 0.05 km2 38 / 46%,
0.1-0.5 km2 53 / 54%, > 5 km2 66 / 65%. So the two emulations agree for the
glaciers that hold the ice and differ for the small ones, which lose more of
their (larger) LIA state naturally with ens178 (58% vs 36% of V1850). Y100 is
the same (median 1934, regional 1943).

## Photo pairs (2026-10-30): `photo_pairs.py`

Before/after photo pairs scraped from the web
(`data/inventories/glacier_before_after_pairs_rgi6.csv`), RGI6 link score
>= 0.7: 265 pairs, 94 glaciers (all RGI 11, all in the subset; median area
7.4 km2), 199 pairs with a dated "before" photo (77 glaciers). State ens178
(cube re-extracted with length and area; detection rerun on it). Per pair,
for the change between the photo years: anthropogenic share = (HIST loss -
median natural loss) / HIST loss, p_nat (share of natural climates losing as
much), SNR. Per glacier: detection years (4 levels), share 1850-2025, Y100.
-> `figs/photo_pairs_<TAG>.csv`, `photo_glaciers_<TAG>.csv`,
`photo_pairs_{time,ranked,patterns}_<TAG>.png`.

- Headline variable **area** (visible, continuous); the modelled length moves
  in ~0.13 km steps (51 of 199 pairs at exactly 100% for length).
- Area share between the photos: median 94% (16-84% of pairs 80-103%); 191
  of 199 changes are beyond natural variability (p_nat < 5%).
- By "before" year: <= 1900 82%, 1901-1930 90%, 1931-1960 99%, 1961-1990
  108% (natural climates would have regained ice), after 1990 100%.
- Best predictor: "before" year relative to the glacier's own Y100 (Spearman
  0.80 for length); also span (-0.63). Not glacier size (-0.01).
- Lowest shares (~50-65%): pairs starting ~1900-1925 on glaciers that relax
  late (Y100 >= 1960 or not before 2025): Hochkönig, Pasterze, Gosau,
  Unteraar, Gries, Albigna, Hallstätter, Rhone, Adamello, Schneeferner.
  Austrian pairs: median 80% (length) vs Swiss 99%; Y100 correlates with
  slope (-0.52) and longitude (0.33): flat and eastern glaciers relax later.

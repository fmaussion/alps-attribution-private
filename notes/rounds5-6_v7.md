# Rounds 5–6, v7 gdirs

(Moved verbatim from CLAUDE.md on 2026-11-02. History and reasoning, not instructions.)

## NAT permutation experiment: conditional NAT ensembles (2026-10-26)

Idea (user): the current SNR compares each HIST member with *all* NAT
members, i.e. with other LIA states. A large state (ens041) shrinks
naturally after 1850, and that is counted as signal. Fix: restart member
*i*'s 1850 glaciers with each of the 197 NAT climates *j* (its own NAT
ensemble, all lines from the same 1850 state). Legitimate because the
pre-1850 members are the central LMR + white noise (see the open question
above): any NAT continuation *j* is as plausible for state *i* as its own.
NAT *j* keeps its own precip. (HIST precip after 1850 = ens148: not great,
observed precip eventually; put aside.)
- **States chosen by the 1850 regional volume** (user, 2026-10-26), not the
  1820–1850 mean: the permutation conditions on the 1850 state, it
  predicts the natural change after 1850 twice as well (R² 0.44 vs 0.20 for
  1850->1900), and the baseline cancels in the conditional signal.
  Quantiles in the 197 NAT runs of `ens_pf3.5_mf5_lam12`: min ens123
  (181.7 km³), P25 ens023, median ens117 (216.8), P75 ens054, max ens178
  (257.7); plus **ens010** (the calibration member: the v7 sweep gdirs use
  ens010's T, own P < 1850, ens148's P after; ens148 is only the precip
  donor) and **ens041**.
- Only 3 of 197 members have their 1600–1875 max area after 1800 (ens041
  1833, ens178 1850, ens075 1856); the median member peaks in the 1620s
  (central LMR coldest then), its 1800–1875 max is 13% below the 17th
  century one. Possibly an argument to weight the states later.
- **State gdirs DONE (2026-10-26):** `lmr_gdirs_v7_202610/states/
  sw_pf3.5_mf5_lam12_1850/`, an incremental `L4` on `exps/sw_pf3.5_mf5_lam12`
  L3 (OGGM 5e9f1332): dyn melt_f in settings.yml, per member
  `climate_historical_hist_ens###` and `model_flowlines_ens###_1850`.
  Restart: `run_from_climate_data(ys=1850, model_flowlines_filesuffix=
  '_ens###_1850', ...)`. 1850 volume == ensemble exactly; restart + own
  NAT/HIST climate == ensemble to < 7.5e-6 relative. See
  [lmr_gdirs_v7_202610/states/README.md](lmr_gdirs_v7_202610/states/README.md).
- **HIST runs from the states, for committed loss (DONE 2026-10-26):** L5
  on the L4 (`states/build_hist.py`, `submit_hist.sh`): each member's HIST
  run 1850–2025 from its state, `model_geometry_hist_ens###.nc` kept
  (yearly; 1.7 GB in total), diagnostics in `states/<tree>/runs/`. A
  committed-loss run starts in any year Y with `init_model_filesuffix=
  '_hist_ens###', init_model_yr=Y, ys=Y` (checked: a restart from 2000 ==
  the run to 5e-8). The restart differs from the continuous ensemble for
  ~40–50 tiny glaciers per member (regionally ≤ 0.0085 km³; one small
  glacier diverges: ens054 11.01252). **Use the L5 HIST runs (not the
  ensemble HIST) as the HIST side of the conditional SNR**: same restart as
  the permutation runs.
- NAT permutation runs are NOT stored with geometry (user, 2026-10-26):
  they converge after 50–100 years, and by 2000 they are so stable that
  their volume can stand in for a committed loss.
- **Permutation runs (round6, submitted 2026-10-26):** `round6/submit_perm.sh
  sw_pf3.5_mf5_lam12 sw_pf3.5_mf5_lam12_1850 perm_pf3.5_mf5_lam12`, job
  **588033** (400 tasks = 40 chunks × 10 batches of 20 NAT; each NAT
  climate run from all 7 states: 1379 runs). Output
  `round6/output/perm_pf3.5_mf5_lam12/perm_state###_nat_ens###_reg11.nc`
  + `perm_state###_hist_reg11.nc` (the L5 HIST strands). See
  [round6/README.md](round6/README.md). Smoke test OK (twin runs == round5
  NAT).
  - When done: check `sacct`, then **merge on the login node** (the slurm
    merge job hung > 20 min on imports in the test; the command is printed by
    submit_perm.sh: `round5/merge_ens.py <out> 40` + `round6/collect_hist.py
    <out> <state tree>`), then `round6/check_perm.py <out>`.
- Email to the crew about the permutation experiment and the precip request:
  draft reviewed 2026-10-26 (HIST continues as one strand after 1850, NAT as
  ~200; baseline 1820–1850; the natural shrinking of a large LIA state is
  counted as signal today). HIST will be rerun with observed precip.
- **round6 DONE (2026-10-26):** 400/400 tasks COMPLETED (slowest 1 h 53),
  1379 files merged on the login node + 7 HIST strands, 11 GB.
  `check_perm.py`: twin runs (state i + NAT i) == round5 NAT except 32–44
  tiny glaciers per state (regionally ≤ 0.005 km³). First look, regional
  volume in 1900 (all glaciers, km³): conditional NAT median 205–215
  (P5 188–198), HIST 191–200. **Every HIST strand is still inside its own
  conditional NAT P5–P95 in 1900**, incl. ens041 (HIST 200.0 vs P5 197.2),
  which the unconditional method put outside NAT from the onset.
- **Conditional SNR (2026-10-26): the 1850 state no longer matters.**
  `round6/preprocess_perm.py <name>` (regional volume / area_min_h on the
  round5 3784-glacier subset, 1 min; == round5 to 0.001 km³, no missing
  glacier) -> `round6/filtered/<name>/`; `round6/attribution/
  regional_conditional.py` -> `figs/regional_{volume,area}_conditional_
  state###_*` (one per state: HIST vs its own NAT, plus the current
  method's NAT median and SNR dashed), `figs/regional_snr_conditional_*`
  (all states) and `figs/snr_conditional_*.csv`. HIST and all NAT of a
  state share its 1820–1850 baseline (pre-1850 from the round5 NAT CSV).
  Volume, w15, conditional / current method:

  | state (P1850) | SNR 1900 | SNR 1950 | SNR 2000 | SNR 2021 | ToE (SNR>2 for good) |
  |---|---|---|---|---|---|
  | ens123 (P0) | 1.27 / 1.39 | 0.99 / 0.84 | 2.23 / 2.00 | 4.72 / 4.10 | 1997 / 2001 |
  | ens023 (P25) | 1.28 / 0.20 | 0.98 / 0.40 | 2.22 / 1.54 | 4.77 / 3.52 | 1997 / 2007 |
  | ens117 (P50) | 1.29 / 1.14 | 0.97 / 0.91 | 2.23 / 2.09 | 4.75 / 4.21 | 1997 / 1999 |
  | ens041 (P90) | 1.31 / 3.51 | 0.96 / 2.15 | 2.23 / 3.35 | 4.73 / 5.68 | 1997 / 1948 |
  | ens178 (P99) | 1.30 / 2.43 | 0.96 / 1.70 | 2.23 / 2.91 | 4.75 / 5.16 | 1997 / 1955 |

  (ens054 / ens010 like ens117.) Area: ToE 2000 for all (current method
  1948–2011), SNR 2021 4.28–4.30. So the spread of ToE (1948–2007) and of
  SNR 2021 (3.5–5.7) under the current method comes entirely from comparing
  each state with the other states' natural evolution. With the
  conditional counterfactual, HIST − NAT is the same for every state
  (the state's natural relaxation is in both). **This undercuts the working
  title** ("LIA state sets when anthropogenic loss emerges") for regional
  volume / area with this model; to be discussed with the user. Other
  features, the same for all states: SNR ≈ −1.9 in the 1850s (HIST above
  NAT), a peak of ~2.2 around 1882 (HIST's warm 1870s vs the NAT climates;
  a false positive in the blend period), ~0 around 1930, plateau ~1.7 in
  1960–1990, > 2 for good from 1997.
- Next: discuss the implications; per-glacier conditional SNR? (Not
  started.)
- **Paper figures (user, 2026-10-27):** the key ones are
  `attr_fraction_conditional_perm_pf3.5_mf5_lam12` and
  `attr_temperature_vs_glacier_conditional_perm_pf3.5_mf5_lam12_ens010_w15_length`.
  **Explainer leading to the latter:** `round6/attribution/
  explainer_conditional.py` (STATE, SNAP, WINDOW) -> `figs/
  explainer_conditional_perm_pf3.5_mf5_lam12_ens010_w15.png`, one state
  only (user, 2026-10-27): (a) one LIA state, 197 natural runs (thin blue) +
  the historical run (red) fanning out from the same 1850 glaciers; (b)
  signal and noise (km³) of this state; (c) histograms of the natural 15-yr
  mean volumes in 1916–1930 / 1961–1975 / 2007–2021 with the historical
  value: SNR = −3/19 = −0.2, 39/23 = 1.7, 98/21 = 4.7 (absolute volumes: the
  shared baseline cancels); (d) the SNR every year (== the conditional
  volume curve).
  Companion without SNR, the two extremes: `explainer_two_states.py`
  (STATES, default "123 178") -> `figs/explainer_two_states_perm_pf3.5_
  mf5_lam12_ens123_ens178.png`: (a)/(b) the fan of each state, (c) both
  states' historical runs and natural medians (16–84%) converge (~1925 for
  HIST, ~1950 for NAT), (d) the gap natural − historical is identical
  (1900 / 1950 / 2000 / 2015: 14 / 40 / 67 / 100 km³ for both).
- **Committed loss of the HIST strands (round6, submitted 2026-10-26):**
  `round6/submit_commit.sh sw_pf3.5_mf5_lam12 sw_pf3.5_mf5_lam12_1850
  commit_pf3.5_mf5_lam12`, job **588434** (40 tasks; `run_commit.py`).
  Each of the 7 HIST strands from its L5 geometry at the start of 2025,
  `run_random_climate` on its own HIST climate, years **2004–2024** (y0 2014,
  halfsize 10; the HIST climate ends in 2024, so not 2006–2025),
  **`unique_samples=True`** (NOT OGGM's default, set explicitly: each year
  once per 21-yr cycle), 150 years, **5 seeds** (0–4; one seed = the same
  year sequence for all glaciers). Output `round6/output/
  commit_pf3.5_mf5_lam12/commit2025_state###_seed#_reg11.nc`; merge on the
  login node (`round5/merge_ens.py <out> 40`), then `round6/check_commit.py
  <out> round6/output/perm_pf3.5_mf5_lam12`. Smoke test (4 glaciers): start
  volume == HIST 2025; seeds differ by ~±2.5% after 150 yr; the 7 strands
  are identical to < 0.1% (same climate after 1850, converged by 2025).
  **DONE (2026-10-26):** 40/40 COMPLETED, 35 runs merged (98 MB), no
  missing glacier. Regional volume (3784-glacier subset): 2025 69.4 km³
  -> after 150 yr 48.0 km³ (seeds 45.3–50.9), i.e. **committed loss ~31%
  (27–35% across seeds)** of the 2025 volume. Most of it within 50 yr (V+50
  49–57 km³); V+100 and V+150 are similar (equilibrium, ±3 km³ from the
  random years). The 7 strands are identical at +150 yr (same climate and
  converged state); default for future runs: ens010 only.
- **Conditional temperature SNR (2026-10-26, `round6/attribution/
  conditional_temperature.py`):** for temperature the conditional baseline
  cancels exactly, so it is one curve for all states by construction
  (spread 1e-14). ens010, conditional / current method: ToE 1988 / 1988,
  SNR 2021 8.04 / 7.55, 1900 0.88 / 1.21. Glacier (conditional): volume
  ToE 1997, SNR 2021 4.74; area 2000, 4.30. So the old member dependence of
  the temperature SNR was the same baseline artefact as the glacier's. The
  glacier collapses onto one curve as a result (it forgets its 1850 state),
  emerges ~10 yr later than temperature, and is smooth (plateau ~1.7 in
  1960–1990 where temperature drops to ~0.1). Figure
  `figs/attr_temperature_vs_glacier_conditional_perm_pf3.5_mf5_lam12_ens010_w15.png`.
  `..._length.png`: conditional only, + regional length (sum of glacier
  lengths; `preprocess_perm.py` now also writes `length_km_perm_reg11.csv`
  and `pre1850_reg11.csv`, the states' 1800–1849 history). Length ToE 1999,
  SNR 1900 / 1950 / 2000 / 2021 1.90 / 0.57 / 2.05 / 4.91: it lags volume by
  ~5–10 yr (peaks ~1890, minimum ~1940) and ends highest of the three.
  `..._length_smb.png` (2026-10-27): + regional specific mass balance
  ((V(t) − V(t−1)) / A(t−1), m w.e., same 1-yr alignment as temperature).
  SMB SNR follows temperature closely (r 0.91 over 1866–2021; volume 0.83,
  area 0.73, length 0.63), ToE 1994, SNR 1900 / 1950 / 1975 / 2000 / 2021
  0.48 / 2.12 / −0.36 / 2.86 / 4.24. It drops lower than temperature in
  1965–1985 (−1.1 in 1980) and ends at 4.2 vs 8.0: the historical glaciers
  have already retreated (smaller, higher), which makes their SMB less
  negative (area feedback). HIST SMB 15-yr means: −0.12 (1900), −0.62
  (1950), −0.61 (2000), −1.09 m w.e. (2021).
- **Anthropogenic share of the loss since 1850, conditional (2026-10-26,
  `round6/attribution/attr_fraction_conditional.py` -> `figs/
  attr_fraction_conditional_perm_pf3.5_mf5_lam12.{png,csv}`):** f = A / L,
  A = V_nat,ij − V_hist (anthropogenic loss), L = V(1850) − V_hist. Both
  HIST and the conditional NAT converge whatever the 1850 state (HIST 2015
  ~97–98 km³, NAT median ~193–198 km³, NAT converged by ~1900), so A is the
  same for all states (2015: 96.5–100.3 km³, NAT 5–95% 65–139) and f is a
  hyperbola in V(1850). f 2015, median [5–95%]: ens123 (182 km³) 119%
  [78–167] (> 100%: it would have grown without anthropogenic forcing),
  ens117 83%, ens010 78%, ens178 (258) 62% [41–87]. **Reinthaler** (ΔV LIA
  -> 2015 = 180 ± 39, as V(1850) = model 2015 + 180 = 278 ± 39 km³, above
  all 197 model states): **55% (45–70% from its ±1σ; 36–77% with the NAT
  spread)**. Caveat: in the model the per-glacier 1800–1875 max differs from
  V(1850) by 3–55 km³ (ens123: 237 vs 182, it retreated before 1850).
  **Uncertainty (user, 2026-10-27): all ranges are now 16–84% (≈ ±1σ, as
  Reinthaler's ±1σ)**, and at the Reinthaler volume NAT and Reinthaler are
  combined by sampling (A from the NAT runs pooled over the states, V(1850)
  ~ N(278, 39)): **2015 share 55% (16–84% 40–76%, 5–95% 32–95%)**; each
  alone: NAT 42–67%, Reinthaler 45–70%. Committed (2004–2024): 64%
  (50–81%; 5–95% 44–96%); committed (2014–2024): 66% (53–82%; 46–96%).
  Saved in `figs/attr_fraction_*_reinthaler_combined.csv`.
  **Up to 2025 (user, 2026-10-27):** `REF_YEAR=2025 python
  attr_fraction_conditional.py` -> `..._ref2025.{png,csv}`: each NAT run
  held at the mean of its last 5 years after it ends (all 197 used; the
  2015 version has 150, 2021 only 127). Reinthaler's V(1850) stays
  anchored on the model's 2015 volume (278 km³), share = A / (278 −
  V_hist(2025)). 2025: A = 126 km³ (states 123–127), HIST 69.2 km³; share
  ens123 113%, ens010 81%, ens178 67%; **Reinthaler 60% (16–84% 46–79%,
  5–95% 39–95%)**, between the 2015 share (55%) and the committed ones
  (64–66%). The 2015 output is unchanged (byte-identical).
  **Up to 2010 (for Marzeion et al. 2014, user 2026-10-27):** `REF_YEAR=2010`
  -> `..._ref2010.{png,csv}` (189 NAT runs, none held): A = 93.5 km³, HIST
  103.6 km³; ens010 77%, ens178 61%, ens123 121%; **Reinthaler 53%
  (16–84% 38–74%, 5–95% 30–94%)**. Period share 1991–2010 (1 − ΔV_nat /
  ΔV_hist, natural runs from 1850): **105% [16–84% 70–131]**, the same for
  all states (HIST loses 45 km³, NAT median gains 2). For comparison
  (global, from memory, check the paper): Marzeion 2014 give 25 ± 35% for
  1851–2010 and 69 ± 24% for 1991–2010.
- **Same, including the committed loss (2026-10-26, `round6/attribution/
  attr_fraction_committed.py` -> `figs/attr_fraction_committed_perm_
  pf3.5_mf5_lam12.{png,csv}`):** HIST continues with the commitment runs
  (**shown up to 2100, user 2026-10-26**: committed volume = mean
  2081–2100 over the 5 seeds, 49.9 km³ for every state; the 2125–2175
  equilibrium is 48.0); NAT held constant at the mean of each run's last
  5 years (median ~195 km³). Committed anthropogenic loss A_c = 145 km³
  (NAT 5–95% 111–182; vs 99 in 2015). Committed share: ens123 ~111%, ens010
  ~83%, ens178 ~70%. **Reinthaler: 64% (54–77% from its
  ±1σ; 49–80% with the NAT spread)**, vs 55% for the loss up to 2015: the
  committed loss is all anthropogenic, so it raises the share. Regional
  volumes cached in `round6/filtered/commit_pf3.5_mf5_lam12_volume_km3_reg11.csv`.
- **Commitment with the 2014–2024 climate (user: 2004–2024 too generous;
  2026-10-26):** JJAS glacier-weighted 13.99 °C (2014–2024) vs 13.54
  (2004–2024) vs 13.04 (2004–2013). `COMMIT_Y0=2019 COMMIT_HALFSIZE=5
  ./submit_commit.sh ... commit_pf3.5_mf5_lam12_c2014-2024` (job 588474,
  ens010 only, 5 seeds; other states use ens010's committed volume).
  Committed volume: +150 yr 34.2 km³ (seeds 33.5–35.1), i.e. **~51% of the
  2025 volume** (vs ~31% with 2004–2024); 2081–2100 mean 36.5 (vs 49.9).
  A_c = 159 km³. Committed share: ens010 84%, ens178 72%; **Reinthaler 66%
  (57–79%)**, vs 64% with 2004–2024 and 55% in 2015: the extra loss goes
  into both A and L, so the share hardly moves. Figure
  `round6/attribution/figs/attr_fraction_committed_perm_pf3.5_mf5_lam12_c2014-2024.png`
  (`COMMIT=commit_pf3.5_mf5_lam12_c2014-2024 python attr_fraction_committed.py`).

## v7 gdirs: sensitivity plan (decided 2026-10-23)

### 2026-10-24 in short (read this first; details further down)

A day of back-and-forth on the v7 calibration. What holds at the end:
- The first v7 runs (calibrated on ens010) matched Hugonnet much worse
  than round4. Not OGGM (v7 + ens183 == round4) and not the forcing for a
  given member: the **calibration member** changed.
- **round4 matched Hugonnet only for its calibration member ens183**; the
  other HIST members lose 15–42% too much in 2000–2020 with the same
  parameters, following their own 2000–2019 precip (r 0.87; ens183 is the
  2nd wettest of 197). See `round5/compare_r4_v7.py`.
- Detours that did NOT lead anywhere useful, don't repeat:
  - blaming the precip anomaly vs the member's own past (ens148 is
    neutral and fails like ens010);
  - domain exits: a start in 1500 moves them to the 17th-century peak,
    and border 240 removes most but convergence does not improve;
  - the OGGM search does get trapped (non-monotonic transient response),
    but `scan_calib.py`'s free search drives melt_f 1–1.5 away from the
    static value. **User's principle: the dyn calibration is a small,
    bounded correction around the static calibration**, otherwise the
    hyperparameters are meaningless. Use the standard OGGM calibration.
- Kept: start the calibration in 1500 (same 1820–1850 state, cheaper),
  border 240 (+1% LIA area, half the glaciers without output; costs
  ~+20–25% calibration time in total, the slowest chunk 2× (46 vs 22 min)),
  and shared HIST precip from 1850 (ens148; NAT keeps its own).
- Plan for the talk: see "Plan for the talk" below (sweep on ens010, then
  5 HIST quantile members + 197 NAT with the chosen config).

**Status 2026-10-24 ~00:30: submitted** (everything but lam12, whose L2
`elev_bands_lambda12` the user is still building). Gdirs in
`lmr_gdirs_v7_202610/` (see its README), runs in `round5/` (README).

| config | tb / build1 / build2 | round5 dyn / merge |
|---|---|---|
| default | 585693 / 585694 / 585695 | 585729 / 585730 |
| default_hugp | (default's gdirs) | 585731 / 585732 |
| default_hugm | (default's gdirs) | 585733 / 585734 |
| pf1.5 | 585696 / 585697 / 585698 | 585735 / 585736 |
| pf3.5 | 585699 / 585700 / 585701 | 585737 / 585738 |
| mf7 | 585702 / 585703 / 585704 | 585739 / 585740 |
| mf9 | 585705 / 585706 / 585707 | 585741 / 585742 |
| ib | 585708 / 585709 / 585710 | 585743 / 585744 |

- Smoke tests (4 glaciers) OK for both the build and the calibration
  (default + hugp). The hugp targets are exactly +108; the stored run ==
  the final melt_f run.
- **lam12 submitted 2026-10-24** (its L2 was built with OGGM master
  faa229a; the λ8 one with fmaussion/oggm@9d6fb15): tb / build1 / build2
  586057 / 586058 / 586059, round5 dyn / merge 586060 / 586061.
- **The other 8 are DONE (2026-10-24)**, all jobs COMPLETED, 3892
  glaciers each, 1000–2025. % of the 11-01 area:

  | run | no output | full success | part | first guess | median melt_f |
  |---|---|---|---|---|---|
  | default | 0.9 | 53.6 | 40.4 | 5.2 | 6.4 |
  | default_hugp | 0.9 | 47.8 | 46.7 | 4.6 | 6.5 |
  | default_hugm | 0.9 | 61.2 | 32.3 | 5.6 | 6.3 |
  | pf1.5 | 0.6 | 59.2 | 35.8 | 4.5 | 6.5 |
  | pf3.5 | 1.2 | 53.6 | 40.0 | 5.2 | 6.4 |
  | mf7 | 1.3 | 50.0 | 45.8 | 2.9 | 9.7 |
  | mf9 | 1.8 | 36.9 | 57.6 | 3.7 | 12.8 |
  | ib | 0.9 | 61.4 | 34.5 | 3.2 | 6.1 |

  Full success covers less area than in v6 / round4 (~70%).
- **Why (2026-10-24): the calibration member's own precipitation.** The
  geometry is identical to v5 (flowlines, elevations, inversion volume), but
  the static temp_bias is −0.78 (v5 lam8_jjas −0.57). The regional 2000–2020
  dmdtda with the static melt_f is −1500 kg m⁻² yr⁻¹ (round4 −1147, v6 −1085),
  and after the dyn calibration it is still −999 vs a target of −808 (round4
  −860). mf9 is −1195.
  - Mechanism: precip is the member's own LMR everywhere, never obs. The
    static calibration on 2000–2020 absorbs that window's precip anomaly
    into temp_bias, which then applies to the whole run. ens010 has a dry
    2000–2019 (−2.1% vs its own 1000–1849, −2.9% vs 1900–1999), so it is
    colder all run long and its glaciers are further out of balance in
    2000–2020. melt_f cannot close the gap.
  - ens183 (round4's calibration member) has a **wet** 2000–2019 (+4.7% /
    +5.7%, ~P97). So the round4 attribution parameters are on the warm side
    for all members: a likely part of the LIA-area deficit.
  - `round5/precip_members.py` -> `figs/precip_members.{csv,png}`: over 197
    members the anomaly is +0.03 ± 2.16% (P5–P95 −3.6/+3.5), uncorrelated
    with the baseline volume or T. Neutral candidates near the median
    (vol P35–P65, |anom| ≤ 1% vs both refs): ens170, 025, **148** (−0.07 /
    −0.04%, vol P45, T P55: the best), 117, 105, 172, 204.
  - The user's point: the calibration member must also be near the median,
    or every member would need its own gdirs. Sharing one precip series for
    all HIST runs (as T after 1850) would remove the member dependence of
    the static calibration.
- **Control (user's request): `exps/default_ens183`**, the v7 default with
  HIST ens183 (`ENS_MEMBER=183` in config.sh), to rule out any other cause.
  tb / build1 / build2 586065 / 586066 / 586067, round5 586068 / 586069.
  Expect temp_bias ≈ −0.57 and dmdtda ≈ −1150 static, ≈ −860 after dyn,
  as round4.
  **DONE, confirmed (2026-10-24):** all jobs COMPLETED. v7 ens183 vs v5
  lam8_jjas (round4): temp_bias −0.57 / −0.57, static dmdtda −1146 / −1147,
  after dyn −871 / −860 (target −807), full success 72.2 / 72.3% of the
  area, area 2003 2338 / 2277 km², vol 1850 222 / 218 km³. So OGGM master,
  the incremental base gdirs and the new 1850–1899 merge change almost
  nothing; the v7 ens010 problem is entirely the member's precipitation.
- **Test of ens148 on one config (user, 2026-10-24): `exps/default_ens148`**
  (the default with `ENS_MEMBER=148`). tb / build1 / build2 586112 /
  586113 / 586114, round5 586115 / 586116. Pass if, like ens183: static
  dmdtda ≈ −1150, after dyn ≈ −860 (target −807), full success ≈ 70% of
  the area. Only then rebuild the whole v7 set (+ hug±σ, lam12) on ens148.
  **FAILED (2026-10-24)**, all jobs COMPLETED: temp_bias −0.73, static
  dmdtda −1423, after dyn −952 (target −808), full success 63% of the
  area, area 2003 2203 km², vol 1850 217 km³. So it is close to ens010
  (−0.78 / −1500 / −999), not to ens183 (−0.57 / −1146 / −871).
  - **Corrected interpretation:** the precip anomaly of 2000–2019 against
    the member's own past is NOT the criterion (ens148 is neutral, −0.1%).
    The odd one is **ens183**: its absolute 2000–2019 glacier-weighted
    precip is P99 of the 197 members (1645 mm; P5/P50/P95 1491/1558/1617;
    ens148 1557 = P49, ens010 1521 = P16). A typical member gives a static
    transient mismatch of ~−1420 and ~−950 after the dyn calibration,
    i.e. ~18% too much mass loss in 2000–2020. **round4's good Hugonnet
    match came from calibrating on the wettest member.**
  - Not yet understood why a wetter calibration period helps so much
    (warmer temp_bias, −0.57 vs −0.73, with the same T history).
  - Not rebuilt.
- **Root cause found (2026-10-24): domain exits at the ~1380s maximum stop
  the dyn calibration.** 20.7% of the area converges with ens183 but not
  with ens148. For these glaciers the static mismatch is similar (median
  −402 vs −460), but ens148 ends at −311 (ens183 −20). Stop reasons:
  "error at lower limit of melt_f" (47%) and "melt_f already tried" (43%).
  The error is `Glacier exceeds domain boundaries` at years ~1370–1395:
  the calibration needs a lower melt_f, and with a lower melt_f the glacier
  outgrows its border-160 domain at the model's 14th-century maximum, so
  the search cannot go there. Two causes stack up for ens148:
  - its colder static temp_bias (from its precip);
  - **its own cold 14th century**: JJAS 1300–1399 11.00 °C, P5 of the 197
    members (ens183 11.12, P68; ens010 11.08, P49). In the round4 NAT runs
    (same parameters for all members) its 1300–1450 max volume is P97.
  So the pre-1850 member differences DO matter (user's suspicion), through
  the domain limit. User: shared HIST precip is a must, but only after
  this is understood.
- **Test (submitted 2026-10-24): calibration from 1500 instead of 1000**,
  after the 14th-century peak, on the existing gdirs. round5 now has a
  `<run>_ys<year>` suffix (`DYN_YS` exported to the jobs).
  `default_ens148_ys1500` 586159 / 586160, `default_ens183_ys1500` 586161
  / 586162. Check: ens148 convergence and dmdtda, and whether ens183's
  1820–1850 state with ys1500 matches ys1000 (enough spinup?).
  Implication either way: the year-1 ensemble runs also go through the
  1380s, so per member some glaciers exit the domain there and lose their
  output.
- **ys1500 result (2026-10-24): starting later does NOT fix it.** ens183
  ys1000 / ys1500: after dyn −871 / −871, within tol 72.2 / 72.4% area;
  ens148 −952 / −952, 63.1 / 63.5%. The domain exits just move to the
  17th-century maximum (median exit year 1368 -> 1689 for ens183, 1378 ->
  1675 for ens148; 10–17% of the area). So the border is the binding
  constraint. But ys1500 is enough spinup: ens183 1820–1850 volume 216.3
  vs 216.7 km³ (1850 / 2003 / 2020 within 0.2 km³). Use ys1500 for the
  calibrations (user: cheaper; do one full run once the params are fixed).
- **How OGGM handles a run error in the dyn calibration** (master
  `minimise_with_spline_fit`, dynamic_spinup.py ~2558–2810): the search
  window is melt_f_initial ± step (0.3), widened one step at a time. An
  error at the lower edge (e.g. domain exit) makes it walk melt_f back up in
  steps of step/10 until a run works: that becomes a hard floor. The next
  proposal below the floor stops the calibration ("error at lower limit" or
  "melt_f already tried"), keeping the best guess (part success). It never
  looks for another optimum.
- **Border 240 test (submitted 2026-10-24)**, the user built b_240 L2 for
  both λ trees. `BORDER=240` in the experiment's config.sh; round5 now reads
  the experiment's border (`R5_BORDER`; gdir path in submit.sh).
  `exps/default_ens148_b240` 586298 / 586299 / 586300 -> round5
  `default_ens148_b240_ys1500` 586301 / 586302; `exps/default_ens183_b240`
  586303 / 586304 / 586305 -> `default_ens183_b240_ys1500` 586306 /
  586307. Check: exits gone? ens148 converges like ens183? How big do the
  exiting glaciers get (if they still exit at 240, they grow unrealistically
  large, which would be the real problem)?
- **Border 240 result (2026-10-24):** all jobs COMPLETED, border 240
  confirmed in the logs. Exits drop (ens148 17.0 -> 6.3% of the area,
  ens183 10.2 -> 3.0%), but convergence does NOT improve: within tol 63.5
  -> 61.4% (ens148), 72.4 -> 70.5% (ens183); after dyn −952 -> −972,
  −871 -> −882. The formerly exiting big glaciers end at the same melt_f
  and mismatch, now with "melt_f already tried". So the domain was not the
  real limit.
- **Real root cause (2026-10-24): the dyn calibration's search, not the
  physics.** melt_f sweeps (2.5–10, step 0.5, from 1500, b240; scratch
  scripts, results in the session scratchpad `sweep/`) on 02739, 03039,
  00897 (HEF), 02630:
  - In the transient run the 2000–2020 mismatch mostly *rises* with melt_f
    (inverse of the static response: higher melt_f = smaller glacier = less
    loss over 2000–2020), with bumps and local optima at low melt_f.
  - **Solutions exist for ens148** at melt_f ~5.6–6.3, about 1–1.5 above
    the start (ens183: ~5.1–5.6, 0.3–0.9 above the start, so reachable).
  - Traced OGGM guesses (wrapped run_function): 02739 with the default step
    0.3 goes 4.67 -> 4.37 -> 4.98 -> 5.29 (a tiny bump, −501 -> −509), then
    the spline extrapolates down to the 1.5 bound and stops "already tried"
    at 4.98 (−501). With step_min 1.0 it converges in 4 runs (6.12, +2).
    03039 gets trapped in a local optimum at ~3.1–3.4 (−367) with both
    steps: the first step goes the static way (down), and the search never
    tries above the start (true crossing ~5.6).
  - Also: multiple crossings exist (03039 ens183: ~3.0 and ~5.1), so the
    solution is not unique; and at the solution these big glaciers are
    smaller than RGI in 2003 (02739 ~13 vs 15.4 km²).
  - Proposed fix: replace the local search with a coarse scan + bisection
    (e.g. melt_f 2–10 by 1, then bisect the sign change closest to the
    static melt_f; run errors = missing points). Similar cost to today's
    ~15 iterations; worth reporting upstream too.
- **Volume at the MB roots (2026-10-24):** at the Hugonnet roots the
  model volume at the inversion's reference year (2004) is only 0.55–0.62
  × the inversion volume (ens148; ens183 0.62–0.73). V = V_inv happens at
  melt_f ≈ 5 (the static value), where the mismatch is −185 to −500. User's
  idea: also match V(RGI date) ± tolerance (more robust than area, which
  depends on dx and λ). With melt_f alone that is impossible.
- **temp_bias × melt_f test** (ens148 b240, offsets −1..+1 K on the static
  temp_bias × melt_f 2–10, 4 glaciers; scratchpad `sweep/sweep2d*.py`): a
  whole-run temp_bias offset barely moves the volume at the root for 02739
  (0.56 -> 0.61 from −1 to +1 K) and 03039 (0.50 -> 0.61). For HEF and
  02630, +1 K with a lower melt_f (3.2 / 3.6) gives V/V_inv 1.10 / 0.93 at
  the MB root. So a 2D (melt_f, temp_bias) calibration can satisfy both
  for some glaciers only, and needs large offsets. Not pursued yet.
- **`round5/scan_calib.py` (2026-10-24): scan + bisection calibration**,
  an OGGM entity task used by `run_dyn.py` when `R5_CALIB=scan` (run-name
  suffix `_scan`; default stays `oggm`). Scan melt_f 2–10 by 1 + the
  static melt_f, find the sign changes of the mismatch, choose a root
  (`SELECT=volume`: V/V_inv closest to 1, default; or `static`), Illinois
  bisection to the tolerance (max 8), final run kept under the run's
  suffix, melt_f written to the settings. Extra columns in
  dyn_calib_reg11.csv: status, within_tol, v_ratio, v_ratio_static,
  a_rgi_ratio, n_roots, n_runs, n_failed_scan, scan_curve
  (`mf:mismatch:v_ratio;...`), scan_errors.
  - Local test (ens148 b240, from 1500): 02739, 03039, 00897, 02630 all
    converge (6.19, 5.58, 6.31, 6.29; 12–14 runs each, = the sweep roots);
    the OGGM search had failed on all four.
  - **Full runs submitted:** `default_ens148_b240_ys1500_scan` 586392 /
    586393, `default_ens183_b240_ys1500_scan` 586394 / 586395.
- **Step back (user, 2026-10-24):** the scan's free search (melt_f 1–1.5
  away from the static value) goes against the purpose of the
  hyperparameters: the dyn calibration should be a small correction around
  the static calibration. `scan_calib.py` is NOT the way forward; the
  "big glaciers 40% too thin" result is an artefact of it.
- **`round5/compare_r4_v7.py` -> `figs/compare_r4_v7_{regional,classes}.csv`
  (2026-10-24)**, common set 1584 glaciers (91% of the 11-01 area), target
  −826 on this set. 2000–2020 regional mismatch (kg m⁻² yr⁻¹) / dV km³
  (Hugonnet ~−36.6) / V2003/V_inv:
  - round4 HIST, all with the ens183 dyn melt_f: ens183 −41 / −36.8 /
    1.04; ens124 −117 / −40.0; ens123 −172 / −42.4; ens178 −244 / −45.5;
    ens053 −250 / −45.7; ens153 −350 / −50.0. V2003/V_inv 1.04–1.10 for
    all. **So round4 matched Hugonnet only for the calibration member**;
    the other attribution HIST members lose 15–42% too much in
    2000–2020. The 2003 *state* is right in all, the *rate* is not.
  - The member mismatch follows the member's 2000–2019 glacier-weighted
    precip (r = 0.87; ens183 1645 mm, P99; ens153 −9.1% -> −350). The
    parameters are fixed, so a drier calibration window means more loss.
    The rest (e.g. ens123: −2.8% precip, −172) is history.
  - v7, OGGM dyn calibration from 1000 at b160 (the round4 set-up),
    calibrated on its own member: ens183 −45 / −37.0, ens148 −132 /
    −40.7, ens010 −181 / −42.8. **v7 is not broken**: calibrated on a
    typical member it does better than any round4 non-calibration member.
  - Errors do not compensate: the per-glacier mismatches are mostly
    negative (calibrated ens183: contributions +20 vs −61). Calibrated
    ens183: 72% of the area within 0.2σ, 85% within 1σ (ens148 62 / 74%).
    Glaciers < 0.5 km² are too big in 2003 in every run (V/V_inv
    1.3–1.6); > 10 km² ≈ 1.0.
  - So the main driver of the member dependence is the 2000–2020 precip:
    shared HIST precip (user: a must) would make one calibration valid for
    all HIST members.
- lam12 (ens010) was cancelled (586057–586061). It must be redone with the
  chosen member.

### Plan for the talk (Wednesday 2026-10-28), decided 2026-10-24

- **HIST forcing with shared precip:** member's own LMR T and P before
  1850; from 1850 the shared T and **ens148's precip** for all HIST members
  (user: a representative member; ens148 is P49 in 2000–2019 and neutral
  against its own past). Built by `data/build_shared_precip.py 148 <members>`
  -> `data/unstacked/lmr_seas_fullsplit_oldBE_BE_on_all_p148/` (T and elev
  symlinked; P spliced at 1850, checked: identical to the member before,
  to ens148 from 1850). Members done: 066 008 010 055 041 (+148).
  **NAT keeps each member's own precip** (user: the counterfactual needs
  randomness).
- **5 HIST quantile members** (1820–1850 mean volume in the round4 NAT
  runs, decided 2026-10-19, user keeps them): min ens066, P25 ens008,
  median **ens010**, P75 ens055, max ens041.
- **Hyperparameter sweep on the median ens010** (12 configs, consensus,
  **border 240**): prcp_fac {1.5, 2.5, 3.5} × melt_f prior {5, 7} × λ {8, 12}.
  `lmr_gdirs_v7_202610/exps/sw_pf{pf}_mf{mf}_lam{lam}` (ENS_MEMBER=10,
  TEMP_ROUND = PRCP_ROUND = the _p148 folder, BORDER=240), each with its
  own temp bias run, then round5 `sw_..._ys1500`: the standard bounded OGGM
  dyn calibration from 1500 (no scan). Smoke test OK (HEF climate == ens010
  T, ens010 P < 1850, ens148 P >= 1850).
  - A first submission at border 160 (586480–586539) was cancelled after
    ~15 min (user: why not 240?). b160 vs b240 (default_ens183/148, ys1500,
    3705 common glaciers): LIA area +0.8 / +1.3% (3597 -> 3627, 3464 ->
    3510), LIA vol +1 / +4.5 km³, dV LIA-2015 unchanged, glaciers without
    output 122 -> 62 / 166 -> 73 (matters for the year-1 ensemble runs
    through the 1380s peak); Hugonnet 10–20 kg m⁻² yr⁻¹ worse.
  - Resubmitted at b240, 2026-10-24 ~22:30:

  | config | tb / build1 / build2 | dyn / merge |
  |---|---|---|
  | pf1.5 mf5 λ12 | 586573 / 586574 / 586575 | 586576 / 586577 |
  | pf1.5 mf5 λ8 | 586578 / 586579 / 586580 | 586581 / 586582 |
  | pf1.5 mf7 λ12 | 586583 / 586584 / 586585 | 586586 / 586587 |
  | pf1.5 mf7 λ8 | 586588 / 586589 / 586590 | 586591 / 586592 |
  | pf2.5 mf5 λ12 | 586593 / 586594 / 586595 | 586596 / 586597 |
  | pf2.5 mf5 λ8 | 586598 / 586599 / 586600 | 586601 / 586602 |
  | pf2.5 mf7 λ12 | 586603 / 586604 / 586605 | 586606 / 586607 |
  | pf2.5 mf7 λ8 | 586608 / 586609 / 586610 | 586611 / 586612 |
  | pf3.5 mf5 λ12 | 586613 / 586614 / 586615 | 586616 / 586617 |
  | pf3.5 mf5 λ8 | 586618 / 586619 / 586620 | 586621 / 586622 |
  | pf3.5 mf7 λ12 | 586623 / 586624 / 586625 | 586626 / 586627 |
  | pf3.5 mf7 λ8 | 586628 / 586629 / 586630 | 586631 / 586632 |

- **Sweep DONE (2026-10-25 ~01:00)**, 564/564 jobs COMPLETED, 12/12 merged.
  `round5/sweep_compare.py` -> `figs/sweep_compare.csv` (3623 common
  glaciers, 99.0% of the area). LIA area / LIA vol / dV LIA-2015 / ratio
  LIA/2015 / 2000–2020 mismatch / V2003/Vinv / A2003/Argi / dA 03–15:

  | run | LIA A | LIA V | dV | ratio | mis | V03 | A03 | dA |
  |---|---|---|---|---|---|---|---|---|
  | pf3.5 mf7 λ12 | 4343 | 269 | −150 | 2.39 | −256 | 1.17 | 1.15 | −23.9 |
  | pf2.5 mf7 λ12 | 4248 | 260 | −137 | 2.21 | −249 | 1.20 | 1.18 | −21.5 |
  | pf3.5 mf7 λ8 | 4060 | 264 | −150 | 2.30 | −271 | 1.14 | 1.12 | −23.9 |
  | pf1.5 mf7 λ12 | 4014 | 235 | −116 | 1.97 | −192 | 1.14 | 1.21 | −18.4 |
  | pf2.5 mf7 λ8 | 3994 | 255 | −136 | 2.12 | −246 | 1.17 | 1.16 | −21.5 |
  | pf1.5 mf7 λ8 | 3811 | 234 | −115 | 1.87 | −193 | 1.15 | 1.19 | −17.8 |
  | pf3.5 mf5 λ12 | 3742 | 226 | −130 | 2.23 | −177 | 0.97 | 1.05 | −22.9 |
  | pf2.5 mf5 λ12 | 3684 | 230 | −118 | 2.03 | −146 | 1.10 | 1.09 | −19.8 |
  | r4 lam8_jjas_dyn (ens183) | 3638 | 235 | −123 | 1.91 | −52 | 1.04 | 1.09 | −15.8 |
  | pf3.5 mf5 λ8 | 3571 | 233 | −126 | 2.12 | −159 | 1.06 | 1.04 | −22.1 |
  | pf1.5 mf5 λ12 | 3552 | 213 | −103 | 1.83 | −95 | 1.06 | 1.12 | −16.4 |
  | pf2.5 mf5 λ8 | 3548 | 231 | −118 | 1.96 | −154 | 1.10 | 1.08 | −19.2 |
  | pf1.5 mf5 λ8 | 3453 | 219 | −103 | 1.76 | −104 | 1.11 | 1.13 | −15.9 |

  Reinthaler: 4211 ± 215 / dV −180 ± 39 / ratio 2.33; dA −13.5%. Effects:
  melt_f prior 7 is the big lever on the LIA (+300–500 km²), λ12 adds
  +100–250, prcp_fac up adds area and dV. But mf7 costs the present day:
  −192 to −271 mismatch after the bounded calibration, V2003 1.14–1.20,
  faster area loss 2003–2015. Same trade-off as round4 ("parameters that
  improve the LIA worsen the present-day mass change"). The area loss
  2003–2015 is too fast in every config (−16 to −24%).
- **CHOSEN (user, 2026-10-25): pf3.5 mf5 λ12** (`sw_pf3.5_mf5_lam12`,
  b240; melt_f from `round5/output/sw_pf3.5_mf5_lam12_ys1500`). vs λ8 (same
  pf/mf): LIA area 3742 vs 3571, ratio 2.23 vs 2.12, dV −130 vs −126,
  mismatch −177 vs −159, V2003/Vinv 0.97 vs 1.06.
- **Ensemble with it (user: all NAT on the latest newnat forcing, and all
  HIST, to pick from):** `round5/submit_ens.sh <exp> <calib run> <name>`
  -> `run_ens_slurm.sh` -> `run_ens.py`, merged by `round5/merge_ens.py`
  (copies of round4's for v7: border from the exp, melt_f put back from
  the calibration CSV, `lmr_mira_hist_reg11.nc` -> ens010).
  - HIST: T = BE_on_all strand, P = own before 1850 then ens148
    (on the fly: `lmr_forcing.process_mira_data(prcp_shared_member=148,
    prcp_shared_from=1850)`, new kwargs; no ~190 spliced files needed).
    Members = strands that also have a precip file.
  - NAT: T = newnat `tp_nat_monthly`, P = own (oldBE).
  - **Runs from year 1000** (`ENS_YS`), not year 1 as round4: half the
    cost; 1500 was shown to reproduce the 1820–1850 state, so 1000 is fine
    for everything from 1300 on.
  - Output: `round5/output_ens/<name>/`.
  - Checks (2026-10-25): the on-the-fly splice == the climate of the sweep
    gdirs (built from the spliced files) to 0.0 for 3 glaciers; NAT climate
    == HIST before 1850. Smoke test on chunk 27 (587138 / 587139, OK): HIST
    ens010 from 1000 vs the calibration run from 1500: +0.2% in
    1800–1900, +0.02% in 2020; NAT == HIST before 1850; NAT ens010 ends
    2006 (its GCM run). The merge takes ~20 min even for 2 members
    (python imports over NFS on the nodes).
  - **Full run submitted 2026-10-25 ~11:45:** `ens_pf3.5_mf5_lam12`, 389
    members (192 HIST, 197 NAT), 800 tasks: run 587140 / merge 587141 ->
    `round5/output_ens/ens_pf3.5_mf5_lam12/`. Then `preprocess_mira.py`
    -style CSVs and the talk plots (5 quantile members 066 008 010 055 041,
    and others to pick from).
  - **DONE (2026-10-25/26):** 800/800 tasks + merge COMPLETED, 389
    members merged (19 GB).
- **Talk figures redone (2026-10-26), all in `round5/`:**
  - `preprocess_ens.py <name>` (parallel, ~1.5 min) -> `filtered_ens/
    <name>/`: common subset **3784 glaciers, 99.68% of the area**
    (round4: 99.4%), `{volume_km3,area_km2}_{hist,nat}_ens_reg11.csv`
    (192 HIST, 197 NAT, years 1000–2025), `lia_max_members.csv`
    (per-glacier maxima over 1800–1875 / 1900 / 1975).
  - `talk_common.py` (shared inputs) + `plot_talk.py`,
    `plot_talk_member.py` (MEMBER, default ens010), `plot_lia_max.py` ->
    `round5/talk/`: talk_7, {volume,area} × {ens010, nat_only,
    ens010_natfull, hist5_natfull}, lia_max_{volume,area} (11 figures).
  - The 5 HIST members are labelled by their percentile of the 1820–1850
    mean volume in this NAT ensemble: ens066 P0, ens008 P26, ens010 P54,
    ens055 P77, ens041 P99 (still the quantiles they were chosen as).
  - Volume references follow the 2026-10-23 rules: inversion volume 2003
    (127.7 km³), anchored LIA ref = 127.7 + 180 − 22.4 (Hugonnet 2003–2015)
    = 285 ± 39 km³; no 2015 Reinthaler volume.
  - LIA 1800–1875 (sum of per-glacier max): area NAT median 3855 [P5–P95
    3506–4228], HIST 3398–4382, ref 4211 ± 215 (round4 newnat NAT median
    3595); volume (at the year of max area) NAT 230 [210–254], HIST
    202–262, ref 285 ± 39.
  - The Hugonnet band now uses the regional uncertainty of RGI 11,
    2000–2020, from OGGM's `hugonnet_2021_regional_avg.csv` (user: the
    paper is between independent and fully correlated), as a relative error
    (12.5%) on the summed dV: −37.3 ± 4.7 km³. round4's figures added the
    per-glacier errors as independent (±0.5 km³).
- Later (after the talk): observed precip; another attempt at the LIA
  volume, ideally with a good part of the ensemble inside its range.
- When done: check `sacct`, the convergence of each `dyn_calib_reg11.csv`,
  then a comparison script (LIA area, ΔV LIA->2015, area ratio, 2003 area,
  dA 2003–2015; reference volume anchored on each run, see the rules below).

- OGGM master `5e9f1332` (incremental gdirs #1951, dyn-calib fixes #2005,
  DEM rounding #2014), no patch. Base L2:
  `https://cluster.klima.uni-bremen.de/~oggm/gdirs/oggm_v1.7a/tests_incr/default_dx/elev_bands_lambda8/`
  (built on `fmaussion/oggm@9d6fb15`; λ is not stored in the gdirs, so it
  must be set again at L3). λ12 needs its own L2, built from the
  `default_dx` L1. Border 160, gdirs up to L3.
- Forcing: HIST **ens010** (`lmr_seas_fullsplit_oldBE_BE_on_all`) +
  `oldBE/ensemble/p_monthly_ens010` + `oldBE/elev.nc`.
- **Every config is dynamically recalibrated to Hugonnet** (melt_f per
  glacier, tolerance 0.2 × err, as before). Each config has its own temp bias
  run. The long 1000–2025 run of the calibration is kept for the comparison
  (no separate year-1 run for the sensitivities).
- One at a time around the default (pf 2.5, mf 5, λ8, consensus): pf1.5,
  pf3.5, mf7, mf9, lam12, ib (IceBoost volume), plus hug±σ (the default
  gdirs; Hugonnet target shifted uniformly for all glaciers by the
  regional σ, not each glacier's own σ).
  - mf7/9 really test the temp_bias / melt_f split, because the dyn calib
    changes melt_f only.
  - Sliding / Glen A were dropped (user): at a fixed volume they are the
    same lever, and they are tied to the inversion. ib is the consistent
    way to test thickness.
- **Comparison rules (user, 2026-10-23):**
  - Do not use the Reinthaler 2015 volume as a target, and do not rank by
    the absolute LIA volume. Both depend on the present-day bed (theirs:
    Swiss/Austrian bed + Millan 2022), and the model's present-day volume
    is just the inversion choice (consensus / IceBoost).
  - Rank by LIA area (4211 ± 215), volume change LIA -> 2015 (−180 ± 39
    km³) and the area ratio.
  - **Absolute-volume plots are still wanted**: draw the reference as the
    run's own RGI-date (2003) volume minus Reinthaler's ΔV, so it follows
    the inversion choice. Their ΔV is LIA -> 2015, so it needs 2003 -> 2015
    added: take the observed (Hugonnet) one, which all runs are calibrated
    to, not the model's.


## round6/glaciers: per-glacier detection and attribution (2026-10-28)

Conditional set-up per glacier, state ens010 (197 natural runs + HIST from the
same 1850 glaciers, 3784 glaciers). Cube extraction ~30 s; see
[round6/glaciers/README.md](round6/glaciers/README.md) for definitions and
results. Headlines: volume detection (SNR > 2 for good) median 2000, 80% of
glaciers / 98% of area by 2021, later for small glaciers; anthropogenic share
1850-2025 per glacier median 71% (loss-weighted = regional 81%), rising with
size (r 0.59); Reinthaler-emulated (uniform scaling k = 1.40 of each
glacier's 1850 -> 2015 loss) median 51%. Y100 (natural median, 15-yr centred,
down to its 2025 level) median 1934, regional 1940; a "stays below"
definition was rejected (depends on the tolerance). Anthropogenic loss per
glacier is state-independent (ens178 vs ens010 r 0.999). **Default attribution state
is ens178** (largest 1850 volume, k = 1.13; user 2026-10-28): share median 54%,
Reinthaler-emulated median 48% (regional 61%), Spearman with size 0.73.
**Photo pairs (2026-10-30):** `round6/glaciers/photo_pairs.py` runs the
before/after photo inventory (`data/inventories/`, score >= 0.7: 199 dated
pairs, 77 glaciers) through the ens178 conditional runs. Area share of the
change between the photos: median 94%; early "before" photos (~1900) on
late-relaxing (flat, eastern) glaciers give 50-65%. Details in
round6/glaciers/README.md.

## round6/lia_validation: LIA state vs Reinthaler & Paul outlines (2026-10-30)

Round 5 HIST ensemble (`ens_pf3.5_mf5_lam12`, 192 members, 1800–1875
per-glacier max) against the 4448 LIA outlines (`data/inventories/lia_*`),
regionally and per outline. Scripts `extract_lia.py`, `validate.py`,
`calibration_options.py`; results and choices in
[round6/lia_validation/README.md](round6/lia_validation/README.md).
- **Regional:** with the not-modelled outlines added back (+410 km² /
  +9.9 km³), ens010 is 4323 km² (+1.8%) / 244 km³ (−14%), the member median
  4234 / 238, ens178 4807 (+13%) / 274. Obs: 4248 ± 217 / 285 ± 44.
  - Additive vs multiplicative correction: < 1.3% difference.
  - 118 RGI glaciers have a `remnant` main outline; they are removed from
    the model total to avoid a double count (46 km²).
  - The 315 glaciers without an outline grow from 11 to 100 km² in the
    model.
  - The model peaks in the 1850s everywhere: no west-east timing.
- **Per outline (2244 groups):**
  - median ×1.06 (area), ×0.97 (volume), but P16–P84 ×0.60–2.16;
  - 4× the member spread, so the pre-1850 climate cannot explain it;
  - small and high outlines are 2–4× too large;
  - eastern Alps (Fischer / Knoll inventories) ×0.6–0.8.
  - Area-weighted, it is mostly the model's own 2003 misfit against RGI
    (R² 0.47; same sign in all 20 worst outlines, e.g. Aletsch 69 of 91 km²
    in 2003, Plaine Morte gone). Size, elevation, subregion and inventory
    explain only 16%.
- **Leclercq:** the model retreats too little since the LIA max (median
  ×0.77), unrelated to the outline error. Bossons is RGI60-11.03646, and
  `climate_analysis/leclercq_alps/` still uses 03648 (Bionnassay).
- **Recommendation:** no per-glacier (or subregional) LIA calibration.
  Constrain the RGI-date state instead (dyn spinup), then use the LIA as an
  independent test.
  - The detection year is the same for 96% of the glaciers in ens010 and
    ens178.
  - The regional share depends on the LIA target, not on the calibration
    detail: 61–63% volume-based vs 76–79% area-based (ens178).
  - The per-glacier "share rises with size" result rests on overgrown small
    glaciers; treat it as unconfirmed.


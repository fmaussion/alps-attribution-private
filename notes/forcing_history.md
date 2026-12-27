# Forcing history and climate analysis

(Moved verbatim from CLAUDE.md on 2026-11-02. History and reasoning, not instructions.)

# lmr_2025

## Python environment

All the data-processing code here (xarray, cftime, oggm, ...) runs in the
`oggm_env` conda/mamba environment, not the system python. The user
normally enters it interactively with a shell function called `goconda`,
but that function lives in `~/.bashrc` behind an interactive-shell guard
(`if [[ $- != *i* ]] ; then return; fi`), so it never loads in a
non-interactive tool shell.

Don't bother with `mamba shell hook` / `mamba activate` either — just call
the env's python binary directly:

```
/home/users/fmaussion/.miniforge3/envs/oggm_env/bin/python script.py ...
```

## data/

- `data/orig/<round_name>/` — original netCDF files as received (one
  subfolder per delivery round, e.g. `Round1_w_mismatch`,
  `ForFabien_Pilot_nc_Round2`). Files use a `(lon, lat, month, year)` grid
  instead of a real time axis, inconsistent variable names/units, and
  ensemble members as separate `<base>_ens###.nc` files.
- `data/unstacked/<round_name>/` — converted output: proper
  `(lat, lon, time)` netCDFs with fixed units, produced by
  [data/unstack.py](data/unstack.py). Ensemble members go under an
  `ensemble/` subfolder.
- `data/unstack.py` — the conversion script (see below). Superseded
  `data/unstack.ipynb`, which was a one-off, hardcoded-per-file notebook
  and is being kept around only for reference on the old approach.

### data/unstack.py

Usage:

```
/home/users/fmaussion/.miniforge3/envs/oggm_env/bin/python data/unstack.py \
    data/orig/<round_name> data/unstacked/<round_name>
```

Converts every `.nc` file in the input directory:
- Files with `year`/`month` dims are stacked into a `(lat, lon, time)`
  array (calendar year + month, `noleap` cftime calendar). Year 0 is
  present in the source files but is **dropped** (not a valid calendar
  year, breaks things downstream), so unstacked files start at 0001-01.
  Unlike the old notebook, there is no hardcoded `year=slice(...)` per
  file; each file's own year range is used as-is. The old per-round manual
  slicing (`slice(1, 2023)` for one file, `slice(1, 2012)` for another) is
  believed to be the cause of the mismatch in `Round1_w_mismatch`.
- Files without those dims (e.g. elevation) are treated as static 2D
  grids and just get `longitude`/`latitude` renamed to `lon`/`lat`.
- `<base>_ens###.nc` files are auto-detected via filename and routed to an
  `ensemble/` output subfolder.
- Which variable maps to which output name/units/transform is config-only:
  see the `VARIABLES` and `STATIC_VARIABLES` dicts at the top of the
  script. To support a new file/round with a new variable name, add an
  entry there — no other code changes needed.

Known variable mappings (input var -> output var, transform):
- `P_monthly` (m/month) -> `pr` (kg m-2 s-1)
- `Tp_monthly` (°C) -> `tas` (K)
- `TpNAT_monthly` (°C) -> `tas` (K)
- `elevation` -> `elevation` (unchanged, just dim rename)

(Temperatures are absolute °C: "monthly T anomalies added to (1960–1990)
monthly climatology", so the conversion is just +273.15.)


## climate_analysis/: dataset comparison over the Alps

Glacier-area weighted temperature comparison (LMR v2.1, Berkeley Earth,
HISTALP, GSWP3-W5E5, CRU TS 4.04) from `~/www_oggm/climate/`. Small
`flat_<name>.nc` extracts (glacier grid points + area weights) make
follow-ups fast. See [climate_analysis/README.md](climate_analysis/README.md).

**Leclercq length records, Alps, pre-1850 (2026-10-26):**
`climate_analysis/leclercq_alps/` (README there). Of the 17 records
starting before 1850, all 7 with dense early data were as long or longer
at least once before (~1600–1645 and/or ~1820), so the 1850 maximum was
not exceptional. 7 of the 9 with ≥ 5 early points were shorter than any
pre-1850 length by 1874–1882.

**BE + LMR forcing `data/unstacked/be_lmr21_v20261009/` (2026-10-09):**
- Berkeley Earth monthly from 1750, inflated LMR v2.1 for years 1–1749,
  no blending. Built by `climate_analysis/build_be_lmr_forcing.py`; see
  `climate_analysis/README.md`.
- Same oldBE climatology / elev. Precip = symlink to oldBE ens183.
- The 31-yr mean steps down ~0.37 K at 1750 (LMR's 1750s are warm vs
  BE's). The user does not accept ignoring it. LMR − BE 31-yr means
  disagree by ±0.3–0.4 K throughout the overlap (−0.32 K in 1850–1899
  too), so it is treated as uncertainty: two more variants shift all of
  LMR by a constant, `be_lmr21_off1750-2000_v20261009` (−0.14 K) and
  `be_lmr21_off1750-1779_v20261009` (−0.38 K, no step). Plan: run all three
  like lam8_jjas_dyn and compare the 1800–1875 LIA max (not started).

**ERA5-based HIST precip, first attempt (2026-10-30):** Mira's
`data/orig/era5_precip/P_monthly_ERA.nc`, checked by
`climate_analysis/era5_precip_check.py` (README there). Means,
seasonality and annual-total std / lag-1 / skew match the 197 member
precip series (climatology −0.4%). But the 1940+ part is only ERA5's
11-yr high-pass annual anomaly (r 0.998; ERA5 trend and decadal variability
removed), so its std of 11-yr means is 28 mm vs members ~41. Everything is
`clim(month) + one anomaly per year`, no within-year variability. Its
pre-1940 part matches none of the 197 members (would break HIST == NAT
before 1850). Not unstacked yet.
WGMS test (`climate_analysis/precip_wgms.py`, 24 glaciers, fixed geometry,
each precip recalibrated to Hugonnet): detrended r of the annual balance
0.59 (ens148) / 0.59 (Mira) / 0.60 (real ERA5), 20 random members
0.42–0.61. So Mira's file adds nothing measurable. Winter balance can't
be validated: the JJAS temperature anomaly is in all 12 months (r ≈ 0;
real ERA5 0.20). Recommendation to the user: keep a random shared precip.
The user's decision is pending.
**LAPrec (2026-10-31):** `data/orig/laprec/LAPrec1871.v1.3.nc` (monthly,
5 km, 1871–2023), compared by `climate_analysis/laprec_compare.py` (README
there). Key finding: **Mira's random member precip is white noise around
ERA5's 1961–1990 climatology**, one anomaly per year, no LMR signal. It has
~25% too little interannual variability (annual CV 9.5 vs LAPrec 12.6%) and
4–5× too little seasonal/monthly variability. So the NAT precip noise in
the SNR is probably too small. ERA5's interannual variability is right
(r 0.93 monthly with LAPrec), its trend is not (+25 vs +7%/century).
LAPrec in the WGMS test = ERA5 (annual 0.59, winter 0.23–0.28, summer
worse). Under discussion: LAPrec for HIST + a resampling generator (whole
LAPrec years) for all random series.
**Decided (user, 2026-10-31): HIST precip = LAPrec from 1900** (1870s–1890s
have a dry-winter seasonal cycle, DJF 16–17% vs 18–23% later), **ERA5 for
2024–2025** (mapped to LAPrec climatology), resampled LAPrec years for all
random series. Built: `data/laprec_generator.py` (pool file) +
`data/build_laprec_precip.py <member>` ->
`data/unstacked/lmr_BE_on_all_laprec_v20261031/` (ens010 so far). Whole
LAPrec calendar years 1900–2023 as ratios to their climatology, drawn within
the tercile of interannual JJAS temperature, seeded by (member, year): HIST
== NAT before 1850, shared HIST series 1850–1899. Reproduces LAPrec's
statistics; coupling −0.32 (obs −0.40). Details in
[lmr_gdirs_v8_202610/README.md](lmr_gdirs_v8_202610/README.md).
NAT files not written yet (`laprec_generator.nat_precip` is ready).

**LMR Seasonal added to the comparison (2026-10-12)**
(`~/www_oggm/climate/lmr/LMR_Seasonal/tas_mean.nc`, 800–2000, DJF/MAM/JJA/
SON, the reconstruction behind the rounds 3–4 forcing; `flat_lmr_seas.nc`).
Glacier-weighted anomalies vs 1961–1990:
- Annual: colder than everything else before 1950 (1850–1899 −0.74 K vs BE
  −0.51, LMR v2.1 −0.18).
- JJA: 1750–1899 −0.43 to −0.49 K vs BE JJAS −0.12 to −0.28, i.e. 0.2–0.3 K
  colder summers than BE. This is the v6 result seen in the forcing: BE
  summers are warmer, so the LIA is smaller.
- Interannual std ~0.2 K annual / 0.27 K JJA (BE 0.49 / 0.65).

Found while building it (not yet reported to Mira):
- **oldBE JJAS HIST** (`jjas_hists_v20261005`, the attribution forcing)
  puts BE's JJAS anomaly into all 12 months from 1900 on: no
  intra-annual variability. Its JJAS means == BE exactly.
- **oldBE monthly HIST** (`monthly_hists_v20261005`) is BE shifted by one
  year: its year Y holds BE year Y−1 (r = 0.999 shifted, 0.15 unshifted).

## lmr_gdirs_v6_202610 (gdirs) + round4a (runs): BE + LMR forcing (2026-10-09)

**Reorganised 2026-10-12 (user's request): the runs and plots moved out of
the gdirs folder into `round4a/`**, the v6 counterpart of round4 (round4
itself is tied to the v5 gdirs and their patched OGGM).
- `lmr_gdirs_v6_202610/`: gdirs only (`submit.sh` = tb + build).
- `round4a/`: `submit.sh <exp>` (dyn array + merge), `run_dyn.py`,
  `run_dyn_slurm.sh`, `merge_chunks.py`, `common.sh` (dyn settings; sources
  the v6 one), `output/<exp>_dyn/`, `compare.py` -> `compare.csv`,
  `figs/volume_area.png`, `_logs/<exp>/`. See
  [round4a/README.md](round4a/README.md).
- Below, "`output/<exp>_dyn/`" and `compare.py` now mean `round4a/...`; the
  dyn / merge job ids were submitted from the v6 `submit.sh` at the time.
- After the move: `compare.py` reproduces `compare.csv` byte for byte.


Three experiments, one per `be_lmr21*` forcing variant, v5 `lam8_jjas`
params (λ8 from L1, consensus, prcp_fac 2.5, melt_f 5), each with its own
temp bias run. Then a dyn melt_f calibration (plain `dynamic_melt_f_run`,
from 1000, maxiter 40) and a run from year 1 -> `output/<exp>_dyn/`. OGGM
`fmaussion/oggm@80039cc`, no patch (dyn calibration fixes included). See
[lmr_gdirs_v6_202610/README.md](lmr_gdirs_v6_202610/README.md).

**Submitted 2026-10-09 ~16:00**, after smoke tests of all stages on the 4
test glaciers (tb / build / dyn+merge: all OK, 4/4 dyn full successes):

| exp | tb | build 1->2 / 2->3a / 3a->3 | dyn | merge |
|---|---|---|---|---|
| `lam8_be_lmr21` | 578195 | 578196 / 578197 / 578198 | 578199 | 578200 |
| `lam8_be_lmr21_off1750-2000` | 578201 | 578202 / 578203 / 578204 | 578205 | 578206 |
| `lam8_be_lmr21_off1750-1779` | 578207 | 578208 / 578209 / 578210 | 578211 | 578212 |

- This OGGM only allows chunks for 2->3a and 3->4a (a chunked level end
  writes partial region summaries). So the L1 build is 1->2 for the whole
  region, then 2->3a chunked, then 3a->3. A first submission (578163-80)
  failed on this and its chains were cancelled.
- v5 had exactly that problem, harmlessly: v5 `L2/summary/
  glacier_statistics_11.csv` has 1000 rows (the last chunk), L3 is complete.

When done:
- check `sacct`;
- the temp bias files of the three should be identical (same forcing
  from 1750);
- convergence of `dyn_calib_reg11.csv` (stop reasons are new);
- the LIA (1800–1875 per-glacier max) of the three variants against
  `lam8_jjas_dyn` and Reinthaler.

**v6 DONE (2026-10-09 ~17:15)**: all jobs COMPLETED. `lmr_gdirs_v6_202610/compare.py` ->
`compare.csv`, `figs/volume_area.png` (3666 common glaciers, 99.3% area):
- The temp bias files of the 3 variants are identical (md5), and so is the
  static calibration (42 failed = 40 init_present_time_glacier + 2 masks,
  prcp_fac 2.42, melt_f 5.45, temp_bias −0.57, inv vol 127.7 km³).
- Dyn calib: ~70% of the area full success (lam8_jjas_dyn 72%), median 7
  iterations. Most common stop reason: "Not able to find new lower limit".
- LIA 1800–1875 (area / vol): no shift 3011 / 191, −0.14 K 3082 / 195,
  −0.38 K 3228 / 204; lam8_jjas_dyn 3646 / 237; Reinthaler 4211 / 281.
  Present day ≈ the same in all (2003 area 2305–2335, dM 00–20 −35.1 to
  −35.7 Gt vs −33.5).
- The LMR shift matters a lot before 1750 (vol 1749: 181 / 200 / 236 km³)
  but is mostly forgotten by 1850 (180 / 184 / 189).
- The LIA is smaller than lam8_jjas_dyn because the BE JJAS of 1750–1899
  is ~+0.25 K warmer than Mira's HIST JJAS (annual means ≈ equal;
  identical from 1900).

## New NAT forcing: `lmr_seas_fullsplit_oldBE_newnat` (2026-10-16)

Mira: "consider this a totally new set of forcings". The new merge blends
only the low-pass parts of LMR and BE/GCM over 1850–1900, then adds the
high-pass residuals back. NAT high-frequency variability is scaled to match
obs, preserving spatial covariance. No precip delivered: Gerard is making a
precip set with obs after 1940, timing unknown. No new HIST members yet.
Mira wants to see these runs first.
- Delivered: 197 `TpNAT_monthly_ens###.nc` (same members, grid and year
  ranges as oldBE) + one `Tp_monthly.nc` (years 0–2024). Unstacked to
  `data/unstacked/lmr_seas_fullsplit_oldBE_newnat/` (no p, no elev).
- v1 checks (superseded, see v2 below), at 10.5°E 46.5°N:
  - From 1850 it differs by up to 1.35 K; its interannual std (annual
    means, 50-yr blocks) is 0.57–0.65 vs old 0.46–0.53.
  - `Tp_monthly.nc` == `jjas_hists_v20261005` ens183 exactly from 1900
    (so the gdirs' 2000–2020 calibration still holds). Before 1850 it
    matches no new NAT member (max |Δ| ≥ 2.6 K), and it is not used.
    **It is the old single HIST (deleted `Tp_monthly.nc`) redone with the new
    merge**: identical (max |Δ| 0.000) to `alternative_hists/
    Tp_monthly_hist_ens124.nc` (a copy of the old `Tp_monthly.nc`) for
    years 1–1849 and 1900–2024; only 1850–1899 differ (up to 1.6 K, mean
    −0.04). Unlike the new NAT, its pre-1850 part did **not** get the
    +0.157 K offset. Not mentioned in Mira's email.
- **v1 (2026-10-16) was faulty:** every NAT member had a fixed spatial
  offset field before 1850 (glacier-weighted +0.157 K). Mira's cause: a
  climatology shift, going from 1950–1980 to 1960–1990. Its runs, test run
  and unstacked files are in `round4/_scratch_to_delete/offset_newnat_v20261016/`
  (to delete).
- **v2 (re-delivered 2026-10-17, same folder name; the v1 originals were
  deleted by the user). Checked:**
  - NAT, years 1–1849: equal to the old oldBE NAT in all 197 members up to
    float rounding (0.07% of the values differ, max ~3e-5 K), so they are
    not bit-for-bit.
  - So the old HIST (`jjas_hists_v20261005`) still matches the NAT before
    1850.
  - NAT 1850–1874: glacier-weighted −0.29..+0.25 K vs old (max |Δ| up to
    3.8 K); 1900–2024: −0.06 K for all members.
  - NAT interannual std (annual, glacier-weighted, 1900–2000): 0.56–0.80
    vs old 0.55–1.38. This is the rescaling to obs.
  - `Tp_monthly.nc` == `jjas_hists_v20261005` ens124 (and NAT ens124)
    exactly before 1850, and == JJAS HIST from 1900. Only 1850–1899 differ
    (max 1.5 K, mean ≈ 0): the new merge. Matches Mira's "BE series =
    strand 124". It is JJAS-type (≠ monthly_hists).
  - So the gdirs need no rebuild: their static calibration is 2000–2020,
    and that climate is identical.
  - The new HIST strands differ from ours only in 1850–1899, which changes
    the HIST runs and slightly the dyn melt_f calibration (1000–2025 on
    ens183).
- **Ensemble run v2 (submitted 2026-10-17):** `lam8_jjas` gdirs +
  `lam8_jjas_dyn` melt_f, 197 NAT, new NAT temperature and oldBE precip of
  the same member (`NAT_ROUND=lmr_seas_fullsplit_oldBE_newnat` in
  `submit_ens.sh`; temperature server only). Run 584234 (400 tasks) /
  merge 584235 -> `round4/ensemble/output/lam8_jjas_dyn_newnat/`
  (members.txt written by hand).
  - When done: link in the HIST files, then `cd round4/ensemble && python
    ../preprocess_mira.py lam8_jjas_dyn_newnat`, then compare with
    `lam8_jjas_dyn` NAT.
- **PLAN (user, 2026-10-17): new HIST strands are picked from these NAT runs.**
  Do *not* ask Mira for new versions of 053/123/153/178/183: with the
  current calibration (lam8_jjas_dyn) those members are no longer the 1850
  volume quantiles we want (they were chosen from round3's
  `volume_km3_nat_ens_reg11.csv`).
  - When the v2 NAT runs are done, rank the members by their regional 1850
    volume (common subset).
  - Pick the members at min / 0.25 / median / 0.75 / max, as in round3.
  - Ask Mira for HIST strands of those members with the new merge.
  - Then: HIST runs, and possibly redo the dyn melt_f calibration on the
    new median member (or keep ens183: to be decided).
  - Task for 2026-10-18: check the runs (584234 / 584235).
- **DONE 2026-10-18:** 401/401 jobs COMPLETED, 197/197 merged. HIST
  files of lam8_jjas_dyn symlinked in (+ `lmr_mira_hist_reg11.nc` ->
  ens183). `preprocess_mira.py lam8_jjas_dyn_newnat` done -> `filtered/
  lam8_jjas_dyn_newnat/` (common subset 3660 glaciers, as the old one).
  - **The 1850 volumes are identical to the old NAT** (the forcing only
    changes from 1850 on), so the quantile picks would have been the same
    from lam8_jjas_dyn.
  - **1850 quantile members (lam8_jjas_dyn, 3660 glaciers):** min ens066
    191.9 km³, P25 ens166 211.6, median ens044 219.5, P75 ens197 227.9,
    max ens139 254.3. These are exact order statistics (197 members).
  - The old set sits at: 123 P1, 124 P14, 053 P18, 183 P41, 153 P78,
    178 P98.
  - NAT regional volume, median (P5–P95), old -> new: 1900 210 (192–228)
    -> 213 (199–233); 1950 192 (159–224) -> 199 (166–232); 2000 194
    (160–231) -> 203 (171–240); 2020 192 -> 201. So the new NAT has
    ~+7–9 km³ more ice after 1900, with a similar spread width.
  - Next: ask Mira for HIST strands of 066 / 166 / 044 / 197 / 139.
    **But see below: rank by the 1820–1850 baseline, not the 1850 volume.**
  - **Key result (2026-10-19, new NAT, 5 old HIST strands):** the present-day
    HIST volume hardly depends on the member: the 15-yr mean ending 2021
    is 105–112 km³ (std 2.6). The 1820–1850 baseline mean is 196–231 km³
    (std 13.3). So the signal ΔV = today − baseline is set by the
    *baseline* LIA state. The SNR order follows the baseline percentile
    in the NAT ensemble exactly: 053 P4 (SNR 2021 3.58) < 183 P39 (4.24)
    < 124 P60 (4.71) < 153 P79 (4.79) < 178 P91 (5.15). It does not follow
    the 1850 volume (124 is P14 in 1850, but its 1820–1850 mean is P60:
    it was already retreating in 1850).
    - NAT side: std of ΔV2021 is 20.6, std of the baseline 11.2, std of
      V2021 18.7; corr(baseline, ΔV) −0.43. So the LIA state is also part
      of the noise.
    - Implication: choose the new HIST quantile members by their
      1820–1850 baseline volume (the attribution reference), not by their
      1850 volume. Not done yet; the user is to confirm.
  - **`round4/attribution/emergence.py`** (EXP, WINDOW; 2026-10-19) ->
    `figs/emergence_<EXP>_w<W>.png` and `emergence_{members,emulated}_<EXP>_w<W>.csv`.
    Regional length = the sum of the glacier lengths, cached in
    `figs/regional_length_<EXP>.csv`.
    - ToE = the first year after which SNR stays > thr until 2021. There is
      also a non-parametric version: HIST stays below the NAT P5.
    - Emulator: HIST_m(t) ≈ the mean of the 5 strands' X(t) minus
      baseline_m, for t ≥ 1950, so ToE for all 197 NAT baselines.
      Leave-one-out validation on the 5 strands: SNR 2021 within ±0.3, and
      ToE mostly the same year, but off by up to 5 yr (w15 volume) or 22 yr
      (w30, ens153) near the gap below.
    - w15 volume, ToE(SNR>2) of the real strands: 053 2007, 183 1998,
      124 1993, 153 1993, 178 1958.
    - Emulated over the 197 baselines: P5/50/95 1958/1997/2007 (area
      1961/2001/2011, length 1967/2003/2011); corr(baseline, ToE) ≈ −0.9.
      With w30, everything is ~5 yr later.
    - **ToE is bimodal:** a gap between ~1960 and ~1985. Baselines above
      ~228 km³ (≈ P85) emerge by ~1960 and stay above 2 through the
      1965–1990 plateau; smaller ones dip below 2 in the plateau (the
      1970s–80s readvance) and emerge only after 1985. So a single ToE is
      fragile; SNR(2021) is linear in the baseline (vol: 3.1 -> 5.9 over
      188–246 km³).
  - **`temperature_members.py`** (EXP default lam8_jjas_dyn_newnat, WINDOW;
    2026-10-19). It caches the glacier-weighted JJAS temperature of the 5
    HIST strands in `figs/hist_jjas_temp_glacw_<EXP>.csv` (== NAT before
    1850 to 1e-5 K). Outputs:
    - `figs/nat_anomaly_members_<EXP>.png`: 30-yr anomaly vs 1800–1850,
      all 5 strands.
    - `figs/attr_temperature_members_<EXP>_w15.{png,csv}`: SNR of the JJAS
      temperature, the toy glacier (τ 20 / 50) and the OGGM volume, per
      strand.
    - Results, w15:
      - Temperature alone emerges: ToE(SNR>2) 1984–1993, a narrow range;
        SNR 2021 6.6–8.2.
      - OGGM volume: ToE 1958–2007, SNR 2021 3.6–5.2. So the glacier
        signal is noisier by 2021, and its emergence date depends much more
        on the member.
      - The temperature SNR dips in 1965–1985 (SNR 1975 0.2–1.7) because of
        the cool period. The glacier integrates the 1940s–50s warmth, so
        large-LIA members (178) stay above 2.
      - **The member order differs:** temperature SNR 124 < 053 < 183 <
        153 < 178 (it follows the 1820–1850 temperature: 124 warmest 11.52
        °C, 178 coldest 11.12). Volume SNR 053 < 183 < 124 < 153 < 178
        (it follows the baseline volume). Example: 124 has the warmest
        baseline but the 2nd-largest glaciers. So the glacier LIA state
        carries memory from before 1820, which temperature does not show.
        τ=50 partly reproduces the volume order.
      - 30-yr anomaly in 2021: HIST +1.56 to +1.86 K (the spread is only
        from the baseline), NAT median ~+0.1.
  - **`memory.py`** (EXP, WINDOW; needs the caches of nat_spread.py and
    temperature_members.py) -> `figs/memory_<EXP>_w15.png`,
    `figs/memory_rtau_<EXP>.csv`. Panels:
    - (a) SNR of temperature (dashed) vs volume (thick) for ens124 and
      ens178.
    - (b) Across the 197 NAT members: the 1820–1850 volume vs the
      1820–1850 JJAS temperature, r = −0.40 (R² 0.16).
    - (c) r between the baseline volume and the 1820–1850 mean of
      exponentially weighted past temperature, vs the time scale τ: peaks
      at **τ ≈ 37 yr, r = −0.72 (R² 0.51)**. It stays > 0.6 for τ ≈ 15–150
      yr.
    - So about half of the LIA-state spread is explained by ~40 years of
      temperature memory. The rest is probably precipitation (each member
      has its own) and nonlinear glacier dynamics; that is untested.
  - `nat_members_anomaly.py` (EXP) -> `figs/nat_members_abs_<EXP>.png`
    (2026-10-19; the user asked for absolute values instead of anomalies vs
    1961–1990): the 31-yr centred mean of the absolute glacier-weighted JJAS
    temperature for all 197 NAT members, plus their median.
    - Median: 11.57 °C (1100), 11.35 (1400), 11.28 (1700), 11.36 (1835),
      11.61 (1950).
    - The P5–P95 range is ~0.35 K before 1850 and widens to ~0.65 K after
      1900 (the GCMs).
    - Single-cell version: `PIXEL=10.5,46.5` -> `figs/nat_members_abs_10.5E_46.5N_<EXP>.png`
      (cache `figs/nat_jjas_temp_10.5E_46.5N_<EXP>.csv`). The same shape
      ~1.8 K colder (median 9.6 °C in 1835, 9.85 in 1950); P5–P95 0.32 K
      in 1835, 0.70 K in 1950.
  - Talk plots redone with the new NAT (2026-10-18; the user moved the old
    ones to `talk/old_nat/`): `EXP=lam8_jjas_dyn_newnat GDIR_EXP=lam8_jjas`
    `plot_talk.py`, `plot_talk_member.py`, `plot_lia_max.py` ->
    `talk/*_lam8_jjas_dyn_newnat*.png` (JJAS only, no monthly newnat run).
    The HIST lines are still the old strands, i.e. the old 1850–1899 merge.
  - LIA 1800–1875, NAT median [P5–P95]: area 3595 [3334–3854], vol 231
    [214–250]. Practically the same as the old NAT (3610 / 232).
  - Attribution figures (the user renamed the old `round4/attribution/figs`
    to `figs_old_nat/`; new ones go to `figs/`). `nat_spread.py` has a new
    `NAT_ROUND` env var, defaulting to newnat when EXP ends in `_newnat`;
    the cache is now `figs/nat_jjas_temp_glacw_<EXP>.csv`. Run with
    `EXP=lam8_jjas_dyn_newnat` -> `figs/nat_{spread,anomaly}_lam8_jjas_dyn_newnat.png`.
    New vs old NAT:
    - The interannual-variability pinch in 1850–1900 is gone. After 1900
      the NAT median is 0.63 K (old 0.72; HIST/obs 0.68), and the 5–95%
      band no longer goes up to 1.1 K.
    - **But the low-frequency spread (31-yr means) pinches harder:** it
      dips to ~0.05 K around 1875 (old: ~0.08 K around 1890), then rises
      to ~0.21 K after 1900 as before. The NAT volume std dips from 12 to
      ~10.5 km³ in 1880–1900. Probably from the low-pass merge (worth
      telling Mira).
    - 30-yr JJAS anomaly vs 1800–1850, NAT median [P95]: 1950 +0.21 [+0.63]
      (old +0.27 [+0.70]); 2020 +0.09 [+0.44] (old +0.15 [+0.50]).
    - The HIST line is still the old ens183 strand, and it keeps the old
      IAV pinch in 1860–1900 (~0.4 K).
    - `nat_spread_compare.py` -> `figs/nat_spread_old_vs_new.png`: old (grey)
      and new (blue) NAT on the same axes, without HIST or the "reach
      2021" lines. It reads the two temperature caches
      (`figs_old_nat/nat_jjas_temp_glacw.csv` and the newnat one) plus both
      filtered CSV sets.
    - Regional SNR (2026-10-19): `REGIONAL_ONLY=1 EXP=lam8_jjas_dyn_newnat
      MEMBER=ens183 python attribution.py` -> `figs/regional_{volume,area}_
      {timeseries,snapshots}_lam8_jjas_dyn_newnat_ens183_w15.png` + CSVs.
      `REGIONAL_ONLY=1` (new) stops before the per-glacier cube (~20 min).
      HIST is still the old ens183 strand. SNR, old -> new NAT:

      | | 1950 | 1975 | 2000 | 2021 |
      |---|---|---|---|---|
      | volume | 0.09 -> 0.38 | 1.04 -> 1.35 | 1.89 -> 2.21 | 3.88 -> 4.24 |
      | area | −0.09 -> 0.27 | 0.91 -> 1.25 | 1.52 -> 1.84 | 3.40 -> 3.77 |

      The noise (NAT std of the change) is about the same after 1925
      (volume ~22 km³) and lower in 1875–1900 (7.5 vs 9.4 km³ at 1875).
      The higher SNR comes from the signal: HIST is unchanged (d_hist
      identical), but the new NAT median loses ~7–9 km³ less from 1900 on
      (volume 1950 / 2000 / 2021: −14.6 / −10.4 / −14.5 vs −20.9 / −18.8 /
      −23.5 km³ before).
    - Full `attribution.py` run (no REGIONAL_ONLY) -> `figs/cube_lam8_jjas_dyn_newnat.nc`
      + per-glacier figures (`glaciers_snr_{hist_2021,time}_..._ens183_w15`).
    - `regional_members.py` (EXP, WINDOW) -> `figs/regional_{volume,area}_
      members_<EXP>_w15.png`: as the timeseries figure, with the 5 HIST
      members (124 053 183 153 178) and 5 SNR lines. Volume SNR 2000 / 2021:
      124 2.59 / 4.71, 053 1.53 / 3.58, 183 2.21 / 4.24, 153 2.51 / 4.79,
      178 2.94 / 5.15.
    - `snr_vars.py` (EXP, MEMBER, WINDOW; needs the cube) ->
      `figs/regional_snr_vars_<EXP>_<MEMBER>_w15.png`: volume / area /
      length SNR on one plot. Regional length = the sum of the glacier
      lengths over the common subset. Volume and area from the cube match
      the CSV numbers exactly. ens183, 1975 / 2000 / 2021: volume 1.35 /
      2.21 / 4.24, area 1.25 / 1.84 / 3.77, length 1.03 / 1.57 / 4.01.

## HIST strands for all members: `lmr_seas_fullsplit_oldBE_BE_on_all` (2026-10-22)

Mira (email 2026-10-22): one LMR+BE strand per member, low-pass merge, the
companions of the newnat NAT (`*_LPmerge_new` in her naming). Delivered as
`Tp_monthly_LMR###.nc` (`unstack.py`'s `ENS_RE` now also matches `_LMR###`).
Unstacked to `data/unstacked/lmr_seas_fullsplit_oldBE_BE_on_all/ensemble/
tp_monthly_ens###.nc` (temperature only, years 1–2024, float32). Checked
2026-10-23 (scripts were throwaway):
- **200 files, 001–200.** Mira says 205: **201–205 are missing**, but they
  have NAT runs. 033–036 and 047–050 have no NAT (NAT starts after 1850):
  ignore them, as she says. So 192 members have both HIST and NAT.
  - **Fixed (user, 2026-11-04):** `Tp_monthly_LMR201–205.nc` are now in
    `data/orig/lmr_seas_fullsplit_oldBE_BE_on_all/` (files dated
    2026-10-30), 205 files. Checked 2026-11-04 (unstacked to a scratch dir
    only): years 1–2024, float32, == their newnat NAT member bit-for-bit
    before 1850, == ens010 bit-for-bit from 1850. So **197 members have
    both HIST and NAT** (every NAT member has a strand). Round 7 still uses
    192.
  - **Done 2026-12-27** (login node, OGGM clone at 413c8d22, used only for
    `cfg.DAYS_IN_MONTH`): 201–205 unstacked into
    `data/unstacked/lmr_seas_fullsplit_oldBE_BE_on_all/ensemble/` (205 files
    there now; the 8 strands without NAT, 033–036 and 047–050, stay unused);
    HIST precip built with `data/build_laprec_precip.py 201 202 203 204 205`
    (log `data/_logs/laprec_hist_201_205_login_20261227.log`, NAT precip ==
    HIST before 1850 for all five); `members_hist.txt` 192 -> 197, now the
    same list as `members_nat.txt`. Same checks as on 2026-11-04 repeated on
    the final files: all true.
  - **Not done:** the HIST glacier runs of 201–205. Rounds 7 and 8 keep
    their 192 HIST members (their `members.txt` copies are unchanged); the
    next ensemble submitted with `round7/submit_ens.sh` takes all 197.
- Every strand == its newnat NAT member **bit-for-bit for years < 1850**.
- **All 200 strands are bit-identical from 1850 on**: one shared series,
  == the newnat `tp_monthly.nc` (strand 124) from 1850, and ==
  `jjas_hists_v20261005` from 1900. So the gdirs and the static
  calibration stay valid. Against the old HIST ens183 it differs only in
  1850–1899 (max 1.9 K, glacier-weighted mean +0.03 K), so the dyn melt_f
  calibration (1000–2025 on ens183) changes a little.
- Still JJAS-type: one anomaly for all 12 months of a year (within-year
  std of the anomaly 0).
- "Merges immediately to BE at 1850" is true for the interannual part only.
  Glacier-weighted JJAS anomaly vs 1961–1990: r(new, BE) ≥ 0.97 per decade
  from 1850, but the new series is 0.2–0.4 K colder than BE in 1850–1879
  (1850s −0.50 vs −0.20, 1860s −0.45 vs −0.05). It equals BE from ~1885. So
  the low-frequency part is still blended over 1850–1900, from one fixed LMR
  (strand 124's), the same for all members.
- So each member jumps at 1850 from its own LMR onto the shared series:
  shared 1850–79 minus member 1820–49 (JJAS, glacier-weighted) = +0.19 ±
  0.11 K (−0.24 for ens123 to +0.47 for ens178). That spread is just the
  members' pre-1850 noise (31-yr ~0.1 K).

## Open question: the shared 1850–1885 HIST series (strand 124) and the early SNR (2026-10-26)

A discussion started from the early SNR of ens041 (round 5). To be continued
in its own thread. Numbers: round 5 (`ens_pf3.5_mf5_lam12`, 3784 glaciers),
glacier-weighted JJAS temperature (caches in `round5/attribution/figs/`).

**What the BE_on_all HIST temperature is** (checks of 2026-10-23, see the
section above):
- Before 1850 each strand is its own member, bit-identical to its newnat NAT.
- From 1850 all 200 strands are bit-identical: one shared series, ==
  the newnat `Tp_monthly.nc`, which == ens124 before 1850 (Mira: "BE series
  = strand 124").
- That series follows BE year to year from 1850 (r ≥ 0.97 per decade), but
  its decadal level is 0.2–0.4 K colder than BE in 1850–1879 (anomaly vs
  1961–1990: 1850s −0.50 vs −0.20, 1860s −0.45 vs −0.05). It equals BE from
  ~1885 and exactly from 1900.
- **Inference, not confirmed by Mira:** her low-pass merge blends the slow
  part of ens124's own LMR into BE over 1850–1900 (keeping BE's fast part),
  and that finished 1850+ series was then copied onto every strand. So all
  HIST members inherit ens124's LMR low frequencies in 1850–1885. ens124's
  LMR after 1850 was never delivered on its own, so this cannot be checked
  directly. Her email said the strands "merge immediately to BE at 1850":
  true for the interannual part only.
- In round 5 the HIST precip also switches at 1850 (to ens148's, our choice).

**Why ens124:** no reason. It is the random member Mira picked at the start
of the project for the first single HIST (round 3 `Tp_monthly.nc`;
`alternative_hists/` ens124 was a copy of it), rebuilt with each new merge
since. Its rank among the 197 round-5 NAT members:

| measure | ens124 | percentile |
|---|---|---|
| JJAS T 1820–1849 | 11.54 °C (median 11.36) | P95 |
| JJAS T 1800–1849 | | P97 |
| volume, 1820–1850 mean (SNR baseline) | 214 km³ (median 210) | P63 |
| volume 1850 | 200 km³ | P11 (already retreating: warm) |
| LIA area 1800–1875 | 3746 km² | P31 |

The cold 1850–1885 offset vs BE comes from ens124's LMR *after* 1850, not
from its warm pre-1850 years.

**Each member jumps at 1850** from its own LMR onto the shared series
(JJAS °C): own 1820–1849 -> shared 1850–1879 (11.55):

| member | own 1820–1849 | jump |
|---|---|---|
| ens066 / 008 / 055 | 11.48–11.49 | ~+0.07 |
| ens010 | 11.29 | +0.26 |
| ens041 | 11.16 | +0.39 |

**Consequence for the early SNR of ens041** (largest baseline, 246 km³,
P99): it lands on a warmer shared climate and loses ~40 km³ by 1900; much
of that is the relaxation of an unusually large LIA state, not the 1850+
forcing. Its NAT twin also warms at 1850 (1850–79 11.43 °C) and also loses
ice (236 -> 206 km³ by 1875). The SNR compares against the median change of
*all* NAT members (typical baselines), and across NAT the baseline and the
later change are anti-correlated (r −0.6 in 1900, −0.47 in 1950). SNR of
the volume (w15) vs a baseline-conditioned one (NAT median of the members
whose baseline is within ±8 km³; same NAT std):

| year | ens041 SNR | ens041 cond. (n=5) | ens010 SNR | ens010 cond. (n≈85) |
|---|---|---|---|---|
| 1875 | 3.49 | 1.87 | 0.35 | 0.44 |
| 1900 | 3.51 | 1.26 | 0.88 | 0.92 |
| 1925 | 1.92 | −0.18 | 0.14 | 0.16 |
| 1950 | 2.15 | 0.89 | 0.82 | 0.84 |
| 2000 | 3.35 | 1.35 | 2.04 | 2.06 |
| 2021 | 5.33 | 3.31 | 3.92 | 4.08 |

(ens066, baseline 178, n=2: 2021 2.70 / 2.69.) So ens041's high SNR before
~1950 and its early ToE (1948) are mostly a baseline effect (the paper's
"LIA state sets emergence" message), not early anthropogenic detection. For
the median member both measures agree. n=5 is noisy: a regression of dNAT
on the baseline would be the cleaner conditioning (not done).
If the 1850s were pure BE (~0.3 K warmer), all HIST would lose more in
1850–1880 and the early SNR would rise for everyone.

**Central value of the pre-1850 ensemble (2026-10-26,
`climate_analysis/lmr_ens_baseline.py`, see climate_analysis/README.md):**
the 197-member mean before 1850 = LMR Seasonal **JJA** anomaly
(re-referenced to 1961–1990) − 0.04 K, one value per year applied to all
12 months (r 0.998 on 31-yr means). All members share this low-frequency
part; only the white noise differs. **The shared 1850–1899 HIST series is
reproduced by a linear 1850->1900 blend of this *central* LMR into BE**
(decadal means within 0.06 K). So the "strand 124" inference above is
probably wrong in substance: the cold 1850–1885 level is LMR's own summer
level (~0.3–0.4 K below BE in 1820–1879), common to all members. Blending
each strand from its own LMR would give almost the same low-frequency
series; the real alternative is pure BE from 1850 (or shifting LMR).

**Decided (user, 2026-10-26): ask Mira** whether the strand-124 blend in
1850–1885 is intended, and for one of the two cleaner options: each strand
blending from its *own* LMR over 1850–1900, or pure BE from 1850. Not sent
yet.

**Closed (user, 2026-12-27): the climate data question is settled for now.**
- Mira's series are the authoritative forcing of the paper: HIST
  `lmr_seas_fullsplit_oldBE_BE_on_all`, NAT `lmr_seas_fullsplit_oldBE_newnat`,
  also before 1850. Nothing newer was delivered after 2026-10-30.
- Our own ensemble (round 8, `lmr_ens_v20261105`) is not the paper forcing.
  It may come back as a sensitivity analysis.
- The two known issues are accepted and become part of the paper's
  narrative, they are not fixed in the data: (1) before 1850 the members are
  one central LMR Seasonal summer series plus independent year-to-year noise,
  which is not a true representation of the uncertainty (section "Low-frequency
  spread" below); (2) the variability changes over the 1850–1900 blending
  period (this section and the BE_on_all section).
- Neither question goes to Mira: the one on the pre-1850 spread is answered
  by the decision above, and the one on the 1850–1885 blend has lost its
  relevance (user).
- Mira's write-up of the NAT method (bias correction, blending onto LMR)
  comes when it is ready.

Attribution status (round 5): `round5/attribution/` copies of the round4
scripts all ran, and `attribution.py` wrote
`figs/cube_ens_pf3.5_mf5_lam12.nc`; **`snr_vars.py` and `emergence.py`
still to run** (they need the cube).


## Low-frequency spread of the pre-1850 members vs LMR's own uncertainty (2026-11-03)

Context: lia_geometry (notes/lia_geometry.md) shows the LIA state is set by the climate
member (ens118, the largest 1850 state, matches the outlines); the user's view: the LIA
may be a "freak event" that few members reach.
- The members before 1850 = one central LMR Seasonal JJA series + white noise (see
  above). Spread across members of the n-yr means, 1500–1850 (median), vs the 20 LMR
  v2.1 MC runs (`climate_analysis/series/lmr_v2.1_annual_mcruns.csv`, annual, Alps):

  | window | LMR MC runs | 197 members (JJAS) | ratio |
  |---|---|---|---|
  | 11 yr | 0.145 K | 0.185 K | 0.8 |
  | 31 yr | 0.131 K | 0.109 K | 1.2 |
  | 101 yr | 0.122 K | 0.059 K | 2.1 |

- LMR's uncertainty is red (persists to century scales); the members' spread is white
  (falls as 1/√N). At the 50–150-yr scale that sets the LIA glacier size, the ensemble
  has about half of LMR's own uncertainty, and the MC-run means are a lower bound (no
  within-run posterior spread).
- ens118 is only −0.14 K below the member mean (31-yr mean centred 1835; members P1–P99
  −0.21..+0.25).
- **To ask Mira (with the 1850–1885 blend question):** sample the pre-1850 low-frequency
  part per member from the LMR posterior / MC runs, not only the central value + white
  noise. More, and bigger, freak LIAs without changing the central reconstruction.
- Testable here (not done): add per-member low-frequency anomalies (MC-run deviations or
  matched red noise) before 1850, ramped out 1850–1900, on the 18 lia_geometry test
  glaciers.

**Report for Mira / Gerard (2026-11-04):** doc "LMR ensemble variance and the Alpine LIA",
https://claude.ai/artifact/Xo5nVRoD9hqZsMQJMGeNSQ (private until shared). Script
`climate_analysis/lmr_variance_report.py` -> `series/lmr_variance_by_window.csv`,
`series/lmr_variance_blend.csv`, `figs/lmr_variance_{by_window,blend}.png`.
- New data: the LMR Seasonal GMT ensemble (800 members, seasonal, 800–2000), downloaded to
  `~/www_oggm/climate/lmr/LMR_Seasonal/GMT_ens.nc` from
  https://atmos.uw.edu/~zilumeng/LMR_Seasonal/data/index/GMT_ens.nc (Meng et al., doi
  10.1175/JCLI-D-25-0048.1).
- Across-member spread of n-yr means (1500–1849 unless noted), 11 / 31 / 51 / 101 yr:
  members (Alps JJAS) 0.184 / 0.110 / 0.087 / 0.065 K; LMR v2.1 MC runs (Alps annual)
  0.146 / 0.130 / 0.127 / 0.120; LMR Seasonal GMT ens. (global JJA) 0.026 / 0.016 / 0.013 /
  0.009; GCM NAT members 1901–2000 (Alps JJAS) 0.275 / 0.218 / 0.192 / 0.166 (100 yr).
  Ratio 101/11 yr: members 0.36, GMT ens. 0.36 (white noise 0.33), MC runs 0.82, GCM 0.60.
  **The LMR Seasonal posterior members are themselves white in time**: our members
  inherit that; the red (century-scale) uncertainty shows only across MC runs.
- Blend: across-member spread of 32-yr means (NAT) 0.10 K before 1850, 0.043 K in 1866,
  0.22 K after 1900 (GCM members). A linear blend of independent anomalies loses variance
  mid-way; √w / √(1−w) weights would keep it.
- Glacier numbers in the doc: round 7 HIST 2 of 192 ≥ 4248 km² (24 within 1σ); ens010 +
  20 MC anomalies 3 of 20 ≥ 4248, 5 of 20 ≥ 4031 (median 3797, range 3246–4731).
- **Correction (2026-11-04, after a doc comment):** the LMR v2 data page
  (https://atmos.uw.edu/%7Ehakim/lmr/LMRv2/index.html) states that the variance across the
  MC-run index does NOT represent the reconstruction error (it reflects only the prior
  draws and the random 75% proxy subsets; most of the error is in each run's ensemble).
  So the MC-run spread is a time-coherent *part* of the error, not "LMR's own
  uncertainty". LMR Seasonal (Meng et al., arXiv 2501.14130): online EnSRF, 800 members
  cycled seasonally by a coupled LIM (CCSM4 + MPI-ESM), no inflation / localization,
  diagonal R, proxies with residual lag-1 autocorrelation > 0.9 removed. Neither product
  provides an uncertainty for century means. Doc text and chart updated accordingly.
- **LMR Seasonal members (2026-11-04 ~13:30, user's request):** wget -r of the 800 tas
  members (2°, seasonal, 800–2000, 594 MB each, ~475 GB, ~8 h at 17 MB/s) into
  `~/www_oggm/climate/lmr/LMR_Seasonal/members_tas/` (log `wget.log` there; restart with
  the same command, `-c`). User deleted GMT_ens.nc (global, useless for us).
  `climate_analysis/lmr_seas_members_alps.py --loop` (nohup, log
  `series/lmr_seas_members_alps.log`) extracts each finished member at the 7 glacier-weighted
  2° points of `flat_lmr_seas.nc` -> `series/lmr_seas_members_alps_{seasonal,jja,ann}.csv`.
  `lmr_variance_report.py` now uses these Alpine members instead of the GMT ensemble.
- **LMR Seasonal posterior members over the Alps (116 of 800, 2026-11-04 14:35):** spread of
  n-yr JJA means 1 / 11 / 31 / 51 / 101 yr = 0.152 / 0.047 / 0.028 / 0.022 / 0.017 K, ratio
  101/11 = 0.35 (white). So LMR Seasonal's own posterior puts the Alpine summer century
  mean at ±0.017 K, 7× below the LMR v2.1 MC-run spread; our members (0.065 K) are already
  4× wider thanks to Mira's added noise. Doc chart + text updated (GMT replaced). Rerun
  `lmr_variance_report.py` when all 800 are in, and update the doc numbers.
- **Download stopped (user, 2026-11-04 ~16:30):** the single members add no information.
  319 complete members on disk (186 GB in `members_tas/`, plus a partial `tas_ens319.nc`),
  all 319 extracted to `series/lmr_seas_members_alps_*.csv`. With 319 members: 0.151 /
  0.046 / 0.028 / 0.022 / 0.016 K (1 / 11 / 31 / 51 / 101 yr), same as with 116; the doc
  keeps the 116-member numbers (identical to rounding).
- **Can the LMR Seasonal members inflate our spread? (2026-11-04, user question)** Not their
  time structure: member deviations from the posterior mean have lag-1 autocorrelation 0.03
  (white). What they give is the **error size per year, which shrinks with time**: posterior
  JJA spread (Alps, 319 members) per century 800s 0.32 K, 1000s 0.25, 1200s 0.23, 1400s
  0.20, 1500s 0.17, 1600–1900 0.145–0.15 K. LMR v2.1 MC-run deviations: lag-1 0.5, lag-10
  0.19, lag-30 0.06, but the run-to-run spread is mostly a **level offset per run**: std of
  the run-mean offset 0.10 K (1000–1849), 0.11 (1500–1849), 0.13 (1700–1849); offsets of
  1100–1200 and 1700–1800 correlate at 0.59 across runs.
  Proposed recipe (not built): member i += a slow offset δ_i(t) drawn per member, std
  ~0.11 K (the MC-run level spread), scaled in time by the LMR Seasonal posterior spread
  (×~2 in the 800s–1000s vs 1800s; matters for the 1000-start paper runs), + red noise of
  a few decades, ramped out 1850–1900, identical for HIST i and NAT i. At ~370 km² per
  0.1 K that spreads the members' LIA area by ±~400 km².

## How Mira's pre-1850 noise is built (2026-11-04, scratch check)

60 newnat NAT members, years 1500–1849, all 112 cells of the 1° grid; noise = member minus
the ensemble mean; compared with the HIST shared series 1900–2023 (== BE) minus a 31-yr
running mean.
- **Gaussian draws with BE's spatial covariance, white in time, one value per year for all 12
  months.** Median cross-cell r 0.79 (BE 0.81); EOF variance fractions 79 / 10.5 / 6% (BE
  80.5 / 10 / 6%); EOF1 / EOF2 patterns r 0.98 / 0.995; correlation of the two cross-cell
  correlation matrices 0.991. Lag-1 0.01, skew 0.00, excess kurtosis 0.2.
- **Not resampled BE years**: best-matching BE year per noise field r median 0.90.
- Amplitude: 0.60 K per cell vs BE high-pass 0.68 K, a uniform factor (per-cell r 0.98).
- The 197-member mean is her central series cell by cell (31-yr noise left 0.006 K): no
  need to rebuild it from LMR Seasonal.
- So the spatial structure can be reproduced exactly with our own seed (EOF / Cholesky
  draws of her noise covariance). Options discussed with the user: (A) add slow per-member
  offsets δ to her members, (B) our own generator = her central + our noise + δ. Chosen:
  B, see the next section.

## Our own LMR ensemble: `lmr_ens_v20261105` (2026-11-05)

User (2026-11-05): build the wider LMR ensemble ourselves; NAT is fine as it is; HIST is one
series from 1850 (the runs restart HIST from the 1850 state anyway). New structure: **LMR
ensemble (to 1849) / NAT ensemble (from 1850) / one HIST (from 1850)**, the LMR and NAT
members not paired. `data/build_lmr_ens.py` + `data/submit_lmr_ens.sh`, checks
`data/check_lmr_ens.py`; details in `data/unstacked/lmr_ens_v20261105/README.md`.
- Member = Mira's central (the mean of her 197) + noise with her noise covariance (our seed)
  + s × a slow offset (random combination of the 20 low-passed LMR v2.1 MC-run deviations).
  200 members, s = 0.0 / 1.0 / 1.5, the same noise and offset draws in each.
- Choices made without the user (to review): (i) the offset is uniform in space and all
  months; (ii) **a step at 1850** (no ramp into HIST / NAT), like the old jumps; (iii) no extra
  time scaling of the offset (LMR Seasonal's posterior spread grows before 1500; the MC-run
  spread does not: 0.08–0.14 K per century throughout); (iv) the precip classes use the
  s = 0 temperature, so the precip is the same for every s.
- Checks (`checks/summary.txt`): s = 0 reproduces Mira's noise (0.606 K per cell, cross-cell
  r 0.788 vs 0.790, EOFs 79.1 / 10.6 / 5.9% vs 79.2 / 10.4 / 5.9, lag-1 0); ensemble means
  differ by 0.007 K (31-yr std). Spread of n-yr JJAS means (1 / 11 / 31 / 101 yr): Mira 0.61
  / 0.18 / 0.11 / 0.06 K, s = 1 0.63 / 0.23 / 0.17 / 0.14, s = 1.5 0.65 / 0.28 / 0.22 / 0.19
  (MC runs 0.19 / 0.15 / 0.13 / 0.12). Precip CV and T–P coupling as before. NAT / HIST cut
  files bit-identical to the sources from 1850.
- Runs: round8/ (README there).
- Note for later: the LAPrec precip files are generated once and stored (~5 s per member);
  the user expected them to be generated on the fly. Not a problem for now.

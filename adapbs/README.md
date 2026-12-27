# ADAPBS recalibration test: Great Aletsch (lmr_2025 project)

Instructions for testing the adaptive particle batch smoother (ADAPBS)
branch of OGGM. The task: calibrate melt_f, prcp_fac and temp_bias of one
glacier together, in a transient run from 1500 to today. The run must
match three targets: the Hugonnet mass balance, the RGI area and the
inversion volume.

Everything needed is online:
- this file and the forward-model script live under
  `https://cluster.klima.uni-bremen.de/~fmaussion/runs/lmr_2025/adapbs/`;
- the glacier directories are listed under Data below.

No cluster access is needed.

## Why: one target, one parameter -> equifinality in the dynamic melt_f calibration

Project: an attribution study of Alpine glacier change since the Little Ice
Age (LIA), with OGGM forced by a reconstruction-based climate ensemble.

Calibration chain, per glacier:
1. OGGM's static informed three-step calibration (melt_f, prcp_fac,
   temp_bias) on Hugonnet 2000–2020, with a fixed geometry.
2. `run_dynamic_melt_f_calibration` with `dynamic_melt_f_run`:
   - only melt_f changes;
   - every iteration runs from the RGI-date flowlines in 1500 to 2025;
   - the target is Hugonnet 2000–2020 within 0.2 × its error;
   - no dynamic spinup and no area or volume target.

**The problem is equifinality, not a bug.**
- The target is the total mass change, Δmass(2000→2020) / RGI area (the
  same normalisation as Hugonnet). That is correct.
- But with one target and one free parameter, several glacier states fit:
  - one the right size that loses too much;
  - one too small that loses the right total mass.
- The calibration often lands on the second.
- OGGM's standard remedy is the dynamic spinup, which adds an area match
  at the RGI date. This project uses the plain `dynamic_melt_f_run`
  without it, because its runs start in 1500, not in a short spinup
  before the RGI date.
- Hence the extra targets below.

- **Great Aletsch:** melt_f goes 6.87 -> 14.15 (reported as a "full
  success").
  - At the RGI date the model glacier is 57 km² instead of 82.2, and
    4.0 km³ instead of the 13.2 km³ of the inversion.
  - Its 2000–2020 total mass loss matches Hugonnet. Spread over its
    smaller modelled area, that is ~1.9 m w.e./yr instead of 1.2.
- **Across the 3892 Alpine glaciers:**
  - the change of melt_f by the dynamic calibration anti-correlates with
    the RGI-date area ratio (Spearman −0.71);
  - glaciers that got melt_f +2 or more (26% of the area) end at 0.5–0.65×
    their RGI area and 0.25–0.34× their inversion volume;
  - glaciers whose melt_f was lowered end 1.5–1.9× too large.
- **Consequence:** this RGI-date misfit carries back in time. It explains
  about half (area-weighted R² 0.47) of the per-glacier mismatch with
  mapped LIA outlines (Reinthaler & Paul 2024). For a paper that will show
  glacier photographs, an Aletsch that is 30% too small today is not
  acceptable.

## Goal

Calibrate **melt_f, prcp_fac and temp_bias** per glacier with ADAPBS:
- small deviations around their priors, centred on the static calibration
  in the gdir;
- the forward model is the same 1500 -> 2025 transient run;
- three targets:

| target | where | Aletsch value |
|---|---|---|
| mass balance 2000–2020 (kg m⁻² yr⁻¹) | `gdir.observations['ref_mb']` (Hugonnet 2021) | −1210.7 ± 131.5 |
| area at the RGI date (km²) | `gdir.rgi_area_km2` | 82.21 |
| volume at the RGI date (km³) | `gdir.observations['ref_volume_m3']` (consensus-calibrated inversion, `year: 2004`) | 13.21 |

Time convention: RGI date 2003. The model state at time 2004 (= start of
2004 = end of 2003) is what `ref_volume_m3` refers to; use the same time
for the area.

## Data

- **OGGM:** master `5e9f1332` (= current master on 2026-10-30), no patch.
  The gdirs are incremental (#1951): the L3 is a *delta* on an OGGM L2, and
  `init_glacier_directories` fetches the parents named in
  `L3.manifest.json` itself. If the ADAPBS branch is older than #1951, it
  cannot read these gdirs.
- **Gdirs:** experiment `sw_pf3.5_mf5_lam12`:
  - elevation bands, trapezoid λ = 12, consensus inversion volume, border
    240;
  - static calibration with prcp_fac preset 3.5 (bounded ±20% by the
    informed three-step) and melt_f prior 5.

  ```
  prepro_base_url = 'https://cluster.klima.uni-bremen.de/~fmaussion/runs/lmr_2025/lmr_gdirs_v7_202610/exps/sw_pf3.5_mf5_lam12/'
  from_prepro_level=3, prepro_rgi_version='62', prepro_border=240
  ```

  - Parent L2: `https://cluster.klima.uni-bremen.de/~oggm/gdirs/oggm_v1.7a/tests_incr/default_dx/elev_bands_lambda12/`
  - Summary: `.../sw_pf3.5_mf5_lam12/RGI62/b_240/L3/summary/glacier_statistics_11.csv`
    (static melt_f / prcp_fac / temp_bias, inversion volume for all
    glaciers).
- **PARAMS** (`params.cfg` of the experiment), to set before init:
  `map_proj='utm'`, `prcp_fac=3.5`, `prcp_fac_min=0.1`, `prcp_fac_max=10`,
  `melt_f=5`, `trapezoid_lambdas=12`, `border=240`. For the runs:
  `store_diagnostic_variables` must include `'mass'`,
  `min_ice_thick_for_area=2`, `min_ice_thick_for_length=2`.
- **Climate:** already in the gdir (`climate_historical.nc`, monthly, years
  1–2024).
  - HIST ensemble member 010: LMR-based temperature and precip before 1850,
    then a temperature series blended into Berkeley Earth over 1850–1900,
    with member 148's precip from 1850.
  - Use it as is: `climate_filename='climate_historical'`, no suffix.
- **Static calibration of Aletsch** (`settings.yml`): melt_f 6.869,
  prcp_fac 2.800 (at the −20% bound of the 3.5 preset), temp_bias −0.085.

## Forward model

`aletsch_forward.py` (same folder): `setup()` downloads the gdir, and
`forward(gdir, melt_f, prcp_fac, temp_bias)` returns the three quantities,
plus the 1850 state. It sets the three parameters in `gdir.settings`, as
`define_new_melt_f_in_gdir` does for melt_f. The core:

```python
gdir.settings['melt_f'] = melt_f
gdir.settings['prcp_fac'] = prcp_fac
gdir.settings['temp_bias'] = temp_bias
tasks.run_from_climate_data(gdir, ys=1500, climate_filename='climate_historical',
                            output_filesuffix='_fwd')
ds = utils.compile_run_output(gdir, input_filesuffix='_fwd', path=False).isel(rgi_id=0)
dmdtda = (ds.mass_kg.sel(time=2020) - ds.mass_kg.sel(time=2000)) / gdir.rgi_area_m2 / 20
area_rgi_date = ds.area_m2.sel(time=2004) * 1e-6
vol_rgi_date = ds.volume_m3.sel(time=2004) * 1e-9
```

**Run the reference checks first:** `python aletsch_forward.py` (no
arguments) runs the static and the round5 calibration and should print:

```
RGI60-11.01450: targets dmdtda -1210.7 +- 131.5, area 82.2 km2, volume 13.21 km3 (state year 2004)
static calibration in the gdir: melt_f 6.869, prcp_fac 2.800, temp_bias -0.085
mf   6.87 pf 2.80 tb -0.09 | dmdtda   -1658 (per model area   -1627) | A   84.9 km2  V  13.40 km3 | 1850: A   93.4  V  16.84  <- static calibration
mf  14.15 pf 2.80 tb -0.09 | dmdtda   -1224 (per model area   -1888) | A   56.8 km2  V   4.00 km3 | 1850: A   68.0  V   8.24  <- round5 dyn melt_f (reference)
```

(Tested on 2026-10-30 with OGGM master 5e9f1332 in a clean environment,
from the URLs only. The second line reproduces the cluster run exactly.)

**This is the whole problem in two lines:**
- With the static parameters, Aletsch's RGI-date state is nearly right:
  84.9 km² / 13.4 km³ against 82.2 / 13.2. But it loses too much mass in
  2000–2020: −1658 against −1211 ± 132.
- The dynamic calibration fixed the mass loss by shrinking the glacier
  (melt_f ×2).
- The solution ADAPBS has to find: less 2000–2020 loss at about the same
  geometry, e.g. more accumulation (prcp_fac) together with a
  compensating temp_bias or melt_f.
- For the LIA: the static run has 93 km² / 16.8 km³ in 1850. The mapped
  LIA outline is 105.6 km² / 19.2 km³, but it contains 11 RGI glaciers
  (Aletsch is 82 of their 91 km² today).

`python aletsch_forward.py <melt_f> <prcp_fac> <temp_bias>` runs one
parameter set. One 1500 -> 2025 run of Aletsch takes ~5 s (the whole check, download included, ~20 s).

## Suggestions for the ADAPBS set-up (choices, not decisions)

- **Priors:** use the branch's priors, centred on the gdir's static values.
  The user's principle: the transient calibration is a *small* correction
  around the static calibration, not a free search; melt_f 6.9 -> 14 is
  exactly what to avoid.
  - prcp_fac sits at its informed bound for many glaciers (Aletsch 2.8 =
    3.5 × 0.8). Decide whether the prior is centred on the bound or on the
    3.5 preset.
- **Observation errors:**
  - mass balance: the Hugonnet error (131.5), not the 0.2 × err tolerance
    of the OGGM calibration;
  - area: a few % (RGI outline uncertainty; ~5% is a reasonable start);
  - volume: the consensus estimate is uncertain to ~±30% per glacier.
    Volume is the weakest target, but it is what stops the "thin glacier"
    solutions.
- **Failed runs:** a glacier that exceeds its domain (border 240) or
  crashes gets zero likelihood. Expect this for low melt_f / high prcp_fac
  particles, around the model's 14th- and 17th-century maxima.
- **Parallel particles:** `gdir.settings` is written to the gdir's
  `settings.yml`. Particles running in parallel on one gdir would overwrite
  each other. Use one gdir copy per worker, or a `settings_filesuffix` per
  particle (both `run_from_climate_data` and the settings support one).
- **Diagnostics to report:**
  - posterior of the three parameters;
  - the fit to the three targets;
  - the 1850 state (`area_1850_km2`, `vol_1850_km3` from `forward`);
  - the area / length time series 1850–2025 (Aletsch is a LIA photo
    glacier; Leclercq length records exist for it in OGGM's sample data).

## More test glaciers (after Aletsch)

RGI-date state of the current calibration (round5 run from 1500), against
the targets:

| glacier | RGI id | area RGI / model (km²) | volume inv. / model (km³) | melt_f static -> dyn | Hugonnet |
|---|---|---|---|---|---|
| Great Aletsch | RGI60-11.01450 | 82.2 / 56.8 | 13.21 / 4.00 | 6.87 -> 14.15 | −1211 |
| Gorner | RGI60-11.02822 | 56.5 / 66.1 | 6.42 / 8.44 | 5.84 -> 4.44 | −848 |
| Gepatsch | RGI60-11.00746 | 16.6 / 5.9 | 1.64 / 0.25 | 5.00 -> 10.83 | −708 |
| Rhône | RGI60-11.01238 | 15.8 / 10.5 | 1.84 / 0.59 | 5.84 -> 9.19 | −1103 |
| Findelen | RGI60-11.02773 | 14.3 / 5.3 | 1.25 / 0.17 | 5.27 -> 11.14 | −611 |
| Plaine Morte | RGI60-11.02072 | 7.7 / 4.3 | 1.07 / 0.18 | 4.03 -> 4.91 | −1291 |
| Hintereis | RGI60-11.00897 | 8.0 / 8.7 | 0.62 / 0.67 | 5.00 -> 5.00 | −1100 |

- Gorner is the opposite case: too large, with melt_f lowered.
- Plaine Morte is a flat plateau glacier with an ELA above most of it. It
  may have no solution near the priors.
- Hintereis is already about right; it is a control (WGMS mass balance
  and Leclercq length available).
- Run any of them with `RGI_ID=<id> python aletsch_forward.py`.

If it works on these, the next step is all 3892 glaciers of RGI 11-01 on
the cluster: same gdirs, 40 chunks of 100. Report the per-glacier
posterior means so they can be written back into the gdirs.

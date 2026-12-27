# lmr_gdirs_v6_202610

Region 11 L3 gdirs (border 160, elev bands from L1, λ8, consensus,
prcp_fac 2.5, melt_f prior 5 = v5's `lam8_jjas` parameters), forced by the
**BE (1750–2024) + inflated LMR v2.1 (1–1749)** temperature of
`climate_analysis/build_be_lmr_forcing.py`. Gdirs only: the runs from them
(dynamic melt_f calibration, historical run) and their plots are in
[../round4a](../round4a/README.md).

## Experiments

One per forcing variant (`data/unstacked/<forcing>`). They differ only
before 1750, by a constant shift of the LMR part:

| exp | forcing | LMR shift |
|---|---|---|
| `lam8_be_lmr21` | `be_lmr21_v20261009` | none (31-yr step −0.37 K at 1750) |
| `lam8_be_lmr21_off1750-2000` | `be_lmr21_off1750-2000_v20261009` | −0.14 K |
| `lam8_be_lmr21_off1750-1779` | `be_lmr21_off1750-1779_v20261009` | −0.38 K (no step) |

Precipitation in all three: the oldBE ens183 member (symlink). The forcing
from 1750 on is identical, so the temp bias files and the static
calibration (2000–2020) should be identical across the three.

## Stages (`submit.sh`, one afterok chain per experiment)

1. **tb**: temp bias run (temp_melt) -> `exps/<exp>/temp_bias/temp_bias.csv`
2. **build**: informed_threestep with that file -> `exps/<exp>/RGI62/b_160/L3`,
   in three jobs: 1->2 (whole region), 2->3a (4 chunks), 3a->3 (whole region).
   This OGGM refuses chunks for any stage that ends a full level (it would
   write partial region summaries), so v5's chunked 1->3a is split.

```
./submit.sh exps/<exp> --test     # smoke test, 4 glaciers, into test_run/
./submit.sh exps/<exp>            # temp bias run, then the build
ONLY=build ./submit.sh exps/<exp> # one stage (tb or build)
```

## Differences from v5

- OGGM: `fmaussion/oggm@80039cc` (branch dynbugpotential = upstream master
  09209f0 + fixes of the dynamic melt_f calibration), **no patch**:
  - the max step uses the farther melt_f bound (12/40 = 0.3 from melt_f 5;
    round4 emulated this with `melt_f_max_step_length_minimum=0.3`, here it
    is back to the default 0.1),
  - the second guess goes in the right direction,
  - bisection instead of repeating a guess when the response is not
    monotonic,
  - the stop reason is stored (`run_dynamic_melt_f_calibration_stop_reason`
    column of `dyn_calib_reg11.csv`).
  - Upstream already accepts a preset prcp_fac with informed_threestep.
- Forcing via the non-ensemble path of `lmr_forcing.process_mira_data`
  (`server=<data/unstacked/<forcing>>`, files `tp_monthly.nc`,
  `p_monthly.nc`, `elev.nc`).
- The runs from these gdirs are in `round4a/`, on the same OGGM (round4 is
  tied to the v5 gdirs and their patched OGGM).

# lmr_gdirs_v7_202610

Region 11 L3 gdirs (border 160, elev bands) for the v7 sensitivity study,
forced by Mira's HIST **ens010** (`lmr_seas_fullsplit_oldBE_BE_on_all`
temperature, oldBE precipitation and elevation of the same member). Gdirs
only: the dynamic melt_f calibration of each config is in
[../round5](../round5/README.md).

## Experiments (one at a time around the default)

| exp | prcp_fac | melt_f prior | λ | inversion | base L2 |
|---|---|---|---|---|---|
| `default` | 2.5 | 5 | 8 | consensus | `elev_bands_lambda8` |
| `pf1.5` / `pf3.5` | 1.5 / 3.5 | 5 | 8 | consensus | `elev_bands_lambda8` |
| `mf7` / `mf9` | 2.5 | 7 / 9 | 8 | consensus | `elev_bands_lambda8` |
| `ib` | 2.5 | 5 | 8 | IceBoost | `elev_bands_lambda8` |
| `lam12` | 2.5 | 5 | 12 | consensus | `elev_bands_lambda12` (being built) |

Each one has its own temp bias run (never share them between configs).

## What is new against v6

- OGGM master `5e9f1332` (OGGM/oggm, no patch, python ≥ 3.12, container
  `oggm_v163.sif`).
- **Incremental gdirs.** The base L2 trees are OGGM's delta trees,
  `https://cluster.klima.uni-bremen.de/~oggm/gdirs/oggm_v1.7a/tests_incr/default_dx/elev_bands_lambda{8,12}/`.
  Our L3 tars hold only what L3 added or changed (climate, calibration,
  inversion, model flowlines; ~240 KB per glacier). Their `L3.manifest.json`
  names the parent L2 by url and id, and the L2 names the `default_dx` L1.
  OGGM layers them when the gdirs are read
  (`init_glacier_directories(from_prepro_level=3, prepro_base_url=...)`).
  The compute nodes read `~oggm` from the read-only download cache
  (`/home/data/download` links to `/home/www/oggm`), so nothing is
  downloaded.
- **trapezoid_lambdas is not stored in the gdirs**: params.cfg must set it,
  and it must match the base L2 (λ only changes the downstream line at L2).
- We start at L2: tb = 2 -> 3 (region), build = 2 -> 3a (4 chunks) +
  3a -> 3 (region). The L3a scratch is deleted after 3a -> 3
  (`KEEP_L3A=true` keeps it).
- Forcing via the ensemble path of `lmr_forcing.process_mira_data`
  (`server` = oldBE for P + elev, `temp_server` = BE_on_all, `ens_member`
  10). P is on a 0.25° grid and T on 1°, so each uses its own nearest cell.

## Usage

```
./submit.sh exps/<exp> --test     # smoke test, 4 glaciers, into test_run/
./submit.sh exps/<exp>            # temp bias run, then the build
ONLY=build ./submit.sh exps/<exp> # one stage (tb or build)
```

## Checks (smoke test, 2026-10-24)

- 4/4 gdirs; HEF (11.00897) climate == ens010 temperature exactly, and
  precip == the p_monthly_ens010 cell 10.75°E 46.75°N exactly.
- HEF static calibration: prcp_fac 3.0 (the +20% bound), melt_f 3.11,
  temp_bias +0.18.

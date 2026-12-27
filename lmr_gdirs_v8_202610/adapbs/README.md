# AdaPBS-calibrated gdirs (L4 delta on v8)

The transient AdaPBS calibration of melt_f, prcp_fac and temp_bias, as an
OGGM incremental level `L4` on top of the L3 of a v8 experiment (LAPrec
precipitation, static calibration). Layered on L1–L3 (OGGM does it when
reading) it gives a full gdir, ready for the NAT / HIST runs with nothing to
put back at run time. Same mechanism as `../../lmr_gdirs_v7_202610/states/`.

## Workflow

1. **Calibration** (expensive): `adapbs/run_batch_slurm.sh` on the v8 L3,
   one AdaPBS calibration per glacier (100 particles, ≤ 6 iterations; each
   particle a run 1500 -> 2025; targets Hugonnet 2000–2020 at 0.2 × its
   error, RGI area at 5% + half a terminus grid point, inversion volume at
   30%). Output `adapbs/out_<tag>/<RGI>_<tag>.nc`.
2. **This build** (cheap): `submit_adapbs.sh <v8 exp> <tag> <name>` reads
   those files, writes the selected set into each gdir and tars the delta.
   Choosing differently later (e.g. a reweighting) means rerunning step 2
   only.

## `pf3.5_mf5_lam12_adapbs/`

Parent: `exps/pf3.5_mf5_lam12` L3 (b_240). Calibration: `adapbs/out_region_v8_pf35/`
(array 589480, submitted 2026-11-01; `adapbs/region_ids_v8.txt`, the 3817 valid
11-01 glaciers, 99.7% of the area). Build: job 589563 (afterok 589480).
OGGM `fmaussion/oggm@50c97b88` for both (master 5e9f1332 + speed-ups
#2024/#2025 + adapbs; the same model output as 5e9f1332).

The delta of each glacier holds:

| file | what |
|---|---|
| `settings.yml` | `melt_f`, `prcp_fac`, `temp_bias` = the top-weighted particle (one consistent set, not the marginal medians), plus `adapbs_*`: status, run tag, particle index, weight, Neff, number of runs, the particle's misfits `adapbs_z_{dmdtda,area,volume}` (in units of the calibration sigma), the static values it replaced |
| `adapbs_particles.nc` | the whole calibration: every particle, its weight, predictions and annual area / volume / length (float32, 1800–2025) |
| `L4.manifest.json` | |

`adapbs_status`: `top_particle`, or `fallback_static: ...` (no calibration
file, or no valid weighted particle; static parameters kept). The 75 glaciers
that failed at L3 have no gdir. Per-chunk tables: `<name>/summary/
adapbs_params_chunk###.csv`.

### Reading

```python
gdirs = workflow.init_glacier_directories(
    rgi_ids, from_prepro_level=4, prepro_border=240,
    prepro_base_url='https://cluster.klima.uni-bremen.de/~fmaussion/runs/'
                    'lmr_2025/lmr_gdirs_v8_202610/adapbs/pf3.5_mf5_lam12_adapbs/')
# the AdaPBS parameters are in settings.yml: run as usual
tasks.run_from_climate_data(gdir, ys=1500, climate_filename='climate_historical', ...)
```

Another particle k: `gdir.create_new_settings('_p{k}', data={...},
parent_filesuffix='')` and `settings_filesuffix='_p{k}'`, as the calibration
does.

### Checks (smoke test, 2026-11-01)

`submit_adapbs.sh ... --test` (job 589562): chunk 8, HEF, Silvretta,
Claridenfirn and Plattalva, from the WGMS calibrations (`out_wgms_v8_pf35`).
`check_adapbs.py` reads the L4 back (layers L1–L4), checks that settings.yml
holds the top particle, and reruns 1500 -> 2025 with the gdir's own settings:
identical to the stored particle run (max rel diff 0.0 for volume, area,
length) for all four.

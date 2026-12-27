# 1850 glacier states (L4 delta gdirs)

For the NAT permutation experiment (CLAUDE.md, 2026-10-26): the glaciers of
member *i* in 1850 are restarted with each of the 197 NAT climates *j*, so
that each state gets its own natural (counterfactual) ensemble.

This folder holds the restart points, as an OGGM incremental level `L4` on
top of the L3 of a v7 experiment. Layered on L1–L3 (OGGM does it when
reading) it gives a full gdir.

## `sw_pf3.5_mf5_lam12_1850/`

Parent: `exps/sw_pf3.5_mf5_lam12` L3 (b_240), the configuration of the
round5 ensemble. OGGM master `5e9f1332` (the v7 one).

Members (decided 2026-10-26): the min / P25 / median / P75 / max of the
1850 regional volume across the 197 NAT runs of `ens_pf3.5_mf5_lam12`
(ens123, 023, 117, 054, 178), plus ens010 (the calibration member) and
ens041 (one of the 3 members whose LIA maximum is in the 19th century).

The delta of each glacier holds:

| file | what |
|---|---|
| `settings.yml` | `melt_f` = the round5 dynamic calibration (`round5/output/sw_pf3.5_mf5_lam12_ys1500/dyn_calib_reg11.csv`); only where it differs from the static one |
| `climate_historical_hist_ens###.nc` | the member's HIST climate, as in the round5 ensemble: own T and P before 1850, then the shared T strand and ens148's P |
| `model_flowlines_ens###_1850.npz` | the glacier at the start of 1850, after a run from 1000 with that climate (HIST == NAT before 1850, so it is also the NAT state) |
| `log.txt` | |

~1.2 MB per glacier, most of it the 7 climate files. Glaciers whose run to
1850 fails get no state file for that member. The runs to 1850 are compiled
outside the gdirs, in `check/state1850_ens###_reg11_chunk###.nc`.

### Reading and restarting

```python
gdirs = workflow.init_glacier_directories(
    rgi_ids, from_prepro_level=4, prepro_border=240,
    prepro_base_url='https://cluster.klima.uni-bremen.de/~fmaussion/runs/'
                    'lmr_2025/lmr_gdirs_v7_202610/states/sw_pf3.5_mf5_lam12_1850/')
# NAT climate j (own P), as round5/run_ens.py
workflow.execute_entity_task(lmr_forcing.process_mira_data, gdirs, ens_member=j,
                             server=<oldBE url>, temp_var='tp_nat_monthly',
                             temp_server=<newnat url>, output_filesuffix=f'_nat_ens{j:03d}')
workflow.execute_entity_task(tasks.run_from_climate_data, gdirs, ys=1850,
                             climate_input_filesuffix=f'_nat_ens{j:03d}',
                             model_flowlines_filesuffix=f'_ens{i:03d}_1850',
                             output_filesuffix=...)
```

The dyn melt_f is in `settings.yml`: nothing to put back at run time.

### Checks (smoke test, 4 glaciers of chunk 8 incl. HEF, 2026-10-26)

`check_states.py` reads the L4 back and compares with the round5 ensemble
(`round5/output_ens/ens_pf3.5_mf5_lam12/`), for all 7 members:
- the run to 1850 == the ensemble, 1000–1850 (exactly);
- restart + the member's own NAT climate == the ensemble NAT run, and
  restart + the stored HIST climate == the ensemble HIST run, to < 7.5e-6
  relative. Not bit-for-bit, cause unknown. It is not the adaptive time
  step: a restart from a stored yearly geometry (L5, below) is exact to
  float32 (5e-8).

### Full build (job 587946, 2026-10-26)

40/40 chunks COMPLETED (10–26 min each, chunk 11 the slowest), 4.8 GB.
`summarize_states.py`: states for 3787–3788 of the 3892 11-01 glaciers per
member (the others fail before 1850, as in the ensemble). The 1850 volume
== the round5 ensemble exactly (max |diff| 0), on the common subset (km³):

| ens123 | ens023 | ens117 | ens054 | ens178 | ens010 | ens041 |
|---|---|---|---|---|---|---|
| 181.7 | 207.0 | 216.8 | 226.2 | 257.7 | 226.8 | 236.2 |

## L5: HIST runs from the states, yearly geometry kept (for committed loss)

`build_hist.py` (`submit_hist.sh`): each member's HIST run from its 1850
state (L4 climate, melt_f and flowlines; exactly as the permutation runs
will start) to the end of the forcing (2025), with
`store_model_geometry=True`. The L5 delta holds
`model_geometry_hist_ens###.nc` per member (~100–200 kB). Diagnostics in
`runs/hist_ens###_reg11_chunk###.nc`. A committed-loss run starts in any
year Y:

```python
gdirs = workflow.init_glacier_directories(ids, from_prepro_level=5, prepro_border=240,
                                          prepro_base_url=<this tree's url>)
workflow.execute_entity_task(tasks.run_from_climate_data, gdirs,
                             init_model_filesuffix='_hist_ens041',
                             init_model_yr=Y, ys=Y, ...)
```

Smoke test (`check_hist.py`, the 4 test glaciers, all 7 members): L5 run ==
ensemble HIST to < 3.4e-6; FileModel volume of the stored geometry == the
run's to 5e-8; a restart from the 2000 geometry with the HIST climate ==
the run to 5.6e-8.

### Full L5 build (job 587988, 2026-10-26)

40/40 chunks COMPLETED (≤ 6 min each), 1.7 GB (L4: 4.5 GB). Runs for
3787–3788 glaciers per member. Regional volume (common subset, km³):

| member | 1850 | 1900 | 1950 | 2000 | 2020 |
|---|---|---|---|---|---|
| ens123 | 181.7 | 190.8 | 152.5 | 130.1 | 83.1 |
| ens023 | 207.0 | 189.9 | 149.6 | 128.2 | 82.4 |
| ens117 | 216.8 | 194.7 | 152.5 | 129.8 | 82.9 |
| ens054 | 226.2 | 194.2 | 151.2 | 128.6 | 82.3 |
| ens178 | 257.7 | 200.0 | 154.2 | 130.4 | 83.2 |
| ens010 | 226.8 | 196.7 | 153.8 | 130.4 | 83.2 |
| ens041 | 236.2 | 199.5 | 154.7 | 130.7 | 83.2 |

**Restart vs the continuous ensemble run:** ~40–50 of ~3788 glaciers per
member differ by > 1e-4 relative at some point, mostly tiny or vanishing
ones. The largest regional difference is 0.0085 km³ (0.004%). One small
glacier diverges for real (ens054 RGI60-11.01252: 0.021 vs 0.012 km³ in
1959). The 1850 state is stored in full float64 (section, surface_h, ...),
so this is most likely round-off when the flowlines are rebuilt, amplified
by the dynamics (not verified). **For the conditional attribution, use these
L5 HIST runs, not the ensemble HIST**: they start from the same restart as
the permutation runs.

## Usage

```
./submit_states.sh <v7 exp> <round5 calibration run> <name> [--test]
./submit_states.sh sw_pf3.5_mf5_lam12 sw_pf3.5_mf5_lam12_ys1500 sw_pf3.5_mf5_lam12_1850
./submit_hist.sh sw_pf3.5_mf5_lam12 sw_pf3.5_mf5_lam12_1850      # L5, after L4
```

`--test`: chunk 8, 4 glaciers, into `test_run/<name>/`, then
`check_states.py`. `MEMBERS="..."` changes the members, `TASKS=ids` reruns
chunks. One array task per chunk of 100 (chunks line up with the tar
bundles, so the tasks never write the same file).

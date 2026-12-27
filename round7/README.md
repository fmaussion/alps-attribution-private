# round7: ensemble runs from the AdaPBS gdirs (v8, LAPrec)

The round 5 ensemble redone on the new calibration: all HIST and NAT members
from the AdaPBS L4 gdirs on v8
(`lmr_gdirs_v8_202610/adapbs/pf3.5_mf5_lam12_adapbs/`), whose settings.yml
holds the transient calibration (melt_f, prcp_fac, temp_bias, calibrated on
HIST ens010 with LAPrec precipitation). One calibration for all members;
nothing is put back at run time.

Scripts: copies of round5's, adapted (`common.sh`, `submit_ens.sh`,
`run_ens_slurm.sh`, `run_ens.py`; `merge_ens.py`, `merge_chunks.py`,
`preprocess_ens.py` unchanged but for the gdir statistics path). OGGM
`fmaussion/oggm@50c97b88` (the calibration's).

## Forcing

`data/unstacked/lmr_BE_on_all_laprec_v20261031/` (members in
`members_{hist,nat}.txt`: 192 HIST = strands with a NAT member, 197 NAT):

| | temperature | precipitation |
|---|---|---|
| HIST | Mira's BE_on_all strand (own LMR < 1850, shared after) | `ensemble/p_monthly_ens###.nc` (`data/build_laprec_precip.py`): resampled LAPrec years from the member's own temperature < 1850, the shared resampled series 1850–1899, LAPrec 1900–2023, ERA5 mapped 2024–2025 |
| NAT | `lmr_seas_fullsplit_oldBE_newnat` | `nat/ensemble/p_monthly_ens###.nc` (`data/build_laprec_nat.py`): resampled LAPrec years from its own NAT temperature |

Built 2026-11-01 (jobs 589750 / 589751, ~5 s per member, 268 MB per file,
~104 GB in total). Checked on 17 members: NAT == HIST before 1850 and every
HIST == ens010 from 1850, bit for bit.

## Runs

`./submit_ens.sh <name> [--test]`: 20 members x 40 chunks per task, runs from
**1500** (the calibration's start year; round 5 ran from 1000), output
`output_ens/<name>/lmr_mira_{hist,nat}_ens###_reg11.nc`. Merge on the login
node (the command is printed by submit_ens.sh), then
`python preprocess_ens.py <name>` -> `filtered_ens/<name>/`.

### `ens_v8_adapbs` (submitted 2026-11-01)

Smoke test (chunk 8, hist + nat ens010, job 589752): HIST ens010 == the
stored AdaPBS run of each glacier's selected particle (100 glaciers, max rel
diff 1e-7 = float32), NAT == HIST before 1850 exactly, NAT ends 2006 (its GCM
run). Full run: array 589753 (800 tasks, afterok on the forcing builds).

### `ens_v8_adapbs_a5v10` (queued 2026-11-01)

Same set-up on the second AdaPBS round's L4 tree
(`pf3.5_mf5_lam12_adapbs_a5v10`: area 5%, volume 10%, area target on
area_min_h): `ADAPBS_TREE=pf3.5_mf5_lam12_adapbs_a5v10 AFTER=<build job>
./submit_ens.sh ens_v8_adapbs_a5v10` -> array 590459 (after the build
590458), merge + preprocess 590460 (`merge_slurm.sh`, also queued for
`ens_v8_adapbs` as 590381).

## Conditional attribution: states + permutation runs (2026-11-02)

The attribution is always conditional (user, 2026-11-02): each 1850 state restarted with
every NAT climate.
- States: `lmr_gdirs_v8_202610/states/` (`build_states.py`, `submit_states.sh`): an L5 on
  the AdaPBS round 2 L4, with per state member the HIST climate (LAPrec), the 1850 glaciers
  (run from 1500) and the HIST run from them with yearly geometry. 5 states = the 1850 NAT
  volume quantiles of `ens_v8_adapbs_a5v10`: ens023 / 007 / 083 / 169 / 118.
- Permutation runs: `perm/` (copies of round6's, `run_perm.py`, `submit_perm.sh`,
  `collect_hist.py`, `preprocess_perm.py`): 5 states x 197 NAT (newnat T, LAPrec-resampled
  NAT P) = 985 runs, then merge + HIST strands + regional CSVs in one afterok job.
- Smoke tests (chunk 8, 4 glaciers): the state runs to 1850 and the HIST from the states
  == the round 7 ensemble (0.0); the twin runs (state i + NAT i) == the ensemble NAT (0.0).
- Full chain (2026-11-02): states 591621 -> perm 591622 -> post 591623 ->
  `perm/output/perm_a5v10/`, `perm/filtered/perm_a5v10/`. Then
  `attribution/attr_fraction.py` (PERM=perm_a5v10 by default).

"""alps_attr.attribution must reproduce the numbers of round 7.

The inputs are the merged regional series of round 7 (ensemble ``ens_v8_adapbs_a5v10``,
permutation runs ``perm_a5v10``); the expected values are the tables that the round 7
scripts wrote (``round7/attribution/figs/*.csv``). The tests are skipped where those
files do not exist (set ROUND7 to their folder once round 7 is archived).

    .cluster_env/run.sh python -m pytest alps_attr -q
"""
import os

import numpy as np
import pandas as pd
import pytest

from alps_attr import attribution as at

ROOT = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
R7 = os.environ.get('ROUND7', f'{ROOT}/round7')
ENS = f'{R7}/filtered_ens/ens_v8_adapbs_a5v10'
PERM = f'{R7}/perm/filtered/perm_a5v10'
FIGS = f'{R7}/attribution/figs'
pytestmark = pytest.mark.skipif(not os.path.exists(f'{PERM}/volume_km3_perm_reg11.csv'),
                                reason='round 7 outputs not found')

STATES = ['ens023', 'ens007', 'ens083', 'ens169', 'ens118']    # standing rule (CLAUDE.md)
REF_YEAR, ANCHOR_YEAR = 2025, 2015
# Reinthaler & Paul (2025), LIA -> 2015, on the modelled glaciers: the volume change
# minus the ice of the outlines that are not modelled (CLAUDE.md, standing rules).
DV_REF, DV_ERR = 180. - 9.9, 39.


@pytest.fixture(scope='module')
def volume():
    perm = at.read_table(f'{PERM}/volume_km3_perm_reg11.csv')
    out = {}
    for s in STATES:
        hist, nat = at.state_runs(perm, s[3:])
        out[s] = hist.reindex(range(at.Y0, REF_YEAR + 1)), at.hold_after_end(nat, REF_YEAR)
    return out


def test_states_are_the_1850_volume_quantiles():
    v1850 = at.read_table(f'{ENS}/volume_km3_nat_ens_reg11.csv').loc[at.Y0]
    assert at.pick_states(v1850) == STATES


def test_share_per_state(volume):
    exp = pd.read_csv(f'{FIGS}/attr_fraction_ens_v8_adapbs_a5v10_ref2025.csv',
                      index_col=['state', 'year'])
    for s in STATES:
        hist, nat = volume[s]
        a, l = at.losses(hist, nat)
        q = at.share(hist, nat)
        for y in (2000, 2015, 2025):
            e = exp.loc[(s, y)]
            got = [hist.loc[at.Y0], hist.loc[y], l.loc[y], a.loc[y].median(),
                   q.loc[y, at.QLO], q.loc[y, 0.5], q.loc[y, at.QHI]]
            want = [e.V1850, e.V_hist, e.total_loss, e.anthro_loss_median,
                    e.share_plo, e.share_median, e.share_phi]
            np.testing.assert_allclose(got, want, atol=6e-4)     # the table has 3 decimals


def test_share_with_the_observed_lia_volume(volume):
    exp = pd.read_csv(f'{FIGS}/attr_fraction_ens_v8_adapbs_a5v10_ref2025_reinthaler_combined.csv',
                      index_col=0).share
    a_pooled = np.concatenate([at.losses(*volume[s])[0].loc[REF_YEAR].values for s in STATES])
    x_hist = np.mean([volume[s][0].loc[REF_YEAR] for s in STATES])
    x_ref = np.mean([volume[s][0].loc[ANCHOR_YEAR] for s in STATES]) + DV_REF
    f = at.share_with_reference(a_pooled, x_hist, x_ref, DV_ERR)
    got = [f[0.05], f[at.QLO], f[0.5], f[at.QHI], f[0.95]]
    # 9.9 km3 is the rounded value of the outline correction: allow 0.2 points
    np.testing.assert_allclose(got, exp[['q05', 'q16', 'q50', 'q84', 'q95']].values, atol=2e-3)
    assert round(100 * f[0.5]) == 52 and round(100 * f[at.QLO]) == 41 and round(100 * f[at.QHI]) == 69


@pytest.mark.parametrize('var,unit', [('volume', 'km3'), ('area', 'km2')])
@pytest.mark.parametrize('window', [15, 30])
def test_snr_and_time_of_emergence(var, unit, window):
    perm = at.read_table(f'{PERM}/{var}_{unit}_perm_reg11.csv')
    ens = at.read_table(f'{ENS}/{var}_{unit}_nat_ens_reg11.csv')    # the states before 1850
    series = at.read_table(f'{FIGS}/snr_conditional_timeseries_perm_a5v10_w{window}.csv')
    table = pd.read_csv(f'{FIGS}/snr_conditional_perm_a5v10_w{window}.csv')
    table = table[table['var'] == var].set_index('state')
    for s in STATES:
        hist, nat = at.state_runs(perm, s[3:])
        hist, nat = at.with_history(ens[s], hist, nat)
        snr = at.snr(hist, nat, window).loc[at.Y0 + 1:2021]
        np.testing.assert_allclose(snr.values, series[f'{var}_cond_{s}'].values, atol=1e-4)
        assert at.time_of_emergence(snr) == table.loc[s, 'toe_cond']

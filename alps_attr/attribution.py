"""Conditional detection and attribution of regional glacier change.

Everything here works on regional time series (volume, area or length, one value
per year) and knows nothing about files of a particular round, about OGGM or about
plotting. The definitions are those of the meeting notes of 2026-11-02
(``comms/DA_followup_meeting_nov2.md``, "question B"):

- A *state* S is a set of glaciers in ``Y0`` (1850). ``hist`` is the historical run
  from that state, ``nat`` the natural runs from the same state, one per NAT climate
  (the "permutation runs").
- Anthropogenic loss  ``A_j(t) = N_j(t | S) - H(t | S)``
- Total loss          ``L(t)   = X_S - H(t | S)``
- Share               ``f_j(t) = A_j(t) / L(t)``, summarised over the NAT climates j
  by its median and 16-84 % range.
- Signal-to-noise     ``SNR(t) = (median_j N_j - H) / std_j N_j`` on trailing
  ``window``-year means. The time of emergence is the first year after which the SNR
  stays above the threshold.

The numbers of round 7 are reproduced by ``tests/test_round7.py``.
"""
import numpy as np
import pandas as pd

Y0 = 1850                 # year of the glacier states
QLO, QHI = 0.16, 0.84     # the range given with every median (about +- 1 sigma)
NAT_HOLD_YEARS = 5        # a NAT run that has ended is held at the mean of its last years


# ------------------------------------------------------------------ input tables

def read_table(path):
    """A csv with one row per year and one column per run, years as integers."""
    df = pd.read_csv(path, index_col=0)
    df.index = df.index.astype(int)
    return df


def state_runs(perm, state):
    """The runs of one state from a table of permutation runs.

    ``perm`` has the columns ``state<state>_hist`` and ``state<state>_nat_<climate>``
    and starts in ``Y0``, where all runs of a state have the same value.

    Returns (hist: Series, nat: DataFrame with one column per NAT climate).
    """
    cols = [c for c in perm.columns if c.startswith(f'state{state}_nat_')]
    if not cols:
        raise KeyError(f'no natural runs for state {state!r}')
    return perm[f'state{state}_hist'], perm[cols]


def pick_states(x_y0, quantiles=(0, 0.25, 0.5, 0.75, 1)):
    """The members closest to the given quantiles of ``x_y0`` (Series member -> value)."""
    return [(x_y0 - x_y0.quantile(q)).abs().idxmin() for q in quantiles]


def hold_after_end(nat, until, n_last=NAT_HOLD_YEARS):
    """Extend every run to the year ``until``, holding it at the mean of its last years.

    The NAT climates end between 2005 and 2020 (the lengths of the GCM runs). The
    natural runs have no trend by then, so each is continued at the mean of its last
    ``n_last`` years. Years before a run's end are not changed.
    """
    out = nat.reindex(range(int(nat.index[0]), max(int(nat.index[-1]), until) + 1))
    for c in out.columns:
        end = nat[c].last_valid_index()
        out.loc[end + 1:, c] = nat[c].loc[:end].iloc[-n_last:].mean()
    return out


# ------------------------------------------------------------------ attribution

def losses(hist, nat, y0=Y0):
    """Anthropogenic loss per NAT climate and total loss since ``y0``.

    Returns (A: DataFrame year x climate, L: Series per year).
    """
    hist = hist.reindex(nat.index)
    return nat.sub(hist, axis=0), hist.loc[y0] - hist


def share(hist, nat, y0=Y0):
    """Anthropogenic share of the loss since ``y0``: quantiles QLO / 0.5 / QHI per year.

    A share above 1 means that the glaciers would have grown in a natural climate.
    """
    a, l = losses(hist, nat, y0)
    return a.div(l, axis=0).quantile([QLO, 0.5, QHI], axis=1).T


def share_with_reference(a_pooled, x_hist, x_y0_ref, x_y0_err, n=200_000, seed=0):
    """Share of the loss since an *observed* ``y0`` state, with both uncertainties.

    The anthropogenic loss hardly depends on the state, the total loss does. With an
    observed state (``x_y0_ref`` +- ``x_y0_err``, one sigma, normal) in place of a
    modelled one, the share is A / (x_y0_ref - x_hist). Both uncertainties are combined
    by sampling: A from ``a_pooled`` (the anthropogenic losses of all states and NAT
    climates in the year of interest), the state from the normal distribution.

    ``x_hist`` is the historical value in the year of interest (mean over the states).
    Returns a dict quantile -> share, for 0.05, QLO, 0.5, QHI and 0.95.
    """
    rng = np.random.default_rng(seed)
    a_pooled = np.asarray(a_pooled)
    a_pooled = a_pooled[np.isfinite(a_pooled)]
    f = rng.choice(a_pooled, n) / (rng.normal(x_y0_ref, x_y0_err, n) - x_hist)
    return {p: float(np.quantile(f, p)) for p in (0.05, QLO, 0.5, QHI, 0.95)}


# ------------------------------------------------------------------ detection

def snr(hist, nat, window=15):
    """Signal-to-noise ratio of the historical run against the natural runs of its state.

    Both are smoothed with a trailing ``window``-year mean first. ``hist`` and ``nat``
    must include the ``window - 1`` years before the first year of interest (the shared
    history of the state before ``Y0``); years with an incomplete window are NaN.
    Positive = the historical run is below the natural ones (a loss). No baseline is
    needed: all runs of a state share their past.
    """
    def smooth(x):
        return x.rolling(window, min_periods=window).mean()
    n, h = smooth(nat), smooth(hist.reindex(nat.index))
    return (n.median(axis=1) - h) / n.std(axis=1)


def with_history(pre, hist, nat, y0=Y0):
    """Put the shared history of a state (Series, years before ``y0``) in front of its runs."""
    pre = pre.loc[:y0 - 1]
    h = pd.concat([pre, hist.loc[y0:]])
    n = pd.concat([pd.DataFrame({c: pre for c in nat.columns}), nat.loc[y0:]])
    return h, n


def time_of_emergence(snr_series, threshold=2):
    """First year after which the SNR stays above ``threshold`` until the end (NaN if never)."""
    s = snr_series.dropna()
    above = (s > threshold)[::-1].cummin()[::-1]
    return int(above.idxmax()) if above.any() else np.nan

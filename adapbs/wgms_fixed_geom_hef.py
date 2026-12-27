"""Hintereisferner: annual MB, WGMS vs fixed geometry (static / AdaPBS params) vs transient.

Reads wgms_fixed_geom_a5v10/{series,stats}.csv (made by wgms_fixed_geom.py, see there).
    $LOCAL_PY wgms_fixed_geom_hef.py [RGI id]     # default HEF
-> wgms_fixed_geom_a5v10/hef_annual_mb.png (or <rgi_id>_annual_mb.png)
"""
import os
import sys

import numpy as np
import pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

HERE = os.path.dirname(os.path.abspath(__file__))
D = os.path.join(HERE, 'wgms_fixed_geom_a5v10')
RID = sys.argv[1] if len(sys.argv) > 1 else 'RGI60-11.00897'
SRC = [('fixed_static', 'C3', 'fixed geometry, static calibration'),
       ('fixed_adapbs', 'C1', 'fixed geometry, AdaPBS melt_f / prcp_fac'),
       ('transient', 'C0', 'transient (round 7 HIST)')]

S = pd.read_csv(os.path.join(D, 'series.csv'))
S = S[S.rgi_id == RID].pivot_table(index='year', columns='source', values='mb')
St = pd.read_csv(os.path.join(D, 'stats.csv'))
St = St[St.rgi_id == RID].set_index('source')
name = St.name.iloc[0].title()
obs = S['WGMS'].dropna()
yrs = obs.index
x0, x1 = yrs.min() - 2, yrs.max() + 2

fig, axs = plt.subplots(2, 1, figsize=(11, 8), sharex=True,
                        gridspec_kw=dict(height_ratios=[1.4, 1]))
a = axs[0]
a.plot(yrs, obs, 'k-', lw=2, marker='o', ms=3,
       label=f'WGMS (trend {St.trend_obs.iloc[0]:.0f} mm w.e./decade)')
p = np.polyfit(yrs, obs, 1)
a.plot(yrs, np.polyval(p, yrs), 'k--', lw=1)
for src, c, lab in SRC:
    m = S[src].loc[yrs]
    st = St.loc[src]
    a.plot(yrs, m, c=c, lw=1.3,
           label=f'{lab} (trend {st.trend_mod:.0f}, bias {st.bias:+.0f}, '
                 f'r {st.r:.2f})')
    a.plot(yrs, np.polyval(np.polyfit(yrs, m, 1), yrs), c=c, ls='--', lw=1)
a.axhline(0, c='grey', lw=0.5)
a.axvspan(2000, 2020, color='grey', alpha=0.12, lw=0)
a.set_ylabel('annual MB (mm w.e.)')
a.set_title(f'(a) {name} ({RID}): annual mass balance, dashed: linear trends '
            '(grey: Hugonnet calibration period)', fontsize=10, loc='left')
a.legend(fontsize=8, loc='lower left')

a = axs[1]
a.plot(yrs, obs.cumsum() * 1e-3, 'k-', lw=2, label='WGMS')
for src, c, lab in SRC:
    a.plot(yrs, S[src].loc[yrs].cumsum() * 1e-3, c=c, lw=1.5, label=lab)
a.axhline(0, c='grey', lw=0.5)
a.axvspan(2000, 2020, color='grey', alpha=0.12, lw=0)
a.set_ylabel('cumulative MB (m w.e.)')
a.set_title(f'(b) cumulative from {yrs.min()}', fontsize=10, loc='left')
a.set_xlim(x0, x1)
fig.tight_layout()
tag = 'hef' if RID == 'RGI60-11.00897' else RID
out = os.path.join(D, f'{tag}_annual_mb.png')
fig.savefig(out, dpi=150)
print(out)

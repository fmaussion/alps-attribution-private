"""The 5 states of a round 8 ensemble: the LMR members at the min / P25 / median / P75 / max
of the regional 1850 volume (as round7/attribution/attr_fraction.py).

    python pick_states.py <name>      # prints e.g. "023 007 083 169 118"
"""
import os
import sys

import pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
vh = pd.read_csv(f'{HERE}/filtered_ens/{sys.argv[1]}/volume_km3_hist_ens_reg11.csv', index_col=0)
vh.index = vh.index.astype(int)
v = vh.loc[1850]
print(' '.join((v - v.quantile(q)).abs().idxmin()[3:] for q in [0, 0.25, 0.5, 0.75, 1]))

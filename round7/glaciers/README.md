# round7/glaciers: per-glacier detection and attribution

Copies of `round6/glaciers/` (see its README for the definitions), on round 7:
`perm_a5v10` (AdaPBS round 2 gdirs, LAPrec), the 3814-glacier subset of
`ens_v8_adapbs_a5v10`, glacier attributes from the v8 L3 statistics. Default state ens118
(largest 1850 volume, as ens178 in round 6); ens083 (median) as the check state. The
Reinthaler emulation uses 180 − 9.88 km³ (not-modelled outlines), as `attr_fraction.py`.

    python extract_cube.py 118 ; python extract_cube.py 083      (~1 min each, 1.7 GB)
    STATE=118 python detection.py ; python attribution.py

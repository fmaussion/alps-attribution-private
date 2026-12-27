# Can we start HIST in 1750 with Berkeley Earth?

> [!summary]
> Two questions: (1) can the HIST simulations use Berkeley Earth (BE) from 1750 instead of LMR, and (2) is the linear blend from LMR to BE over 1850–1900 justified?
> **(1) No. (2) Yes.** Before 1900 the temperature datasets disagree with each other by 0.3–0.5 K on multi-decadal means, and that is enough to change the simulated LIA glacier area by ~20%. No single dataset can be trusted as "the" forcing before 1900, so an ensemble for HIST before 1900 is the only approach that makes sense.

All temperatures below are glacier-area weighted over the Alps (RGI 6.2, region 11-01), as anomalies to 1961–1990.

## 1. The datasets disagree before 1900

![[tas_annual_anom_1700.png]]
*Fig. 1: Annual temperature anomaly (vs 1961–1990) over the Alpine glaciers, from 1700. Thin lines: yearly values; thick lines: centered 11-yr running mean. Grey band: reference period; black line: 1850.*

**After 1900** the four observational datasets agree:

- BE, CRU and GSWP3-W5E5 are nearly identical: they correlate at 0.98–0.99 year to year (1961–1990).
- HISTALP follows them closely (0.86–0.88), and its multi-decadal means are within 0.1 K of BE's.

**Before 1900** nothing agrees, not even the two observational datasets that reach that far back:

- **HISTALP vs BE:** HISTALP is ~0.4 K warmer around 1790–1805.
- **BE on its own:** it has no independent check before 1780 (HISTALP starts then), and its 1750–1779 interannual variability is suspiciously low (std 0.40 K, against ~0.55 K later). That is what sparse station coverage would look like.
- **LMR v2.1 vs BE:** they differ by ±0.3–0.4 K on 30-yr means, with changing sign: LMR v2.1 is 0.38 K warmer than BE in 1750–1779, 0.08 K colder in 1800–1849 and 0.32 K warmer in 1850–1899. It is not a constant offset that could be corrected.
- **LMR Seasonal vs BE:** LMR Seasonal is colder throughout, by 0.10 K in 1750–1799, 0.32 K in 1800–1849 and 0.23 K in 1850–1899, and it stays colder until about 1950.

![[lmr_be_annual_anom.png]]
*Fig. 2: LMR v2.1, LMR Seasonal and Berkeley Earth, annual anomaly vs 1961–1990. Top: from 800, 31-yr running mean. Bottom: from 1700, 11-yr running mean.*

The two LMR products also disagree with each other. They agree until about 1250, then LMR Seasonal is 0.3–0.5 K colder than LMR v2.1 until about 1950:

| Annual anomaly (K) | 1250–1499 | 1500–1749 | 1750–1849 | 1850–1949 |
| --- | --- | --- | --- | --- |
| LMR v2.1 | −0.30 | −0.37 | −0.38 | −0.14 |
| LMR Seasonal | −0.63 | −0.69 | −0.70 | −0.63 |
| Berkeley Earth | – | – | −0.49 | −0.36 |

BE sits between the two. Neither LMR follows BE's decadal swings (warm 1790s and 1820s, cold 1810s and 1880s).

![[tas_jjas_anom_1700.png]]
*Fig. 3: As Fig. 1 for summer (June–September; LMR Seasonal is June–August, it has no September value).*

Summer is what matters for the glaciers, and there the gap is systematic: **from 1750 to 1899, BE's summers are 0.2–0.3 K warmer than LMR Seasonal's** (which our current forcing is built on).

| Summer anomaly (K) | 1750–1799 | 1800–1849 | 1850–1899 | 1900–1949 |
| --- | --- | --- | --- | --- |
| LMR Seasonal (JJA) | −0.43 | −0.46 | −0.49 | −0.14 |
| Berkeley Earth (JJAS) | −0.12 | −0.28 | −0.21 | −0.19 |
| HISTALP (JJAS) | +0.28 | −0.17 | −0.25 | −0.26 |

From 1900 the three agree. Early thermometers are known to read too warm in summer; I have not checked how far BE and HISTALP correct for it, so I cannot say which side is right. That is the point: we do not know.

## 2. What it does to the glaciers

To test it, I built a forcing with BE monthly anomalies from 1750 to 2024 and LMR v2.1 before 1750 (its interannual variability inflated to BE's, no blending), on the same 1961–1990 climatology as the current forcing. Since LMR v2.1 is ~0.35 K warmer than BE at the 1750 switch, I ran three variants, with the whole LMR part shifted by 0, −0.14 and −0.38 K. Same model setup as our current default run (`lam8_jjas_dyn`, HIST ens183), recalibrated on each forcing.

![[volume_area.png]]
*Fig. 4: Regional glacier volume (top) and area (bottom) from 1500, for the three BE-based runs (solid) and the current default run (`lam8_jjas_dyn`, HIST ens183; dashed). Dashed vertical line: the switch from LMR to BE in 1750; black line: 1850; shaded: LIA window 1800–1875.*

| | BE, no shift | BE, −0.14 K | BE, −0.38 K | Current default run | Observed |
| --- | --- | --- | --- | --- | --- |
| LIA area (km²) | 3011 | 3082 | 3228 | 3646 | 4211 ± 215 |
| LIA volume (km³) | 191 | 195 | 204 | 237 | 281 ± 43 |
| Volume in 1749 (km³) | 181 | 200 | 236 | 203 | |
| Volume in 1850 (km³) | 180 | 184 | 189 | 218 | |
| Area in 2003 (km²) | 2305 | 2317 | 2335 | 2266 | 2075 |
| Mass change 2000–2020 (Gt) | −35.1 | −35.3 | −35.7 | −35.6 | −33.5 |

*LIA = per-glacier maximum over 1800–1875, summed. Observed LIA: Reinthaler & Paul. All on the same 3666 glaciers (99.3% of the area).*

- **With BE from 1750, the LIA is 17–24% smaller in area than with the current forcing**, and further from the observed extent (−23 to −28% against −13%). The cause is the warmer BE summers of 1750–1899 (Fig. 3).
- **The present day is the same in all runs.** The difference is entirely in the pre-1900 forcing.
- **What happens before 1750 matters little for the LIA.** The three variants differ by 55 km³ in 1749 but only by 9 km³ in 1850: the glaciers forget within about a century. So the choice of reconstruction before 1750 is secondary; the choice for 1750–1900 is not.

> [!warning] Not strictly like-for-like
> The BE-based runs use monthly BE anomalies and a newer OGGM version (with fixes to the dynamic calibration); the current HIST uses the summer anomaly for all months. Precipitation is the ens183 member in all runs. These differences are small next to the LIA signal, but they are there.

## 3. Conclusions

1. **Starting HIST in 1750 with BE: no.** It would replace one uncertain dataset by another, with nothing to check it against before 1780, and it gives a less realistic LIA. BE's 1750–1900 summers are 0.2–0.3 K warmer than LMR Seasonal's, and we cannot tell which is right.
2. **The linear blend over 1850–1900: yes.** It moves from the reconstruction to the observations over exactly the period in which the observations go from uncertain to reliable. A hard switch at 1850 would import BE's least reliable decades.
3. **An ensemble for HIST before 1900 is the right approach.** A 0.25 K difference in summer temperature, well within the disagreement between datasets, changes the LIA area by ~20%. A single HIST realisation before 1900 would hide that.

> [!question] Open point
> The BE-based runs give a LIA area of 3011–3228 km², below the range of our five HIST members (3434–3890 km²). So the current ensemble may not span the full pre-1900 uncertainty: it samples LMR Seasonal's members, not the difference between datasets.

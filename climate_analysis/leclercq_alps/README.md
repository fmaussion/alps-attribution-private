# Alpine glacier length records before 1850 (Leclercq)

Question: was the ~1850 Little Ice Age (LIA) maximum in the Alps
exceptional compared with the 250 years before it? And when did the
glaciers become shorter than any length observed before 1850?

Run with:

```
/home/users/fmaussion/.miniforge3/envs/oggm_env/bin/python leclercq_alps_pre1850.py
```

## Data

- Glacier length changes from the Leclercq et al. (2014) database, as
  shipped in OGGM's sample data:
  - `leclercq/Glacier_Lengths_Leclercq.nc`, 471 records;
  - `leclercq/rgi_leclercq_links_2014_RGIV6.csv`, record id (LID) -> RGI6
    id.
- Selection: records linked to RGI region 11 whose first observation is
  before 1850. That gives **17 glaciers**, all in 11-01. None of the records
  without an RGI link are Alpine.
- Mapping trap: the netCDF groups are not in LID order. Group `k` holds
  LID `index[k-1]` (the top-level `index` variable), as in OGGM's
  `GlacierDirectory.get_ref_length_data`. The group's own `index` attribute
  is just `k`. Matching on it puts the wrong RGI id on every record (e.g.
  Hintereis would be RGI-17).

## Method

- Each record's `dL` has its own arbitrary zero. Every record is shifted so
  that **0 = its maximum length over 1840–1875** (the "1850" maximum; the
  window is wide enough to include the late peaks of Forni, 1863, and
  Unteraar, 1871). A positive value before 1840 means the glacier was
  longer than at its 1850s maximum.
- Earlier maxima: per glacier, the maximum length in 1590–1660, 1760–1800
  and 1810–1835, relative to the 1850s maximum.
- Crossing date, for the 9 glaciers with at least 5 observations before 1850:
  - the shortest observed length before 1850;
  - *first shorter*: the first observation from 1850 on that is shorter;
  - *stays shorter*: the first observation after which all later ones are
    shorter;
  - repeated with the shortest length from 1600 on only, which leaves out
    the small states of the 1570s, before the LIA advance.
- Sub-regions (colours in the figures): Mont Blanc (Argentière, Bossons,
  Mer de Glace, Pré de Bard), central Swiss (Unterer / Oberer Grindelwald,
  Rhône, Unteraar, Rosenlaui, Gries), eastern Alps (Gepatsch, Hintereis,
  Rotmoos, Pasterze, Ödenwinkel, Wurten, Forni).

## Results

### 1. The 1850 maximum was not exceptional

The 7 records with dense data before 1840 all reached the 1850s length, or
more, at least once earlier. The 1850s state is one of three LIA peaks of
similar size: ~1600–1645, ~1820 and ~1850.

Earlier glacier lengths, relative to the 1850s maximum:

| glacier | longer earlier, or about equal |
|---|---|
| Argentière | +350 m in 1819; +200 m around 1612–1654 |
| Rhône | +245 m in 1600 (one early point) |
| Bossons | +150 m in 1818 |
| Mer de Glace | +100 m in 1644; +65 m around 1820 |
| Pré de Bard | +80 m in 1818 |
| Rosenlaui | +55 m in 1824–28 |
| Unterer Grindelwald | +40 m in 1600 |
| Hintereis | +60 m in 1770 (one point) |
| Oberer Grindelwald | within 10 m in 1593–1620 |
| Pasterze, Ödenwinkel | equal in 1620 / 1816 |

- In the Mont Blanc records the ~1820 peak is the largest; in the central
  Swiss records it is the ~1600 one.
- Gepatsch, Forni, Wurten and Unteraar have their maximum in the 1850s–70s.
  But the first three have only 1–3 earlier points, and Unteraar is a slow,
  debris-covered glacier that kept advancing until 1871.
- Gries and Rotmoos start in 1847 and say nothing about earlier states.

### 2. When the glaciers got shorter than any pre-1850 length

| glacier | obs. before 1850 | shortest pre-1850 length | first shorter | stays shorter | first shorter, min. from 1600 |
|---|---|---|---|---|---|
| Rosenlaui | 15 | −415 m (1815) | 1874 | 1915 | same |
| Bossons | 41 | −527 m (1742) | 1874 | 1946 | same |
| Pré de Bard | 6 | −420 m (1842) | 1875 | 1875 | same |
| Mer de Glace | 53 | −1086 m (1570) | 1878 | 1878 | 1870 (−665 m, 1770) |
| Oberer Grindelwald | 26 | −692 m (1679) | 1879 | 1992 | same |
| Argentière | 15 | −450 m (1700) | 1882 | 1934 | same |
| Rhône | 20 | −1020 m (1770) | 1882 | 1882 | same |
| Unterer Grindelwald | 26 | −920 m (1570) | 1899 | 1899 | 1879 (−660 m, 1686) |
| Unteraar | 7 | −1158 m (1719) | 1948 | 1948 | same |

- 7 of the 9 glaciers were shorter than any pre-1850 observation by
  1874–1882, i.e. 25–30 years after the 1850 peak.
- Several came back inside their pre-1850 range for decades through later
  re-advances: Bossons and Argentière in the 1890s and 1920s, Oberer
  Grindelwald in the 1910s–20s and 1970s–80s (out of its pre-1850 range for
  good only from 1992).
- The Rhône date depends on one suspicious point (1770, −1020 m, then
  −700 m in 1772). Without it the shortest pre-1850 length is −550 m (1810),
  and the crossing is ~1874.

## Caveats

- Most early records are point observations with long gaps. An earlier
  peak or minimum can fall between two points. So the earlier maxima here
  are lower bounds, and the shortest pre-1850 lengths are probably too long:
  the crossing dates are probably a bit early.
- Records rebuilt from moraines miss any earlier advance smaller than 1850,
  because the 1850 advance destroyed those moraines. That hides only
  smaller pre-1850 states, so it cannot create the larger earlier maxima
  above. The densest early records (the Grindelwald glaciers, Mer de Glace)
  come from documents and drawings.
- Only 9 glaciers have enough early data, all in the western and central
  Alps. The eastern Alps cannot be judged from this database.

## Relevance for the OGGM runs

The model has no maximum around 1600: a 1600–1900 window gives the same
LIA state as 1800–1900, and the model's earlier maximum is in the 14th
century. The length records suggest maxima around 1600–1645 and around
1820 about as large as the one around 1850.

## Outputs

- `leclercq_alps_pre1850.py`: the script (~5 s).
- `leclercq_alps_pre1850.csv`: all data points of the 17 records,
  raw `dL` and shifted `dL_rel`.
- `leclercq_alps_pre1850_summary.csv`: per glacier, the maxima in the
  earlier windows.
- `leclercq_alps_pre1850_crossing.csv`: the crossing dates.
- `figs/leclercq_alps_pre1850.png`: (a) all records on one plot,
  (b) earlier maxima vs the 1850s maximum.
- `figs/leclercq_alps_pre1850_multiples.png`: one panel per glacier,
  with the shortest pre-1850 length and the first crossing.

## Reference

Leclercq, P. W., Oerlemans, J., Basagic, H. J., Bushueva, I., Cook, A. J.,
and Le Bris, R.: A data set of worldwide glacier length fluctuations, The
Cryosphere, 8, 659–672, https://doi.org/10.5194/tc-8-659-2014, 2014.

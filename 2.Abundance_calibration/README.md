Calibration of SeaFlow cell abundance
================

SeaFlow abundance is the number of cells of a population divided by the
volume of the virtual core, which is estimated from the OPP/EVT ratio.
This folder documents how that abundance is calibrated, in two steps:

1.  **Time-varying bead location for OPP filtering.** The OPP filter
    parameters (see [`1.OPP_calibration`](../1.OPP_calibration)) are set
    from the position of the 1 µm beads. Their location is estimated
    hourly and smoothed over 7 h (`smoothed_7h`) instead of being fixed
    for the whole cruise (`orig`).
2.  **A correction that needs no Influx sample from the cruise.** One
    rule, fitted once on all cruises with Influx samples, corrects every
    cruise from SeaFlow data alone. It replaces the old per-cruise
    Influx factors
    (`popcycle/inst/abundance/abundance-calibration.csv`).

The result for every cruise is in
[`output/abundance-calibration.csv`](output/abundance-calibration.csv).

# Data

- **SeaFlow**: the stat table of the 2026-12-04 filtering (one row per
  3-min file × population × bead strategy), reduced by `R/01_extract.R`
  to the tables in `data/derived/`.
- **Influx**: `data/influx-cruise.parquet`, the BD Influx samples
  collected on SeaFlow cruises. Only samples at ≤ 15 m and ≤ 5 km from
  the ship track are used, because SeaFlow samples the ~5 m underway
  intake. Each sample is compared with all SeaFlow files within ±30 min
  (at least 3): 527 samples from 19 cruises on four instruments (130,
  740, 751, 989).
- **HOT**: `data/HOT_raw.csv`, the HOT program’s Influx counts at
  Station ALOHA (one surface sample per cruise). They are used only for
  the HOT cruises of 2017–2021 (see below).
- `data/abundance-calibration-popcycle-old.csv`: the old per-cruise
  factors, used only for comparison.

The comparison metric is log10(SeaFlow / Influx). SeaFlow abundance is
the cell count divided by the analysed volume times the
**cruise-median** OPP/EVT ratio, for all three populations (OPP
filtering quantile 2.5). How the virtual core changes from file to file
is carried by the exponent *b* of the correction below (*b* = 1 would be
the per-file OPP/EVT ratio).

# 1. Time-varying bead location (`smoothed_7h`)

![](figures/bead-fig-1.png)<!-- -->

The within-cruise scatter is the spread of log10(SeaFlow / Influx) along
a cruise, after removing the cruise’s median offset. It measures how
well SeaFlow follows Influx, independently of the offset that the
correction of Section 2 removes. Both strategies are scored on the same
514 Influx samples.

| Metric | Population | Cruises | Scatter ratio | 95 % interval | Cruises improved | Paired test p |
|:---|:---|---:|:---|:---|:---|:---|
| Abundance | Prochlorococcus | 13 | 0.98 | 0.93–1.03 | 46% | 0.5 |
| Abundance | Synechococcus | 13 | 0.97 | 0.88–1.07 | 54% | 6.4e-07 |
| Abundance | Picoeukaryotes | 13 | 0.83 | 0.56–1.17 | 62% | 0.03 |
| Diameter | Prochlorococcus | 13 | 0.90 | 0.80–1.02 | 77% | 8e-09 |
| Diameter | Synechococcus | 13 | 0.78 | 0.63–0.96 | 54% | 3.2e-11 |
| Diameter | Picoeukaryotes | 13 | 1.13 | 0.92–1.40 | 54% | 0.13 |

Time-varying vs fixed bead location. Paired test: Wilcoxon on the
per-sample deviation from the cruise median.

- **Diameter improves for *Prochlorococcus* and *Synechococcus*.**
  Within-cruise diameter scatter is 10% and 22% lower (paired tests p \<
  10⁻⁷). Picoeukaryote diameter does not improve.
- **Abundance changes little for *Prochlorococcus* and *Synechococcus***
  (2% and 3% less scatter; the *Synechococcus* gain is small but
  consistent across samples). Picoeukaryote abundance improves on
  average (17% less scatter), but not consistently across cruises.
- **The bead location itself is more stable.** The relative spread of
  the bead apparent diameter within a cruise falls from 4.1% to 2.3%
  (median over cruises).
- **Coverage.** Hourly bead locations need enough beads in each hour.
  The median cruise keeps 100% of its files, but a few short cruises
  lose many: HOT318 8%, SCOPE_12 12%, HOT317 14%. For hours with too few
  beads, fall back to a longer window or to the cruise bead location.

# 2. Abundance correction without Influx

## The old method

Until now, abundance was calibrated cruise by cruise: one Influx-derived
factor per cruise, for *Prochlorococcus* on every instrument and for
picoeukaryotes on three 130 cruises. Most factors rested on a few Influx
samples, often taken at the same station. Cruises without Influx
borrowed a neighbour’s factor, and *Synechococcus* was never corrected.

## The rule

$$\text{abundance}^{*} = \frac{\text{abundance}_{\text{SeaFlow}}}{10^{\,B_{pop}} \; \left(\text{OPP/EVT}_{file} \,/\, \text{OPP/EVT}_{cruise}\right)^{\,b_{pop}}}$$

- **Within the cruise**: SeaFlow/Influx rises with the file’s OPP/EVT
  ratio relative to the cruise median, with exponent *b*. It is fitted
  per population on instruments 130 and 740; the other instruments have
  too few cruises, so *b* = 0 for them.
- **Cruise level**: the cruise offset *B* is predicted from the
  **cruise-median OPP/EVT ratio** for *Prochlorococcus* and
  picoeukaryotes, and is a constant for *Synechococcus*. It is fitted
  once, one vote per cruise, on the 15 cruises with ≥ 3 Influx samples.
  The cruise OPP/EVT is clamped to the fitted range (10^-3.35 –
  10^-1.81).
- **HOT 2017–2021**: an extra *Prochlorococcus* term for the failing
  laser (below).

| Population | Model | a | c | SE(c) | Held-out RMS error (log10) |
|:---|:---|:---|:---|:---|:---|
| Picoeukaryotes | B = a + c \* log10(cruise OPP/EVT) | -0.563 | -0.360 | 0.040 | 0.257 |
| Prochlorococcus | B = a + c \* log10(cruise OPP/EVT) | 0.607 | 0.303 | 0.049 | 0.127 |
| Synechococcus | B = a | 0.172 | 0.000 |  | 0.172 |

Cruise offset B (log10 SeaFlow/Influx). The correction factor is 10^-B.

| Instrument | Prochlorococcus | Synechococcus | Picoeukaryotes |
|:-----------|----------------:|--------------:|---------------:|
| 130        |            1.49 |          0.77 |           0.94 |
| 740        |            0.87 |          0.62 |           0.29 |

Within-cruise OPP/EVT exponent b.

![](figures/oe-fig-1.png)<!-- -->

The lower a cruise’s OPP/EVT ratio, the more SeaFlow under-counts
*Prochlorococcus* and over-counts picoeukaryotes, on every instrument.
The cruise OPP/EVT ratio appears to measure how strongly the virtual
core depends on cell size: small cells are under-counted and large cells
over-counted, most on instrument 130, which has the lowest OPP/EVT.
Because the rule uses the OPP/EVT ratio rather than the instrument, it
also works on instruments with only one or two Influx cruises, and on a
new instrument.

## Validation: leave one cruise out

Each cruise was predicted from the rule fitted without it, and its
offset error was measured against its own Influx samples.

| Cruise-level correction        | Pro  | Syn  | Euk  | Pro | Syn | Euk |
|:-------------------------------|:-----|:-----|:-----|:----|:----|:----|
| No correction                  | 0.22 | 0.22 | 0.41 | 7%  | 13% | 7%  |
| Old fallback: nearest cruise   | 0.12 | 0.18 | 0.26 | 50% | 53% | 27% |
| Population x instrument factor | 0.11 | 0.11 | 0.19 | 50% | 60% | 40% |
| Influx-free rule               | 0.10 | 0.11 | 0.13 | 64% | 60% | 73% |

Held-out cruises (14–15 per population): mean \|offset error\| (log10),
then share of cruises within ±25 % of Influx.

![](figures/k-fig-1.png)<!-- -->

- The rule brings 64% (*Prochlorococcus*), 60% (*Synechococcus*) and 73%
  (picoeukaryotes) of held-out cruises within ±25 % of Influx. Without
  correction almost none are.
- It beats the old fallback of borrowing the nearest cruise’s offset,
  and a per-instrument factor for picoeukaryotes.
- Calibrating a cruise from **one Influx sample** is no better than the
  rule (worse for *Prochlorococcus*). Samples taken together at one
  station are worth little more: 10 consecutive samples are comparable
  to the rule (worse for *Prochlorococcus*, better for picoeukaryotes).
  A cruise needs 3–5 samples spread along it before its own calibration
  clearly beats the rule.
- The mean errors include two cruises that no method gets right:
  KiloMoana_1 (high for every population, which points to the Influx
  side) and KM2206_740 picoeukaryotes (a gating issue).

## HOT cruises 2017–2021: failing laser

![](figures/hot-fig-1.png)<!-- -->

The laser of instrument 740 was failing during the HOT cruises of
2017–2021, which went unnoticed at the time. Cells were measured dimmer,
so part of the dim surface *Prochlorococcus* at Station ALOHA fell below
detection. *Synechococcus* and picoeukaryotes are bright enough to be
unaffected. No SeaFlow-only measure (bead or cell fluorescence, OPP/EVT)
tracks this, so these cruises are calibrated against the HOT program’s
Influx record:

1.  SeaFlow at ALOHA (\< 15 km) during the HOT_raw station window,
    corrected by the rule, is compared with HOT_raw.
2.  *Synechococcus* and picoeukaryotes serve as an internal standard.
    The **laser deficit** *D* is the *Prochlorococcus* residual minus
    their mean residual, which removes what the three populations share
    (the single sample, the volume, the station).
3.  *Prochlorococcus* on a HOT cruise: B = B<sub>rule</sub> + *D*.
    *Synechococcus* and picoeukaryotes keep the rule.

- **HOT_raw and on-cruise Influx agree**: HOT304 -0.27 vs -0.29; HOT309
  -0.62 vs -0.66; HOT315 -0.81 vs -0.82.
- The deficit averages ×0.36 (a correction of ×2.8). It varies between
  cruises (worst from late 2018 to 2019) but not smoothly in time. Each
  cruise therefore uses its own estimate, lightly shrunk toward the HOT
  median (error ≈ 0.09 log10, vs ≈ 0.17 for one HOT-wide factor).
- HOT cruises without a usable match (HOT297, HOT302, HOT303, HOT317,
  HOT318, HOT319, HOT324) get the HOT median.
- Other 740 cruises in the same years, such as KM1906 in 2019, show no
  deficit: their *Prochlorococcus* are brighter than at ALOHA.

## Result: SeaFlow vs Influx

![](figures/oldnew-fig-1.png)<!-- -->

Same Influx samples in both panels. The old method left *Synechococcus*
and picoeukaryotes ×1.6 and ×1.8 too high; with the new method all three
populations are within 3% of Influx (median over samples). This
comparison is in-sample for both methods; the leave-one-cruise-out
results above are the fair test. The low picoeukaryotes in the right
panel are KM2206_740 (gating). The *Prochlorococcus* points far above
the line at very low Influx counts lie north of the *Prochlorococcus*
front on coastal cruises, where SeaFlow reports a floor of dim
particles; this is a gating issue, not a calibration one.

# Applying the correction

[`output/abundance-calibration.csv`](output/abundance-calibration.csv)
has one row per cruise × population:

| Column | Meaning |
|----|----|
| `inst` | SeaFlow serial |
| `log10_oe_cruise` | log10 of the cruise-median OPP/EVT ratio (`smoothed_7h`) |
| `B_model` | cruise offset from the rule (log10 SeaFlow/Influx) |
| `hot_laser_D` | HOT 2017–2021 *Prochlorococcus* laser deficit (0 otherwise) |
| `B`, `a` | total offset, and the factor `a = 10^-B` |
| `oe_outside_fitted_range` | cruise OPP/EVT outside the fitted range (clamped; treat as uncertain) |
| `n_influx_matchups` | Influx samples on the cruise (information only; not used) |

Exponents *b* are in
[`output/opp-evt-exponent.csv`](output/opp-evt-exponent.csv). For each
3-min file and population:

``` r
abundance <- n_count / (volume * opp_evt_cruise_median)   # cells/µL, cruise-median virtual core
abundance_corrected <- abundance * a / (opp_evt_ratio / opp_evt_cruise_median)^b
```

Cruises not in the table use the rule itself, from their own
cruise-median OPP/EVT ratio:
[`output/abundance-calibration-model.csv`](output/abundance-calibration-model.csv)
gives `B = intercept + slope * log10(OPP/EVT)`, with log10(OPP/EVT)
clamped to \[`log10_oe_min`, `log10_oe_max`\], and the held-out error
`rms_log10`. HOT cruises of the laser period that are not in the table
(for example HOT300, HOT301, HOT308 and HOT310, which were not in the
2026-12-04 filtering) add the HOT median deficit to *Prochlorococcus*
([`output/hot-laser.csv`](output/hot-laser.csv)).

The factors are for OPP filtering with the `smoothed_7h` bead location
and quantile 2.5. [popcycle](https://github.com/seaflow-uw/popcycle)
applies them in `stat_calibration()` (stat table) and `add_abundance()`
(gridded data), with the same files in `inst/abundance/`.

The held-out RMS errors in the coefficient table give the calibration
uncertainty (log10) for a cruise without Influx. **Refit the rule, not
individual cruise factors**, whenever the filtering changes or new
Influx samples become available: rerun the scripts below.

# Reproducing

From this folder:

``` bash
Rscript R/01_extract.R        # needs the full stat table (SEAFLOW_STAT, see R/config.R)
Rscript R/02_bead_location.R  # fixed vs time-varying bead location
Rscript R/03_influx_free.R    # the Influx-free rule, validation
Rscript R/04_hot_laser.R      # HOT laser term, output/abundance-calibration.csv, output/hot-laser.csv
Rscript -e 'rmarkdown::render("README.Rmd")'
```

`01_extract.R` is the only step that needs the full SeaFlow stat table
(300 MB, not in the repository). Its outputs in `data/derived/` are
committed, so steps 2–4 and this README run from the repository alone.

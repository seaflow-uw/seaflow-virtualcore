# OPP filter calibration

SeaFlow has no sheath fluid. A particle is **optimally positioned** (OPP) in the laser focus when the signals of the two forward-scatter detectors D1 and D2 are small relative to its forward scatter (FSC); particles out of focus have larger D1 and D2. The OPP filter is therefore defined by lines of D1 and D2 against FSC, set from bead suspensions of known size (0.3–5.7 µm) for each instrument. The OPP/EVT ratio (optimally positioned / all detected particles) gives the virtual-core volume used for abundance ([`../2.Abundance_calibration`](../2.Abundance_calibration)).

![OPP filter slopes](figures/ALL_MERGED_Slopes.png)

Position (FSC, D1, D2) of optimally positioned beads of each size, and the OPP filter lines (red: fit; grey: 95 % prediction interval) for small (≤ 1 µm) and large (≥ 1 µm) particles. Instruments 740, 751 and 989 (first generation; oligo and coastal PMT settings merged) and 130 (second generation).

## Workflow

Scripts are run from this folder, in order.

| Script | Does | Needs raw data |
|---|---|---|
| `0.Influx_bead_counts.R` | Bead concentration of each suspension on the BD Influx (interactive gating) → `output/beadcal_data_FR.csv` | Influx FCS files |
| `1.EVT_beadscoordinate.R` | FSC, D1, D2 of optimally positioned beads in each SeaFlow EVT file, 740 / 751 / 989 (interactive gating) → `output/<inst>-summary.csv` | SeaFlow EVT files |
| `1b.EVT_beadscoordinate_130.R` | Same for instrument 130 (automatic gating) → `output/130-summary.csv` | SeaFlow V2 EVT files |
| `2.OPP_filter_slopes.R` | OPP filter lines from the bead positions → **`output/seaflow_filter_slopes.csv`**, `output/<inst>-beadscoordinates.csv`, `figures/ALL_MERGED_Slopes.png` | no |
| `3.EVT_filtration_screening.R` | Screens the filter offset on the bead EVT files (bead counts, OPP/EVT) and compares bead abundance with Influx → `output/<inst>-beads_count.csv`, `figures/<inst>-Influx-vs-SeaFlow.png` | SeaFlow EVT files |

`output/seaflow_filter_slopes.csv` is the result used for OPP filtering: one row per instrument, with the slope (`notch`) and intercept (`intersect`) of the small- and large-particle lines for D1 and D2, and their 2.5 / 97.5 % bounds.

## Folders

* `data/`: inputs entered by hand: Influx bead counts and volumes (`beadcal_data.csv`), SeaFlow run times and volumes of the bead files (`beadcalruntimes_flowrates.csv`).
* `output/`: tables written by the scripts.
* `figures/`: gating figures for every bead file (`<inst>_caldata/`, `influx_gating/`) and the summary figures.

## Raw data

The raw files are not in the repository. Put them in the git-ignored `seaflow-virtualcore-data/` folder at the root of the repository (or point the environment variables to them):

* `seaflow-virtualcore-data/<inst>_caldata/` (740, 751, 989): SeaFlow EVT files of the 2017 bead experiments, available with DAT at `dat://fa2bb5981465ff583e091071f2f2c5e5f1b118c5219971a2dde107e4dec25e63` (`SEAFLOW_VC_DATA`).
* `seaflow-virtualcore-data/Influx_bead_data/`: Influx FCS files of the same suspensions (`SEAFLOW_VC_DATA`).
* `seaflow-virtualcore-data/130_caldata/<date>/`: SeaFlow V2 EVT files of the 2021 bead experiments, with `functions.R` (`SEAFLOW_V2_DATA`).

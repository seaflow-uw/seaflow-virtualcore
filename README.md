# Calibration of the SeaFlow virtual core and cell abundance

SeaFlow is an underway flow cytometer for continuous, real-time observations of small phytoplankton, including *Prochlorococcus*. Unlike other flow cytometers, SeaFlow does not use sheath fluid. Instead, a **virtual core** defines the part of the sample stream where particles are in focus ([Swalwell et al. 2011](https://doi.org/10.4319/lom.2011.9.466)). Optimally positioned particles (OPP) are selected from all detected particles (EVT) by the ratio of their two forward-scatter detectors (D1, D2), and the virtual-core volume is the analysed volume times the OPP/EVT ratio. Cell abundance is the number of cells of a population divided by that volume.

This repository documents how each step is calibrated.

| Folder | What it does |
|---|---|
| [`1.OPP_calibration`](1.OPP_calibration) | Bead experiments that set the OPP filter (D1/D2 position of optimally positioned beads) for each instrument (130, 740, 751, 989), checked against bead counts on a BD Influx. |
| [`2.Abundance_calibration`](2.Abundance_calibration) | Field calibration of abundance against Influx samples from SeaFlow cruises: time-varying bead location for OPP filtering (7-h smoothing) and an abundance correction that needs no Influx sample from the cruise. **Correction factors for every cruise: [`2.Abundance_calibration/output/abundance-calibration.csv`](2.Abundance_calibration/output/abundance-calibration.csv).** |
| [`flow_rate_calibration`](flow_rate_calibration) | Flow rate vs stream pressure, used to compute the analysed volume. Measured on 740; the other instruments (751, 130, 989) share the same pressure sensor and are assumed to have the same response. |
| `detectable_region.csv` | Ratio of the detectable region to the full stream, from bead suspensions counted by Influx and SeaFlow. |

![SeaFlow vs Influx abundance, old and new calibration](2.Abundance_calibration/figures/oldnew-fig-1.png)

SeaFlow vs Influx abundance for *Prochlorococcus*, *Synechococcus* and picoeukaryotes on 19 cruises. Left: fixed bead location with the old per-cruise Influx factors. Right: time-varying bead location with the Influx-free correction. Details in [`2.Abundance_calibration`](2.Abundance_calibration).

Raw data (EVT files of the bead experiments, the full SeaFlow stat table) are not in the repository. Scripts expect them in a git-ignored `seaflow-virtualcore-data/` folder at the root.

***François Ribalet, Annette Hynes, Jarred Swalwell, Michael Carlson, Sophie Clayton, Gwenn Hennon, Rhonda Morales, Camille Poirier, Eric Shimabukuro and Alexandra Worden contributed to this project***

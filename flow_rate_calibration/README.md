# Flow rate calibration

The analysed volume of each SeaFlow file is the flow rate times the acquisition time. The flow rate is set by the stream pressure. It was measured on instrument 740 by collecting and weighing the seawater at the outlet for a known time at several pressures, and fitted as a power law:

flow rate (mL/min) = coeff × pressure (psi)^expo

**All other instruments (751, 130 and 989) are assumed to have the same response, because they share the same pressure sensor.**

Run `flow_rate_calibration.R` from this folder.

| File | Content |
|---|---|
| `740-streampressure.csv` | Measurements: tare and weight (g), time (s), raw and measured pressure (psi) |
| `seaflow_flowrate.csv` | `expo`, `coeff` and their 95 % intervals |
| `lm_740` | Fitted model (`load()`) |
| `740-flowrate.png` | Fit; green: flow rate at 12 psi |

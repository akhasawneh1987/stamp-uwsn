# STAMP (STAleness Model for Pressure routing): model code and simulation data

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25071799.svg)](https://doi.org/10.5281/zenodo.25071799)

Supporting data and code for the article "STAMP: A Staleness Model for Hello-Interval Design in Sender-Based Pressure Routing of Underwater Sensor Networks" (A. M. Khasawneh, submitted).

## Contents

### model/  (Python 3, NumPy, SciPy)
- `model3.py`: marked Poisson table, per-hop kernel and depth recursion (independent drift)
- `model4.py`: near-surface phase with frozen nearest-sink distance and stale-sink term (main model)
- `model6.py`: pair-trajectory dispersion and regime mixture for the meandering current
- `meander.py`: meandering-current velocity field (replica of the simulator field)
- `acoustic.py`: acoustic packet success (Thorp absorption, Wenz noise, BPSK)
- `collide.py`: unslotted ALOHA collision term
- `baseline.py`: average-neighbour estimate (Heissenbuettel et al. 2007, extended to 3-D)
- `predict_all.py`, `predict_baseline.py`: predictions for all Aqua-Sim settings
- `mc.py`, `mc2.py`, `mc_box.py`: Monte Carlo simulation under the model assumptions

### aquasim/  (Aqua-Sim NG on NS-3.38)
- `0001-validation-switches.patch`: switches added to the routing module and scenario driver
  (velocity reflection at walls, random first-hello phase, hello jitter, warm-up, route-flag control)
- `pbrx-sim.cc`: scenario driver
- `run_*.py`: scripts that ran each setting (seeds 11-13 in `run_vX.py`, seeds 14-15 in `run_vXs.py`)

### results/
- `v4.jsonl` (meandering current), `v5.jsonl` (independent drift, range channel),
  `v6.jsonl` (design sweep), `v7.jsonl` (acoustic channel), `v8.jsonl` (densities of sensors and sinks),
  `val3.jsonl` (expiry and fallback runs): one JSON record per simulation run
- `predict_all.json`, `predict_baseline.json`: model and average-neighbour predictions
- `aqua_rows.json`, `summary.json`: per-setting comparison and summary statistics used in the article
- `figs.py`: script that produces Figures 2-6 and the error table

## Reproducing the predictions

```
cd model
python3 predict_all.py        # writes ../results/predict_all.json (path may need adjusting)
python3 predict_baseline.py
```

## How to cite

A. M. Khasawneh, STAMP: model code and simulation data, v1.0, Zenodo, 2026. https://doi.org/10.5281/zenodo.25071799

## Licence
Code: MIT. Data: CC BY 4.0.

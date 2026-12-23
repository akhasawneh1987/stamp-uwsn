# STAMP (STAleness Model for Pressure routing): model code and simulation data

Supporting data and code for the article "STAMP: A Staleness Model and Closed-Form Hello-Period Rules for Sender-Based Pressure Routing in Drifting Underwater Sensor Networks" (A. M. Khasawneh, submitted).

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
- `predict_sink.py`: predictions for the sink hello period study
- `mc2.py`: Monte Carlo simulation under the model assumptions (torus, Section V-A)
- `mc_box.py`: Monte Carlo simulation in a reflecting box with static sinks (sink closed form)
- `mc_validate.py`: Monte Carlo validation of Section V-A (writes `results/mc_validate.jsonl` and `mc_validate.json`)
- `mc_k.py`: effect of the expiry rule on the nearest rule (Section VI-C)
- `mc_sink.py`: Monte Carlo check of the sink closed form
- `mixture_bins.py`: sensitivity of the current prediction to the number of regime bins

### simulator/  (Aqua-Sim NG on NS-3.38)
- `aqua-sim-ng/`: the Aqua-Sim NG module used in the article, with the routing module
  `model/aqua-sim-routing-pbrx.{h,cc}` (RE-PBR-type sender-based pressure routing with a single relay;
  `--near=1` gives the nearest rule, `--rankDepth=1` the greedy rule). The routing module includes the switches described in the article
  (velocity reflection at the walls, random first-hello phase, hello jitter, warm-up, route-flag control)
  and the sink hello period (`--sinkHello`, default 20 s).
- `scratch/pbrx-sim.cc`: scenario driver. Its second output line gives the sensor energy counted over the
  measurement window only.

Build:
```
git clone --depth 1 --branch ns-3.38 https://github.com/nsnam/ns-3-dev-git.git ns-3.38
cp -r simulator/aqua-sim-ng ns-3.38/src/
cp simulator/scratch/pbrx-sim.cc ns-3.38/scratch/
cd ns-3.38
./ns3 configure --build-profile=optimized --enable-modules=aqua-sim-ng --disable-python --disable-tests --disable-examples
./ns3 build pbrx-sim
export LD_LIBRARY_PATH=$PWD/build/lib
```
With GCC 13 or newer, add `#include <cstdint>` to `src/wifi/model/sta-wifi-mac.h`.

### aquasim/
- `run_v4.py` (meandering current, seeds 11-15), `run_v5.py`/`run_v5s.py` (independent drift, range channel),
  `run_v6.py`/`run_v6s.py` (design sweep), `run_v7.py`/`run_v7s.py` (acoustic channel),
  `run_v8.py`/`run_v8s.py` (densities): seeds 11-13 in `run_vX.py` and 14-15 in `run_vXs.py`.
- `run_sink.py`: sink hello period study.
- Set `NS3_DIR` to the ns-3.38 folder. Each script appends one JSON record per run to its result file.

### results/
- `v4.jsonl` (meandering current), `v5.jsonl` (independent drift, range channel),
  `v6.jsonl` (design sweep), `v7.jsonl` (acoustic channel), `v8.jsonl` (densities of sensors and sinks),
  `sink.jsonl` (sink hello period study): one JSON record per simulation run
- `mc_validate.jsonl`, `mc_validate.json`, `mc_k.json`, `mc_sink.json`, `mixture_bins.json`: Monte Carlo and model results
- `predict_all.json`, `predict_baseline.json`: model and average-neighbour predictions
- `pred_sink.json`: model predictions for the sink hello period study
- `figs_mc.py`: Figures 2-4 and the Monte Carlo numbers (`mc_summary.json`)
- `figs_aqua.py`: Figures 5 and 7, Table III and the Aqua-Sim numbers (`aqua_rows.json`, `aqua_summary.json`)
- `fig_sink.py`, `analyze_sink.py`: Figure 6 and the numbers of the sink hello period study
- Figures are written to `results/figs/`

## Reproducing the results

All scripts can be run from any folder and read or write `results/`.
```
python3 model/predict_all.py        # model predictions for the Aqua-Sim settings
python3 model/predict_baseline.py   # average-neighbour estimate
python3 model/predict_sink.py       # sink hello period study
python3 model/mc_validate.py        # Monte Carlo validation
python3 model/mc_k.py
python3 model/mc_sink.py
python3 model/mixture_bins.py
python3 results/figs_mc.py          # Figures 2-4
python3 results/figs_aqua.py        # Figures 5 and 7, Table III
python3 results/fig_sink.py         # Figure 6
python3 results/analyze_sink.py
```
The Aqua-Sim runs themselves are repeated with the scripts in `aquasim/` after building the simulator.

## How to cite

A. M. Khasawneh, STAMP: model code and simulation data, GitHub, 2026. https://github.com/akhasawneh1987/stamp-uwsn
(an archived copy with a DOI and the article citation will be added after publication)

## Disclosure
RE-PBR, from which the routing module derives its nearest rule, was proposed in earlier work of the author.

## Licence
The simulation code derives from ns-3 and Aqua-Sim NG and, like them, is distributed under the GNU General Public
License version 2 (see `LICENSE`). The model code is distributed under the same licence. The result files and
figures are released under the Creative Commons Attribution 4.0 International licence (CC BY 4.0).

## Acknowledgments
The routing module is built on Aqua-Sim NG (R. Martin, S. Rajasekaran and Z. Peng, University of Connecticut) and ns-3.

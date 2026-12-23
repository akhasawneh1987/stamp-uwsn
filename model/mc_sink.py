"""Monte Carlo check of the sink closed form p_sk ~ v*Ts*sqrt(rho_s) under the model assumptions
(mc_box.run: reflecting box, static sinks, nearest rule, k=3, K=3, no MAC). Writes results/mc_sink.json."""
import os, sys
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import json, math, sys
from concurrent.futures import ProcessPoolExecutor
import mc_box
N, SIDE, DMAX, R, NS = 2250, 3000.0, 1500.0, 250.0, 200
CASES = [(v, 10.0, Ts) for v in (1.0, 3.0) for Ts in (2.5, 5, 10, 20, 40)]
def one(a):
    v, T, Ts, seed = a
    pdr, tx, dr = mc_box.run(N, SIDE, DMAX, R, v, T, NS, Ts=Ts, n_pkt=1500, seed=seed)
    return dict(v=v, T=T, Ts=Ts, seed=seed, pdr=pdr, sink_stale=dr["sink_stale"], node_stale=dr["node_stale"], void=dr["void"])
if __name__ == "__main__":
    jobs = [(v, T, Ts, s) for (v, T, Ts) in CASES for s in (1, 2, 3)]
    with ProcessPoolExecutor(2) as ex: out = list(ex.map(one, jobs))
    json.dump(out, open(os.path.join(HERE, "..", "results", "mc_sink.json"), "w"), indent=1)

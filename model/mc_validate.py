"""Monte Carlo validation of STAMP under its own assumptions (Section V-A).
Writes ../results/mc_validate.jsonl (one record per seed) and ../results/mc_validate.json
(per-setting mean of the Monte Carlo and the model with and without the one-hop memory)."""
import os, sys
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import json, sys, numpy as np
from concurrent.futures import ProcessPoolExecutor
import mc2, model3
N, side, Dmax, R, dmin, K = 1000, 2000.0, 1500.0, 250.0, 10.0, 3
lam = N / (side * side * Dmax)
SEEDS, NPKT = (1, 2, 3), 1500
set1 = [(r, 0.0, 60, 1, 0) for r in ("greedy", "nearest")] + \
       [(r, v, T, 1, 0) for r in ("greedy", "nearest") for v in (0.3, 1.0, 3.0) for T in (10, 30, 60, 120, 240)]
set2 = [(r, v, T, 3, 2) for r in ("greedy", "nearest") for v in (0.3, 1.0, 3.0) for T in (10, 30, 60, 120)]
extra = [("greedy", 0.3, 60, 3, 0)]                  # k = 3 without fallback (Section VI-C)
SETS = set1 + set2 + extra

def mc_job(a):
    (r, v, T, k, F), s = a
    pdr, tx = mc2.run(N, side, Dmax, R, dmin, v, T, k=k, F=F, K=K, rule=r, n_pkt=NPKT, seed=s)
    return dict(rule=r, v=v, T=T, k=k, F=F, seed=s, pdr=pdr, tx=tx)

def model_job(c):
    r, v, T, k, F = c
    out = dict(rule=r, v=v, T=T, k=k, F=F)
    for mem in (True, False):
        p, x = model3.evaluate(lam, R, dmin, v, T, Dmax, k=k, F=F, K=K, rule=r, memory=mem)[:2]
        out["model_mem" if mem else "model_nomem"] = float(p); out["tx_mem" if mem else "tx_nomem"] = float(x)
    return out

if __name__ == "__main__":
    with ProcessPoolExecutor(2) as ex:
        recs = list(ex.map(mc_job, [(c, s) for c in SETS for s in SEEDS]))
        with open(os.path.join(HERE, "..", "results", "mc_validate.jsonl"), "w") as f:
            for d in recs: f.write(json.dumps(d) + "\n")
        mods = list(ex.map(model_job, SETS))
    rows = []
    for c, m in zip(SETS, mods):
        x = [d for d in recs if (d["rule"], d["v"], d["T"], d["k"], d["F"]) == c]
        m["pdr_mc"] = float(np.mean([d["pdr"] for d in x])); m["tx_mc"] = float(np.mean([d["tx"] for d in x]))
        rows.append(m)
    json.dump(rows, open(os.path.join(HERE, "..", "results", "mc_validate.json"), "w"), indent=1)
    for name, sel in (("k=1,F=0", lambda r: r["k"] == 1), ("k=3,F=2", lambda r: r["k"] == 3 and r["F"] == 2)):
        rr = [r for r in rows if sel(r)]
        for mk in ("model_mem", "model_nomem"):
            e = [abs(r[mk] - r["pdr_mc"]) for r in rr]
            print(name, mk, len(rr), "MAE %.4f max %.4f" % (np.mean(e), max(e)))
            for rule in ("greedy", "nearest"):
                e2 = [abs(r[mk] - r["pdr_mc"]) for r in rr if r["rule"] == rule]
                print("   ", rule, "MAE %.4f max %.4f" % (np.mean(e2), max(e2)))

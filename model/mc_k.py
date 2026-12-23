"""Effect of the expiry rule k on the nearest rule (Section VI-C), Monte Carlo network of Section V-A."""
import os, sys
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import json, numpy as np, mc2, model3
lam = 1000 / (2000 * 2000 * 1500.)
out = []
for k in (1, 3):
    x = [mc2.run(1000, 2000., 1500., 250., 10., 0.3, 60, k=k, F=0, K=3, rule="nearest", n_pkt=1500, seed=s)[0] for s in (1, 2, 3)]
    out.append(dict(rule="nearest", v=0.3, T=60, k=k, F=0, pdr_mc_seeds=x, pdr_mc=float(np.mean(x)),
                    model_mem=float(model3.evaluate(lam, 250., 10., 0.3, 60, 1500., k=k, F=0, K=3, rule="nearest", memory=True)[0])))
json.dump(out, open(os.path.join(HERE, "..", "results", "mc_k.json"), "w"), indent=1); print(out)

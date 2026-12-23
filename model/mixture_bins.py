"""Sensitivity of the meandering-current prediction to the number of regime bins (Section IV-F, Appendix C).
M = 1 is the field-averaged kernel. Uses the collision term of predict_all.json for each setting."""
import json, os, model6
HERE = os.path.dirname(os.path.abspath(__file__))
SIDE, DMAX, R, DMIN, N, S = 3000.0, 1500.0, 250.0, 0.5, 2250, 200
lam, rs = N / (SIDE * SIDE * DMAX), S / SIDE ** 2
pred = {(p["v"], p["T"]): p for p in json.load(open(os.path.join(HERE, "..", "results", "predict_all.json"))) if p["set"] == "v4m"}
out = []
for v, T in [(3.0, 240), (1.0, 240)]:
    q = pred[(v, T)]["q"]
    for M in (1, 6, 10):
        p, x = model6.evaluate_mixture(lam, R, DMIN, T, DMAX, rs, SIDE, v, nbins=M, qh=q)
        out.append(dict(v=v, T=T, M=M, pdr=float(p))); print(out[-1], flush=True)
json.dump(out, open(os.path.join(HERE, "..", "results", "mixture_bins.json"), "w"), indent=1)

import os, sys
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import json, baseline, acoustic
N0, SIDE, DMAX, R, DMIN = 2250, 3000.0, 1500.0, 250.0, 0.5
ps = acoustic.make_psr()
pred = json.load(open(os.path.join(HERE, "..", "results", "predict_all.json"))); out = []
for p in pred:
    lam = p["N"] / (SIDE * SIDE * DMAX); rs = p["S"] / SIDE ** 2
    pb = baseline.p_bar_random(p["v"], p["T"], R) if p["mob"] == "random" else baseline.p_bar_meander(p["T"], R, SIDE, p["v"])
    b, x = baseline.evaluate(lam, R, DMIN, p["T"], DMAX, rs, pb, rule=p["rule"], qh=p["q"], psr=ps if p["ch"] == "acoustic" else None)
    out.append(dict(p, p_bar=pb, base=b)); print(p["set"], p["rule"], p["v"], p["T"], round(p["pdr"], 3), round(b, 3), flush=True)
    json.dump(out, open(os.path.join(HERE, "..", "results", "predict_baseline.json"), "w"), indent=1)

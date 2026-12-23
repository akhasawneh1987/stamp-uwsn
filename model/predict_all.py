"""All model predictions used in the paper, with the analytic collision term (no simulator input)."""
import os, sys
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import json, model4, model6, collide, acoustic
N0, SIDE, DMAX, R, DMIN = 2250, 3000.0, 1500.0, 250.0, 0.5
def lam_of(N): return N / (SIDE * SIDE * DMAX)
def pred(rule, v, T, N=N0, S=200, psr=None, mob="random"):
    lam = lam_of(N); rs = S / SIDE ** 2
    f = (lambda q: model4.evaluate_frozen(lam, R, DMIN, v, T, DMAX, rs, rule=rule, qh=q, psr=psr)) if mob == "random" else \
        (lambda q: model6.evaluate_mixture(lam, R, DMIN, T, DMAX, rs, SIDE, v, qh=q))
    p, x = f(0.95)
    q = collide.q_success(lam, R, T, 0.5, N, x)
    p, x = f(q)
    return dict(rule=rule, v=v, T=T, N=N, S=S, mob=mob, ch="acoustic" if psr else "range", q=q, pdr=p, tx=x)
out = []
ps = acoustic.make_psr()
for ru, v, T in [("nearest",0.0,30),("nearest",0.3,30),("nearest",1.0,30),("nearest",1.0,60),("nearest",3.0,10),
                 ("greedy",0.0,30),("greedy",0.3,30),("greedy",0.3,120),("greedy",1.0,10),("greedy",1.0,30),("greedy",1.0,60),("greedy",3.0,10),("greedy",3.0,30)]:
    out.append(dict(pred(ru, v, T), set="v5")); print("v5",ru,v,T,out[-1]["pdr"],flush=True)
for ru, v, T in [("nearest",0.0,30),("nearest",0.3,30),("nearest",1.0,30),("nearest",1.0,60),("greedy",0.0,30),("greedy",0.3,30),("greedy",1.0,10),("greedy",1.0,30)]:
    out.append(dict(pred(ru, v, T, psr=ps), set="v7"))
for ru, Ts in [("nearest",(10,20,30,60,100,200)),("greedy",(5,10,20,30,60,100))]:
    for T in Ts: out.append(dict(pred(ru, 0.3, T), set="v6"))
for ru, v, T in [("greedy",0.3,30),("nearest",1.0,30)]:
    for N, S in [(1500,200),(3000,200),(2250,100),(2250,400)]:
        out.append(dict(pred(ru, v, T, N=N, S=S), set="v8"))
for v, T in [(0.3,240),(1.0,30),(1.0,120),(1.0,240),(3.0,30),(3.0,120),(3.0,240)]:
    out.append(dict(pred("nearest", v, T, mob="meander"), set="v4m"))
    print("meander", v, T, out[-1]["pdr"], flush=True)
    json.dump(out, open(os.path.join(HERE, "..", "results", "predict_all.json"), "w"), indent=1)
json.dump(out, open(os.path.join(HERE, "..", "results", "predict_all.json"), "w"), indent=1)
print("done", len(out))

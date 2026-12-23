"""Numbers of the sink hello period study: model error, log-slopes, and the closed form against
Monte Carlo and a simpler alternative."""
import os, json, math, collections, statistics as st
HERE = os.path.dirname(os.path.abspath(__file__))
RS = math.sqrt(200 / 3000 ** 2); R = 250.0
D = collections.defaultdict(list)
for l in open(os.path.join(HERE,"sink.jsonl")):
    d = json.loads(l); D[(d["v"], d["T"], d["Ts"])].append(d["pdr"])
P = {(p["v"], p["T"], p["Ts"]): p["pdr"] for p in json.load(open(os.path.join(HERE,"pred_sink.json")))}
err = [abs(st.mean(D[k]) - P[k]) for k in D if k in P]
print(f"settings {len(err)}  model MAE {sum(err)/len(err):.4f}  max {max(err):.4f}")
def slope(f, v, T):
    xs, ys = [], []
    for Ts in (2.5, 5, 10, 20, 40):
        if (v, T, Ts) in D and (v, T, Ts) in P: xs.append(v * Ts); ys.append(math.log(f((v, T, Ts))))
    mx, my = sum(xs) / len(xs), sum(ys) / len(ys)
    return -sum((x - mx) * (y - my) for x, y in zip(xs, ys)) / sum((x - mx) ** 2 for x in xs)
for v, T in [(1.0, 10), (1.0, 30), (3.0, 10), (3.0, 30), (0.3, 30)]:
    print(f"v={v} T={T}  slope Aqua-Sim {slope(lambda k: st.mean(D[k]), v, T):.5f}  model {slope(lambda k: P[k], v, T):.5f}")
print(f"closed form sqrt(rho_s) = {RS:.5f} per m;  uniform-ball alternative 3/(8R) = {3/(8*R):.5f} per m")
M = collections.defaultdict(list)
for d in json.load(open(os.path.join(HERE,"mc_sink.json"))): M[(d["v"], d["Ts"])].append(d)
print("Monte Carlo: loss among packets that reach a sink entry, against 1-exp(-v Ts sqrt(rho_s)) and the ball alternative")
for k in sorted(M):
    L = M[k]; pdr = st.mean(x["pdr"] for x in L); ss = st.mean(x["sink_stale"] for x in L)
    c = ss / (pdr + ss); x = k[0] * k[1]
    print(f"  v={k[0]} Ts={k[1]}: MC {c:.4f}  closed {1-math.exp(-x*RS):.4f}  ball {1-math.exp(-x*3/(8*R)):.4f}")

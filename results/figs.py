"""Figures and summary numbers for the hello-model paper. Run from hello-paper/."""
import json, collections, sys
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

sys.path.insert(0, "/home/claude/hello-model")
import model

HM = "/home/claude/hello-model/"
C = ["#2a78d6", "#eb6834", "#1baf7a", "#eda100"]   # validated categorical order
MK = ["o", "s", "^", "D"]
INK, INK2, GRID = "#0b0b0b", "#52514e", "#e4e3df"
plt.rcParams.update({
    "font.family": "serif", "font.size": 9, "axes.labelsize": 9, "legend.fontsize": 8,
    "xtick.labelsize": 8, "ytick.labelsize": 8, "axes.edgecolor": INK2, "axes.labelcolor": INK,
    "xtick.color": INK2, "ytick.color": INK2, "axes.grid": True, "grid.color": GRID,
    "grid.linewidth": 0.6, "axes.spines.top": False, "axes.spines.right": False,
    "lines.linewidth": 1.6, "lines.markersize": 5, "legend.frameon": False,
    "savefig.bbox": "tight", "savefig.pad_inches": 0.02})
summary = {}


def jl(path):
    return [json.loads(l) for l in open(path)]


# ---------------- Fig. 2: model vs Monte Carlo (torus, v1 assumptions) ----------------
val = json.load(open(HM + "validate.json"))
N, side, Dmax, R, dmin = 1000, 2000.0, 1500.0, 250.0, 10.0
lam = N / (side * side * Dmax)
Tg = np.array([10, 15, 20, 30, 45, 60, 90, 120, 180, 240])
fig, axs = plt.subplots(1, 2, figsize=(7.0, 2.7), sharey=True)
for ax, rule, title in zip(axs, ["greedy", "nearest"], ["(a) Greedy (largest depth advance)", "(b) Nearest shallower neighbour"]):
    for ci, v in enumerate([0.3, 1.0, 3.0]):
        line = [model.evaluate(lam, R, dmin, v, T, Dmax, rule)[0] for T in Tg]
        ax.plot(Tg, line, color=C[ci], label=f"model, v = {v:g} m/s")
        pts = [(r["T"], r["pdr_mc"]) for r in val if r["rule"] == rule and r["v"] == v]
        if pts:
            x, y = zip(*sorted(pts))
            ax.plot(x, y, MK[ci], color=C[ci], mfc="white", mew=1.4, ls="none", label=f"Monte Carlo, v = {v:g} m/s")
    st = [r["pdr_mc"] for r in val if r["rule"] == rule and r["v"] == 0.0]
    ax.axhline(model.evaluate(lam, R, dmin, 0.0, 60, Dmax, rule)[0], color=INK2, lw=0.9, ls="--")
    ax.text(11, model.evaluate(lam, R, dmin, 0.0, 60, Dmax, rule)[0] + 0.02, "static", color=INK2, fontsize=7.5)
    ax.set_xscale("log"); ax.set_xticks([10, 30, 60, 120, 240]); ax.set_xticklabels(["10", "30", "60", "120", "240"])
    ax.set_xlabel("Hello period T (s)"); ax.set_title(title, fontsize=9, color=INK, loc="left")
axs[0].set_ylabel("Packet delivery ratio"); axs[0].set_ylim(0, 1.02)
h, l = axs[0].get_legend_handles_labels()
fig.legend(h, l, ncol=3, loc="upper center", bbox_to_anchor=(0.5, -0.02))
fig.savefig("figs/Figure_2.pdf")
err = [abs(r["pdr_model"] - r["pdr_mc"]) for r in val]
summary["mc_v1"] = dict(n=len(val), mean=float(np.mean(err)), max=float(max(err)))
plt.close(fig)

# ---------------- Fig. 3: collapse on vT ----------------
fig, ax = plt.subplots(figsize=(3.5, 2.7))
xs = np.geomspace(2, 400, 40)
for ci, rule in enumerate(["greedy", "nearest"]):
    ax.plot(xs / R, [model.evaluate(lam, R, dmin, 1.0, x, Dmax, rule)[0] for x in xs], color=C[ci], label=f"model, {rule}")
    for vi, v in enumerate([0.3, 1.0, 3.0]):
        pts = [(r["v"] * r["T"] / R, r["pdr_mc"]) for r in val if r["rule"] == rule and r["v"] == v]
        x, y = zip(*sorted(pts))
        ax.plot(x, y, MK[vi + 1], color=C[ci], mfc="white", mew=1.2, ls="none",
                label=f"MC, v = {v:g} m/s" if ci == 0 else None)
ax.set_xscale("log"); ax.set_xlabel("Drift per hello period, vT/R"); ax.set_ylabel("Packet delivery ratio")
ax.set_ylim(0, 1.02); ax.legend(loc="lower left")
fig.savefig("figs/Figure_3.pdf"); plt.close(fig)

# ---------------- Fig. 4: closed form vs full model (greedy, k = 1) ----------------
zc, w, q = model.hop_kernel(lam, R, dmin, 0.0, 60, "greedy")
pv = w.sum(); Ez = (w * zc).sum() / pv; Einv = (w / np.sqrt(R ** 2 - zc ** 2)).sum() / pv
p0 = model.evaluate(lam, R, dmin, 0.0, 60, Dmax, "greedy")[0]
d = np.linspace(0, Dmax, 3001); H = np.where(d > R, np.ceil((d - R) / Ez), 0)
vts = np.array([2, 5, 10, 20, 40, 60, 80, 120])
cf = [p0 * np.mean((1 - min(1, 4 * x / np.pi ** 2 * Einv)) ** H) for x in vts]
full = [model.evaluate(lam, R, dmin, 1.0, x, Dmax, "greedy")[0] for x in vts]
near = [model.evaluate(lam, R, dmin, 1.0, x, Dmax, "nearest")[0] for x in vts]
fig, ax = plt.subplots(figsize=(3.5, 2.6))
ax.plot(vts, full, color=C[0], label="greedy, full model")
ax.plot(vts, cf, "o", color=C[0], mfc="white", mew=1.4, label="greedy, closed form")
ax.plot(vts, near, color=C[1], ls="-", label="nearest, full model")
ax.set_xlabel("Drift per hello period vT (m)"); ax.set_ylabel("Packet delivery ratio"); ax.set_ylim(0, 1.02)
ax.legend(loc="lower left")
fig.savefig("figs/Figure_4.pdf"); plt.close(fig)
summary["closed_form"] = dict(vt=vts.tolist(), cf=[round(x, 3) for x in cf], full=[round(x, 3) for x in full],
                              Ez=float(Ez), ERinv=float(Einv * R), p0=float(p0))

# ---------------- Fig. 5: Aqua-Sim parity ----------------
pred = json.load(open(HM + "ns3/predict_all.json"))
def mean_by(rows, keys):
    g = collections.defaultdict(list)
    for r in rows: g[tuple(r[k] for k in keys)].append(r["pdr"])
    return {k: (float(np.mean(v)), float(np.std(v)), len(v)) for k, v in g.items()}
sets = []
v5 = mean_by(jl(HM + "ns3/v5.jsonl"), ["rule", "v", "T"])
v7 = mean_by(jl(HM + "ns3/v7.jsonl"), ["rule", "v", "T"])
v8 = mean_by(jl(HM + "ns3/v8.jsonl"), ["rule", "N", "S"])
v4 = mean_by([r for r in jl(HM + "ns3/v4.jsonl") if r["mob"] == "meander"], ["v", "T"])
rows = []
for p in pred:
    if p["set"] == "v5": a = v5.get((p["rule"], p["v"], p["T"]))
    elif p["set"] == "v7": a = v7.get((p["rule"], p["v"], p["T"]))
    elif p["set"] == "v8": a = v8.get((p["rule"], p["N"], p["S"]))
    elif p["set"] == "v4m": a = v4.get((p["v"], p["T"]))
    else: continue
    if a: rows.append(dict(p, aqua=a[0], sd=a[1], n=a[2]))
labels = {"v5": "random drift, range channel", "v7": "random drift, acoustic channel",
          "v4m": "meandering current", "v8": "density and sink count"}
from scipy.stats import t as tdist
base = {(b["set"], b["rule"], b["v"], b["T"], b["N"], b["S"]): b["base"] for b in json.load(open(HM + "ns3/predict_baseline.json"))}
for r in rows:
    r["base"] = base[(r["set"], r["rule"], r["v"], r["T"], r["N"], r["S"])]
    r["ci"] = float(tdist.ppf(0.975, r["n"] - 1) * r["sd"] * np.sqrt(r["n"] / (r["n"] - 1)) / np.sqrt(r["n"]))
fig, axs = plt.subplots(1, 2, figsize=(7.0, 3.5), sharey=True)
for ax, key, title in zip(axs, ["pdr", "base"], ["(a) Proposed model", "(b) Average-neighbour estimate"]):
    ax.fill_between([0, 1], [-0.05, 0.95], [0.05, 1.05], color=GRID, alpha=0.6, lw=0, label="±0.05")
    ax.plot([0, 1], [0, 1], color=INK2, lw=0.9)
    for i, s_ in enumerate(["v5", "v7", "v4m", "v8"]):
        rr = [r for r in rows if r["set"] == s_]
        ax.errorbar([r[key] for r in rr], [r["aqua"] for r in rr], yerr=[r["ci"] for r in rr], fmt=MK[i], color=C[i],
                    mfc="white" if i % 2 else C[i], mew=1.3, ms=4.5, elinewidth=0.8, capsize=1.5, ls="none", label=labels[s_])
    ax.set_xlim(0.1, 1.0); ax.set_ylim(0.1, 1.0); ax.set_aspect("equal")
    ax.set_xlabel("Predicted PDR"); ax.set_title(title, fontsize=9, color=INK, loc="left")
axs[0].set_ylabel("Aqua-Sim NG PDR"); axs[0].legend(loc="upper left", fontsize=7)
fig.savefig("figs/Figure_5.pdf"); plt.close(fig)
for s_ in ["v5", "v7", "v4m", "v8"]:
    rr = [r for r in rows if r["set"] == s_]
    e = [r["aqua"] - r["pdr"] for r in rr]; eb = [r["aqua"] - r["base"] for r in rr]
    summary["aqua_" + s_] = dict(n=len(rr), mean=float(np.mean(np.abs(e))), max=float(np.max(np.abs(e))), bias=float(np.mean(e)),
                                 bmean=float(np.mean(np.abs(eb))), bmax=float(np.max(np.abs(eb))), bbias=float(np.mean(eb)))
for ru in ["greedy", "nearest"]:
    rr = [r for r in rows if r["rule"] == ru]
    summary["rule_" + ru] = dict(n=len(rr), mean=float(np.mean([abs(r["aqua"] - r["pdr"]) for r in rr])),
                                 bmean=float(np.mean([abs(r["aqua"] - r["base"]) for r in rr])),
                                 bbias=float(np.mean([r["aqua"] - r["base"] for r in rr])))
summary["ci"] = dict(mean=float(np.mean([r["ci"] for r in rows])), max=float(np.max([r["ci"] for r in rows])),
                     inside=int(sum(abs(r["aqua"] - r["pdr"]) <= r["ci"] for r in rows)),
                     within_ci_or_005=int(sum(abs(r["aqua"] - r["pdr"]) <= max(r["ci"], 0.05) for r in rows)),
                     nseeds=sorted(set(r["n"] for r in rows)))
summary["base_all"] = dict(mean=float(np.mean([abs(r["aqua"] - r["base"]) for r in rows])),
                           max=float(np.max([abs(r["aqua"] - r["base"]) for r in rows])))
allerr = [abs(r["aqua"] - r["pdr"]) for r in rows]
summary["aqua_all"] = dict(n=len(rows), mean=float(np.mean(allerr)), max=float(np.max(allerr)))
for r in rows:
    if r["rule"] == "greedy":
        summary.setdefault("greedy_err", []).append(abs(r["aqua"] - r["pdr"]))
summary["greedy_mean"] = float(np.mean(summary.pop("greedy_err")))
json.dump(rows, open("aqua_rows.json", "w"), indent=1)

# ---------------- Fig. 6: design example at 0.3 m/s ----------------
v6 = collections.defaultdict(list)
for r in jl(HM + "ns3/v6.jsonl"): v6[(r["rule"], r["T"])].append(r)
fig, axs = plt.subplots(1, 2, figsize=(7.0, 2.6))
for ci, rule in enumerate(["nearest", "greedy"]):
    Ts = sorted(T for (ru, T) in v6 if ru == rule)
    aq = [np.mean([x["pdr"] for x in v6[(rule, T)]]) for T in Ts]
    J = [np.mean([x["J_per_deliv"] for x in v6[(rule, T)]]) for T in Ts]
    md = [next(p["pdr"] for p in pred if p["set"] == "v6" and p["rule"] == rule and p["T"] == T) for T in Ts]
    axs[0].plot(Ts, md, color=C[ci], label=f"model, {rule}")
    ci95 = [tdist.ppf(0.975, len(v6[(rule, T)]) - 1) * np.std([x["pdr"] for x in v6[(rule, T)]], ddof=1) / np.sqrt(len(v6[(rule, T)])) for T in Ts]
    axs[0].errorbar(Ts, aq, yerr=ci95, fmt=MK[ci], color=C[ci], mfc="white", mew=1.4, elinewidth=0.8, capsize=1.5, ls="none", label=f"Aqua-Sim, {rule}")
    tx = [next(p["tx"] for p in pred if p["set"] == "v6" and p["rule"] == rule and p["T"] == T) for T in Ts]
    lam6 = 2250 / (9e6 * 1500); ef = 0.0512 * (2.0 + 4 / 3 * np.pi * lam6 * 250 ** 3 * 0.75)
    Em = [ef * (2250 / T + 0.5 * x) / (0.5 * p) * (max(100, 3 * T + 50) + 1400) / 1400 for T, x, p in zip(Ts, tx, md)]
    axs[1].plot(Ts, Em, color=C[ci], label=f"model, {rule}")
    axs[1].plot(Ts, J, MK[ci], color=C[ci], mfc="white", mew=1.4, ls="none", label=f"Aqua-Sim, {rule}")
    summary.setdefault("energy_err", []).extend([abs(e / j - 1) for e, j, T in zip(Em, J, Ts) if T >= 20])
    summary["design_" + rule] = dict(T=Ts, aqua=[round(x, 3) for x in aq], model=[round(x, 3) for x in md], J=[round(x, 1) for x in J])
for ax in axs:
    ax.set_xscale("log"); ax.set_xticks([5, 10, 20, 30, 60, 100, 200]); ax.set_xticklabels(["5", "10", "20", "30", "60", "100", "200"])
    ax.set_xlabel("Hello period T (s)")
axs[0].set_ylabel("Packet delivery ratio"); axs[0].set_ylim(0.3, 1.0); axs[0].legend(loc="lower left", fontsize=7.5)
axs[0].set_title("(a) Delivery", fontsize=9, loc="left")
axs[1].set_ylabel("Energy per delivered packet (J)"); axs[1].set_ylim(0, 620); axs[1].legend(loc="upper right", fontsize=7.5)
axs[1].set_title("(b) Energy", fontsize=9, loc="left")
fig.savefig("figs/Figure_6.pdf"); plt.close(fig)

summary["energy_err"] = float(max(summary["energy_err"]))
json.dump(summary, open("summary.json", "w"), indent=1)
print(json.dumps(summary, indent=1))

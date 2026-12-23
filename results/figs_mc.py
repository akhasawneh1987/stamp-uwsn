"""Figures 2-4 and the Monte Carlo numbers of Section V-A, from mc_validate.json (written by model/mc_validate.py).
The model is STAMP as described in the article (model3 with the one-hop memory). Run from results/."""
import json, os, sys
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from scipy.optimize import brentq
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "model"))
import model3

C = ["#2a78d6", "#eb6834", "#1baf7a", "#eda100"]
MK = ["o", "s", "^", "D"]
INK, INK2, GRID = "#0b0b0b", "#52514e", "#e4e3df"
plt.rcParams.update({
    "font.family": "serif", "font.size": 9, "axes.labelsize": 9, "legend.fontsize": 8,
    "xtick.labelsize": 8, "ytick.labelsize": 8, "axes.edgecolor": INK2, "axes.labelcolor": INK,
    "xtick.color": INK2, "ytick.color": INK2, "axes.grid": True, "grid.color": GRID,
    "grid.linewidth": 0.6, "axes.spines.top": False, "axes.spines.right": False,
    "lines.linewidth": 1.6, "lines.markersize": 5, "legend.frameon": False,
    "savefig.bbox": "tight", "savefig.pad_inches": 0.02})
os.makedirs(os.path.join(HERE, "figs"), exist_ok=True)
N, side, Dmax, R, dmin = 1000, 2000.0, 1500.0, 250.0, 10.0
lam = N / (side * side * Dmax)
ev = lambda v, T, rule: model3.evaluate(lam, R, dmin, v, T, Dmax, k=1, F=0, K=3, rule=rule, memory=True)[0]
val = [r for r in json.load(open(os.path.join(HERE, "mc_validate.json"))) if r["k"] == 1]
out = {}

# Fig. 2
Tg = np.array([10, 15, 20, 30, 45, 60, 90, 120, 180, 240])
fig, axs = plt.subplots(1, 2, figsize=(7.0, 2.7), sharey=True)
for ax, rule, title in zip(axs, ["greedy", "nearest"], ["(a) Greedy (largest depth advance)", "(b) Nearest shallower neighbour"]):
    for ci, v in enumerate([0.3, 1.0, 3.0]):
        ax.plot(Tg, [ev(v, T, rule) for T in Tg], color=C[ci], label=f"STAMP, v = {v:g} m/s")
        x, y = zip(*sorted((r["T"], r["pdr_mc"]) for r in val if r["rule"] == rule and r["v"] == v))
        ax.plot(x, y, MK[ci], color=C[ci], mfc="white", mew=1.4, ls="none", label=f"Monte Carlo, v = {v:g} m/s")
    p0 = ev(0.0, 60, rule)
    ax.axhline(p0, color=INK2, lw=0.9, ls="--"); ax.text(11, p0 + 0.02, "static", color=INK2, fontsize=7.5)
    ax.set_xscale("log"); ax.set_xticks([10, 30, 60, 120, 240]); ax.set_xticklabels(["10", "30", "60", "120", "240"])
    ax.set_xlabel("Hello period T (s)"); ax.set_title(title, fontsize=9, color=INK, loc="left")
axs[0].set_ylabel("Packet delivery ratio"); axs[0].set_ylim(0, 1.02)
h, l = axs[0].get_legend_handles_labels()
fig.legend(h, l, ncol=3, loc="upper center", bbox_to_anchor=(0.5, -0.02))
fig.savefig(os.path.join(HERE, "figs", "Figure_2.pdf")); plt.close(fig)

# Fig. 3
fig, ax = plt.subplots(figsize=(3.5, 2.7))
xs = np.geomspace(2, 400, 40)
for ci, rule in enumerate(["greedy", "nearest"]):
    ax.plot(xs / R, [ev(1.0, x, rule) for x in xs], color=C[ci], label=f"STAMP, {rule}")
    for vi, v in enumerate([0.3, 1.0, 3.0]):
        x, y = zip(*sorted((r["v"] * r["T"] / R, r["pdr_mc"]) for r in val if r["rule"] == rule and r["v"] == v))
        ax.plot(x, y, MK[vi + 1], color=C[ci], mfc="white", mew=1.2, ls="none", label=f"MC, v = {v:g} m/s" if ci == 0 else None)
    out["vT_R_at_0.9_" + rule] = brentq(lambda u: ev(1.0, u * R, rule) - 0.9, 0.002, 1.5)
ax.set_xscale("log"); ax.set_xlabel("Drift per hello period, vT/R"); ax.set_ylabel("Packet delivery ratio")
ax.set_ylim(0, 1.02); ax.legend(loc="lower left")
fig.savefig(os.path.join(HERE, "figs", "Figure_3.pdf")); plt.close(fig)

# Fig. 4: closed form (eq. pdrcf) against the full model, greedy rule
S = model3.samples(R, dmin, 0.0, 60, 1)
zc, w = model3.kernel(S, lam, R, dmin, 0, 3, "greedy")[:2]
pv = w.sum(); Ez = (w * zc).sum() / pv; Einv = (w / np.sqrt(R ** 2 - zc ** 2)).sum() / pv
p0 = ev(0.0, 60, "greedy")
d = np.linspace(0, Dmax, 3001); H = np.where(d > R, np.ceil((d - R) / Ez), 0)
vts = np.array([2, 5, 10, 20, 40, 60, 80, 120])
cf = [p0 * np.mean((1 - min(1, 4 * x / np.pi ** 2 * Einv)) ** H) for x in vts]
full = [ev(1.0, x, "greedy") for x in vts]
near = [ev(1.0, x, "nearest") for x in vts]
fig, ax = plt.subplots(figsize=(3.5, 2.6))
ax.plot(vts, full, color=C[0], label="greedy, full model")
ax.plot(vts, cf, "o", color=C[0], mfc="white", mew=1.4, label="greedy, closed form")
ax.plot(vts, near, color=C[1], label="nearest, full model")
ax.set_xlabel("Drift per hello period vT (m)"); ax.set_ylabel("Packet delivery ratio"); ax.set_ylim(0, 1.02)
ax.legend(loc="lower left")
fig.savefig(os.path.join(HERE, "figs", "Figure_4.pdf")); plt.close(fig)
out["closed_form"] = dict(vt=vts.tolist(), cf=[round(x, 4) for x in cf], full=[round(x, 4) for x in full],
                          diff=[round(abs(a - b), 4) for a, b in zip(cf, full)], Ez=float(Ez), ERinv=float(Einv * R), p0=float(p0))
json.dump(out, open(os.path.join(HERE, "mc_summary.json"), "w"), indent=1)
print(json.dumps(out, indent=1))

"""Model v4: v3 + discrete static surface sinks (Poisson, areal density rho_s).

Sinks send hellos every Ts s; a sensor prefers a sink whenever a sink entry is in its table and
picks the nearest one.  Sink entries form a 2-D marked Poisson process (stored horizontal position,
slot m, age) seen at height d; the relative drift is the sensor's own velocity.  A stale sink entry
that fails is a drop after K+1 attempts (no fallback), as in RE-PBR.
"""
import numpy as np
from scipy.stats import qmc
import model3


def sink_terms(R, d, v, Ts, ks, rho_s, n=2 ** 14, seed=5, nb=60, psr=None, K=3):
    rho = np.sqrt(max(R ** 2 - d ** 2, 0.0))
    if rho <= 0:
        return 0.0, 0.0
    s = qmc.Sobol(4, scramble=True, seed=seed).random(n)
    rh = rho * np.sqrt(s[:, 0]); ph = 2 * np.pi * s[:, 1]
    yx, yy = rh * np.cos(ph), rh * np.sin(ph)
    a0 = Ts * s[:, 2]; beta = 2 * np.pi * s[:, 3]
    m = np.arange(n) % ks
    wx, wy = v * np.cos(beta), v * np.sin(beta)
    P = (lambda dd: np.ones_like(dd)) if psr is None else psr
    w = P(np.sqrt(rh ** 2 + d ** 2))
    for mp in range(ks - 1):
        lag = (m - mp) * Ts
        h2 = (yx + wx * lag) ** 2 + (yy + wy * lag) ** 2
        w = w * np.where(m > mp, np.where(h2 > rho ** 2, 1.0, 1 - P(np.sqrt(h2 + d ** 2))), 1.0)
    age = a0 + m * Ts
    h2 = (yx + wx * age) ** 2 + (yy + wy * age) ** 2
    succ = np.where(h2 <= rho ** 2, 1 - (1 - P(np.sqrt(h2 + d ** 2))) ** (K + 1), 0.0)
    wgt = w * np.pi * rho ** 2 * ks / n * rho_s
    edges = np.quantile(rh, np.linspace(0, 1, nb + 1))
    b = np.clip(np.searchsorted(edges, rh, side="right") - 1, 0, nb - 1)
    ls = np.bincount(b, wgt * succ, nb); lf = np.bincount(b, wgt * (1 - succ), nb)
    L = np.concatenate([[0], np.cumsum(ls + lf)])[:-1]
    p_succ = float(((1 - np.exp(-ls)) * np.exp(-L)).sum())
    p_any = float(1 - np.exp(-(ls + lf).sum()))
    return p_any, p_succ


def evaluate(lam, R, d_min, v, T, Dmax, rho_s, k=3, F=0, K=3, rule="nearest", Ts=20.0, ks=3,
             dd=2.0, memory=True):
    S = model3.samples(R, d_min, v, T, k)
    zc, g1, txs1, txf1, prob = model3.kernel(S, lam, R, d_min, F, K, rule)
    if memory:
        th = model3.thinning(S, prob, rule, R)
        _, g2, txs2, txf2, _ = model3.kernel(S, lam, R, d_min, F, K, rule, thin=th)
    else:
        g2, txs2, txf2 = g1, txs1, txf1
    nd = int(Dmax / dd) + 1
    depth = np.arange(nd) * dd
    sk = {}
    for i in range(nd):
        if depth[i] <= R:
            key = round(depth[i] / 10) * 10
            if key not in sk:
                sk[key] = sink_terms(R, max(key, 1.0), v, Ts, ks, rho_s)
    steps = np.maximum(1, np.round(zc / dd).astype(int))
    out = {}
    for tag, (g, txs, txf) in {"first": (g1, txs1, txf1), "later": (g2, txs2, txf2)}.items():
        out[tag] = (g, txs, txf)
    S1 = np.zeros(nd); S2 = np.zeros(nd); X1 = np.zeros(nd); X2 = np.zeros(nd)
    for i in range(nd):
        j = np.maximum(i - steps, 0)
        valid = (i - steps) >= 0                      # cannot rise above the surface
        hop2 = np.sum(g2 * S2[j] * valid); hx2 = np.sum((txs2 + g2 * X2[j]) * valid) + txf2
        hop1 = np.sum(g1 * S2[j] * valid); hx1 = np.sum((txs1 + g1 * X2[j]) * valid) + txf1
        if depth[i] <= R:
            pa, ps = sk[round(depth[i] / 10) * 10]
            sx = ps * 1 + (pa - ps) * (K + 1)
            S2[i] = ps + (1 - pa) * hop2; X2[i] = sx + (1 - pa) * hx2
            S1[i] = ps + (1 - pa) * hop1; X1[i] = sx + (1 - pa) * hx1
        else:
            S2[i], X2[i], S1[i], X1[i] = hop2, hx2, hop1, hx1
    return float(S1.mean()), float(X1.mean())


def evaluate_frozen(lam, R, d_min, v, T, Dmax, rho_s, k=3, F=0, K=3, rule="nearest", Ts=20.0, ks=3,
                    dd=2.0, memory=True, nds=40, stale=True, qh=1.0, psr=None):
    """Like evaluate(), but the horizontal distance D_s to the nearest sink is frozen while the
    packet climbs the last R metres (sink coverage is spatially correlated along the path):
    a sink becomes usable once rho(d) = sqrt(R^2 - d^2) >= D_s."""
    S = model3.samples(R, d_min, v, T, k, qh=qh, psr=psr, K=K)
    zc, g1, txs1, txf1, prob = model3.kernel(S, lam, R, d_min, F, K, rule)
    if memory:
        th = model3.thinning(S, prob, rule, R)
        _, g2, txs2, txf2, _ = model3.kernel(S, lam, R, d_min, F, K, rule, thin=th)
    else:
        g2, txs2, txf2 = g1, txs1, txf1
    nd = int(Dmax / dd) + 1
    depth = np.arange(nd) * dd
    steps = np.maximum(1, np.round(zc / dd).astype(int))
    # nearest-sink horizontal distance: P(D_s > r) = exp(-rho_s pi r^2); bins up to R, plus "none"
    r_edges = np.linspace(0, R, nds + 1)
    cdf = 1 - np.exp(-rho_s * np.pi * r_edges ** 2)
    pr = np.diff(cdf); rmid = 0.5 * (r_edges[1:] + r_edges[:-1])
    p_none = np.exp(-rho_s * np.pi * R ** 2)
    # staleness of the sink link given that a sink is usable: success fraction near d
    cache = {}
    def sink_ok(dv):
        """(success prob. when a sink is usable now, prob. of a stale sink entry when none is)."""
        key = round(dv / 10) * 10
        if key not in cache:
            pa, ps = sink_terms(R, max(key, 1.0), v, Ts, ks, rho_s, psr=psr, K=K)
            u = 1 - np.exp(-rho_s * np.pi * max(R ** 2 - key ** 2, 0))
            q = min(1.0, ps / u) if u > 0 else 1.0
            st = max(0.0, pa - u) / (1 - u) if (stale and u < 1) else 0.0
            cache[key] = (q, st)
        return cache[key]
    iR = int(R / dd)
    # near-surface recursion for each D_s bin (and the no-sink case), later-hop kernel
    def near(dsr):
        Sn = np.zeros(iR + 1); Xn = np.zeros(iR + 1)
        for i in range(iR + 1):
            dv = depth[i]
            usable = dsr is not None and np.sqrt(max(R ** 2 - dv ** 2, 0)) >= dsr
            q, st = sink_ok(dv)
            if usable:
                Sn[i] = q; Xn[i] = q + (1 - q) * (K + 1)
                continue
            j = i - steps; valid = j >= 0; jj = np.maximum(j, 0)
            Sn[i] = (1 - st) * np.sum(g2 * Sn[jj] * valid)
            Xn[i] = st * (K + 1) + (1 - st) * (np.sum((txs2 + g2 * Xn[jj]) * valid) + txf2)
        return Sn, Xn
    Snear = np.zeros(iR + 1); Xnear = np.zeros(iR + 1)
    for p, r in zip(pr, rmid):
        a, b = near(r); Snear += p * a; Xnear += p * b
    a, b = near(None); Snear += p_none * a; Xnear += p_none * b
    S2 = np.zeros(nd); X2 = np.zeros(nd); S1 = np.zeros(nd); X1 = np.zeros(nd)
    S2[:iR + 1] = Snear; X2[:iR + 1] = Xnear; S1[:iR + 1] = Snear; X1[:iR + 1] = Xnear
    for i in range(iR + 1, nd):
        j = np.maximum(i - steps, 0)
        S2[i] = np.sum(g2 * S2[j]); X2[i] = np.sum(txs2 + g2 * X2[j]) + txf2
        S1[i] = np.sum(g1 * S2[j]); X1[i] = np.sum(txs1 + g1 * X2[j]) + txf1
    return float(S1.mean()), float(X1.mean())

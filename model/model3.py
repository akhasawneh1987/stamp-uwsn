"""Model v3: v2 + one-hop memory of the known-empty region.

When sender i hands the packet to j, part of j's candidate region is known to hold no (stored)
entries: nearest rule -> nodes closer to i than j; greedy rule -> nodes in i's ball shallower than j.
Hops after the first use an entry intensity thinned by the probability that a point lies in that
region, averaged over the geometry u = j - i of a successful previous hop (mean-field memory).
"""
import numpy as np
from scipy.stats import qmc, poisson


def samples(R, d_min, v, T, k, n=2 ** 17, seed=1, qh=1.0, psr=None, K=3):
    s = qmc.Sobol(6, scramble=True, seed=seed).random(n)
    z = d_min + (R - d_min) * s[:, 0]
    rh = R * np.sqrt(s[:, 1]); ph = 2 * np.pi * s[:, 2]
    keep = rh ** 2 + z ** 2 <= R ** 2
    vol = np.pi * R ** 2 * (R - d_min)
    a0 = T * s[:, 3]
    psi = 2 * np.pi * s[:, 4]; beta = 2 * np.pi * s[:, 5]
    m = np.arange(n) % k
    wmag = 2 * v * np.abs(np.sin(psi / 2))
    wx, wy = wmag * np.cos(beta), wmag * np.sin(beta)
    yx, yy = rh * np.cos(ph), rh * np.sin(ph)
    rho2 = R ** 2 - z ** 2
    P = (lambda d: np.ones_like(d)) if psr is None else psr
    d0 = np.sqrt(rh ** 2 + z ** 2)
    w = keep.astype(float) * qh * P(d0)            # slot m itself was received
    for mp in range(k - 1):
        lag = (m - mp) * T
        h2 = (yx + wx * lag) ** 2 + (yy + wy * lag) ** 2
        out = h2 > rho2
        miss = np.where(out, 1.0, 1.0 - qh * P(np.sqrt(h2 + z ** 2)))   # out of range or lost
        w = w * np.where(m > mp, miss, 1.0)
    age = a0 + m * T
    h2 = (yx + wx * age) ** 2 + (yy + wy * age) ** 2
    succ = np.where(h2 <= rho2, 1 - (1 - P(np.sqrt(h2 + z ** 2))) ** (K + 1), 0.0)
    return dict(x=yx, y=yy, z=z, dist=np.sqrt(rh ** 2 + z ** 2), w=w * vol * k / n, succ=succ)


def kernel(S, lam, R, d_min, F, K, rule, thin=None, nb=200, nz=100):
    wgt = S["w"] if thin is None else S["w"] * (1 - thin)
    succ, z = S["succ"], S["z"]
    key = -z if rule == "greedy" else S["dist"]
    pos = wgt > 0
    edges = np.quantile(key[pos], np.linspace(0, 1, nb + 1))
    b = np.clip(np.searchsorted(edges, key, side="right") - 1, 0, nb - 1)
    lam_s = lam * np.bincount(b, wgt * succ, nb)
    lam_f = lam * np.bincount(b, wgt * (1 - succ), nb)
    zb = np.clip(((z - d_min) / (R - d_min) * nz).astype(int), 0, nz - 1)
    H = np.zeros((nb, nz)); np.add.at(H, (b, zb), wgt * succ)
    H = H / np.maximum(H.sum(1, keepdims=True), 1e-300)
    Ls = np.concatenate([[0], np.cumsum(lam_s)])[:-1]
    Lf = np.concatenate([[0], np.cumsum(lam_f)])[:-1]
    psb = (1 - np.exp(-lam_s)) * np.exp(-Ls) * poisson.cdf(F, Lf)
    n = np.arange(F + 1)
    pm = poisson.pmf(n[None, :], Lf[:, None])
    e_fail = (pm * n).sum(1) / np.maximum(pm.sum(1), 1e-300)
    g = (psb[:, None] * H).sum(0)
    txs = ((psb * (1 + (K + 1) * e_fail))[:, None] * H).sum(0)
    p_exh = np.exp(-lam_s.sum()) * poisson.pmf(n, lam_f.sum())
    p_max = max(0.0, 1 - psb.sum() - p_exh.sum())
    txf = (p_exh * n * (K + 1)).sum() + p_max * (F + 1) * (K + 1)
    # previous-hop geometry for the memory term: sample successful chosen entries
    prob = (psb[b] / np.maximum(np.bincount(b, wgt * succ, nb)[b], 1e-300)) * wgt * succ
    zc = d_min + (np.arange(nz) + 0.5) / nz * (R - d_min)
    return zc, g, txs, txf, prob


def thinning(S, prob, rule, R, n_u=300, seed=3):
    rng = np.random.default_rng(seed)
    p = prob / prob.sum()
    idx = rng.choice(len(p), n_u, p=p)
    ux, uy, uz = S["x"][idx], S["y"][idx], S["z"][idx]
    rot = rng.uniform(0, 2 * np.pi, n_u)            # relative azimuth is uniform
    th = np.zeros(len(S["z"]))
    for k in range(n_u):
        c, s_ = np.cos(rot[k]), np.sin(rot[k])
        px = S["x"] + c * ux[k] - s_ * uy[k]
        py = S["y"] + s_ * ux[k] + c * uy[k]
        pz = S["z"] + uz[k]
        d_i = np.sqrt(px ** 2 + py ** 2 + pz ** 2)
        lim = np.sqrt(ux[k] ** 2 + uy[k] ** 2 + uz[k] ** 2) if rule == "nearest" else R
        th += d_i < lim
    return th / n_u


def evaluate(lam, R, d_min, v, T, Dmax, k=1, F=0, K=3, rule="greedy", dd=5.0, memory=True):
    S = samples(R, d_min, v, T, k)
    zc, g1, txs1, txf1, prob = kernel(S, lam, R, d_min, F, K, rule)
    if memory:
        th = thinning(S, prob, rule, R)
        _, g2, txs2, txf2, _ = kernel(S, lam, R, d_min, F, K, rule, thin=th)
    else:
        g2, txs2, txf2 = g1, txs1, txf1
    nd = int(Dmax / dd) + 1
    depth = np.arange(nd) * dd
    steps = np.maximum(1, np.round(zc / dd).astype(int))
    S2 = np.ones(nd); X2 = np.zeros(nd); S1 = np.ones(nd); X1 = np.zeros(nd)
    for i in range(nd):
        if depth[i] <= R:
            S1[i] = S2[i] = 1.0; X1[i] = X2[i] = 1.0
            continue
        j = np.maximum(i - steps, 0)
        S2[i] = np.sum(g2 * S2[j]); X2[i] = np.sum(txs2 + g2 * X2[j]) + txf2
        S1[i] = np.sum(g1 * S2[j]); X1[i] = np.sum(txs1 + g1 * X2[j]) + txf1
    return float(S1.mean()), float(X1.mean())

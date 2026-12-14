"""Monte Carlo with the same assumptions as model.py (for validation)."""
import numpy as np


def run(N, side, Dmax, R, d_min, v, T, rule="greedy", K=3, n_pkt=4000, seed=0):
    rng = np.random.default_rng(seed)
    p0 = np.column_stack([rng.uniform(0, side, N), rng.uniform(0, side, N)])
    depth = rng.uniform(0, Dmax, N)
    th = rng.uniform(0, 2 * np.pi, N)
    vel = v * np.column_stack([np.cos(th), np.sin(th)])
    phase = rng.uniform(0, T, N)
    ok = tx = 0
    for _ in range(n_pkt):
        t = rng.uniform(5 * T, 5 * T + 5000)
        i = int(rng.integers(N))
        # last hello time of every node, positions then and now (torus)
        th_last = t - np.mod(t - phase, T)
        pos_now = np.mod(p0 + vel * t, side)
        pos_h = np.mod(p0 + vel * th_last[:, None], side)
        hops = 0
        while True:
            if depth[i] <= R:
                tx += 1; ok += 1
                break
            # i's position at j's hello time
            pi_h = np.mod(p0[i] + vel[i] * th_last[:, None], side)
            dxy = np.abs(pos_h - pi_h); dxy = np.minimum(dxy, side - dxy)
            dz = depth[i] - depth
            d_h = np.sqrt((dxy ** 2).sum(1) + dz ** 2)
            cand = (d_h <= R) & (dz >= d_min)
            cand[i] = False
            c = np.flatnonzero(cand)
            if len(c) == 0:
                break                                       # void
            j = c[np.argmax(dz[c])] if rule == "greedy" else c[np.argmin(d_h[c])]
            dn = np.abs(pos_now[j] - pos_now[i]); dn = np.minimum(dn, side - dn)
            if np.sqrt((dn ** 2).sum() + dz[j] ** 2) <= R:
                tx += 1; i = int(j); hops += 1
            else:
                tx += K + 1
                break
    return ok / n_pkt, tx / n_pkt

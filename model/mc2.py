"""Monte Carlo v2: k-missed-hello expiry, F fallbacks, K retries (same assumptions as model2)."""
import numpy as np


def run(N, side, Dmax, R, d_min, v, T, k=1, F=0, K=3, rule="greedy", n_pkt=1500, seed=0):
    rng = np.random.default_rng(seed)
    p0 = np.column_stack([rng.uniform(0, side, N), rng.uniform(0, side, N)])
    depth = rng.uniform(0, Dmax, N)
    th = rng.uniform(0, 2 * np.pi, N)
    vel = v * np.column_stack([np.cos(th), np.sin(th)])
    phase = rng.uniform(0, T, N)
    ok = tx = 0
    for _ in range(n_pkt):
        t = rng.uniform(5 * k * T, 5 * k * T + 5000)
        i = int(rng.integers(N))
        t_last = t - np.mod(t - phase, T)
        pos_now = np.mod(p0 + vel * t, side)
        while True:
            if depth[i] <= R:
                tx += 1; ok += 1; break
            dz = depth[i] - depth
            best_m = np.full(N, -1); sd = np.full(N, np.inf)
            for m in range(k - 1, -1, -1):            # most recent in-range slot wins
                tm = (t_last - m * T)[:, None]
                pj = np.mod(p0 + vel * tm, side)
                pi = np.mod(p0[i] + vel[i] * tm, side)
                d = np.abs(pj - pi); d = np.minimum(d, side - d)
                dist = np.sqrt((d ** 2).sum(1) + dz ** 2)
                inr = dist <= R
                best_m[inr] = m; sd[inr] = dist[inr]
            cand = (best_m >= 0) & (dz >= d_min); cand[i] = False
            c = np.flatnonzero(cand)
            order = c[np.argsort(-dz[c])] if rule == "greedy" else c[np.argsort(sd[c])]
            moved = False
            for j in order[:F + 1]:
                dn = np.abs(pos_now[j] - pos_now[i]); dn = np.minimum(dn, side - dn)
                if np.sqrt((dn ** 2).sum() + dz[j] ** 2) <= R:
                    tx += 1; i = int(j); moved = True; break
                tx += K + 1
            if not moved:
                break
    return ok / n_pkt, tx / n_pkt

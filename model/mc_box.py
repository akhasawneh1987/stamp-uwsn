"""Idealized MC with the Aqua-Sim geometry: reflecting box, discrete static sinks with 20 s hellos,
central sources, nearest rule, k-missed-hello expiry, K retries, no MAC (instantaneous hops)."""
import numpy as np


def refl(x, L):
    x = np.mod(x, 2 * L)
    return np.where(x > L, 2 * L - x, x)


def run(N, side, Dmax, R, v, T, n_sinks, k=3, K=3, Ts=20.0, margin=500, n_pkt=1500, seed=0,
        rule="nearest"):
    rng = np.random.default_rng(seed)
    p0 = np.column_stack([rng.uniform(0, side, N), rng.uniform(0, side, N)])
    depth = rng.uniform(0, Dmax, N)
    th = rng.uniform(0, 2 * np.pi, N)
    vel = v * np.column_stack([np.cos(th), np.sin(th)])
    phase = rng.uniform(0, T, N)
    sk = np.column_stack([rng.uniform(0, side, n_sinks), rng.uniform(0, side, n_sinks)])
    sph = rng.uniform(0, Ts, n_sinks)
    ok = tx = 0; drops = {"void": 0, "sink_stale": 0, "node_stale": 0}
    pos = lambda tt: refl(p0 + vel * np.asarray(tt)[..., None] if np.ndim(tt) else p0 + vel * tt, side)
    for _ in range(n_pkt):
        t = rng.uniform(200, 1500)
        now = refl(p0 + vel * t, side)
        cen = np.flatnonzero((now[:, 0] > margin) & (now[:, 0] < side - margin) &
                             (now[:, 1] > margin) & (now[:, 1] < side - margin))
        i = int(rng.choice(cen))
        t_last = t - np.mod(t - phase, T)
        s_last = t - np.mod(t - sph, Ts)
        hops = 0
        while hops < 200:
            hops += 1
            # sink entries: most recent in-range sink hello among last k
            pi_s = [refl(p0[i] + vel[i] * (s_last - m * Ts)[:, None], side) for m in range(k)]
            s_in = np.zeros(n_sinks, bool); s_d = np.full(n_sinks, np.inf)
            for m in range(k - 1, -1, -1):
                dd = np.sqrt(((sk - pi_s[m]) ** 2).sum(1) + depth[i] ** 2)
                inr = dd <= R; s_in[inr] = True; s_d[inr] = dd[inr]
            if s_in.any():
                j = int(np.argmin(s_d))
                dn = np.sqrt(((sk[j] - now[i]) ** 2).sum() + depth[i] ** 2)
                if dn <= R:
                    tx += 1; ok += 1
                else:
                    tx += K + 1; drops["sink_stale"] += 1
                break
            dz = depth[i] - depth
            best = np.full(N, -1); sd = np.full(N, np.inf)
            for m in range(k - 1, -1, -1):
                tm = (t_last - m * T)[:, None]
                pj = refl(p0 + vel * tm, side); pi = refl(p0[i] + vel[i] * tm, side)
                dist = np.sqrt(((pj - pi) ** 2).sum(1) + dz ** 2)
                inr = dist <= R; best[inr] = m; sd[inr] = dist[inr]
            cand = (best >= 0) & (dz > 0); cand[i] = False
            c = np.flatnonzero(cand)
            if len(c) == 0:
                drops["void"] += 1; break
            j = int(c[np.argmin(sd[c])]) if rule == "nearest" else int(c[np.argmax(dz[c])])
            dn = np.sqrt(((now[j] - now[i]) ** 2).sum() + dz[j] ** 2)
            if dn <= R:
                tx += 1; i = j
            else:
                tx += K + 1; drops["node_stale"] += 1; break
    return ok / n_pkt, tx / n_pkt, {k_: v_ / n_pkt for k_, v_ in drops.items()}

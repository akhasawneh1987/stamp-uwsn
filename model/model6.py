"""Model v6: mobility enters only through two-node relative dispersion. For a current field we
integrate node pairs through the field (Euler, 10 s, reflecting walls, as in pbrx-sim) and use the
actual relative position after each lag; sink links use one-node displacement."""
import numpy as np
from scipy.stats import qmc
import meander, model3, model4

DT = 10.0


def advect(px, py, t0, x0, y0, sc, steps, side):
    out = [(px.copy(), py.copy())]
    t = t0.copy()
    for _ in range(steps):
        u, v = meander.raw(px, py, t, x0, y0)
        px = px + u * sc * DT; py = py + v * sc * DT
        px = np.where(px < 0, -px, px); px = np.where(px > side, 2 * side - px, px)
        py = np.where(py < 0, -py, py); py = np.where(py > side, 2 * side - py, py)
        t = t + DT
        out.append((px.copy(), py.copy()))
    return out


def setup(side, speed, n, rng, tmax=1500.0, margin=500.0):
    nseed = 50
    x0s = rng.uniform(0, 7.5, nseed); y0s = rng.uniform(-1, 1, nseed)
    scs = np.array([meander.scale_for(side, speed, a, b) for a, b in zip(x0s, y0s)])
    idx = rng.integers(0, nseed, n)
    px = rng.uniform(margin, side - margin, n); py = rng.uniform(margin, side - margin, n)
    return px, py, x0s[idx], y0s[idx], scs[idx]


def samples_traj(R, d_min, T, k, side, speed, n=2 ** 15, seed=1, qh=1.0):
    s = qmc.Sobol(5, scramble=True, seed=seed).random(n)
    rng = np.random.default_rng(seed)
    z = d_min + (R - d_min) * s[:, 0]
    rh = R * np.sqrt(s[:, 1]); ph = 2 * np.pi * s[:, 2]
    keep = rh ** 2 + z ** 2 <= R ** 2
    vol = np.pi * R ** 2 * (R - d_min)
    a0 = T * s[:, 3]
    m = np.arange(n) % k
    yx, yy = rh * np.cos(ph), rh * np.sin(ph)
    rho2 = R ** 2 - z ** 2
    age = a0 + m * T
    steps = int(np.ceil((k * T) / DT)) + 1
    px, py, x0, y0, sc = setup(side, speed, n, rng)
    t0 = rng.uniform(0, 1500.0 - k * T - 10, n) if 1500.0 - k * T - 10 > 0 else np.zeros(n)
    A = advect(px, py, t0, x0, y0, sc, steps, side)
    B = advect(px + yx, py + yy, t0, x0, y0, sc, steps, side)
    def rel(lag):
        st = np.clip(np.floor(lag / DT).astype(int), 0, steps)
        ax = np.choose(st, [a[0] for a in A]); ay = np.choose(st, [a[1] for a in A]) if False else None
        return st
    Ax = np.stack([a[0] for a in A]); Ay = np.stack([a[1] for a in A])
    Bx = np.stack([b[0] for b in B]); By = np.stack([b[1] for b in B])
    cols = np.arange(n)
    def at(lag):
        st = np.clip(np.floor(lag / DT).astype(int), 0, steps)
        return Bx[st, cols] - Ax[st, cols], By[st, cols] - Ay[st, cols]
    w = keep.astype(float) * qh
    for mp in range(k - 1):
        lx, ly = at((m - mp) * T)
        miss = np.where(lx ** 2 + ly ** 2 > rho2, 1.0, 1.0 - qh)
        w = w * np.where(m > mp, miss, 1.0)
    cx, cy = at(age)
    succ = (cx ** 2 + cy ** 2 <= rho2).astype(float)
    return dict(x=yx, y=yy, z=z, dist=np.sqrt(rh ** 2 + z ** 2), w=w * vol * k / n, succ=succ)


def sink_traj(R, d, Ts, ks, rho_s, side, speed, n=2 ** 13, seed=5, nb=60):
    rho = np.sqrt(max(R ** 2 - d ** 2, 0.0))
    if rho <= 0:
        return 0.0, 0.0
    s = qmc.Sobol(4, scramble=True, seed=seed).random(n)
    rng = np.random.default_rng(seed)
    rh = rho * np.sqrt(s[:, 0]); ph = 2 * np.pi * s[:, 1]
    yx, yy = rh * np.cos(ph), rh * np.sin(ph)        # sink minus node at the stored hello
    a0 = Ts * s[:, 2]; m = np.arange(n) % ks
    steps = int(np.ceil(ks * Ts / DT)) + 1
    px, py, x0, y0, sc = setup(side, speed, n, rng)
    t0 = rng.uniform(0, 1400, n)
    A = advect(px, py, t0, x0, y0, sc, steps, side)
    Ax = np.stack([a[0] for a in A]); Ay = np.stack([a[1] for a in A]); cols = np.arange(n)
    def at(lag):
        st = np.clip(np.floor(lag / DT).astype(int), 0, steps)
        return yx - (Ax[st, cols] - Ax[0]), yy - (Ay[st, cols] - Ay[0])
    w = np.ones(n)
    for mp in range(ks - 1):
        lx, ly = at((m - mp) * Ts)
        w = w * np.where(m > mp, lx ** 2 + ly ** 2 > rho ** 2, 1.0)
    cx, cy = at(a0 + m * Ts)
    succ = (cx ** 2 + cy ** 2 <= rho ** 2).astype(float)
    wgt = w * np.pi * rho ** 2 * ks / n * rho_s
    edges = np.quantile(rh, np.linspace(0, 1, nb + 1))
    b = np.clip(np.searchsorted(edges, rh, side="right") - 1, 0, nb - 1)
    ls = np.bincount(b, wgt * succ, nb); lf = np.bincount(b, wgt * (1 - succ), nb)
    L = np.concatenate([[0], np.cumsum(ls + lf)])[:-1]
    return float(1 - np.exp(-(ls + lf).sum())), float(((1 - np.exp(-ls)) * np.exp(-L)).sum())


def evaluate(lam, R, d_min, T, Dmax, rho_s, side, speed, k=3, F=0, K=3, rule="nearest", Ts=20.0,
             ks=3, dd=2.0, qh=1.0):
    o_s, o_t = model3.samples, model4.sink_terms
    model3.samples = lambda R_, dm_, v_, T_, k_, qh=1.0, **kw: samples_traj(R_, dm_, T_, k_, side, speed, qh=qh)
    model4.sink_terms = lambda R_, d_, v_, Ts_, ks_, rs_, **kw: sink_traj(R_, d_, Ts_, ks_, rs_, side, speed)
    try:
        return model4.evaluate_frozen(lam, R, d_min, 0.0, T, Dmax, rho_s, k=k, F=F, K=K, rule=rule,
                                      Ts=Ts, ks=ks, dd=dd, qh=qh)
    finally:
        model3.samples, model4.sink_terms = o_s, o_t


def evaluate_mixture(lam, R, d_min, T, Dmax, rho_s, side, speed, nbins=6, k=3, F=0, K=3,
                     rule="nearest", Ts=20.0, ks=3, dd=2.0, qh=1.0, n=2 ** 16):
    """Heterogeneous current: a packet's hops share the local flow regime. Split the pair samples
    by local current speed at the source region (quantile bins), evaluate the PDR in each regime with
    that regime's pair dispersion and sink drift, and average over regimes."""
    rng = np.random.default_rng(3)
    S_all = samples_traj(R, d_min, T, k, side, speed, n=n, qh=qh)
    # local speed of each pair sample (recomputed with the same RNG stream as samples_traj)
    rng2 = np.random.default_rng(1)
    px, py, x0, y0, sc = setup(side, speed, n, rng2)
    t0 = rng2.uniform(0, 1500.0 - k * T - 10, n) if 1500.0 - k * T - 10 > 0 else np.zeros(n)
    u, v = meander.raw(px, py, t0, x0, y0); spd = np.hypot(u, v) * sc
    edges = np.quantile(spd, np.linspace(0, 1, nbins + 1)); edges[-1] += 1e-9
    o_s, o_t = model3.samples, model4.sink_terms
    tot = 0.0; totx = 0.0
    try:
        for b in range(nbins):
            sel = (spd >= edges[b]) & (spd < edges[b + 1])
            S = {key: val[sel] for key, val in S_all.items()}
            S["w"] = S["w"] * (n / sel.sum())                  # renormalize intensity
            vb = 0.5 * (edges[b] + edges[b + 1])
            model3.samples = lambda *a, **kw: S
            model4.sink_terms = lambda R_, d_, v_, Ts_, ks_, rs_, **kw: model4_sink_const(R_, d_, vb, Ts_, ks_, rs_)
            p, x = model4.evaluate_frozen(lam, R, d_min, 0.0, T, Dmax, rho_s, k=k, F=F, K=K, rule=rule,
                                          Ts=Ts, ks=ks, dd=dd, qh=qh)
            tot += p / nbins; totx += x / nbins
    finally:
        model3.samples, model4.sink_terms = o_s, o_t
    return tot, totx


def model4_sink_const(R, d, v, Ts, ks, rho_s):
    return model4.__dict__["_sink_orig"](R, d, v, Ts, ks, rho_s)

model4._sink_orig = model4.sink_terms

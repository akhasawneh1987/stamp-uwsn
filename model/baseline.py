"""Average-neighbour baseline (Heissenbuettel et al. 2007 style), run through the same machinery.

Every table entry is taken to be invalid with the same probability p_bar, the fraction of a
neighbour's range sphere that has been left after the mean relative displacement, averaged over the
entry age a ~ U(0, T):   p_bar = E_a[ f(D(a)) ],   f(d) = 1 - (4R + d)(2R - d)^2 / (16 R^3).
D(a) = E_rel * a with E_rel = 4v/pi (independent horizontal drift), or, for the meandering current,
the measured mean pair separation change at lag a. Everything else (density, collisions, acoustic
packet success, sinks, retries, recursion over depth) is identical to the full model with v = 0, so
the only difference is that staleness is blind to which neighbour the rule selects.
"""
import numpy as np
import model3, model4, model6, meander


def lost_fraction(d, R):
    d = np.minimum(np.asarray(d, float), 2 * R)
    return 1 - (4 * R + d) * (2 * R - d) ** 2 / (16 * R ** 3)


def p_bar_random(v, T, R, na=400):
    a = (np.arange(na) + 0.5) / na * T
    return float(lost_fraction(4 * v / np.pi * a, R).mean())


def p_bar_meander(T, R, side, speed, n=2 ** 13, seed=1, na=40):
    rng = np.random.default_rng(seed)
    S = np.random.default_rng(seed)
    rh = R * np.sqrt(S.uniform(size=n)); ph = 2 * np.pi * S.uniform(size=n)
    yx, yy = rh * np.cos(ph), rh * np.sin(ph)
    steps = int(np.ceil(T / model6.DT)) + 1
    px, py, x0, y0, sc = model6.setup(side, speed, n, rng)
    t0 = rng.uniform(0, 1500.0 - T - 10, n)
    A = model6.advect(px, py, t0, x0, y0, sc, steps, side)
    B = model6.advect(px + yx, py + yy, t0, x0, y0, sc, steps, side)
    Ax = np.stack([a[0] for a in A]); Ay = np.stack([a[1] for a in A])
    Bx = np.stack([b[0] for b in B]); By = np.stack([b[1] for b in B])
    disp = np.hypot(Bx - Ax - yx, By - Ay - yy).mean(1)          # mean |change of separation| per step
    a = (np.arange(na) + 0.5) / na * T
    D = np.interp(a, np.arange(steps + 1)[:len(disp)] * model6.DT, disp)
    return float(lost_fraction(D, R).mean())


def evaluate(lam, R, d_min, T, Dmax, rho_s, p_bar, **kw):
    s = 1 - p_bar
    o_s, o_t = model3.samples, model4.sink_terms
    def samp(*a, **k):
        S = o_s(*a, **k); S = dict(S); S["succ"] = S["succ"] * s; return S
    def sink(R_, d_, v_, Ts_, ks_, rs_, **k):
        pa, ps = o_t(R_, d_, 0.0, Ts_, ks_, rs_, **k); return pa, ps * s
    model3.samples, model4.sink_terms = samp, sink
    try:
        return model4.evaluate_frozen(lam, R, d_min, 0.0, T, Dmax, rho_s, **kw)
    finally:
        model3.samples, model4.sink_terms = o_s, o_t

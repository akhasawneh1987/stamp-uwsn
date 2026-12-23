"""Python replica of the meandering-current field in pbrx-sim.cc (Caruso et al. 2008), and the
statistics the model needs: node velocities (for sink links) and velocity gradients (for
sensor-sensor links, which only see the relative motion)."""
import numpy as np

A, C, K, OM, EPS = 1.2, 0.12, 2 * np.pi / 7.5, 0.4, 0.3


def psi(x, y, t):
    B = A + EPS * np.cos(OM * t); ph = K * (x - C * t)
    return -np.tanh((y - B * np.sin(ph)) / np.sqrt(1 + (K * B * np.cos(ph)) ** 2))


def raw(xm, ym, ts, x0, y0):
    x = x0 + 4.0 * xm / 1000.0; y = y0 + 4.0 * ym / 1000.0 - 2.5; t = ts / 3600.0; h = 1e-4
    u = -(psi(x, y + h, t) - psi(x, y - h, t)) / (2 * h)
    v = (psi(x + h, y, t) - psi(x - h, y, t)) / (2 * h)
    return u, v


def scale_for(side, speed, x0, y0):
    a = np.linspace(0, side, 25)
    X, Y = np.meshgrid(a, a)
    u, v = raw(X, Y, 0.0, x0, y0)
    return speed / max(np.hypot(u, v).max(), 1e-9)


def field_samples(side, speed, n=20000, tmax=1500.0, seed=7, margin=0.0):
    """Velocity and velocity-gradient samples at random points/times/seeds (m/s and 1/s)."""
    rng = np.random.default_rng(seed)
    x0 = rng.uniform(0, 7.5, n); y0 = rng.uniform(-1, 1, n)
    xm = rng.uniform(margin, side - margin, n); ym = rng.uniform(margin, side - margin, n)
    ts = rng.uniform(0, tmax, n)
    sc = np.array([scale_for(side, speed, a, b) for a, b in zip(x0[:200], y0[:200])])
    s = np.resize(sc, n)            # scale depends on (x0,y0); reuse 200 draws cyclically
    x0 = np.resize(x0[:200], n); y0 = np.resize(y0[:200], n)
    u, v = raw(xm, ym, ts, x0, y0)
    d = 1.0                         # metres
    ux1, vx1 = raw(xm + d, ym, ts, x0, y0); ux0, vx0 = raw(xm - d, ym, ts, x0, y0)
    uy1, vy1 = raw(xm, ym + d, ts, x0, y0); uy0, vy0 = raw(xm, ym - d, ts, x0, y0)
    J = np.stack([np.stack([(ux1 - ux0) / (2 * d), (uy1 - uy0) / (2 * d)], -1),
                  np.stack([(vx1 - vx0) / (2 * d), (vy1 - vy0) / (2 * d)], -1)], -2) * s[:, None, None]
    return np.column_stack([u * s, v * s]), J


if __name__ == "__main__":
    for sp in (0.3, 1.0):
        vel, J = field_samples(3000, sp)
        rel250 = np.linalg.norm(np.einsum("nij,j->ni", J, [250 / np.sqrt(2), 250 / np.sqrt(2)]), axis=1)
        print(f"vmax={sp}: |u| mean {np.linalg.norm(vel, axis=1).mean():.3f} m/s;"
              f" relative speed of neighbours 250 m apart ~ {rel250.mean():.3f} m/s"
              f" (p90 {np.quantile(rel250, 0.9):.3f})")

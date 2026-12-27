# Direct numerical test of the statement of Proposition 9.7 (no use of the proof).
# sum_{|k|<=m} c_|k| prod_j kappa(zeta_j;|k|) e^{ik theta},  normalised by the k=0 coefficient.
import numpy as np, sys
rng = np.random.default_rng(2024)


def kappa(C, k, m):
    W = np.sqrt(k**2 + 4 / C**2 * (m**2 - k**2))
    return (m**2 - k**2) / (m + W)


def coeffs(m, zetas):
    k = np.arange(m + 1, dtype=float)
    n = m + 1
    a = 1 - k / n
    for z in zetas:
        kp = kappa(z, k, m)
        a = a * kp / kp[0]
    return a


TH = {}
def cosmat(m, L=48):
    if m not in TH:
        th = np.linspace(0, np.pi, L * m + 1)
        TH[m] = (th, np.cos(np.outer(np.arange(m + 1), th)))
    return TH[m]


def minval(m, zetas):
    a = coeffs(m, zetas)
    th, Cm = cosmat(m)
    w = 2 * a
    w[0] = a[0]
    v = w @ Cm
    i = v.argmin()
    # local refinement (golden section like, three Newton steps)
    k = np.arange(m + 1)
    x = th[i]
    for _ in range(6):
        d1 = -(w * k * np.sin(k * x)).sum()
        d2 = -(w * k * k * np.cos(k * x)).sum()
        if d2 <= 0:
            break
        step = -d1 / d2
        if abs(step) > np.pi / m / 10:
            break
        x += step
    v2 = (w * np.cos(k * x)).sum()
    return (v2, x) if v2 < v[i] else (v[i], th[i])


def draw(J):
    kind = rng.integers(0, 6)
    if kind == 0:
        return rng.uniform(0, 4, J)
    if kind == 1:
        return 10 ** rng.uniform(-9, np.log10(4), J)
    if kind == 2:
        return np.full(J, 10 ** rng.uniform(-9, np.log10(4)))
    if kind == 3:
        return rng.choice([1e-12, 1e-6, 1e-3, 0.05, 0.5, 1, 2, 3, 4], J).astype(float)
    if kind == 4:
        return 4 - 10 ** rng.uniform(-6, 0.5, J)
    return np.where(rng.random(J) < 0.5, 4.0, 10 ** rng.uniform(-9, 0.6, J))


if __name__ == "__main__":
    for m in (8, 9, 10, 11, 20, 33, 60, 150):
        for J in (2, 3, 4, 6, 10, 40):
            best = (np.inf, None, None)
            reps = 1500 if m <= 20 else (500 if m <= 60 else 120)
            for _ in range(reps):
                z = np.clip(draw(J), 1e-13, 4)
                v, th = minval(m, z)
                if v < best[0]:
                    best = (v, th, z)
            print("m=%3d J=%2d  min (sum/coefficient k=0) = %.6f  2m*min=%.4f theta/pi=%.4f zeta=%s" % (
                m, J, best[0], 2 * m * best[0], best[1] / np.pi, np.array2string(np.sort(best[2])[:6], precision=3)))
        sys.stdout.flush()

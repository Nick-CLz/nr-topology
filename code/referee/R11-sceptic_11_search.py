"""R11-sceptic, part 11: direct attack on Theorem thm:negshift for n = 6, 7, 8 (the zero search of part 7 stops at n = 5).

X1  random starts for the system E_1(x;H) = ... = E_m(x;H) = 0 on a sphere |x| = rho, for H = -1, -0.999, -0.7, -0.2 and rho chosen so that
    many points lie in the critical zone C(r) < 2; every zero found must be a regular n-gon.  The norm rho is fixed, the starts include
    clusters, pairs +-x, points near the unit circle and points near 0.                                                      NUMERICAL
X2  control: the same search for H = -1.4 on |x|^2 = n(-1-H) must find zeros that are not regular n-gons                      NUMERICAL
Regularity is tested by the power sums: x is a regular n-gon iff sum x_j^k = 0 for 1 <= k <= n-1 (Newton) and x != 0.
Run:  python3 R11-sceptic_11_search.py
"""
import os
import sys
from math import factorial

for _v in ("OPENBLAS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS", "OMP_NUM_THREADS"):
    os.environ.setdefault(_v, "1")

import numpy as np
from scipy.optimize import least_squares

FAIL = []


def report(name, ok, extra=""):
    print(("PASS  " if ok else "FAIL  ") + name + ("   " + extra if extra else ""), flush=True)
    if not ok:
        FAIL.append(name)


class System:
    def __init__(self, n, H):
        self.n, self.m, self.h = n, n - 1, 1.0 + H
        m = self.m
        self.g = {k: [(l, factorial(m) / (factorial(l) * factorial(l + k) * factorial(m - 2 * l - k))) for l in range((m - k) // 2 + 1)]
                  for k in range(1, m + 1)}

    def fun_jac(self, v, rho):
        """scaled equations E_k / (|x|^k D^{m-k}) with D = 1+H+rho^2 fixed, and |x|^2/rho^2 - 1; Jacobian with respect to (Re x, Im x)"""
        n, m, h = self.n, self.m, self.h
        x = v[:n] + 1j * v[n:]
        t = np.abs(x) ** 2
        A = h + t
        D = h + rho * rho
        F = np.zeros(2 * m + 1)
        Jm = np.zeros((2 * m + 1, 2 * n))
        for k in range(1, m + 1):
            G = np.zeros(n)
            dG = np.zeros(n)
            for l, c in self.g[k]:
                e = m - 2 * l - k
                G += c * t ** l * A ** e
                if l:
                    dG += c * l * t ** (l - 1) * A ** e
                if e:
                    dG += c * t ** l * e * A ** (e - 1)
            sc = rho ** k * D ** (m - k)
            xk1 = x ** (k - 1)
            xk = xk1 * x
            val = np.sum(xk * G) / sc
            # d(x^k G(|x|^2)) = k x^{k-1} G dx + x^k G' 2 Re(conj(x) dx)
            dre = (k * xk1 * G + 2 * xk * dG * x.real) / sc
            dim = (1j * k * xk1 * G + 2 * xk * dG * x.imag) / sc
            F[k - 1], F[m + k - 1] = val.real, val.imag
            Jm[k - 1, :n], Jm[k - 1, n:] = dre.real, dim.real
            Jm[m + k - 1, :n], Jm[m + k - 1, n:] = dre.imag, dim.imag
        F[-1] = t.sum() / rho ** 2 - 1
        Jm[-1, :n], Jm[-1, n:] = 2 * x.real / rho ** 2, 2 * x.imag / rho ** 2
        return F, Jm


def start(rs, n, rho, kind):
    if kind == 0:
        x = rs.normal(size=n) + 1j * rs.normal(size=n)
    elif kind == 1:                                              # radii near 1, random arguments
        x = (1 + 0.5 * rs.uniform(-1, 1, n)) * np.exp(2j * np.pi * rs.uniform(size=n))
    elif kind == 2:                                              # pairs +-x with perturbation
        y = (rs.normal(size=(n + 1) // 2) + 1j * rs.normal(size=(n + 1) // 2))
        x = np.concatenate([y, -y])[:n] + 0.1 * (rs.normal(size=n) + 1j * rs.normal(size=n))
    elif kind == 3:                                              # some points near 0, the others a polygon with fewer vertices
        q = rs.integers(2, n + 1)
        x = np.concatenate([np.exp(2j * np.pi * np.arange(q) / q), np.zeros(n - q)]) + 0.05 * (rs.normal(size=n) + 1j * rs.normal(size=n))
    else:                                                        # two concentric polygons
        q = rs.integers(1, n)
        r1, r2 = np.exp(rs.uniform(-1, 1, 2))
        x = np.concatenate([r1 * np.exp(2j * np.pi * np.arange(q) / q), r2 * np.exp(2j * np.pi * (np.arange(n - q) / (n - q) + rs.uniform()))])
    x = x * rho / np.linalg.norm(x)
    return np.concatenate([x.real, x.imag])


def search(n, H, rho, starts, rs):
    sysn = System(n, H)
    zeros, irregular = 0, []
    for i in range(starts):
        v0 = start(rs, n, rho, i % 5)
        cache = {}

        def both(v):
            key = v.tobytes()
            if key not in cache:
                cache.clear()
                cache[key] = sysn.fun_jac(v, rho)
            return cache[key]
        sol = least_squares(lambda v: both(v)[0], v0, jac=lambda v: both(v)[1], xtol=1e-15, ftol=1e-15, gtol=1e-15, max_nfev=250)
        if np.max(np.abs(sol.fun)) < 1e-12:
            zeros += 1
            a = (sol.x[:n] + 1j * sol.x[n:]) / rho * np.sqrt(n)          # radius 1 if regular
            dev = max(abs(np.sum(a ** k)) for k in range(1, n))
            if dev > 1e-5:
                irregular.append((dev, np.sort(np.abs(a))))
    return zeros, irregular


def jac_test():
    rs = np.random.default_rng(1)
    S = System(6, -0.7)
    v = rs.normal(size=12)
    F, Jm = S.fun_jac(v, 1.3)
    num = np.zeros_like(Jm)
    for i in range(12):
        e = np.zeros(12)
        e[i] = 1e-6
        num[:, i] = (S.fun_jac(v + e, 1.3)[0] - S.fun_jac(v - e, 1.3)[0]) / 2e-6
    return np.max(np.abs(num - Jm)) / np.max(np.abs(Jm))


if __name__ == "__main__":
    report("X0  Jacobian against finite differences", jac_test() < 1e-7)
    rs = np.random.default_rng(11)
    tot = 0
    bad = []
    lines = []
    for n, starts in ((6, 60), (7, 50), (8, 40)):
        for H in (-1.0, -0.999, -0.7, -0.2):
            for r in (0.35, 1.0, 1.35):                             # rho = r sqrt(n): the regular n-gon of this norm has circumradius r
                z, irr = search(n, H, r * np.sqrt(n), starts, rs)
                tot += z
                lines.append("n=%d H=%g r=%g: %d/%d" % (n, H, r, z, starts))
                bad += [(n, H, r) + b for b in irr]
    report("X1  n = 6, 7, 8, H in {-1,-0.999,-0.7,-0.2}, circumradius 0.35, 1, 1.35: every zero found is a regular n-gon", not bad and tot > 200,
           "%d zeros found, %d irregular" % (tot, len(bad)))
    print("      converged starts: " + "; ".join(lines))
    for b in bad[:6]:
        print("      ", b)
    txt = []
    okc = True
    for n in (6, 7, 8):
        H = -1.4
        z, irr = search(n, H, np.sqrt(n * 0.4), 60, rs)
        txt.append("n=%d: %d zeros, %d of them irregular" % (n, z, len(irr)))
        okc = okc and len(irr) > 0
    report("X2  control H = -1.4, |x|^2 = n(-1-H): the same search finds irregular zeros", okc, "; ".join(txt))
    print()
    print("FAILED: %s" % FAIL if FAIL else "all checks of part 11 passed")
    sys.exit(1 if FAIL else 0)

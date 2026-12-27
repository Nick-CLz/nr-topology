"""R11-sceptic, part 7: Theorems thm:topology and thm:topneg, in particular H -> -1 with |x| -> 0 or infinity.

T1  eq:EPhi, eq:EPsi, the two inverse charts, Psi(a;beta,0) = Phi(a;0,beta), c = alpha beta (1-beta)         EXACT (Gaussian rationals)
T2  E_k from its definition: (-1)^k E_k is the coefficient of e^{-ik theta} of sum (H+|z-x_j|^2)^m, also H < -1   EXACT
T3  zeros of Psi(.;beta,s) on S, all faces and corners of [0,1]^2, n = 3, 4, 5: only regular n-gons            NUMERICAL (many starts)
T4  inf over a of |Psi(a;beta,s)| / dist(a, R_n cap S) stays away from 0, faces and corners included, n = 3, 4   NUMERICAL
T5  the estimate of thm:topology(ii) along H = -1 + h, |x| = rho with h, rho -> 0, infinity in all regimes       NUMERICAL
T6  sign of the determinant of the intrinsic derivative at regular n-gons, H >= -1 and H < -1                 NUMERICAL
T7  H < -1: extra zeros on |x|^2 = n(-1-H), and their indices for n = 3                                       NUMERICAL
Run:  python3 R11-sceptic_7_topneg.py          (T1 with T2, T4, T5, T6, T7; about 30 s)
      python3 R11-sceptic_7_topneg.py T3       (about 40 s)
"""
import itertools
import os
import random
import sys
from fractions import Fraction
from math import factorial

for _v in ("OPENBLAS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS", "OMP_NUM_THREADS"):
    os.environ.setdefault(_v, "1")

import numpy as np
from scipy.optimize import least_squares, minimize

FAIL = []


def report(name, ok, extra=""):
    print(("PASS  " if ok else "FAIL  ") + name + ("   " + extra if extra else ""), flush=True)
    if not ok:
        FAIL.append(name)


def gam(m, k, l):
    return factorial(m) // (factorial(l) * factorial(l + k) * factorial(m - 2 * l - k))


# ---------------------------------------------------------------- exact complex arithmetic
class Q:
    """Gaussian rationals"""
    __slots__ = ("a", "b")

    def __init__(self, a, b=0):
        self.a, self.b = Fraction(a), Fraction(b)

    def __add__(self, o):
        o = o if isinstance(o, Q) else Q(o)
        return Q(self.a + o.a, self.b + o.b)
    __radd__ = __add__

    def __sub__(self, o):
        o = o if isinstance(o, Q) else Q(o)
        return Q(self.a - o.a, self.b - o.b)

    def __mul__(self, o):
        o = o if isinstance(o, Q) else Q(o)
        return Q(self.a * o.a - self.b * o.b, self.a * o.b + self.b * o.a)
    __rmul__ = __mul__

    def pw(self, k):
        r = Q(1)
        for _ in range(k):
            r = r * self
        return r

    def n2(self):
        return self.a ** 2 + self.b ** 2

    def __eq__(self, o):
        return self.a == o.a and self.b == o.b


def E_exact(x, H, k, m):
    s = Q(0)
    for xj in x:
        r2 = xj.n2()
        s = s + xj.pw(k) * sum(gam(m, k, l) * r2 ** l * (H + 1 + r2) ** (m - 2 * l - k) for l in range((m - k) // 2 + 1))
    return s


def T1_T2():
    rnd = random.Random(1)
    ok1 = ok2 = ok3 = ok4 = ok5 = True
    fr = lambda: Fraction(rnd.randint(-9, 9), rnd.randint(1, 7))
    for m in range(1, 8):
        n = m + 1
        for trial in range(4):
            x = [Q(fr(), fr()) for _ in range(n)]
            if trial == 1:
                x[0] = Q(0)
            if all(v.n2() == 0 for v in x):
                continue
            H = [Fraction(-1), Fraction(-1) + Fraction(1, 50), Fraction(3, 7), Fraction(-9, 4)][trial]
            N2 = sum(v.n2() for v in x)             # ||x||^2
            D = 1 + H + N2
            for k in range(1, m + 1):
                Ek = E_exact(x, H, k, m)
                lk = (m - k) // 2
                # T2: coefficient of w^{-k}, w = e^{i theta}: H+1+r^2 - conj(x) w - x w^{-1}
                coeff = Q(0)
                for xj in x:
                    poly = {0: Q(1)}
                    base = {0: Q(H + 1 + xj.n2()), 1: Q(-xj.a, xj.b), -1: Q(-xj.a, -xj.b)}
                    for _ in range(m):
                        new = {}
                        for e, c in poly.items():
                            for de, f in base.items():
                                new[e + de] = new.get(e + de, Q(0)) + c * f
                        poly = new
                    coeff = coeff + poly.get(-k, Q(0))
                if not coeff == Ek * (-1) ** k:
                    ok2 = False
                if H < -1:
                    continue
                # T1: use |a_j|^2 = |x_j|^2/N2 and a_j^k = x_j^k / N^k; compare the sums multiplied by N^k (rational)
                beta = (1 + H) / D
                c = N2 / D ** 2
                s = c / (1 + c)
                Psi = Q(0)
                for xj in x:
                    aj2 = xj.n2() / N2
                    Psi = Psi + xj.pw(k) * sum(gam(m, k, l) * s ** l * (1 - s) ** (lk - l) * aj2 ** l * (beta + (1 - beta) * aj2) ** (m - 2 * l - k)
                                               for l in range(lk + 1))
                if not Psi * (D ** (m - k) * (1 + c) ** lk) == Ek:
                    ok1 = False
                # inverse chart
                if not ((1 - beta) / c == D and (1 - beta) ** 2 / c == N2 and beta * (1 - beta) / c == 1 + H):
                    ok3 = False
                if H > -1:
                    al = 1 / (1 + H)
                    if c != al * beta * (1 - beta):
                        ok4 = False
                    Phi = Q(0)
                    for xj in x:
                        aj2 = xj.n2() / N2
                        Phi = Phi + xj.pw(k) * sum(gam(m, k, l) * al ** l * (beta * (1 - beta)) ** l * aj2 ** l * (beta + (1 - beta) * aj2) ** (m - 2 * l - k)
                                                   for l in range(lk + 1))
                    if not Phi * (D ** (m - k)) == Ek:
                        ok5 = False
    report("T1  eq:EPsi, H >= -1 incl. H = -1 and a point x_j = 0 (exact, m <= 7)", ok1)
    report("T1' inverse chart D=(1-beta)/c, |x|^2=(1-beta)^2/c, 1+H=beta(1-beta)/c; c=alpha beta(1-beta); eq:EPhi (exact)", ok3 and ok4 and ok5)
    report("T2  (-1)^k E_k is the coefficient of e^{-ik theta}, also for H = -9/4 (exact)", ok2)


# ---------------------------------------------------------------- floating point
def Psi_num(a, beta, s, m):
    out = np.empty(m, dtype=complex)
    r2 = np.abs(a) ** 2
    B = beta + (1 - beta) * r2
    for k in range(1, m + 1):
        lk = (m - k) // 2
        tot = 0
        for l in range(lk + 1):
            tot = tot + gam(m, k, l) * s ** l * (1 - s) ** (lk - l) * r2 ** l * B ** (m - 2 * l - k)
        out[k - 1] = np.sum(a ** k * tot)
    return out


def E_num(x, H, m):
    out = np.empty(m, dtype=complex)
    r2 = np.abs(x) ** 2
    for k in range(1, m + 1):
        tot = 0
        for l in range((m - k) // 2 + 1):
            tot = tot + gam(m, k, l) * r2 ** l * (H + 1 + r2) ** (m - 2 * l - k)
        out[k - 1] = np.sum(x ** k * tot)
    return out


_cache = {}


def ngon_vectors(n):
    if n not in _cache:
        w = np.exp(2j * np.pi / n)
        _cache[n] = np.array([[w ** p for p in (0,) + q] for q in itertools.permutations(range(1, n))]) / np.sqrt(n)
    return _cache[n]


def dist_R(x):
    """distance of x to the set R_n of labelled regular n-gons in C^n (union of (n-1)! punctured complex lines)"""
    n = len(x)
    ip = np.abs(ngon_vectors(n).conj() @ x)
    return np.sqrt(max(0.0, np.sum(np.abs(x) ** 2) - ip.max() ** 2))


def faces(rnd):
    g = [0.0, 1e-6, 1e-3, 0.05, 0.3, 0.7, 0.95, 0.999, 1 - 1e-6, 1.0]
    pts = [(b, s) for b in g for s in g if (b in (0.0, 1.0) or s in (0.0, 1.0))]
    pts += [(rnd.random(), rnd.random()) for _ in range(12)]
    pts += [(10 ** rnd.uniform(-5, -1), 1 - 10 ** rnd.uniform(-5, -1)) for _ in range(5)]
    pts += [(1 - 10 ** rnd.uniform(-5, -1), 10 ** rnd.uniform(-5, -1)) for _ in range(5)]
    pts += [(1 - 10 ** rnd.uniform(-5, -1), 1 - 10 ** rnd.uniform(-5, -1)) for _ in range(5)]
    return pts


def T3():
    rnd = random.Random(3)
    rs = np.random.default_rng(3)
    bad = []
    found = {3: 0, 4: 0, 5: 0}
    for n, starts in ((3, 14), (4, 14), (5, 8)):
        m = n - 1
        for beta, s in faces(rnd):
            def fun(v):
                a = v[:n] + 1j * v[n:]
                p = Psi_num(a, beta, s, m)
                return np.concatenate([p.real, p.imag, [np.sum(np.abs(a) ** 2) - 1]])
            for _ in range(starts):
                v0 = rs.normal(size=2 * n)
                if rs.random() < 0.3:                      # start with one or two small points
                    v0[[0, n]] *= 1e-3
                v0 /= np.linalg.norm(v0)
                sol = least_squares(fun, v0, xtol=1e-15, ftol=1e-15, gtol=1e-15, max_nfev=300)
                if np.max(np.abs(sol.fun)) < 1e-11:
                    a = sol.x[:n] + 1j * sol.x[n:]
                    found[n] += 1
                    if dist_R(a) > 1e-5:
                        bad.append((n, beta, s, dist_R(a), np.abs(a)))
    report("T3  every zero of Psi(.;beta,s) found on S is a regular n-gon (n=3,4,5; faces, corners, interior of [0,1]^2)", not bad,
           "zeros found: %s; exceptions: %d" % (found, len(bad)))
    for b in bad[:5]:
        print("      ", b)


def min_ratio(n, beta, s, rs, starts):
    m = n - 1

    def f(v):
        a = v[:n] + 1j * v[n:]
        a = a / np.linalg.norm(a)
        d = dist_R(a)
        if d < 1e-9:
            return 1e3
        return np.linalg.norm(Psi_num(a, beta, s, m)) / d
    best = 1e9
    arg = None
    for i in range(starts):
        v = rs.normal(size=2 * n)
        if i % 3 == 0:
            a = ngon_vectors(n)[rs.integers(len(ngon_vectors(n)))]
            v = np.concatenate([a.real, a.imag]) + 0.02 * v
        r = minimize(f, v, method="Nelder-Mead", options={"maxiter": 1200, "xatol": 1e-9, "fatol": 1e-12})
        if r.fun < best:
            best, arg = r.fun, r.x
    return best, arg


def T4():
    rs = np.random.default_rng(5)
    for n, starts in ((3, 9), (4, 6)):
        rows = []
        for beta in (0.0, 0.5, 1.0):
            for s in (0.0, 0.5, 1.0):
                rows.append((beta, s, min_ratio(n, beta, s, rs, starts)[0]))
        for beta, s in ((1e-4, 1 - 1e-4), (1 - 1e-4, 1 - 1e-4), (1 - 1e-4, 1e-4), (1e-4, 1e-4)):
            rows.append((beta, s, min_ratio(n, beta, s, rs, starts)[0]))
        ok = min(r[2] for r in rows) > 1e-3
        report("T4  n=%d: inf_a |Psi|/dist over S, faces and corners of [0,1]^2" % n, ok,
               "; ".join("(%g,%g): %.4f" % r for r in rows))


def T5():
    """sup of dist(x,R_n)/(|x| * (sum |E_k|^2/(|x|^{2k} D^{2(m-k)}))^{1/2}) for x of norm rho and shift H = -1+h.
    For n = 3 all l_k are 0 and the factor (1+c)^{l_k} of eq:EPsi is invisible, so n = 4, 5 (l_1 >= 1) are the relevant cases."""
    rs = np.random.default_rng(9)
    grid = ((0, 1e-4), (0, 1.0), (0, 1e4), (1e-8, 1e-4), (1e-4, 1e-4), (1e-2, 1e-4), (1e-12, 1e-3), (1e-3, 1e4), (1, 1e-5),
            (1e6, 1.0), (1e6, 1e3), (1e6, 1e6))
    for n, starts in ((3, 5), (4, 5), (5, 3)):
        m = n - 1
        rows = []
        for h, rho in grid:
            D = h + rho * rho

            def f(v):
                a = v[:n] + 1j * v[n:]
                a = a / np.linalg.norm(a)
                d = dist_R(a)
                if d < 1e-9:
                    return 0.0
                E = E_num_h(rho * a, h, m)
                q = np.sqrt(sum(abs(E[k - 1]) ** 2 / (rho ** (2 * k) * D ** (2 * (m - k))) for k in range(1, m + 1)))
                return -d / q
            best = 0
            for i in range(starts):
                v = rs.normal(size=2 * n)
                if i == 0:
                    a = ngon_vectors(n)[rs.integers(len(ngon_vectors(n)))]
                    v = np.concatenate([a.real, a.imag]) + 0.02 * v
                r = minimize(f, v, method="Nelder-Mead", options={"maxiter": 1000, "xatol": 1e-9, "fatol": 1e-12})
                best = min(best, r.fun)
            rows.append((h, rho, -best))
        sup = max(r[2] for r in rows)
        report("T5  n=%d: the constant needed in thm:topology(ii) for 1+H=h, |x|=rho is bounded" % n, sup < 100,
               "; ".join("(%g,%g): %.3f" % r for r in rows))


def E_num_h(x, h, m):
    """E_k with 1+H = h given directly (no cancellation)"""
    out = np.empty(m, dtype=complex)
    r2 = np.abs(x) ** 2
    for k in range(1, m + 1):
        tot = 0
        for l in range((m - k) // 2 + 1):
            tot = tot + gam(m, k, l) * r2 ** l * (h + r2) ** (m - 2 * l - k)
        out[k - 1] = np.sum(x ** k * tot)
    return out


def intrinsic_det(x, H, m):
    """determinant of d_x E restricted to (C x)^perp (or, for a zero, of the section on CP^{n-1}), complex orientations"""
    n = len(x)
    # complex orthonormal basis of the complement of x
    A = np.concatenate([x[:, None], np.eye(n, dtype=complex)], axis=1)
    q, _ = np.linalg.qr(A)
    basis = q[:, 1:n]
    eps = 1e-6
    J = np.empty((2 * m, 2 * m))
    for i in range(m):
        for jj, f in enumerate((1.0, 1j)):
            v = basis[:, i] * f
            d = (E_num(x + eps * v, H, m) - E_num(x - eps * v, H, m)) / (2 * eps)
            J[:m, 2 * i + jj] = d.real
            J[m:, 2 * i + jj] = d.imag
    # reorder rows (Re1, Im1, Re2, Im2, ...)
    order = [z for k in range(m) for z in (k, m + k)]
    return np.linalg.det(J[order]), np.linalg.cond(J)


def T6():
    ok = True
    info = []
    for n in range(3, 8):
        m = n - 1
        w = np.exp(2j * np.pi * np.arange(n) / n)
        lo = 1e99
        for H in (-1.0, -0.999, -0.9, -0.5, 0.0, 2.0):
            for r in (0.05, 0.4, 1.0, 3.0):
                x = r * w
                d, _ = intrinsic_det(x, H, m)
                scale = np.prod([(k * abs(sum(gam(m, k, l) * r ** (2 * l + k) * (H + 1 + r * r) ** (m - 2 * l - k) for l in range((m - k) // 2 + 1))) * np.sqrt(n) / r) ** 2
                                 for k in range(1, m + 1)])
                lo = min(lo, d / scale)
        ok = ok and lo > 1e-6
        info.append("n=%d: %.3g" % (n, lo))
    report("T6  determinant at regular n-gons positive for H >= -1 (normalised minimum)", ok, "; ".join(info))
    # information: H < -1
    for n in (3, 4, 5):
        m = n - 1
        w = np.exp(2j * np.pi * np.arange(n) / n)
        signs = []
        for fac in (0.3, 0.7, 0.95, 1.0, 1.05, 1.5, 3.0):
            H = -2.0                                  # R = 1; circumradius r = fac * R
            d, cond = intrinsic_det(fac * w, H, m)
            signs.append("%g:%+.2g(cond %.0e)" % (fac, d, cond))
        print("      information, H = -2 (R = 1), n = %d, circumradius:determinant  " % n + "  ".join(signs))


def T7():
    H = -1.7
    R = np.sqrt(-1 - H)
    ok = True
    for n in (3, 4, 5, 6):
        m = n - 1
        if n % 2:
            x = R * np.exp(2j * np.pi * np.arange(n) / n)
            x[0] = -x[0]
        else:
            x = R * np.array([1, -1] * (n // 2), dtype=complex)
            x[2:4] *= np.exp(0.7j)
        E = E_num(x, H, m)
        if np.max(np.abs(E)) > 1e-10 or abs(np.sum(np.abs(x) ** 2) - n * (-1 - H)) > 1e-12 or dist_R(x) < 1e-2:
            ok = False
    report("T7  thm:topneg(ii): the constructed points are zeros of norm rho and not regular", ok)
    # n = 3: all zeros on the sphere |x|^2 = 3(-1-H), modulo rotation, with their indices
    n, m = 3, 2
    rho = np.sqrt(n * (-1 - H))
    rs = np.random.default_rng(1)
    reps = []

    def fun(v):
        x = v[:n] + 1j * v[n:]
        e = E_num(x, H, m)
        return np.concatenate([e.real, e.imag, [np.sum(np.abs(x) ** 2) - rho ** 2]])
    for _ in range(600):
        v = rs.normal(size=2 * n)
        v *= rho / np.linalg.norm(v)
        sol = least_squares(fun, v, xtol=1e-15, ftol=1e-15, gtol=1e-15, max_nfev=200)
        if np.max(np.abs(sol.fun)) < 1e-11:
            x = sol.x[:n] + 1j * sol.x[n:]
            if not any(np.sqrt(max(0, 1 - (abs(np.vdot(x, y)) / rho ** 2) ** 2)) < 1e-4 for y in reps):
                reps.append(x)
    tot = 0
    txt = []
    for x in reps:
        d, cond = intrinsic_det(x, H, m)
        tot += int(np.sign(d)) if cond < 1e7 else 0
        txt.append("dist %.3f, |x_j| = %s, det %+.3g, cond %.1e" % (dist_R(x), np.round(np.abs(x), 4), d, cond))
    print("      n=3, H=-1.7, |x|^2=3(-1-H): %d zeros modulo rotation; sum of the signs of the nondegenerate ones %d (Euler number 2)" % (len(reps), tot))
    for s in txt:
        print("        " + s)


if __name__ == "__main__":
    which = sys.argv[1:] or ["T1", "T4", "T5", "T6", "T7"]
    table = {"T1": T1_T2, "T3": T3, "T4": T4, "T5": T5, "T6": T6, "T7": T7}
    for w_ in which:
        table[w_]()
    print()
    print("FAILED: %s" % FAIL if FAIL else "all checks of part 7 passed")
    sys.exit(1 if FAIL else 0)

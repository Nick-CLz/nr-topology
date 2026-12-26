#!/usr/bin/env python3
"""Referee F1-core, script 3: Proposition 3.1 (the paired Fejer test).

  A. EXACT (sympy): w(r)^2 K(s,r,t) + w(s)^2 K(r,s,t) = 2 w(r) w(s) V(r,s,t) for symbolic positive
     values f_k(r), f_k(s), w(r), w(s) and symbolic weights c_k (m = 1..5).
  B. EXACT (rational arithmetic): the summed identity of the proof,
        sum_{pairs in J} 2 w_i w_j V(r_i,r_j,th_i-th_j) + (n-n') sum_{i in J} w_i^2
            = 2 Re sum_k c_k E_k(x) sum_{i in J} w_i^2 e^{-ik th_i} / f_k(r_i),
     for p = n-1, w = r^p, rational H (also H in (-1,0)) and points with rational coordinates on rational
     angles (Gaussian rationals on Pythagorean directions), including points at the origin and repeated points.
     For E_k = 0 this is the identity displayed in the proof.
  C. NUMERICAL the same identity for non-integer p (f_k by quadrature, 25 digits).
  D. EXACT the Fejer kernel: n F_n(t) = |1+z+...+z^m|^2 at z = e^{it} (so F_n >= 0, F_n(0) = n, zeros at
     2 pi j/n, j not divisible by n); NUMERICAL: E_k = 0 on regular n-gons for 1 <= k <= n-1.
Run time: a few seconds.
"""
import sys
from fractions import Fraction as Fr
import mpmath as mp
import sympy as sp

OK = True


def report(name, ok, extra=""):
    global OK
    OK = OK and bool(ok)
    print(("PASS  " if ok else "FAIL  ") + name + ("   " + extra if extra else ""))


def part_A():
    ok = True
    t = sp.symbols('t', real=True)
    for m in range(1, 6):
        a = sp.symbols('a1:%d' % (m + 1), positive=True)   # f_k(r)
        b = sp.symbols('b1:%d' % (m + 1), positive=True)   # f_k(s)
        c = sp.symbols('c1:%d' % (m + 1), positive=True)
        u, v = sp.symbols('u v', positive=True)             # w(r), w(s)
        K_sr = 1 + 2 * sum(c[k] * b[k] / a[k] * sp.cos((k + 1) * t) for k in range(m))   # K(s,r,t)
        K_rs = 1 + 2 * sum(c[k] * a[k] / b[k] * sp.cos((k + 1) * t) for k in range(m))   # K(r,s,t)
        X = [(a[k] / u) / (b[k] / v) for k in range(m)]                                   # e^{L_k}
        V = sp.Rational(1, 2) * (u / v + v / u) + 2 * sum(c[k] * (X[k] + 1 / X[k]) / 2 * sp.cos((k + 1) * t) for k in range(m))
        ok = ok and sp.simplify(sp.expand(u ** 2 * K_sr + v ** 2 * K_rs - 2 * u * v * V)) == 0
    report("A  EXACT  w(r)^2 K(s,r,.) + w(s)^2 K(r,s,.) = 2 w(r) w(s) V(r,s,.), m = 1..5", ok)


# ---------- exact complex rationals
class Q2:
    """a + b i with rational a, b."""
    __slots__ = ('a', 'b')

    def __init__(self, a, b=0):
        self.a = Fr(a)
        self.b = Fr(b)

    def __add__(self, o):
        o = o if isinstance(o, Q2) else Q2(o)
        return Q2(self.a + o.a, self.b + o.b)
    __radd__ = __add__

    def __mul__(self, o):
        o = o if isinstance(o, Q2) else Q2(o)
        return Q2(self.a * o.a - self.b * o.b, self.a * o.b + self.b * o.a)
    __rmul__ = __mul__

    def conj(self):
        return Q2(self.a, -self.b)

    def __pow__(self, k):
        r = Q2(1)
        for _ in range(k):
            r = r * self
        return r

    def __eq__(self, o):
        o = o if isinstance(o, Q2) else Q2(o)
        return self.a == o.a and self.b == o.b


def fk_exact(m, k, r, H):
    """f_k(r) for p = m (closed form checked in F1-core_fourier.py)."""
    A = H + 1 + r * r
    tot = Fr(0)
    for l in range(0, (m - k) // 2 + 1):
        g = Fr(sp.factorial(m), sp.factorial(l) * sp.factorial(l + k) * sp.factorial(m - 2 * l - k))
        tot += g * r ** (2 * l + k) * A ** (m - 2 * l - k)
    return tot


def part_B():
    # unit vectors with rational coordinates
    dirs = [Q2(1, 0), Q2(Fr(3, 5), Fr(4, 5)), Q2(Fr(-5, 13), Fr(12, 13)), Q2(Fr(-8, 17), Fr(-15, 17)),
            Q2(Fr(20, 29), Fr(-21, 29)), Q2(0, 1), Q2(Fr(-4, 5), Fr(3, 5))]
    configs = []
    # (n, H, list of (radius, direction index))
    configs.append((2, Fr(0), [(Fr(1), 0), (Fr(1, 2), 1)]))
    configs.append((3, Fr(0), [(Fr(1), 0), (Fr(0), 0), (Fr(7, 3), 2)]))                  # origin, |x|=1
    configs.append((4, Fr(2, 3), [(Fr(1, 2), 1), (Fr(1, 2), 1), (Fr(3), 3), (Fr(0), 0)]))  # repeated, origin
    configs.append((4, Fr(-1, 4), [(Fr(1, 2), 0), (Fr(3, 2), 4), (Fr(1, 5), 5), (Fr(4), 6)]))  # boundary radii, H<0
    configs.append((5, Fr(-9, 25), [(Fr(2, 5), 1), (Fr(8, 5), 1), (Fr(0), 0), (Fr(0), 0), (Fr(2), 3)]))
    configs.append((6, Fr(5), [(Fr(1), 0), (Fr(2), 1), (Fr(3), 2), (Fr(1, 3), 3), (Fr(1, 7), 4), (Fr(9, 4), 5)]))
    ok = True
    for (n, H, pts) in configs:
        m = n - 1
        for (r, d) in pts:
            assert H + (1 - r) ** 2 >= 0
        J = [i for i, (r, d) in enumerate(pts) if r > 0]
        nprime = len(J)
        c = [Fr(n - k, n) for k in range(0, n)]
        w = {i: pts[i][0] ** m for i in J}
        f = {(k, i): fk_exact(m, k, pts[i][0], H) for k in range(0, m + 1) for i in J}
        e = {i: dirs[pts[i][1]] for i in J}          # e^{i theta_i}
        # E_k
        E = {}
        for k in range(1, m + 1):
            tot = Q2(0)
            for i in J:
                tot = tot + (e[i] ** k) * f[(k, i)]
            E[k] = tot
        # left side
        lhs = Fr(n - nprime) * sum(w[i] ** 2 for i in J)
        for ai in range(len(J)):
            for bi in range(ai + 1, len(J)):
                i, j = J[ai], J[bi]
                # cos k(theta_i - theta_j) = Re( e_i^k conj(e_j)^k )
                V = Fr(1, 2) * (w[i] / w[j] + w[j] / w[i])
                for k in range(1, m + 1):
                    X = (f[(k, i)] / w[i]) / (f[(k, j)] / w[j])
                    ck = ((e[i] ** k) * (e[j].conj() ** k)).a
                    V += 2 * c[k] * (X + 1 / X) / 2 * ck
                lhs += 2 * w[i] * w[j] * V
        rhs = Fr(0)
        for k in range(1, m + 1):
            inner = Q2(0)
            for i in J:
                inner = inner + (e[i].conj() ** k) * (w[i] ** 2 / f[(k, i)])
            rhs += 2 * c[k] * (E[k] * inner).a
        ok = ok and (lhs == rhs)
    report("B  EXACT  summed identity of the proof (6 rational configurations; origin, repeats, H<0, boundary radii)", ok)


def part_C():
    mp.mp.dps = 25

    def fq(p, k, r, H):
        d = (H + (1 - r) ** 2) / (4 * r)
        val = mp.quad(lambda t: (d + mp.sin(t / 2) ** 2) ** p * mp.cos(k * t), mp.linspace(0, mp.pi, 2 * k + 3))
        return (-1) ** k * (4 * r) ** p * val / mp.pi

    worst = mp.mpf(0)
    for (n, p, H, pts) in [
        (3, mp.mpf('2.5'), mp.mpf('0.3'), [(mp.mpf('0.8'), mp.mpf('0.3')), (mp.mpf('1.9'), mp.mpf('2.2')), (mp.mpf(0), mp.mpf(0))]),
        (4, mp.mpf('3.7'), mp.mpf('-0.16'), [(mp.mpf('0.55'), mp.mpf('0.1')), (mp.mpf('1.45'), mp.mpf('-1.2')),
                                             (mp.mpf('0.55'), mp.mpf('0.1')), (mp.mpf('2.5'), mp.mpf('3.0'))]),
        (2, mp.mpf('1.5'), mp.mpf(0), [(mp.mpf(1), mp.mpf('0.4')), (mp.mpf('0.2'), mp.mpf('2.0'))]),
    ]:
        m = n - 1
        J = [i for i, (r, th) in enumerate(pts) if r > 0]
        c = [mp.mpf(n - k) / n for k in range(n)]
        w = {i: pts[i][0] ** p for i in J}
        f = {(k, i): fq(p, k, pts[i][0], H) for k in range(1, m + 1) for i in J}
        E = {k: sum(f[(k, i)] * mp.expj(k * pts[i][1]) for i in J) for k in range(1, m + 1)}
        lhs = (n - len(J)) * sum(w[i] ** 2 for i in J)
        for ai in range(len(J)):
            for bi in range(ai + 1, len(J)):
                i, j = J[ai], J[bi]
                V = (w[i] / w[j] + w[j] / w[i]) / 2
                for k in range(1, m + 1):
                    Lk = mp.log((f[(k, i)] / w[i]) / (f[(k, j)] / w[j]))
                    V += 2 * c[k] * mp.cosh(Lk) * mp.cos(k * (pts[i][1] - pts[j][1]))
                lhs += 2 * w[i] * w[j] * V
        rhs = mp.mpf(0)
        for k in range(1, m + 1):
            inner = sum(w[i] ** 2 * mp.expj(-k * pts[i][1]) / f[(k, i)] for i in J)
            rhs += 2 * c[k] * mp.re(E[k] * inner)
        worst = max(worst, abs(lhs - rhs) / max(abs(lhs), mp.mpf(1)))
    report("C  NUMERICAL summed identity for non-integer p (3 configurations)", worst < mp.mpf('1e-18'),
           "max rel. err %s" % mp.nstr(worst, 3))


def part_D():
    # F_n: sum_{|k|<=m} (n-|k|) z^{k+m} = (1 + z + ... + z^m)^2  (exact integer coefficients).  On |z| = 1 this is
    # z^m |1+...+z^m|^2, so n F_n(t) = (sin(nt/2)/sin(t/2))^2 >= 0, F_n(0) = n, and F_n vanishes exactly at the
    # n-th roots of unity other than 1.
    ok = True
    for n in range(2, 60):
        m = n - 1
        sq = [0] * (2 * m + 1)
        for a in range(n):
            for b in range(n):
                sq[a + b] += 1
        if sq != [n - abs(k) for k in range(-m, m + 1)]:
            ok = False
    report("D1 EXACT  sum_{|k|<=m} (n-|k|) z^{k+m} = (1+z+...+z^m)^2, 2 <= n < 60 (closed form and zeros of F_n)", ok)
    # regular n-gon => E_k = 0 for 1 <= k <= n-1: sum_j w^{jk} = 0 for an n-th root of unity w^k != 1 (30 digits)
    mp.mp.dps = 30
    worst = mp.mpf(0)
    for n in range(2, 13):
        for k in range(1, n):
            worst = max(worst, abs(sum(mp.expj(2 * mp.pi * j * k / n) for j in range(n))))
    report("D2 NUMERICAL sum_j e^{2 pi i jk/n} = 0 for 1 <= k <= n-1, 2 <= n <= 12 (so E_k = 0 on regular n-gons)",
           worst < mp.mpf(10) ** (-27), "max abs %s" % mp.nstr(worst, 3))


if __name__ == "__main__":
    part_A()
    part_B()
    part_C()
    part_D()
    print("ALL PASS" if OK else "SOME FAILED")
    sys.exit(0 if OK else 1)

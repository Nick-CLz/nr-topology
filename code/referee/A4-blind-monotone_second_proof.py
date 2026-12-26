#!/usr/bin/env python3
"""A4-blind-monotone, script 4: checks of the SECOND, independent proof of the key lemma.

M(y,nu) = d/dy log w = -k - t(t+2) p_t(t,k)/p(t,k),  k = sqrt(nu),  t = coth y - 1  (see scripts 2, 3).
Second proof: M is analytic in nu off the cut (-infinity,0], M = -k + O(1/|k|), and on the cut
(nu = -lambda + i0, k = i kappa, kappa = sqrt(lambda))
    -Im M = kappa * prod_{s=1}^m (s^2 + kappa^2) / |p(t, i kappa)|^2  > 0.                      (I)
Collapsing Cauchy's integral on the cut gives, for ANY distinct nodes x_0,...,x_j >= 0 and j >= 1,
    (-1)^j M[x_0,...,x_j] = (2/pi) int_0^oo kappa^2 prod(s^2+kappa^2) / |p(t,i kappa)|^2
                                            / prod_i (kappa^2 + x_i)  d kappa  > 0.            (II)
[1] identity (I), i.e. kappa|p|^2 + t(t+2) Im(p_t conj p) = kappa prod(s^2+kappa^2): exact, polynomial in (t,kappa)
[2] formula (II) at coinciding nodes (derivatives) and at the integer nodes nu_i = (m-i)^2: 40-digit quadrature
[3] formula (II) integrated over y in (y2,y1) against the divided differences of L_k computed from the
    definition of h_k
[4] p(t,k) has no zero with Re k >= 0 (numerical root check, the proof is by an energy identity)
"""
import time
from fractions import Fraction as F
from math import comb, factorial
from mpmath import mp, mpf, mpc


def pmul(a, b):
    r = [0] * (len(a) + len(b) - 1)
    for i, x in enumerate(a):
        if x:
            for j, y in enumerate(b):
                r[i + j] += x * y
    return r


def A_polys(m):
    out = []
    for i in range(m + 1):
        q = [F(factorial(m + i), 2 ** i * factorial(i) * factorial(m - i))]
        for s in range(i + 1, m + 1):
            q = pmul(q, [F(s), F(1)])
        out.append(q)
    return out


def exact_identity(mmax):
    t0 = time.time()
    for m in range(1, mmax + 1):
        A = A_polys(m)
        # p(t, i kappa) = a + i b ;  store a, b as dict power of t -> list in kappa (common degree m)
        a = [[(c if r % 4 == 0 else -c) if r % 2 == 0 else F(0) for r, c in enumerate(q)] for q in A]
        b = [[(c if r % 4 == 1 else -c) if r % 2 == 1 else F(0) for r, c in enumerate(q)] for q in A]
        tot = [[F(0)] * (2 * m + 2) for _ in range(2 * m + 3)]   # tot[power of t][power of kappa]

        def add(i, pol, c=1, shift=0):
            if c:
                for r, z in enumerate(pol):
                    if z:
                        tot[i][r + shift] += c * z
        for i in range(m + 1):
            for l in range(m + 1):
                add(i + l, pmul(a[i], a[l]), 1, 1)
                add(i + l, pmul(b[i], b[l]), 1, 1)
                # t(t+2)(a b_t - b a_t): a_i t^i * l b_l t^(l-1) - b_i t^i * l a_l t^(l-1)
                if l:
                    ab = pmul(a[i], b[l])
                    ba = pmul(b[i], a[l])
                    add(i + l + 1, ab, l)
                    add(i + l, ab, 2 * l)
                    add(i + l + 1, ba, -l)
                    add(i + l, ba, -2 * l)
        rhs = [F(0), F(1)]
        for s in range(1, m + 1):
            rhs = pmul(rhs, [F(s * s), F(0), F(1)])
        assert tot[0][:len(rhs)] == rhs and not any(tot[0][len(rhs):])
        assert all(not any(row) for row in tot[1:]), m
    print(f"[1] identity (I) exact for all 1 <= m <= {mmax}: OK  ({time.time() - t0:.1f}s)")


def pk(m, t):
    q = [mpf(1)]
    P = [mpf(0)] * (m + 1)
    Q = [mpf(0)] * (m + 1)
    for i in range(m, -1, -1):
        a = mpf(factorial(m + i)) / (2 ** i * factorial(i) * factorial(m - i))
        for r, c in enumerate(q):
            P[r] += a * t ** i * c
            if i:
                Q[r] += a * i * t ** (i - 1) * (t * (t + 2)) * c
        if i:
            q = [(q[r] * i if r < len(q) else 0) + (q[r - 1] if r else 0) for r in range(len(q) + 1)]
    return P[::-1], Q[::-1]


def M(m, y, nu):
    t = mp.coth(y) - 1
    P, Q = pk(m, t)
    k = mp.sqrt(nu)
    return -k - mp.polyval(Q, k) / mp.polyval(P, k)


def divdiff(xs, fs):
    c = list(fs)
    out = [c[0]]
    for j in range(1, len(xs)):
        for i in range(len(xs) - 1, j - 1, -1):
            c[i] = (c[i] - c[i - 1]) / (xs[i] - xs[i - j])
        out.append(c[j])
    return out


def density(m, y):
    P, _ = pk(m, mp.coth(y) - 1)

    def f(kap):
        r = mpf(1)
        for s in range(1, m + 1):
            r *= s * s + kap * kap
        z = mp.polyval(P, mpc(0, kap))
        return 2 / mp.pi * kap ** 2 * r / (z.real ** 2 + z.imag ** 2)
    return f


def numeric_formula():
    t0 = time.time()
    worst = mpf(0)
    n = 0
    for m, y in ((1, '0.5'), (2, '0.1'), (3, '1.3'), (5, '0.4'), (8, '0.25')):
        y = mpf(y)
        mp.dps = 40
        f = density(m, y)
        br = [0, 1, m, 3 * m, 10 * m, mp.inf]
        nodes = [mpf((m - i) ** 2) for i in range(m + 1)]
        mp.dps = 120
        dd = divdiff(nodes, [M(m, mpf(y), x) for x in nodes])
        mp.dps = 40
        for j in range(1, m + 1):
            def g(kap):
                r = f(kap)
                for x in nodes[:j + 1]:
                    r /= kap * kap + x
                return r
            if j == m:   # last node is 0: integrand prod.../kappa^2 stays bounded, avoid 0/0
                g0 = g

                def g(kap, g0=g0):
                    return g0(kap if kap > mpf(10) ** -30 else mpf(10) ** -30)
            I = mp.quad(g, br)
            err = abs(I - (-1) ** j * dd[j]) / abs(dd[j])
            assert mp.isfinite(I) and err < mpf(10) ** -20
            worst = max(worst, err)
            n += 1
            assert dd[j] * (-1) ** j > 0
    print(f"[2] formula (II) at the integer nodes: {n} divided differences of M, worst relative error {mp.nstr(worst, 3)}  ({time.time() - t0:.1f}s)")
    # control: with the factor s = m of the density left out the formula must fail visibly
    m, y = 3, mpf('1.3')
    f = density(m, y)
    nodes = [mpf(9), mpf(4)]
    mp.dps = 60
    d1 = divdiff(nodes, [M(m, y, x) for x in nodes])[1]
    mp.dps = 40
    I = mp.quad(lambda z: f(z) * m * m / (m * m + z * z) / ((z * z + 9) * (z * z + 4)), [0, 1, 3, 10, 30, mp.inf])
    print(f"    control (one factor of the density removed): relative error {mp.nstr(abs(I + d1) / abs(d1), 3)}, correctly not small")


def numeric_L():
    t0 = time.time()
    worst = mpf(0)
    n = 0
    for m, y1, y2 in ((1, '1.0', '0.4'), (2, '0.9', '0.3'), (3, '2.0', '0.7')):
        y1, y2 = mpf(y1), mpf(y2)
        mp.dps = 60
        nodes = [mpf((m - i) ** 2) for i in range(m + 1)]
        L = []
        for k in range(m, -1, -1):
            a = sum(comb(m, i) * comb(m, i + k) * mp.exp((m - k - 2 * i) * y1) for i in range(m - k + 1))
            b = sum(comb(m, i) * comb(m, i + k) * mp.exp((m - k - 2 * i) * y2) for i in range(m - k + 1))
            L.append(mp.log(a / b))
        dd = divdiff(nodes, L)
        mp.dps = 18
        for j in range(1, m + 1):
            def inner(y):
                f = density(m, y)

                def g(kap):
                    kap = max(kap, mpf(10) ** -12)
                    r = f(kap)
                    for x in nodes[:j + 1]:
                        r /= kap * kap + x
                    return r
                return mp.quad(g, [0, 1, m + 1, 10 * m, mp.inf])
            I = mp.quad(inner, [y2, (y1 + y2) / 2, y1], maxdegree=4)
            mp.dps = 60   # compare at 60 digits, otherwise both sides are rounded to 18 digits first
            err = abs(I - (-1) ** j * dd[j]) / abs(dd[j])
            assert mp.isfinite(I) and err < mpf(10) ** -12
            mp.dps = 18
            worst = max(worst, err)
            n += 1
    print(f"[3] double integral against the divided differences of L_k from the definition: {n} values, "
          f"worst relative error {mp.nstr(worst, 3)}  ({time.time() - t0:.1f}s)")


def roots():
    t0 = time.time()
    mp.dps = 60
    worst = -mpf(10) ** 9
    for m in (1, 2, 3, 5, 8, 12, 16):
        for y in ('0.01', '0.2', '1', '3', '10'):
            P, _ = pk(m, mp.coth(mpf(y)) - 1)
            r = mp.polyroots(P, maxsteps=400, extraprec=400)
            worst = max(worst, max(mp.re(z) for z in r))
    print(f"[4] largest real part of a zero k of p(t,k), m <= 16, y in [0.01,10]: {mp.nstr(worst, 6)} (must be < 0)  ({time.time() - t0:.1f}s)")


if __name__ == "__main__":
    exact_identity(40)
    numeric_formula()
    numeric_L()
    roots()

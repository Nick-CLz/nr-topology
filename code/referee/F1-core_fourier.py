#!/usr/bin/env python3
"""Referee F1-core, script 1: Section 2 (the Fourier system).

Checks, independently of the paper's own programs:
  A. EXACT    integer p = m: h_k(y) = sum_l C(m,l) C(m,l+k) e^{(m-k-2l)y}  (Laurent polynomial identity)
              and the closed form f_k(r) = sum_l gamma_{k,l} r^{2l+k} (H+1+r^2)^{m-2l-k};
              the inversion r -> (1+H)/r for integer p.
  B. NUMERICAL (30 digits) real p > 0: the series (eq:hkseries) against the integral (eq:hk),
              for 0 <= k, also k > p, and y > 0.
  C. NUMERICAL h_k(0) = Gamma(2p+1)/(Gamma(p+k+1) Gamma(p-k+1)) against the integral at y = 0,
              for all k >= 0 (the proof of Theorem 1.1 needs k = n > p).
  D. NUMERICAL f_k(r) = r^p h_k(Y(r)); Y(r*) = Y(r) for r* = (1+H)/r; r^{-2p} f_0(r) = (1+H)^{-p} f_0(r*).
  E. NUMERICAL Lemma 2.2: Fourier coefficients of sum_j (H+|e^{i t}-x_j|^2)^p against (-1)^k E_k(x),
              with points at the origin, on the unit circle (H = 0), at the boundary radii 1-h, 1+h
              (H = -h^2), repeated points, n = 2, non-integer p.
Run time: a few seconds.
"""
import sys
import mpmath as mp
import sympy as sp

mp.mp.dps = 30
OK = True


def report(name, ok, extra=""):
    global OK
    OK = OK and bool(ok)
    print(("PASS  " if ok else "FAIL  ") + name + ("   " + extra if extra else ""))


# ---------------------------------------------------------------- A (exact)
def part_A():
    q, z, r, H = sp.symbols('q z r H')
    ok1 = True
    ok2 = True
    for m in range(1, 9):
        # (2cosh y - 2cos psi)^m with q = e^{-y}, z = e^{i psi}
        expr = sp.expand((1 / q + q - z - 1 / z) ** m)
        A = H + 1 + r ** 2
        expr2 = sp.expand((A - r * (z + 1 / z)) ** m)
        for k in range(0, m + 1):
            coeff = sp.expand(expr * z ** m).coeff(z, m + k)   # coefficient of z^k
            hk = sp.expand((-1) ** k * coeff)
            closed = sum(sp.binomial(m, l) * sp.binomial(m, l + k) * q ** (-(m - k - 2 * l))
                         for l in range(0, m - k + 1))
            if sp.simplify(hk - closed) != 0:
                ok1 = False
            coeff2 = sp.expand(expr2 * z ** m).coeff(z, m + k)
            fk = sp.expand((-1) ** k * coeff2)
            closed2 = sum(sp.factorial(m) / (sp.factorial(l) * sp.factorial(l + k) * sp.factorial(m - 2 * l - k))
                          * r ** (2 * l + k) * A ** (m - 2 * l - k) for l in range(0, (m - k) // 2 + 1))
            if sp.expand(fk - closed2) != 0:
                ok2 = False
    report("A1 EXACT  h_k for integer p=m, 1<=m<=8, 0<=k<=m (finite sum of positive terms)", ok1)
    report("A2 EXACT  f_k(r)=sum_l gamma_{k,l} r^{2l+k}(H+1+r^2)^{m-2l-k}, 1<=m<=8", ok2)
    # inversion r -> r* = (1+H)/r for integer p = m:  r^{-m} f_k(r) = r*^{-m} f_k(r*)  (i.e. Y(r*) = Y(r)),
    # in particular r^{-2m} f_0(r) = (1+H)^{-m} f_0(r*)
    ok3 = True
    for m in range(1, 7):
        for k in range(0, m + 1):
            def fk(rr):
                A = H + 1 + rr ** 2
                return sum(sp.factorial(m) / (sp.factorial(l) * sp.factorial(l + k) * sp.factorial(m - 2 * l - k))
                           * rr ** (2 * l + k) * A ** (m - 2 * l - k) for l in range(0, (m - k) // 2 + 1))
            rs = (1 + H) / r
            if sp.simplify(fk(r) / r ** m - fk(rs) / rs ** m) != 0:
                ok3 = False
        A = H + 1 + r ** 2
        f0 = lambda rr: sum(sp.factorial(m) / (sp.factorial(l) ** 2 * sp.factorial(m - 2 * l)) * rr ** (2 * l) * (H + 1 + rr ** 2) ** (m - 2 * l)
                            for l in range(0, m // 2 + 1))
        if sp.simplify(f0(r) / r ** (2 * m) - f0((1 + H) / r) / (1 + H) ** m) != 0:
            ok3 = False
    report("A3 EXACT  r^{-m} f_k(r) = r*^{-m} f_k(r*) and r^{-2m} f_0(r) = (1+H)^{-m} f_0(r*), r* = (1+H)/r, 1<=m<=6", ok3)


# ---------------------------------------------------------------- numerics
def h_int(p, k, y):
    """(eq:hk) by quadrature; integrand even in psi, so integrate over [0,pi] and double."""
    c = 2 * mp.cosh(y)
    f = lambda t: (c - 2 * mp.cos(t)) ** p * mp.cos(k * t)
    val = mp.quad(f, mp.linspace(0, mp.pi, 2 * max(k, 1) + 3))
    return (-1) ** k * val / mp.pi


def h_series(p, k, y):
    """(eq:hkseries)."""
    return (-1) ** k * mp.rf(-p, k) / mp.factorial(k) * mp.exp((p - k) * y) * mp.hyp2f1(-p, k - p, k + 1, mp.exp(-2 * y))


def h_zero(p, k):
    return mp.gamma(2 * p + 1) * mp.rgamma(p + k + 1) * mp.rgamma(p - k + 1)


def part_B():
    worst = mp.mpf(0)
    for p in [mp.mpf('0.3'), mp.mpf(1), mp.mpf('1.5'), mp.mpf(2), mp.mpf('2.75'), mp.mpf(4), mp.mpf('6.2')]:
        for k in range(0, 9):
            for y in [mp.mpf('0.05'), mp.mpf('0.4'), mp.mpf(1), mp.mpf('2.5')]:
                a = h_int(p, k, y)
                b = h_series(p, k, y)
                err = abs(a - b) / max(abs(a), abs(b), mp.mpf(1))
                worst = max(worst, err)
    report("B  NUMERICAL (eq:hkseries) = (eq:hk), p in {0.3,1,1.5,2,2.75,4,6.2}, 0<=k<=8, y in {0.05,0.4,1,2.5}",
           worst < mp.mpf(10) ** (-20), "max rel. err %s" % mp.nstr(worst, 3))
    # positivity for 0 <= k <= p (statement of Lemma 2.1), sample
    okpos = True
    for p in [mp.mpf('0.3'), mp.mpf(1), mp.mpf('1.5'), mp.mpf(2), mp.mpf('2.75'), mp.mpf(4), mp.mpf('6.2')]:
        for k in range(0, int(mp.floor(p)) + 1):
            for y in [mp.mpf(0), mp.mpf('1e-6'), mp.mpf('0.05'), mp.mpf('0.4'), mp.mpf(1), mp.mpf('2.5'), mp.mpf(6)]:
                v = h_zero(p, k) if y == 0 else h_series(p, k, y)
                okpos = okpos and (v > 0)
    report("B' NUMERICAL h_k(y) > 0 for 0<=k<=p on the sample (including y=0)", okpos)


def part_C():
    worst = mp.mpf(0)
    for p in [mp.mpf('0.3'), mp.mpf(1), mp.mpf('1.5'), mp.mpf(2), mp.mpf('2.75'), mp.mpf(4), mp.mpf('6.2')]:
        for k in range(0, 9):
            a = h_int(p, k, mp.mpf(0))
            b = h_zero(p, k)
            err = abs(a - b) / max(abs(a), abs(b), mp.mpf(1))
            worst = max(worst, err)
            # limit of the series as y -> 0+ (Gauss's theorem, c-a-b = 2p+1 > 0)
            g = (-1) ** k * mp.rf(-p, k) / mp.factorial(k) * mp.gamma(k + 1) * mp.gamma(2 * p + 1) \
                * mp.rgamma(k + 1 + p) * mp.rgamma(p + 1)
            worst = max(worst, abs(g - b) / max(abs(b), mp.mpf(1)))
    report("C  NUMERICAL h_k(0)=Gamma(2p+1)/(Gamma(p+k+1)Gamma(p-k+1)) for ALL 0<=k<=8 (also k>p)",
           worst < mp.mpf(10) ** (-20), "max rel. err %s" % mp.nstr(worst, 3))
    # the case used in the proof of Theorem 1.1: k = n, n-1 < p  (p-n+1 > 0)
    ok = True
    for n in range(2, 9):
        for dp in ['0.001', '0.5', '0.999', '1', '1.5', '3.25']:
            p = n - 1 + mp.mpf(dp)
            ok = ok and (h_zero(p, n) > 0)
    report("C' h_n(0) > 0 for p = n-1+d, d in {0.001,0.5,0.999,1,1.5,3.25}, 2<=n<=8", ok)


def Y_of(r, H):
    return mp.acosh((H + 1 + r * r) / (2 * r))


def f_int(p, k, r, H):
    A = H + 1 + r * r
    f = lambda t: (A - 2 * r * mp.cos(t)) ** p * mp.cos(k * t)
    val = mp.quad(f, mp.linspace(0, mp.pi, 2 * max(k, 1) + 3))
    return (-1) ** k * val / mp.pi


def part_D():
    worst = mp.mpf(0)
    worst2 = mp.mpf(0)
    worst3 = mp.mpf(0)
    for H in [mp.mpf(0), mp.mpf('0.7'), mp.mpf('-0.25'), mp.mpf('-0.81')]:
        h = mp.sqrt(-H) if H < 0 else mp.mpf(0)
        radii = [mp.mpf('0.07'), (1 - h) / 2, 1 - h, 1 + h, 2 * (1 + h), mp.mpf(5)]
        if H >= 0:
            radii += [mp.mpf('0.9'), mp.mpf(1), mp.mpf('1.1')]
        for p in [mp.mpf(1), mp.mpf('1.5'), mp.mpf(3), mp.mpf('3.6')]:
            for r in radii:
                assert H + (1 - r) ** 2 >= -mp.mpf(10) ** (-25)
                Yr = Y_of(r, H) if abs(H + (1 - r) ** 2) > mp.mpf(10) ** (-25) else mp.mpf(0)
                for k in range(0, int(mp.floor(p)) + 1):
                    a = f_int(p, k, r, H)
                    hv = h_zero(p, k) if Yr == 0 else h_series(p, k, Yr)
                    b = r ** p * hv
                    worst = max(worst, abs(a - b) / max(abs(a), mp.mpf(1)))
                rs = (1 + H) / r
                # r* admissible, Y(r*) = Y(r)
                assert H + (1 - rs) ** 2 >= -mp.mpf(10) ** (-25)
                c1 = (H + 1 + r * r) / (2 * r)
                c2 = (H + 1 + rs * rs) / (2 * rs)
                worst2 = max(worst2, abs(c1 - c2))
                lhs = r ** (-2 * p) * f_int(p, 0, r, H)
                rhs = (1 + H) ** (-p) * f_int(p, 0, rs, H)
                worst3 = max(worst3, abs(lhs - rhs) / abs(lhs))
    report("D1 NUMERICAL f_k(r) = r^p h_k(Y(r)) incl. r=1 (H=0) and r=1-h,1+h (H=-h^2)",
           worst < mp.mpf(10) ** (-18), "max rel. err %s" % mp.nstr(worst, 3))
    report("D2 NUMERICAL cosh Y(r*) = cosh Y(r), r* = (1+H)/r", worst2 < mp.mpf(10) ** (-25),
           "max abs err %s" % mp.nstr(worst2, 3))
    report("D3 NUMERICAL r^{-2p} f_0(r) = (1+H)^{-p} f_0(r*)", worst3 < mp.mpf(10) ** (-18),
           "max rel. err %s" % mp.nstr(worst3, 3))


def part_E():
    mp.mp.dps = 20
    tests = []
    # (H, p, list of points)
    tests.append((mp.mpf(0), mp.mpf('1.5'), [mp.mpc(1, 0), mp.mpc('0.3', '-0.4')]))                 # n=2, |x_1|=1
    tests.append((mp.mpf(0), mp.mpf(2), [mp.mpc(0, 0), mp.mpc('0.6', '0.8'), mp.mpc('-1.2', '0.5')]))  # origin, |x|=1
    tests.append((mp.mpf('0.4'), mp.mpf('3.3'), [mp.mpc('0.2', '0.1'), mp.mpc('0.2', '0.1'), mp.mpc(2, 1), mp.mpc(0, 0)]))  # repeated
    h = mp.mpf('0.5')
    tests.append((-h * h, mp.mpf('2.5'), [(1 - h) * mp.expj(1), (1 + h) * mp.expj(2), mp.mpc(0, 0), mp.mpc('0.1', '0.2')]))
    tests.append((-h * h, mp.mpf(3), [(1 - h) * mp.expj(1), (1 + h) * mp.expj(1), 3 * mp.expj(-2), mp.mpc(0, 0)]))
    worst = mp.mpf(0)
    for (H, p, xs) in tests:
        angs = sorted([mp.arg(x) % (2 * mp.pi) for x in xs if abs(x) > 0])
        brk = [mp.mpf(0)] + angs + [2 * mp.pi]
        # refine break points
        pts = []
        for a, b in zip(brk[:-1], brk[1:]):
            if b > a:
                pts += [a + (b - a) * j / 6 for j in range(6)]
        pts.append(2 * mp.pi)
        def F(t, H=H, p=p, xs=xs):
            tot = mp.mpf(0)
            for x in xs:
                base = H + abs(mp.expj(t) - x) ** 2
                # at the boundary radii the base vanishes at one point; clamp rounding errors of size 1e-20
                if base < 0:
                    assert base > -mp.mpf(10) ** (-15)
                    base = mp.mpf(0)
                tot += base ** p
            return tot
        for k in range(1, int(mp.floor(p)) + 1):
            # coefficient of e^{-ik t}:  (1/2pi) int F(t) e^{+ik t} dt
            re = mp.quad(lambda t: F(t) * mp.cos(k * t), pts) / (2 * mp.pi)
            im = mp.quad(lambda t: F(t) * mp.sin(k * t), pts) / (2 * mp.pi)
            coeff = mp.mpc(re, im)
            E = mp.mpc(0)
            for x in xs:
                r = abs(x)
                if r == 0:
                    continue
                E += f_int(p, k, r, H) * mp.expj(k * mp.arg(x))
            worst = max(worst, abs(coeff - (-1) ** k * E) / max(abs(E), mp.mpf(1)))
    report("E  NUMERICAL Lemma 2.2: coefficient of e^{-ik t} equals (-1)^k E_k(x) (5 configurations, edge cases)",
           worst < mp.mpf(10) ** (-12), "max rel. err %s" % mp.nstr(worst, 3))
    mp.mp.dps = 30


if __name__ == "__main__":
    part_A()
    part_B()
    part_C()
    part_D()
    part_E()
    print("ALL PASS" if OK else "SOME FAILED")
    sys.exit(0 if OK else 1)

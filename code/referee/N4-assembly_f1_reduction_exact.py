"""N4-assembly (f): the reduction of the theorem for H >= -1 to TARGET T, small exact examples (rational arithmetic).

1. Fourier coefficients (Lemma lem:fourier for the integer exponent m, any real H): for x in Q(i)^n the coefficient of z^{-k} in
   sum_j (H + |z - x_j|^2)^m, |z| = 1, equals (-1)^k sum_j f_k(|x_j|) e^{ik arg x_j},
   f_k(r) = sum_l gamma_{k,l} r^(2l+k) (H+1+r^2)^(m-2l-k)   (sympy, m = 2..5, H in {-3, -1, -1/2, 0, 2}, points incl. 0).
2. f_k(r)/r^m = g_k(C(r)), C(r) = (H+1+r^2)/r; f_k > 0 on r > 0 for H >= -1; H = -1: C(r) = r.   (fractions, m <= 12)
3. Kernel of prop:criterion with w = r^m:   V(r,s,theta) = cosh(m l) + 2 sum_k c_k cosh(L_k) cos(k theta),
       = [cosh(m l) - cosh(m tau)] + Vcal(C(r), C(s), theta),  cosh(m l) - cosh(m tau) >= 0 for H >= -1, = 0 for H = -1,
   coefficientwise in exact arithmetic; tau <= l; the case C(r) = C(s), r != s (s = (H+1)/r): all L_k = 0.
   For H < -1 the inequality tau <= l fails (example), so H >= -1 is used.
4. The pairing identity  w(r)^2 K(s,r,theta) + w(s)^2 K(r,s,theta) = 2 w(r) w(s) V(r,s,theta)  coefficientwise, and the
   identity behind the proof of prop:criterion, for arbitrary x (not only solutions), with points at the origin:
     (n-|J|) sum_{i in J} r_i^(2m) + sum_{pairs in J} 2 r_i^m r_j^m V(r_i,r_j,theta_i-theta_j)
        = 2 Re sum_k c_k E_k(x) sum_{i in J} r_i^(2m) e^{-ik theta_i}/f_k(r_i),
   exact for points x_j = r_j u_j with rational r_j >= 0 and Pythagorean unit numbers u_j.
5. Regular n-gons are solutions for every H (exact, n = 3, 4, 6 with Gaussian-rational... n = 4 exact; n = 3, 6 with sympy roots of unity).
"""
import importlib
import random
from fractions import Fraction as Fr
import sympy as sp

L = importlib.import_module("N4-assembly_lib")


def f_k(m, k, r, H):
    return sum(L.gamma_kl(m, k, l) * r ** (2 * l + k) * (H + 1 + r * r) ** (m - 2 * l - k) for l in range((m - k) // 2 + 1))


def part1():
    ok = True
    z = sp.symbols("z")
    rnd = random.Random(1)
    for m in range(2, 6):
        n = m + 1
        for H in [sp.Rational(-3), sp.Rational(-1), sp.Rational(-1, 2), sp.Rational(0), sp.Rational(2)]:
            xs = [sp.Rational(rnd.randint(-5, 5), rnd.randint(1, 4)) + sp.I * sp.Rational(rnd.randint(-5, 5), rnd.randint(1, 4)) for _ in range(n - 1)] + [sp.Integer(0)]
            # |z - x|^2 = (z - x)(1/z - conj x) on |z| = 1
            total = sum(sp.expand((H + (z - x) * (1 / z - sp.conjugate(x))) ** m) for x in xs)
            total = sp.expand(total)
            for k in range(0, m + 1):
                coeff = sp.expand(total).coeff(z, -k)
                # f_k(r) e^{ik theta} = sum_l gamma |x|^(2l) (H+1+|x|^2)^(m-2l-k) x^k
                Ek = 0
                for x in xs:
                    ax2 = sp.expand(x * sp.conjugate(x))
                    Ek += sum(L.gamma_kl(m, k, l) * ax2 ** l * (H + 1 + ax2) ** (m - 2 * l - k) for l in range((m - k) // 2 + 1)) * x ** k
                if sp.simplify(sp.expand(coeff - (-1) ** k * Ek)) != 0:
                    ok = False
                    print("  MISMATCH Fourier coefficient m=%d H=%s k=%d" % (m, H, k))
            # no other frequencies
            if sp.Poly(sp.expand(total * z ** m), z).degree() > 2 * m:
                ok = False
    print("1. Fourier coefficients of sum_j (H+|z-x_j|^2)^m are (-1)^k sum_j f_k(r_j) e^{ik theta_j}, exact, m = 2..5, H in {-3,-1,-1/2,0,2}:", "OK" if ok else "FAIL")
    return ok


def part2():
    ok = True
    rnd = random.Random(2)
    for m in range(1, 13):
        for H in [Fr(-1), Fr(-1, 2), Fr(-1, 100), Fr(0), Fr(3, 2)]:
            for _ in range(6):
                r = Fr(rnd.randint(1, 40), rnd.randint(1, 40))
                C = (H + 1 + r * r) / r
                if H == -1 and C != r:
                    ok = False
                for k in range(0, m + 1):
                    fk = f_k(m, k, r, H)
                    if fk <= 0 or fk / r ** m != L.gk(m, k, C):
                        ok = False
                    if k >= 1 and f_k(m, k, Fr(0), H) != 0:
                        ok = False
    print("2. f_k(r)/r^m = g_k((H+1+r^2)/r), f_k > 0 on r > 0, f_k(0) = 0 (k >= 1), C(r) = r for H = -1; exact, m <= 12:", "OK" if ok else "FAIL")
    return ok


def cosh_log(q, e=1):
    """cosh(e log q) for a positive rational q."""
    return (q ** e + q ** (-e)) / 2


def part3():
    ok = True
    rnd = random.Random(3)
    count = 0
    eq_cases = 0
    for m in [2, 3, 4, 7, 29, 30]:
        n = m + 1
        for H in [Fr(-1), Fr(-9, 10), Fr(-1, 2), Fr(-1, 50), Fr(0), Fr(5)]:
            for trial in range(8):
                r = Fr(rnd.randint(1, 60), rnd.randint(1, 30))
                s = Fr(rnd.randint(1, 60), rnd.randint(1, 30))
                if trial == 0 and H > -1:
                    s = (H + 1) / r          # then C(r) = C(s)
                if r == s:
                    continue
                Cr = (H + 1 + r * r) / r
                Cs = (H + 1 + s * s) / s
                # kernel of prop:criterion, w(r) = r^m
                const_V = cosh_log(r / s, m)                    # (w(r)/w(s) + w(s)/w(r))/2 = cosh(m l)
                coeffs_V = []
                for k in range(1, m + 1):
                    rho = (f_k(m, k, r, H) / r ** m) / (f_k(m, k, s, H) / s ** m)
                    coeffs_V.append((1 - Fr(k, n)) * cosh_log(rho))
                # Vcal(C(r), C(s)) (symmetric in the two arguments)
                const_T = cosh_log(Cr / Cs, m)                  # cosh(m tau)
                coeffs_T = [(1 - Fr(k, n)) * cosh_log(L.gk(m, k, Cr) / L.gk(m, k, Cs)) for k in range(1, m + 1)]
                if coeffs_V != coeffs_T:
                    ok = False
                    print("  MISMATCH of the cosine coefficients", m, H, r, s)
                gap = const_V - const_T                          # cosh(m l) - cosh(m tau)
                if gap < 0:
                    ok = False
                    print("  cosh(m l) < cosh(m tau):", m, H, r, s)
                if H == -1 and gap != 0:
                    ok = False
                # tau <= l  <=>  max(Cr/Cs, Cs/Cr) <= max(r/s, s/r)
                if max(Cr / Cs, Cs / Cr) > max(r / s, s / r):
                    ok = False
                    print("  tau > l:", m, H, r, s)
                if Cr == Cs:
                    eq_cases += 1
                    if any(c != (1 - Fr(k + 1, n)) for k, c in enumerate(coeffs_V)) or not (const_V > 1):
                        ok = False
                count += 1
    print("3. kernel of prop:criterion = [cosh(m l) - cosh(m tau)] + Vcal(C(r),C(s),.), gap >= 0 (= 0 for H = -1), tau <= l; exact, %d pairs (m up to 30), %d with C(r) = C(s), r != s: %s"
          % (count, eq_cases, "OK" if ok else "FAIL"))
    # H < -1: tau <= l fails
    H = Fr(-2)
    r, s = Fr(3, 2), Fr(2)
    Cr = (H + 1 + r * r) / r
    Cs = (H + 1 + s * s) / s
    print("   H = -2, r = 3/2, s = 2: C(r) = %s, C(s) = %s, max ratio of C = %s > max ratio of r = %s (tau > l: the hypothesis H >= -1 is used)"
          % (Cr, Cs, max(Cr / Cs, Cs / Cr), max(r / s, s / r)))
    ok = ok and max(Cr / Cs, Cs / Cr) > max(r / s, s / r)
    return ok


PYTH = [(3, 4, 5), (5, 12, 13), (8, 15, 17), (7, 24, 25), (20, 21, 29), (-3, 4, 5), (5, -12, 13), (-8, -15, 17), (4, 3, 5), (1, 0, 1), (0, 1, 1), (-1, 0, 1)]


def part4():
    ok = True
    rnd = random.Random(4)
    ncase = 0
    for m in [2, 3, 4, 5]:
        n = m + 1
        for H in [Fr(-1), Fr(-1, 2), Fr(0), Fr(3)]:
            for trial in range(6):
                rs = [Fr(rnd.randint(1, 9), rnd.randint(1, 5)) for _ in range(n)]
                if trial % 2 == 0:
                    rs[0] = Fr(0)                       # a point at the origin
                if trial == 3:
                    rs[1] = rs[2]                       # two equal radii
                us = []
                for _ in range(n):
                    p, q, h = rnd.choice(PYTH)
                    us.append((Fr(p, h), Fr(q, h)))     # unit complex number (cos, sin)

                def cmul(u, v):
                    return (u[0] * v[0] - u[1] * v[1], u[0] * v[1] + u[1] * v[0])

                def cpow(u, k):
                    out = (Fr(1), Fr(0))
                    for _ in range(k):
                        out = cmul(out, u)
                    return out

                def conj(u):
                    return (u[0], -u[1])

                J = [i for i in range(n) if rs[i] > 0]
                # E_k = sum_j f_k(r_j) u_j^k
                E = {}
                for k in range(1, m + 1):
                    re = im = Fr(0)
                    for j in range(n):
                        fk = f_k(m, k, rs[j], H)
                        uk = cpow(us[j], k)
                        re += fk * uk[0]
                        im += fk * uk[1]
                    E[k] = (re, im)
                # left-hand side
                lhs = (n - len(J)) * sum(rs[i] ** (2 * m) for i in J)
                for a in range(len(J)):
                    for b in range(a + 1, len(J)):
                        i, j = J[a], J[b]
                        r, s = rs[i], rs[j]
                        V = cosh_log(r / s, m) if r != s else Fr(1)
                        d = cmul(us[i], conj(us[j]))
                        for k in range(1, m + 1):
                            rho = (f_k(m, k, r, H) / r ** m) / (f_k(m, k, s, H) / s ** m)
                            V += 2 * (1 - Fr(k, n)) * cosh_log(rho) * cpow(d, k)[0]
                        lhs += 2 * r ** m * s ** m * V
                        # pairing identity  w(r)^2 K(s,r) + w(s)^2 K(r,s) = 2 w(r) w(s) V
                        Ksr = 1 + sum(2 * (1 - Fr(k, n)) * f_k(m, k, s, H) / f_k(m, k, r, H) * cpow(d, k)[0] for k in range(1, m + 1))
                        Krs = 1 + sum(2 * (1 - Fr(k, n)) * f_k(m, k, r, H) / f_k(m, k, s, H) * cpow(d, k)[0] for k in range(1, m + 1))
                        if r ** (2 * m) * Ksr + s ** (2 * m) * Krs != 2 * r ** m * s ** m * V:
                            ok = False
                            print("  pairing identity fails")
                # right-hand side
                rhs = Fr(0)
                for k in range(1, m + 1):
                    sre = sim = Fr(0)
                    for i in J:
                        uk = conj(cpow(us[i], k))
                        c = rs[i] ** (2 * m) / f_k(m, k, rs[i], H)
                        sre += c * uk[0]
                        sim += c * uk[1]
                    prod_re = E[k][0] * sre - E[k][1] * sim
                    rhs += 2 * (1 - Fr(k, n)) * prod_re
                if lhs != rhs:
                    ok = False
                    print("  criterion identity fails: m=%d H=%s trial=%d" % (m, H, trial))
                ncase += 1
    print("4. pairing identity and the identity behind prop:criterion (arbitrary x, points at the origin, equal radii), exact, %d configurations: %s" % (ncase, "OK" if ok else "FAIL"))
    return ok


def part5():
    ok = True
    z = sp.symbols("z")
    for n in [3, 4, 6]:
        m = n - 1
        for H in [sp.Rational(-1), sp.Rational(-1, 3), sp.Rational(0)]:
            rad = sp.Rational(7, 5)
            xs = [rad * sp.exp(2 * sp.pi * sp.I * j / n + sp.I * sp.Rational(0)) for j in range(n)]
            xs = [sp.expand_complex(x) for x in xs]
            total = sp.expand(sum(sp.expand((H + (z - x) * (1 / z - sp.conjugate(x))) ** m) for x in xs))
            nonconst = [sp.nsimplify(sp.simplify(total.coeff(z, k))) for k in range(-m, m + 1) if k != 0]
            if any(c != 0 for c in nonconst):
                ok = False
                print("  regular %d-gon is not a solution for H = %s ?!" % (n, H))
            # and a non-regular configuration is not (sanity): move one point
            xs2 = list(xs)
            xs2[0] = xs2[0] * sp.Rational(11, 10)
            total2 = sp.expand(sum(sp.expand((H + (z - x) * (1 / z - sp.conjugate(x))) ** m) for x in xs2))
            if all(sp.simplify(total2.coeff(z, k)) == 0 for k in range(1, m + 1)):
                ok = False
    print("5. regular n-gons (n = 3, 4, 6) give constant sums for H in {-1, -1/3, 0}; a perturbed one does not:", "OK" if ok else "FAIL")
    return ok


if __name__ == "__main__":
    r = [part1(), part2(), part3(), part4(), part5()]
    print("ALL OK" if all(r) else "SOME FAILED")

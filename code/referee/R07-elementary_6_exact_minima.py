#!/usr/bin/env python3
"""
R07-elementary, part 6.  The minimum of Phi = lhs/sigma over the admissible set as an algebraic number.
EXACT root isolation (sympy), values printed with 25 digits.

Fact proved in the report (it uses m >= 5 only):  for fixed x and J the minimum of Phi over the box
[s_*,1]^J is attained at the corner sigma_1 = ... = sigma_J = s_*, and the corner value increases with J.
At the corner, with s = s_*,
     Phi = min(E_J, B_J),   E_J = a(1+2x^2) - x - 2xD[2 - s(1+J x^2)],
                            B_J = a + x U (1+t-s)/(1-x^2 s) - 2xD(2-s),   U = 2ax-1+2x^2 D J s,
and B_J < E_J exactly where U < 0 (then t > vartheta_m and s = 1/2).

For m in {29,30,35,50,100,1000} and J in {2,3,4,10,50} the script finds
   * all critical points of E_J in (0, x_b], x_b = sqrt(1-vartheta_m)   (s = 1/2, rational function N_J/t),
   * all critical points of E_J in (x_b, 1)                             (s = vartheta_m/(vartheta_m+t)),
   * the zero x_U of U and all critical points of B_J in (0, x_U),
as real roots of polynomials with rational coefficients, and evaluates Phi there and at x_b, x_U.
(Phi -> a as x -> 0 and Phi -> +infinity as x -> 1.)

Run:  python3 code/referee/R07-elementary_6_exact_minima.py
"""
import sys
import sympy as sp

X = sp.Symbol('x')
T = 1 - X ** 2
DIG = 30


def crit_roots(expr, lo, hi):
    """real zeros in (lo, hi) of the derivative of the rational function expr (exact isolation)."""
    num = sp.numer(sp.together(sp.diff(expr, X)))
    pol = sp.Poly(sp.expand(num), X)
    return [r for r in sp.real_roots(pol, multiple=True) if lo < r < hi]


ok = True
ms = [29, 30, 35, 50, 100, 1000]
Js = [2, 3, 4, 10, 50]
print("%5s %3s  %-28s %-14s %-9s %-28s %s" % ("m", "J", "min of Phi (25 digits)", "at x", "branch", "min of B_J on {U<0}", "min of E_J on {t<vartheta_m}"))
table = {}
for m in ms:
    a = sp.Rational(m, m + 1)
    th = sp.Rational(8 * m + 4, 3 * m * m)
    D = (1 - a * X) / T
    xb = sp.sqrt(1 - th)
    for J in Js:
        half = sp.Rational(1, 2)
        EJa = a * (1 + 2 * X ** 2) - X - 2 * X * D * (2 - half * (1 + J * X ** 2))
        sb = th / (th + T)
        EJb = a * (1 + 2 * X ** 2) - X - 2 * X * D * (2 - sb * (1 + J * X ** 2))
        Ua = 2 * a * X - 1 + X ** 2 * D * J                  # U at the corner, s = 1/2
        BJ = a + X * Ua * (1 + 2 * T) / (1 + T) - 3 * X * D  # (1+t-s)/(1-x^2 s) at s=1/2 is (1+2t)/(1+t)
        # zero of U (s = 1/2):  t*U = (2ax-1)(1-x^2) + J x^2 (1-ax)
        polU = sp.Poly(sp.expand((2 * a * X - 1) * T + J * X ** 2 * (1 - a * X)), X)
        rU = [r for r in sp.real_roots(polU, multiple=True) if 0 < r < 1]
        assert len(rU) == 1, (m, J, rU)
        xU = rU[0]
        assert sp.N(xU, DIG) < sp.N(xb, DIG)               # U < 0 only where t > vartheta_m
        cands = []
        # E_J on [x_U, x_b]  (there U >= 0 and Phi = E_J)
        for r in crit_roots(EJa, 0, 1):
            if sp.N(xU, DIG) <= sp.N(r, DIG) <= sp.N(xb, DIG):
                cands.append((sp.N(EJa.subs(X, r), DIG), sp.N(r, 15), "E_J (a)"))
        cands.append((sp.N(EJa.subs(X, xb), DIG), sp.N(xb, 15), "x_b"))
        cands.append((sp.N(EJa.subs(X, xU), DIG), sp.N(xU, 15), "x_U"))
        # E_J on (x_b, 1): value at x_b, critical points, and E_J -> +infinity as x -> 1
        minb = sp.N(EJa.subs(X, xb), DIG)
        for r in crit_roots(EJb, 0, 1):
            if sp.N(r, DIG) > sp.N(xb, DIG):
                v = sp.N(EJb.subs(X, r), DIG)
                cands.append((v, sp.N(r, 15), "E_J (b)"))
                minb = min(minb, v)
        minb_txt = "%s" % sp.N(minb, 10)
        # B_J on (0, x_U)
        minB = sp.N(a, DIG)                                  # limit x -> 0
        for r in crit_roots(BJ, 0, 1):
            if sp.N(r, DIG) < sp.N(xU, DIG):
                v = sp.N(BJ.subs(X, r), DIG)
                cands.append((v, sp.N(r, 15), "B_J"))
                minB = min(minB, v)
        minB = min(minB, sp.N(BJ.subs(X, xU), DIG))
        best = min(cands, key=lambda c: c[0])
        table[(m, J)] = best
        if best[0] <= 0:
            ok = False
        print("%5d %3d  %-28s %-14s %-9s %-28s %s" % (m, J, sp.N(best[0], 25), sp.N(best[1], 12), best[2], sp.N(minB, 20), minb_txt))

print()
print("closed form for J = 3 on t >= vartheta_m:  E_3 = a - 4x + 5a x^2, minimum a - 4/(5a) at x = 2/(5a):")
a_s = sp.Symbol('a', positive=True)
E3 = a_s * (1 + 2 * X ** 2) - X - 2 * X * (1 - a_s * X) / T * (2 - sp.Rational(1, 2) * (1 + 3 * X ** 2))
print("   E_3 - (a - 4x + 5ax^2) =", sp.simplify(E3 - (a_s - 4 * X + 5 * a_s * X ** 2)))
for m in ms:
    a = sp.Rational(m, m + 1)
    v = a - sp.Rational(4, 5) / a
    print("   m=%d: a - 4/(5a) = %s = %s   (table: %s)" % (m, v, sp.N(v, 20), sp.N(table[(m, 3)][0], 20)))
    if abs(sp.N(v, DIG) - table[(m, 3)][0]) > sp.Float(10) ** (-(DIG - 6)):
        ok = False

print()
print("limit m -> infinity (a = 1, vartheta = 0), J = 2:  E = P(x)/(1+x),  P = 1-3x+x^2+4x^3")
Einf = (1 - 3 * X + X ** 2 + 4 * X ** 3) / (1 + X)
for r in crit_roots(Einf, 0, 1):
    print("   critical point x = %s, value %s" % (sp.N(r, 15), sp.N(Einf.subs(X, r), 20)))

print()
print("exact test (rational arithmetic) of the fact used above: Phi(x, sigma) >= Phi(x, corner), corner value nondecreasing in J")
import random
from fractions import Fraction as Fr
random.seed(6)


def phi_exact(m, x, sig):
    a = m / (m + 1); t = 1 - x * x
    sigma = sum(sig)
    D = (1 - a * x) / t
    U = 2 * a * x - 1 + 2 * x * x * D * sigma
    mu = sum(v * (1 + t - v) / (1 - x * x * v) for v in sig)
    q = sum(v * (2 - v) for v in sig)
    return (a * sigma + x * min(sigma * U, mu * U) - 2 * x * D * q) / sigma, U


npts = 0
viol = 0
neg_u = 0
for _ in range(6000):
    m = random.choice([Fr(5), Fr(14), Fr(29), Fr(30), Fr(100), Fr(random.randint(50, 20000), 10)])
    th = (8 * m + 4) / (3 * m * m)
    r = random.random()
    if r < 0.5:
        x = Fr(random.randint(1, 9999), 10000)
    elif r < 0.8:
        x = Fr(random.randint(1, 5500), 10000)             # where U may be negative
    else:
        x = 1 - Fr(random.randint(1, 999), 1000) * min(th, Fr(1, 2)) / 2   # t of the size of vartheta_m
    t = 1 - x * x
    ss = max(Fr(1, 2), th / (th + t))
    J = random.choice([2, 2, 3, 4, 7])
    kind = random.random()
    if kind < 0.4:
        sig = [ss + (1 - ss) * Fr(random.randint(0, 1000), 1000) for _ in range(J)]
    elif kind < 0.7:
        sig = [ss + (1 - ss) * Fr(random.randint(0, 50), 1000) for _ in range(J)]      # close to the corner
    else:
        sig = [random.choice([ss, Fr(1), ss + (1 - ss) * Fr(random.randint(0, 1000), 1000)]) for _ in range(J)]
    v, U = phi_exact(m, x, sig)
    c, Uc = phi_exact(m, x, [ss] * J)
    c_next, _ = phi_exact(m, x, [ss] * (J + 1))
    npts += 1
    neg_u += (U < 0)
    if U < 0 and ss != Fr(1, 2):
        viol += 1                                           # for m >= 5, U < 0 forces s_* = 1/2
    if v < c or c_next < c:
        viol += 1
print("   points: %d (of which %d with U < 0), violations: %d" % (npts, neg_u, viol))
if viol:
    ok = False

print()
print("ALL MINIMA POSITIVE" if ok else "PROBLEM")
sys.exit(0 if ok else 1)

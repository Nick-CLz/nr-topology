#!/usr/bin/env python3
"""Referee S1-convex-proof: symbolic / exact checks of the algebra in the proof of Theorem thm:convex
(paper/main.tex, Section 8, Steps 1-3) and of the arithmetic facts about R_j and X_n.

Everything in this file is EXACT (sympy symbolic identities, Laurent polynomials in w = e^D with integer
coefficients, Python Fractions).  Nothing is floating point.

Checks
  S1  Step 1: n d^0_{j-1} = (q+1) cosh(qD), n d^0_j = q cosh((q-1)D), n d^0_{j+1} = (q-1) cosh((q-2)D), q = n-j
      (symbolic in n, j, D).
  S2  eq:ideal as an identity in (q, D): symbolic q, and separately for integer q = 2..60 as an identity of
      Laurent polynomials in w.
  S3  Step 2: U = 2 e^{-D} sinh D;  2 e^{-D} cosh D = 1 + e^{-2D};  2 e^{-D} sinh^2 D = (1+e^{-D})^2 (cosh D - 1);
      U sinh(qD) = (1+e^{-2D}) sinh D sinh((q-1)D) + (1+e^{-D})^2 (cosh D - 1) cosh((q-1)D)   (symbolic q).
  S4  Step 2, final comparison: n Delta^0_j - U sinh(qD) written as an explicitly nonnegative expression
      (1-e^{-2D}) sinh D sinh((q-1)D) + (2q - (1+e^{-D})^2)(cosh D - 1) cosh((q-1)D); and, for integer q,
      with w = 1 + b, the numerator polynomial in b has only nonnegative coefficients for q >= 2 (certificate
      for all D >= 0), while for q = 1 it does NOT (the step really needs q >= 2).
  S5  Step 3 bookkeeping: c_{j-1} = (q+1)/n, s_1(j-1) = m q/j, c_{j+1} = (q-1)/n, s_1(j+1) = m (q-2)/(j+2),
      and the resulting constants  n c_{j-1} s_1(j-1)/m = q(q+1)/j,  n c_{j+1} s_1(j+1)/m = (q-1)(q-2)/(j+2).
  S6  R_2 = (3n^2-13n+16)/4;  12 (R_2 - R_1) = 5n^2 - 19n + 24 (negative discriminant);  X_n = m R_2
      = (3n^3 - 16n^2 + 29n - 16)/4;  (3/4) n^3 - X_n = (16n^2 - 29n + 16)/4 > 0.
  S7  Monotonicity of R_j on 2 <= j <= m-1: R_j - R_{j+1} as a rational function; after n = j + 3 + t,
      j = 2 + u (t, u >= 0) the numerator has only nonnegative coefficients and a positive constant term
      (so R_j > R_{j+1} whenever 2 <= j, j+1 <= m-1).  Plus brute force for 4 <= n <= 1500, all j.
  S8  Small cases: n = 3 (only j = 1, R_1 = 0), n = 4 (j = 1, 2; R_1 = 2/3, R_2 = 3, X_4 = 9), values of X_n.
  S9  The exact threshold in H of Theorem thm:explicitH: (sqrt(H+1)+sqrt(H))^2 >= X  <=>  H >= (X-1)^2/(4X),
      and (X-1)^2/(4X) < X/4 < 3n^3/16.
"""
import os
import sys
from fractions import Fraction as Fr

import sympy as sp

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, '..'))  # code/ (nrcore.py lives there; not needed in this file)

FAIL = []


def check(name, ok, extra=""):
    print(f"  [{'ok' if ok else 'FAIL'}] {name}{(' -- ' + extra) if extra else ''}")
    if not ok:
        FAIL.append(name)


def is_zero(expr):
    """Exact zero test for expressions in exp of linear forms: rewrite in exp, expand powers, simplify."""
    e = sp.simplify(sp.expand(sp.powsimp(sp.expand(expr.rewrite(sp.exp)), force=True)))
    if e == 0:
        return True
    e = sp.simplify(sp.powsimp(sp.expand_power_exp(sp.expand(e)), force=True))
    return e == 0


def main():
    D = sp.symbols('D', positive=True)
    n, j, q = sp.symbols('n j q', positive=True)
    m = n - 1

    print("S1  Step 1 formulas")
    c = lambda k: 1 - k / n
    d0 = lambda k: c(k) * sp.cosh((m - k) * D)
    qq = n - j
    check("n d0_{j-1} = (q+1) cosh(qD)", sp.simplify(n * d0(j - 1) - (qq + 1) * sp.cosh(qq * D)) == 0)
    check("n d0_j     = q cosh((q-1)D)", sp.simplify(n * d0(j) - qq * sp.cosh((qq - 1) * D)) == 0)
    check("n d0_{j+1} = (q-1) cosh((q-2)D)", sp.simplify(n * d0(j + 1) - (qq - 1) * sp.cosh((qq - 2) * D)) == 0)

    print("S2  eq:ideal")
    lhs = (q + 1) * sp.cosh(q * D) - 2 * q * sp.cosh((q - 1) * D) + (q - 1) * sp.cosh((q - 2) * D)
    rhs = 2 * q * (sp.cosh(D) - 1) * sp.cosh((q - 1) * D) + 2 * sp.sinh(D) * sp.sinh((q - 1) * D)
    check("identity, symbolic q", is_zero(lhs - rhs))
    w = sp.symbols('w', positive=True)
    ch = lambda k: (w**k + w**(-k)) / 2
    sh = lambda k: (w**k - w**(-k)) / 2
    bad = 0
    for Q in range(2, 61):
        l = (Q + 1) * ch(Q) - 2 * Q * ch(Q - 1) + (Q - 1) * ch(Q - 2)
        r = 2 * Q * (ch(1) - 1) * ch(Q - 1) + 2 * sh(1) * sh(Q - 1)
        if sp.expand(l - r) != 0:
            bad += 1
    check("identity as Laurent polynomials in w, q = 2..60", bad == 0, f"violations {bad}")

    print("S3  Step 2 identities")
    U = 1 - sp.exp(-2 * D)
    check("U = 2 e^{-D} sinh D", is_zero(U - 2 * sp.exp(-D) * sp.sinh(D)))
    check("2 e^{-D} cosh D = 1 + e^{-2D}", is_zero(2 * sp.exp(-D) * sp.cosh(D) - 1 - sp.exp(-2 * D)))
    check("2 e^{-D} sinh^2 D = (1+e^{-D})^2 (cosh D - 1)",
          is_zero(2 * sp.exp(-D) * sp.sinh(D)**2 - (1 + sp.exp(-D))**2 * (sp.cosh(D) - 1)))
    usq = (1 + sp.exp(-2 * D)) * sp.sinh(D) * sp.sinh((q - 1) * D) \
        + (1 + sp.exp(-D))**2 * (sp.cosh(D) - 1) * sp.cosh((q - 1) * D)
    check("U sinh(qD) = (1+e^{-2D}) sinh D sinh((q-1)D) + (1+e^{-D})^2 (cosh D-1) cosh((q-1)D), symbolic q",
          is_zero(U * sp.sinh(q * D) - usq))

    print("S4  Step 2 comparison")
    gap = (1 - sp.exp(-2 * D)) * sp.sinh(D) * sp.sinh((q - 1) * D) \
        + (2 * q - (1 + sp.exp(-D))**2) * (sp.cosh(D) - 1) * sp.cosh((q - 1) * D)
    check("n Delta0_j - U sinh(qD) = (1-e^{-2D}) sinh D sinh((q-1)D) + (2q-(1+e^{-D})^2)(cosh D-1)cosh((q-1)D)",
          is_zero(rhs - U * sp.sinh(q * D) - gap))
    b = sp.symbols('b', nonnegative=True)
    bad = 0
    lead = {}
    for Q in range(1, 41):
        nD0 = 2 * Q * (ch(1) - 1) * ch(Q - 1) + 2 * sh(1) * sh(Q - 1)
        Uw = 1 - w**(-2)
        num = sp.expand(sp.together((nD0 - Uw * sh(Q)) * 2 * w**(Q + 2)))   # polynomial in w
        P = sp.Poly(sp.expand(num.subs(w, 1 + b)), b)
        coeffs = P.all_coeffs()
        nonneg = all(cf >= 0 for cf in coeffs)
        # lowest-order nonzero coefficient (behaviour as D -> 0)
        low = [(i, cf) for i, cf in enumerate(reversed(coeffs)) if cf != 0]
        lead[Q] = low[0] if low else None
        if Q >= 2 and not nonneg:
            bad += 1
        if Q == 1:
            q1_nonneg = nonneg
    check("q = 2..40: numerator of (n Delta0 - U sinh qD), in b = w-1, has only coefficients >= 0", bad == 0)
    check("q = 1: the same certificate FAILS (so q >= 2 is really used)", not q1_nonneg,
          f"lowest term for q=1: {lead[1]}, q=2: {lead[2]}, q=3: {lead[3]}")
    # value of the gap for q = 1 is negative: explicit
    g1 = sp.simplify(gap.subs(q, 1))
    check("q = 1: gap = (2-(1+e^{-D})^2)(cosh D - 1) < 0 for small D (value at D=1/10)",
          sp.N(g1.subs(D, sp.Rational(1, 10)), 30) < 0, f"{sp.N(g1.subs(D, sp.Rational(1, 10)), 12)}")

    print("S5  Step 3 bookkeeping")
    s1 = lambda k: m * (m - k) / (k + 1)
    check("c_{j-1} = (q+1)/n", sp.simplify(c(j - 1) - (qq + 1) / n) == 0)
    check("s_1(j-1) = m q / j", sp.simplify(s1(j - 1) - m * qq / j) == 0)
    check("c_{j+1} = (q-1)/n", sp.simplify(c(j + 1) - (qq - 1) / n) == 0)
    check("s_1(j+1) = m (q-2)/(j+2)", sp.simplify(s1(j + 1) - m * (qq - 2) / (j + 2)) == 0)
    check("n c_{j-1} s_1(j-1) / m = q(q+1)/j = (n-j+1)(n-j)/j",
          sp.simplify(n * c(j - 1) * s1(j - 1) / m - (n - j + 1) * (n - j) / j) == 0)
    check("n c_{j+1} s_1(j+1) / m = (q-1)(q-2)/(j+2) = (n-j-1)(n-j-2)/(j+2)",
          sp.simplify(n * c(j + 1) * s1(j + 1) / m - (n - j - 1) * (n - j - 2) / (j + 2)) == 0)
    check("sinh argument: m-(j-1) = q and m-(j+1) = q-2",
          sp.simplify(m - (j - 1) - qq) == 0 and sp.simplify(m - (j + 1) - (qq - 2)) == 0)

    print("S6  R_1, R_2, X_n")
    R = lambda jj: (n - jj + 1) * (n - jj) / jj + (n - jj - 1) * (n - jj - 2) / (jj + 2)
    R1 = (n - 2) * (n - 3) / 3
    R2 = sp.simplify(R(2))
    check("R_2 = (3n^2-13n+16)/4", sp.simplify(R2 - (3 * n**2 - 13 * n + 16) / 4) == 0)
    check("R_1 equals the j=1 formula without its first term",
          sp.simplify(R1 - (n - 1 - 1) * (n - 1 - 2) / (1 + 2)) == 0)
    diff = sp.expand(12 * (R2 - R1))
    check("12 (R_2 - R_1) = 5n^2 - 19n + 24", sp.expand(diff - (5 * n**2 - 19 * n + 24)) == 0)
    check("discriminant of 5n^2-19n+24 is negative", sp.discriminant(5 * n**2 - 19 * n + 24, n) < 0,
          f"disc = {sp.discriminant(5 * n**2 - 19 * n + 24, n)}")
    Xn = sp.expand((n - 1) * (3 * n**2 - 13 * n + 16) / 4)
    check("X_n = m R_2 = (3n^3-16n^2+29n-16)/4",
          sp.expand(Xn - (3 * n**3 - 16 * n**2 + 29 * n - 16) / 4) == 0 and sp.simplify(Xn - m * R2) == 0)
    gap34 = sp.expand(sp.Rational(3, 4) * n**3 - Xn)
    check("(3/4) n^3 - X_n = (16n^2-29n+16)/4, negative discriminant",
          sp.expand(gap34 - (16 * n**2 - 29 * n + 16) / 4) == 0
          and sp.discriminant(16 * n**2 - 29 * n + 16, n) < 0,
          f"disc = {sp.discriminant(16 * n**2 - 29 * n + 16, n)}")

    print("S7  monotonicity of R_j, 2 <= j <= m-1")
    t, u = sp.symbols('t u', nonnegative=True)
    dR = sp.together(R(j) - R(j + 1))
    num, den = sp.fraction(dR)
    num_s = sp.expand(num.subs(n, j + 3 + t).subs(j, 2 + u))
    den_s = sp.expand(den.subs(n, j + 3 + t).subs(j, 2 + u))
    Pn = sp.Poly(num_s, t, u)
    Pd = sp.Poly(den_s, t, u)
    sgn = 1 if all(cf >= 0 for cf in Pd.coeffs()) else (-1 if all(cf <= 0 for cf in Pd.coeffs()) else 0)
    cn = [sgn * cf for cf in Pn.coeffs()]
    check("R_j - R_{j+1}: numerator in (t,u), n=j+3+t, j=2+u, all coefficients >= 0, constant term > 0",
          sgn != 0 and all(cf >= 0 for cf in cn) and sgn * Pn.eval({t: 0, u: 0}) > 0,
          f"constant term {sgn * Pn.eval({t: 0, u: 0})}, {len(cn)} monomials")
    bad = 0
    worst = None
    for N in range(4, 1501):
        M = N - 1
        prev = None
        for J in range(2, M):          # 2..m-1
            r = Fr((N - J + 1) * (N - J), J) + Fr((N - J - 1) * (N - J - 2), J + 2)
            if prev is not None and not r < prev:
                bad += 1
            prev = r
        r1 = Fr((N - 2) * (N - 3), 3)
        r2 = Fr(3 * N * N - 13 * N + 16, 4)
        if not r1 < r2:
            bad += 1
        ratio = r1 / r2
        if worst is None or ratio > worst[0]:
            worst = (ratio, N)
    check("brute force 4 <= n <= 1500: R_j strictly decreasing on 2..m-1 and R_1 < R_2", bad == 0,
          f"max R_1/R_2 = {float(worst[0]):.6f} at n = {worst[1]} (limit 4/9)")

    print("S8  small cases")
    Xf = lambda N: Fr((N - 1) * (3 * N * N - 13 * N + 16), 4)
    Rf = lambda N, J: Fr((N - J + 1) * (N - J), J) + Fr((N - J - 1) * (N - J - 2), J + 2)
    check("n = 3: m-1 = 1, R_1 = 0; the general formula would give X_3 = 2 (paper sets X_3 := 1)",
          Fr((3 - 2) * (3 - 3), 3) == 0 and Xf(3) == 2)
    check("n = 4: R_1 = 2/3, R_2 = 3, X_4 = 9; index j = 2 = m-1 exists",
          Fr((4 - 2) * (4 - 3), 3) == Fr(2, 3) and Rf(4, 2) == 3 and Xf(4) == 9)
    print("      X_n for n = 4..12:", [str(Xf(N)) for N in range(4, 13)])
    check("X_n >= 9 > 1 for all n >= 4 (so y_2 > 0 there)", all(Xf(N) >= 9 for N in range(4, 3000)))

    print("S9  threshold in H")
    H, X = sp.symbols('H X', positive=True)
    # t = sqrt(H+1)+sqrt(H) is increasing in H, and at H0 = (X-1)^2/(4X) (X >= 1): t^2 = X
    H0 = (X - 1)**2 / (4 * X)
    # sqrt(H0+1) = (X+1)/(2 sqrt X), sqrt(H0) = (X-1)/(2 sqrt X) for X >= 1
    check("H0 + 1 = (X+1)^2/(4X)", sp.simplify(H0 + 1 - (X + 1)**2 / (4 * X)) == 0)
    check("((X+1) + (X-1))^2/(4X) = X", sp.simplify(((X + 1) + (X - 1))**2 / (4 * X) - X) == 0)
    check("X/4 - H0 = (2X-1)/(4X) > 0 for X >= 1", sp.simplify(X / 4 - H0 - (2 * X - 1) / (4 * X)) == 0)
    okH = True
    for N in range(4, 2001):
        xn = Xf(N)
        h0 = (xn - 1)**2 / (4 * xn)
        if not (h0 < xn / 4 < Fr(3 * N**3, 16)):
            okH = False
    check("(X_n-1)^2/(4X_n) < X_n/4 < 3n^3/16 for 4 <= n <= 2000", okH)
    print("      exact minimal H = (X_n-1)^2/(4X_n) for n = 4..8:",
          [f"{float((Xf(N) - 1)**2 / (4 * Xf(N))):.4f}" for N in range(4, 9)],
          " vs X_n/4:", [f"{float(Xf(N) / 4):.4f}" for N in range(4, 9)],
          " vs 3n^3/16:", [f"{3 * N**3 / 16:.4f}" for N in range(4, 9)])

    print()
    print("ALL SYMBOLIC CHECKS PASS" if not FAIL else f"FAILED: {FAIL}")
    return 0 if not FAIL else 1


if __name__ == "__main__":
    sys.exit(main())

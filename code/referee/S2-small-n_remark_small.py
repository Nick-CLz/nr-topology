#!/usr/bin/env python3
"""S2-small-n_remark_small.py -- referee S2-small-n: Remark rem:small of paper/main.tex, symbolically / exactly.

 n = 3:  h_1 = 4 cosh y, h_2 = 1;  Delta_1 = cosh 2D - (4/3) cosh L_1 + 1/3;
         cosh 2D - (4/3) cosh D + 1/3 = (2/3)(3c+1)(c-1), c = cosh D;  Delta_2 = (2/3)(cosh L_1 - 1);  Delta_3 = 1/3.
 n = 4:  h_1 = 3 + 12 cosh^2 y, h_2 = 6 cosh y, h_3 = 1;  rho = cosh y_1 / cosh y_2 = e^{L_2};
         e^{L_1} - E = 4 (rho^2 - 1)(u - 1) / (5 (1 + 4u)),  u = cosh^2 y_2,  E = (1 + 4 rho^2)/5;
         (3/2)(E + 1/E) + 1 - 2(rho + 1/rho) = (rho-1)^2 (48 rho^3 + 16 rho^2 + 48 rho - 20) / (50 E rho);
         cosh 3D - (3/2) cosh 2D + 1/2 = (c-1)(4c^2 + c - 2);  Delta_3 = (1/2)(cosh L_2 - 1);  Delta_4 = 1/4.
 Signs of the factors on the relevant ranges (Taylor coefficients at rho = 1 resp. c = 1).
 Exact rational sampling of the inequalities themselves (definition of Delta_j versus the stated lower bounds).
 n = 8:  Delta_2 < 0 at e^{2 y_2} = 1, e^D = 1001/1000, exact rational arithmetic (and the first n for which
         the D^4-coefficient of Delta_2 at y_2 = 0 is negative).

sympy (symbolic identities) + fractions (exact).  Usage: python3 S2-small-n_remark_small.py
"""
import importlib.util
import os
import random
from fractions import Fraction

import sympy as sp

HERE = os.path.dirname(os.path.abspath(__file__))
spec = importlib.util.spec_from_file_location("s2lib", os.path.join(HERE, "S2-small-n_lib.py"))
L = importlib.util.module_from_spec(spec)
spec.loader.exec_module(L)


def h_sym(m, y):
    """h_k(y), k = 0..m, as sympy expressions, from the Laurent table of (t+1/t+z+1/z)^m."""
    tab = L.laurent_table(m)
    out = [0] * (m + 1)
    for (et, ez), c in tab.items():
        if 0 <= ez <= m:
            out[ez] += c * sp.exp(et * y)
    return out


def is_zero(expr):
    return sp.simplify(sp.expand(expr.rewrite(sp.exp))) == 0


def main():
    y, D = sp.symbols("y D", real=True)
    c, rho, u, t = sp.symbols("c rho u t", positive=True)

    print("--- n = 3 ---")
    h = h_sym(2, y)
    print("h_1 - 4 cosh y == 0:", is_zero(h[1] - 4 * sp.cosh(y)), "   h_2 == 1:", h[2] == 1)
    e1 = sp.cosh(2 * D) - sp.Rational(4, 3) * sp.cosh(D) + sp.Rational(1, 3)
    e2 = sp.Rational(2, 3) * (3 * sp.cosh(D) + 1) * (sp.cosh(D) - 1)
    print("cosh2D - (4/3)coshD + 1/3 == (2/3)(3c+1)(c-1):", is_zero(e1 - e2))
    print("  c_1, c_2 =", sp.Rational(2, 3), sp.Rational(1, 3), "; Delta_1 = d_0 - 2 d_1 + d_2, Delta_2 = d_1 - 2 d_2, Delta_3 = d_2")

    print("--- n = 4 ---")
    h = h_sym(3, y)
    print("h_1 - (3 + 12 cosh^2 y) == 0:", is_zero(h[1] - 3 - 12 * sp.cosh(y) ** 2),
          "   h_2 - 6 cosh y == 0:", is_zero(h[2] - 6 * sp.cosh(y)), "   h_3 == 1:", h[3] == 1)
    E = (1 + 4 * rho ** 2) / 5
    eL1 = (3 + 12 * rho ** 2 * u) / (3 + 12 * u)          # h_1(y_1)/h_1(y_2), u = cosh^2 y_2, cosh y_1 = rho cosh y_2
    gap = sp.factor(sp.together(eL1 - E))
    print("e^{L_1} - E =", gap, "   (>= 0 for rho >= 1, u >= 1)")
    assert sp.simplify(gap - 4 * (rho ** 2 - 1) * (u - 1) / (5 * (1 + 4 * u))) == 0
    lhs = sp.Rational(3, 2) * (E + 1 / E) + 1 - 2 * (rho + 1 / rho)
    rhs = (rho - 1) ** 2 * (48 * rho ** 3 + 16 * rho ** 2 + 48 * rho - 20) / (50 * E * rho)
    print("(3/2)(E+1/E) + 1 - 2(rho+1/rho) == (rho-1)^2 (48rho^3+16rho^2+48rho-20)/(50 E rho):",
          sp.simplify(lhs - rhs) == 0)
    print("  factor of the left side:", sp.factor(sp.together(lhs)))
    cub = sp.expand((48 * rho ** 3 + 16 * rho ** 2 + 48 * rho - 20).subs(rho, 1 + t))
    print("  cubic factor at rho = 1 + t:", cub, " -> all coefficients positive:",
          all(co > 0 for co in sp.Poly(cub, t).all_coeffs()))
    e1 = sp.cosh(3 * D) - sp.Rational(3, 2) * sp.cosh(2 * D) + sp.Rational(1, 2)
    e2 = (sp.cosh(D) - 1) * (4 * sp.cosh(D) ** 2 + sp.cosh(D) - 2)
    print("cosh3D - (3/2)cosh2D + 1/2 == (c-1)(4c^2+c-2):", is_zero(e1 - e2))
    q = sp.expand((4 * c ** 2 + c - 2).subs(c, 1 + t))
    print("  4c^2+c-2 at c = 1 + t:", q, " -> positive for c >= 1:", all(co > 0 for co in sp.Poly(q, t).all_coeffs()))
    q3 = sp.expand((3 * c + 1).subs(c, 1 + t))
    print("  (n=3) 3c+1 at c = 1 + t:", q3)

    # exact sampling of the inequalities of the remark (definition of Delta_j vs stated bounds)
    rng = random.Random(7)
    cnt = 0
    worst3 = None
    worst4 = None
    for _ in range(4000):
        uu = Fraction(rng.randint(1000, 60000), 1000) if rng.random() < 0.7 else Fraction(1000 + rng.randint(0, 50), 1000)
        ww = Fraction(1000 + rng.randint(1, 4000), 1000) if rng.random() < 0.7 else Fraction(10 ** 6 + rng.randint(1, 5000), 10 ** 6)
        if rng.random() < 0.1:
            uu = Fraction(1)
        ch = lambda tt: (tt + 1 / tt) / 2
        cD = ch(ww)
        # n = 3
        d3 = L.delta_from_definition(3, uu, ww)
        lb = Fraction(2, 3) * (3 * cD + 1) * (cD - 1)
        assert d3[0] >= lb > 0 and d3[1] >= 0 and d3[2] == Fraction(1, 3)
        r1 = ch(uu * ww) / ch(uu)                       # e^{L_1} for n = 3
        assert 1 <= r1 <= ww
        assert d3[1] == Fraction(2, 3) * ((r1 + 1 / r1) / 2 - 1)
        worst3 = min(worst3, d3[0] / lb) if worst3 is not None else d3[0] / lb
        # n = 4
        d4 = L.delta_from_definition(4, uu, ww)
        rr = ch(uu * ww) / ch(uu)                       # rho = e^{L_2}
        EE = (1 + 4 * rr * rr) / 5
        eL1v = (3 + 12 * ch(uu * ww) ** 2) / (3 + 12 * ch(uu) ** 2)
        assert eL1v >= EE >= 1 and eL1v <= ww * ww and rr > 1
        lb2 = (rr - 1) ** 2 * (48 * rr ** 3 + 16 * rr ** 2 + 48 * rr - 20) / (50 * EE * rr)
        assert 4 * d4[1] >= lb2 >= 0
        assert 4 * d4[1] == 3 * (eL1v + 1 / eL1v) / 2 + 1 - 4 * (rr + 1 / rr) / 2
        lb1 = (cD - 1) * (4 * cD * cD + cD - 2)
        assert d4[0] >= lb1 > 0
        assert d4[2] == Fraction(1, 2) * ((rr + 1 / rr) / 2 - 1) and d4[3] == Fraction(1, 4)
        worst4 = min(worst4, d4[0] / lb1) if worst4 is not None else d4[0] / lb1
        cnt += 1
    print("exact sampling of all displayed (in)equalities for n = 3, 4 at %d rational points (u = e^{y_2} in [1,60], "
          "w = e^D in (1,5]): OK;  min Delta_1/bound: n=3 %.6f, n=4 %.6f" % (cnt, float(worst3), float(worst4)))
    # equality case of e^{L_1} >= E at y_2 = 0
    for ww in (Fraction(3, 2), Fraction(1001, 1000)):
        ch = lambda tt: (tt + 1 / tt) / 2
        rr = ch(ww)
        assert (3 + 12 * rr ** 2) / 15 == (1 + 4 * rr * rr) / 5
    print("e^{L_1} = E exactly when y_2 = 0 (so the n = 4 bound for Delta_2 is attained there): OK")

    print("--- n = 8, e^{2 y_2} = 1, e^D = 1001/1000 ---")
    for n in (7, 8, 9):
        d = L.delta_from_definition(n, Fraction(1), Fraction(1001, 1000))
        print("  n=%d: Delta_j, j=1..%d: %s" % (n, n - 1, ", ".join("%.6e" % float(v) for v in d[:n - 1])))
        if n == 8:
            v = d[1]
            print("  n=8: Delta_2 is the exact rational with numerator sign %s (numerator has %d digits, denominator %d digits);"
                  " Delta_2 = %.15e  -> Delta_2 < 0: %s" % ("-" if v < 0 else "+", len(str(abs(v.numerator))),
                                                          len(str(v.denominator)), float(v), v < 0))
            # the same number through my numerator/denominator polynomials
            A, Q, wpow = L.blocks_original(8)
            parts, B = L.numerator_parts(8, A, Q, wpow, js=[2])
            M = L.denominators(8, B, wpow)
            v2 = Fraction(parts[2][0].evaluate(1, Fraction(1001, 1000)) - parts[2][1].evaluate(1, Fraction(1001, 1000)),
                          M[2].evaluate(1, Fraction(1001, 1000)))
            print("  n=8: N_2/M_2 at (X,w) = (1, 1001/1000) equals it:", v2 == v)
    # the leading coefficient at y_2 = 0: L_k = kappa_k D^2/2 + O(D^4), kappa_k = h_k''(0)/h_k(0)
    print("  D^4-coefficient of Delta_2 at y_2 = 0:  (1/8) * second difference at k=2 of c_k kappa_k^2, kappa_k = h_k''(0)/h_k(0)")
    for n in range(4, 13):
        m = n - 1
        p = L.p_polys(m)
        kap = []
        for k in range(0, m + 1):
            h0 = sum(p[k])
            h2 = sum(v * (2 * b + k - m) ** 2 for b, v in enumerate(p[k]))
            kap.append(Fraction(h2, h0))
            assert kap[-1] == Fraction(m * m - k * k, 2 * m - 1)
        ck = [Fraction(n - k, n) for k in range(0, m + 1)] + [Fraction(0)]
        kap.append(Fraction(0))
        s2 = ck[1] * kap[1] ** 2 - 2 * ck[2] * kap[2] ** 2 + ck[3] * kap[3] ** 2
        print("    n=%2d: second difference = %s = %.5f" % (n, s2, float(s2)))


if __name__ == "__main__":
    main()

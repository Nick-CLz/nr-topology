#!/usr/bin/env python3
"""
R07-elementary, part 1.  EXACT (sympy / rational arithmetic).

Every algebraic identity and every rational constant that occurs in the proof of
Lemma lem:elementary (paper/main.tex, lines 1275-1312) is re-derived here by
computer algebra.  Nothing is taken from other scripts of the repository.

Run:  python3 code/referee/R07-elementary_1_proof_exact.py
"""
import sys
import sympy as sp
from sympy import Rational as Q

ok_all = True


def check(name, cond):
    global ok_all
    cond = bool(cond)
    ok_all = ok_all and cond
    print(("  ok    " if cond else "  FAIL  ") + name)


x, a, vs, sg, S2, de, w, m, th, ss = sp.symbols('x a varsigma sigma S2 delta w m vartheta s_star', real=True)
t = 1 - x**2
D = (1 - a*x)/t            # D = (1-ax)/t
U = 2*a*x - 1 + 2*x**2*D*sg

print("General facts (line 1277)")
check("1+t-s-(1-x^2 s) = t(1-s)", sp.simplify((1 + t - vs) - (1 - x**2*vs) - t*(1 - vs)) == 0)
check("3/2(1-x^2 s)-(1+t-s) = -1/2[(1-2s)-x^2(2-3s)]",
      sp.simplify(Q(3, 2)*(1 - x**2*vs) - (1 + t - vs) + Q(1, 2)*((1 - 2*vs) - x**2*(2 - 3*vs))) == 0)
check("(1-2s)+(3s-2) = s-1", sp.simplify((1 - 2*vs) + (3*vs - 2) - (vs - 1)) == 0)
check("3/2 s - s(2-s) = s(s-1/2)", sp.simplify(Q(3, 2)*vs - vs*(2 - vs) - vs*(vs - Q(1, 2))) == 0)
# derivative of the ratio (1+t-s)/(1-x^2 s) in s is -t^2/(1-x^2 s)^2 (used only in my own analysis)
check("d/ds[(1+t-s)/(1-x^2 s)] = -t^2/(1-x^2 s)^2",
      sp.simplify(sp.diff((1 + t - vs)/(1 - x**2*vs), vs) + t**2/(1 - x**2*vs)**2) == 0)

print("Case U<0 (lines 1283-1287)")
b1 = a - Q(3, 2)*x*(1 - 2*a*x - 2*x**2*D) - 3*x*D
b2 = a - Q(3, 2)*x + 3*a*x**2 - 3*x*t*D
b3 = a - Q(9, 2)*x + 6*a*x**2
check("first bracket = second bracket", sp.simplify(b1 - b2) == 0)
check("second bracket = a - 9x/2 + 6ax^2 (uses tD = 1-ax)", sp.simplify(b2 - b3) == 0)
disc = sp.discriminant(b3, x)
check("discriminant of a-9x/2+6ax^2 in x is 81/4-24a^2", sp.simplify(disc - (Q(81, 4) - 24*a**2)) == 0)
check("81/4 < 24 a^2 at a = 29/30   (24a^2 = %s)" % (24*Q(29, 30)**2), Q(81, 4) < 24*Q(29, 30)**2)
a_c = sp.sqrt(Q(27, 32))
print("        (the bracket is positive for all x iff a > sqrt(27/32) = %.6f, i.e. m > %.4f)"
      % (float(a_c), float(a_c/(1 - a_c))))
# -U <= 1-2ax-2x^2 D  <=> 2x^2 D (sigma-1) >= 0
check("(1-2ax-2x^2D) - (-U) = 2x^2 D (sigma-1)", sp.simplify((1 - 2*a*x - 2*x**2*D) + U - 2*x**2*D*(sg - 1)) == 0)
# lower bound chain: a*sg + x*(3/2 sg)*U - 2xD*(3/2 sg) with U replaced by -(1-2ax-2x^2D)
check("sigma[a + 3/2 x U_min - 3xD] = sigma*b1",
      sp.simplify(a*sg + x*Q(3, 2)*sg*(-(1 - 2*a*x - 2*x**2*D)) - 2*x*D*Q(3, 2)*sg - sg*b1) == 0)

print("Case U>=0 (lines 1289-1293)")
q_expr = 2*sg - S2                       # q = 2 sigma - sum sigma_j^2
lhsA = a*sg + x*sg*U - 2*x*D*q_expr
disp = sg*(a*(1 + 2*x**2) - x) - 2*x*D*(2*sg - S2 - x**2*sg**2)
check("a sigma + x sigma U - 2xD q = displayed expression", sp.simplify(lhsA - disp) == 0)
E = a*(1 + 2*x**2) - x - 2*x*D*(2 - ss*(1 + 2*x**2))
# replace S2 by s* sigma and sigma^2 by 2 s* sigma inside the bracket
disp_low = sg*(a*(1 + 2*x**2) - x) - 2*x*D*(2*sg - ss*sg - x**2*2*ss*sg)
check("bracket with S2 -> s*sigma, sigma^2 -> 2s*sigma gives sigma*E", sp.simplify(disp_low - sg*E) == 0)
check("displayed - sigma E = 2xD[(S2 - s*sigma) + x^2 sigma (sigma - 2s*)]",
      sp.simplify(disp - sg*E - 2*x*D*((S2 - ss*sg) + x**2*sg*(sg - 2*ss))) == 0)
# equality for J=2, sigma_1=sigma_2=s*
check("equality at J=2, sigma_1=sigma_2=s*",
      sp.simplify((disp - sg*E).subs({S2: 2*ss**2, sg: 2*ss})) == 0)

print("Case (a): t >= vartheta_m, s* = 1/2 (lines 1295-1301)")
Ea = E.subs(ss, Q(1, 2))
tE = sp.expand(sp.simplify(t*Ea))
check("tE = t[a(1+2x^2)-x] - x(1-ax)(3-2x^2)",
      sp.simplify(tE - (t*(a*(1 + 2*x**2) - x) - x*(1 - a*x)*(3 - 2*x**2))) == 0)
check("tE = a-4x+4ax^2+3x^3-4ax^4", sp.expand(tE - (a - 4*x + 4*a*x**2 + 3*x**3 - 4*a*x**4)) == 0)
P = 1 - 3*x + x**2 + 4*x**3
R = 1 + 4*x**2 - 4*x**4
check("tE = (1-x)P - delta R with a = 1-delta", sp.expand(tE.subs(a, 1 - de) - ((1 - x)*P - de*R)) == 0)
check("R = 2-(2x^2-1)^2", sp.expand(R - (2 - (2*x**2 - 1)**2)) == 0)
check("x^2 - (6x/7 - 9/49) = (x-3/7)^2", sp.expand(x**2 - (Q(6, 7)*x - Q(9, 49)) - (x - Q(3, 7))**2) == 0)
check("x^3 - (27x/49 - 54/343) = (x-3/7)^2 (x+6/7)",
      sp.expand(x**3 - (Q(27, 49)*x - Q(54, 343)) - (x - Q(3, 7))**2*(x + Q(6, 7))) == 0)
check("1-3x+(6x/7-9/49)+4(27x/49-54/343) = 64/343 + 3x/49",
      sp.expand(1 - 3*x + (Q(6, 7)*x - Q(9, 49)) + 4*(Q(27, 49)*x - Q(54, 343)) - (Q(64, 343) + Q(3, 49)*x)) == 0)
check("P - (64/343+3x/49) = (x-3/7)^2 (4x+31/7)",
      sp.expand(P - (Q(64, 343) + Q(3, 49)*x) - (x - Q(3, 7))**2*(4*x + Q(31, 7))) == 0)
check("P' = 12x^2+2x-3", sp.expand(sp.diff(P, x) - (12*x**2 + 2*x - 3)) == 0)
check("P'(3/7) = 3/49", sp.diff(P, x).subs(x, Q(3, 7)) == Q(3, 49))
check("P'' = 24x+2 (>0 for x>=0, so P' is increasing)", sp.expand(sp.diff(P, x, 2) - (24*x + 2)) == 0)
check("P(3/5) = 53/125", P.subs(x, Q(3, 5)) == Q(53, 125))
check("P(5/6) = 163/108", P.subs(x, Q(5, 6)) == Q(163, 108))
check("R(5/6) = 599/324", R.subs(x, Q(5, 6)) == Q(599, 324))
check("R' = 8x(1-2x^2), negative on [5/6,1] since 2(5/6)^2 = 25/18 > 1",
      sp.expand(sp.diff(R, x) - 8*x*(1 - 2*x**2)) == 0 and 2*Q(5, 6)**2 > 1)
check("2/5*64/343 = 128/1715", Q(2, 5)*Q(64, 343) == Q(128, 1715))
check("128/1715 - 1/15 = 41/5145 > 0", Q(128, 1715) - Q(1, 15) == Q(41, 5145))
check("1/6*53/125 = 53/750 and 53/750-1/15 = 1/250",
      Q(1, 6)*Q(53, 125) == Q(53, 750) and Q(53, 750) - Q(1, 15) == Q(1, 250))
check("1-x = t/(1+x)", sp.simplify((1 - x) - t/(1 + x)) == 0)
th_m = (8*m + 4)/(3*m**2)
check("vartheta_m/2 = (4m+2)/(3m^2)", sp.simplify(th_m/2 - (4*m + 2)/(3*m**2)) == 0)
check("(4m+2)/(3m^2) - 4/(3(m+1)) = (6m+2)/(3m^2(m+1))  (>0)",
      sp.simplify((4*m + 2)/(3*m**2) - Q(4, 3)/(m + 1) - (6*m + 2)/(3*m**2*(m + 1))) == 0)
check("4/3*163/108 - 599/324 = 53/324", Q(4, 3)*Q(163, 108) - Q(599, 324) == Q(53, 324))

print("Case (b): t < vartheta_m (lines 1303-1311)")
check("vartheta_29 = 236/2523 < 1/10", th_m.subs(m, 29) == Q(236, 2523) and Q(236, 2523) < Q(1, 10))
check("d vartheta_m/dm = -(8m+8)/(3m^3) < 0", sp.simplify(sp.diff(th_m, m) + (8*m + 8)/(3*m**3)) == 0)
check("14/5*29/30 - 1 = 128/75", Q(14, 5)*Q(29, 30) - 1 == Q(128, 75))
tt = sp.Symbol('t', positive=True)
check("vartheta/(vartheta+t) = 1/(1+w) for w = t/vartheta", sp.simplify(th/(th + tt) - 1/(1 + tt/th)) == 0)
check("2 - (3-2t)/(1+w) = (2w+2t-1)/(1+w)", sp.simplify(2 - (3 - 2*tt)/(1 + w) - (2*w + 2*tt - 1)/(1 + w)) == 0)
check("3/5 - (11w/5-1)/(1+w) = 8(1-w)/(5(1+w))",
      sp.simplify(Q(3, 5) - (Q(11, 5)*w - 1)/(1 + w) - 8*(1 - w)/(5*(1 + w))) == 0)
check("2x(1-ax)/t = 2x/(1+x) + 2 delta x^2/t with a = 1-delta",
      sp.simplify((2*x*D).subs(a, 1 - de) - (2*x/(1 + x) + 2*de*x**2/t)) == 0)
check("delta/vartheta_m = 3m^2/((m+1)(8m+4))", sp.simplify(1/(m + 1)/th_m - 3*m**2/((m + 1)*(8*m + 4))) == 0)
check("3/8 - 3m^2/((m+1)(8m+4)) = 3(3m+1)/(2(m+1)(8m+4))  (>0)",
      sp.simplify(Q(3, 8) - 3*m**2/((m + 1)*(8*m + 4)) - 3*(3*m + 1)/(2*(m + 1)*(8*m + 4))) == 0)
check("1 + 22/5*3/8 = 53/20", 1 + Q(22, 5)*Q(3, 8) == Q(53, 20))
check("128/75 - 53/20*3/5 = 7/60", Q(128, 75) - Q(53, 20)*Q(3, 5) == Q(7, 60))

print("Independent confirmation of case (a) for delta = 1/30 by root counting (Sturm)")
# R >= 1 > 0 on [0,1], so (1-x)P - delta R is decreasing in delta; delta <= 1/30.
pol = sp.Poly(30*(1 - x)*P - R, x)
check("30(1-x)P - R has no real root in [0, 5/6] and is positive at 0",
      pol.count_roots(0, Q(5, 6)) == 0 and pol.eval(0) > 0)
r_list = [r for r in sp.real_roots(pol) if 0 < r < 1]
print("        real roots of 30(1-x)P - R in (0,1):", [sp.N(r, 12) for r in r_list],
      " ( 1 - root = %s, to be compared with 4/3*delta = %s )" % (
          [sp.N(1 - r, 6) for r in r_list], sp.N(Q(4, 3)/30, 6)))
check("min of R on [0,1] is R(0)=R(1)=1 (R = 2-(2x^2-1)^2)", R.subs(x, 0) == 1 and R.subs(x, 1) == 1)

print()
print("ALL CHECKS PASSED" if ok_all else "SOME CHECK FAILED")
sys.exit(0 if ok_all else 1)

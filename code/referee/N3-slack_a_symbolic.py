"""
N3-slack_a_symbolic.py -- exact / symbolic checks for steps 2 and 3 of notes/NEGATIVE-SHIFTS-handoff.md.

 A1  G = (C + w + 1/w)^m satisfies (C^2-4) G_CC + (1-2m) C G_C + m^2 G = (w d/dw)^2 G   (symbolic m),
     hence g_k = [w^k] G solves the ODE with nu = k^2.
 A2  coefficients of g_k satisfy a_{j+2} = a_j ((m-j)^2 - k^2)/(4 (j+1)(j+2)); parity of g_k is that of m-k;
     leading coefficient at C = 0 positive (exact integers, 1 <= m <= 80, all k).
 A3  Riccati equation (R) from the ODE; equation for d = b_o - b_e; its value at d = 1.
 A4  expansions at C -> 0:  b_e = v C^2/4 + ..,  b_o = 1 + ((m-1)^2-nu) C^2/12 + ..,
     d = 1 + (2 nu - 2m^2 - 2m + 1) C^2/12 + O(C^4).
 A5  self-adjoint form ((4-C^2)^(1/2-m) g')' = v (4-C^2)^(-1/2-m) g   (used for g_e >= 1, g_o > 0, b_e >= 0 when v >= 0).
 A6  identity  V - F_n - M - S = 2 sum_{0<k<m, m-k odd} c_k (cosh L_k - cosh Lambda_k)(1 + cos k theta)
     when Lambda_k = L_k for m-k even, k >= 1  (symbols, m = 2..9).
 A7  Taylor step: cosh(B+x) - cosh B - (sinh B/B) x (B + x/2) = x^2 (B cosh B - sinh B)/(2B) + sum_{j>=3} x^j cosh^(j)(B)/j!.
 A8  algebra of the two brackets:  lam (B + lam q/2) - 2 sum c_k B_k = q[(m^2-mu_0^2)/2 - 2 Sig1] + p[m(m-mu_0) - 2 Sig2].
 A9  Sig2 = (1/n) sum_{odd j <= m-1} j(j+1): closed forms for both parities, Hermite-Hadamard bound m^2(2m+3)/(12(m+1));
     Sig1 closed forms; Sig1 <= Sig2  (exact, m = 2..3000, and symbolic in m).
 A10 the two polynomial inequalities:  bracket1 (with the bound) > 0  <=>  m^2 - 7m + 1 > 0,
     bracket2 (with the bound) > 0  <=>  2m^2 - 4m - 3 > 0;  exact range of m, with the bound and with the exact sums.
 A11 the brackets with the exact sums in closed form (both parities): positive for every m >= 3, not for m = 2.
"""
import sys
from fractions import Fraction
from math import factorial
import sympy as sp

bad = 0


def check(name, cond, extra=""):
    global bad
    print(("ok   " if cond else "FAIL ") + name + (("   " + extra) if extra else ""))
    if not cond:
        bad += 1


# ------------------------------------------------------------------ A1
C, w, m, nu = sp.symbols("C w m nu")
u = C + w + 1 / w
G = u ** m
T = lambda f: w * sp.diff(f, w)
lhs = (C ** 2 - 4) * sp.diff(G, C, 2) + (1 - 2 * m) * C * sp.diff(G, C) + m ** 2 * G
rhs = T(T(G))
res = sp.simplify(sp.expand(sp.simplify((lhs - rhs) / u ** (m - 2))))
check("A1  (C^2-4)G_CC + (1-2m) C G_C + m^2 G = (w d/dw)^2 G for G = (C+w+1/w)^m, symbolic m", res == 0, "residual/u^(m-2) = %s" % res)

# ------------------------------------------------------------------ A2
cnt = 0
okA2 = True
for mm in range(1, 81):
    for k in range(0, mm + 1):
        co = {}
        for l in range((mm - k) // 2 + 1):
            e = mm - 2 * l - k
            co[e] = factorial(mm) // (factorial(l) * factorial(l + k) * factorial(e))
        par = (mm - k) % 2
        if any((e - par) % 2 for e in co) or min(co) != par or co[par] <= 0 or any(c <= 0 for c in co.values()):
            okA2 = False
        for j in range(par, mm - k + 1, 2):
            a_j = co.get(j, 0)
            a_j2 = co.get(j + 2, 0)
            if a_j2 * 4 * (j + 1) * (j + 2) != a_j * ((mm - j) ** 2 - k * k):
                okA2 = False
            cnt += 1
check("A2  recurrence, parity, positive coefficients of g_k (m <= 80, all k): %d coefficient relations" % cnt, okA2)

# ------------------------------------------------------------------ A3
g = sp.Function("g")
v, zeta = sp.symbols("v zeta")
b = C * sp.diff(g(C), C) / g(C)
gpp = ((2 * m - 1) * C * sp.diff(g(C), C) - v * g(C)) / (C ** 2 - 4)          # from the ODE
dotb = (C * sp.diff(b, C)).subs(sp.diff(g(C), C, 2), gpp)
zz = 4 / C ** 2 - 1
resR = sp.simplify(zz * dotb - (v - zz * b ** 2 - (2 * m - 1 - zz) * b))
check("A3a Riccati (R): zeta*dot b = v - zeta b^2 - (2m-1-zeta) b", resR == 0, "residual %s" % resR)
be, bo, dd = sp.symbols("b_e b_o d")
Rr = lambda x: v - zeta * x ** 2 - (2 * m - 1 - zeta) * x
diff_eq = sp.expand(Rr(bo) - Rr(be) + (bo - be) * (zeta * (bo + be) + 2 * m - 1 - zeta))
check("A3b zeta*dot d = -d [zeta (b_o + b_e) + 2m - 1 - zeta]", diff_eq == 0)
at1 = sp.expand((-(dd) * (zeta * (2 * be + dd) + 2 * m - 1 - zeta)).subs(dd, 1) + (2 * zeta * be + 2 * m - 1))
check("A3c at d = 1: zeta*dot d = -(2 zeta b_e + 2m - 1)", at1 == 0)

# ------------------------------------------------------------------ A4
N = 8
a = [0] * (N + 3)
a[0] = 1
for j in range(0, N + 1, 2):
    a[j + 2] = a[j] * ((m - j) ** 2 - nu) / (4 * (j + 1) * (j + 2))
ge = sum(a[j] * C ** j for j in range(0, N + 1, 2))
o = [0] * (N + 4)
o[1] = 1
for j in range(1, N + 1, 2):
    o[j + 2] = o[j] * ((m - j) ** 2 - nu) / (4 * (j + 1) * (j + 2))
go = sum(o[j] * C ** j for j in range(1, N + 2, 2))
bes = sp.series(C * sp.diff(ge, C) / ge, C, 0, 6).removeO()
bos = sp.series(C * sp.diff(go, C) / go, C, 0, 6).removeO()
vv = m ** 2 - nu
c2e = sp.simplify(bes.coeff(C, 2) - vv / 4)
c2o = sp.simplify(bos.coeff(C, 2) - ((m - 1) ** 2 - nu) / 12)
c0o = sp.simplify(bos.coeff(C, 0) - 1)
ds = sp.expand(bos - bes)
c2d = sp.simplify(ds.coeff(C, 2) - (2 * nu - 2 * m ** 2 - 2 * m + 1) / 12)
check("A4a b_e = v C^2/4 + O(C^4)", c2e == 0 and sp.simplify(bes.coeff(C, 0)) == 0)
check("A4b b_o = 1 + ((m-1)^2 - nu) C^2/12 + O(C^4)", c2o == 0 and c0o == 0)
check("A4c d = 1 + (2 nu - 2m^2 - 2m + 1) C^2/12 + O(C^4)", c2d == 0)
c4d = sp.factor(sp.simplify(ds.coeff(C, 4)))
print("     coefficient of C^4 in d:", c4d)
# sign of the C^2 coefficient for nu <= m^2: (2 nu - 2m^2 - 2m + 1) <= 1 - 2m < 0
check("A4d coefficient of C^2 in d at nu = m^2 equals (1-2m)/12", sp.simplify((2 * nu - 2 * m ** 2 - 2 * m + 1).subs(nu, m ** 2) - (1 - 2 * m)) == 0)
# b_e expansion one order further (used for the sign of b_e and of 1 - d near 0)
print("     b_e =", sp.factor(bes.coeff(C, 2)), "* C^2 +", sp.factor(sp.simplify(bes.coeff(C, 4))), "* C^4 + ...")

# ------------------------------------------------------------------ A5
p = (4 - C ** 2) ** (sp.Rational(1, 2) - m)
expr = sp.diff(p * sp.diff(g(C), C), C).subs(sp.diff(g(C), C, 2), ((2 * m - 1) * C * sp.diff(g(C), C) - v * g(C)) / (C ** 2 - 4))
resS = sp.simplify(expr / ((4 - C ** 2) ** (-sp.Rational(1, 2) - m)) - v * g(C))
check("A5  ((4-C^2)^(1/2-m) g')' = v (4-C^2)^(-1/2-m) g", resS == 0, "residual %s" % resS)

# ------------------------------------------------------------------ A6
th = sp.symbols("theta", real=True)
okA6 = True
for mm in range(2, 10):
    n = mm + 1
    L = sp.symbols("L0:%d" % (mm + 1), real=True)
    Lam = sp.symbols("Lam0:%d" % (mm + 1), real=True)
    tau = sp.symbols("tau", positive=True)
    ck = [sp.Rational(n - k, n) for k in range(mm + 1)]
    # hypotheses of step 2: Lambda_k = L_k for m-k even (k >= 1), L_m = Lambda_m = 0
    subs = {}
    for k in range(1, mm + 1):
        if (mm - k) % 2 == 0:
            subs[Lam[k]] = L[k]
    subs[L[mm]] = 0
    V = sp.cosh(mm * tau) + 2 * sum(ck[k] * sp.cosh(L[k]) * sp.cos(k * th) for k in range(1, mm + 1))
    Fn = 1 + 2 * sum(ck[k] * sp.cos(k * th) for k in range(1, mm + 1))
    M = (sp.cosh(Lam[0]) - 1) + 2 * sum(ck[k] * (sp.cosh(Lam[k]) - 1) * sp.cos(k * th) for k in range(1, mm + 1))
    S = sp.cosh(mm * tau) - sp.cosh(Lam[0]) - 2 * sum(ck[k] * (sp.cosh(L[k]) - sp.cosh(Lam[k])) for k in range(1, mm) if (mm - k) % 2 == 1)
    R = 2 * sum(ck[k] * (sp.cosh(L[k]) - sp.cosh(Lam[k])) * (1 + sp.cos(k * th)) for k in range(1, mm) if (mm - k) % 2 == 1)
    r = sp.expand((V - Fn - M - S - R).subs(subs).subs(subs))
    if r != 0:
        okA6 = False
        print("   A6 residual m=%d: %s" % (mm, r))
check("A6  V - F_n - M - S = 2 sum_{0<k<m, m-k odd} c_k (cosh L_k - cosh Lambda_k)(1 + cos k theta), m = 2..9", okA6)

# ------------------------------------------------------------------ A7
B, x = sp.symbols("B x", positive=True)
f = sp.cosh(B + x) - sp.cosh(B) - sp.sinh(B) / B * x * (B + x / 2)
ser = sp.series(f, x, 0, 7).removeO()
okA7 = sp.simplify(ser.coeff(x, 0)) == 0 and sp.simplify(ser.coeff(x, 1)) == 0
c2 = sp.simplify(ser.coeff(x, 2) - (B * sp.cosh(B) - sp.sinh(B)) / (2 * B))
okA7 = okA7 and c2 == 0
for j in range(3, 7):
    cj = sp.simplify(ser.coeff(x, j) - (sp.sinh(B) if j % 2 else sp.cosh(B)) / sp.factorial(j))
    okA7 = okA7 and cj == 0
check("A7  Taylor step: all Taylor coefficients in x are >= 0 for B > 0 (x^2: (B cosh B - sinh B)/(2B); x^j: cosh^(j)(B)/j!)", okA7)

# ------------------------------------------------------------------ A8
ms, q, pp, S1, S2 = sp.symbols("m q p Sig1 Sig2")
mu0 = ms ** 2 / (2 * ms - 1)
lam = ms - mu0
Bs = mu0 * q + ms * pp
lhs8 = lam * q * (Bs + lam * q / 2) - 2 * q * (q * S1 + pp * S2)
rhs8 = q * (q * ((ms ** 2 - mu0 ** 2) / 2 - 2 * S1) + pp * (ms * (ms - mu0) - 2 * S2))
check("A8a lam q (B + lam q/2) - 2 q (q Sig1 + p Sig2) = q [ q((m^2-mu_0^2)/2 - 2 Sig1) + p (m(m-mu_0) - 2 Sig2) ]", sp.simplify(lhs8 - rhs8) == 0)
check("A8b B + lam q = m (q + p) = m tau", sp.simplify(Bs + lam * q - ms * (q + pp)) == 0)
check("A8c m^2 - mu_0^2 = m^2 (m-1)(3m-1)/(2m-1)^2,  m(m-mu_0) = m^2 (m-1)/(2m-1),  lam = m(m-1)/(2m-1)",
      sp.simplify(ms ** 2 - mu0 ** 2 - ms ** 2 * (ms - 1) * (3 * ms - 1) / (2 * ms - 1) ** 2) == 0
      and sp.simplify(ms * (ms - mu0) - ms ** 2 * (ms - 1) / (2 * ms - 1)) == 0
      and sp.simplify(lam - ms * (ms - 1) / (2 * ms - 1)) == 0)

# ------------------------------------------------------------------ A9, A10 exact
def sig(mm):
    n = mm + 1
    s1 = Fraction(0)
    s2 = Fraction(0)
    for k in range(1, mm):
        if (mm - k) % 2 == 1:
            ck = Fraction(n - k, n)
            s1 += ck * Fraction(mm * mm - k * k, 2 * mm - 1)
            s2 += ck * (mm - k)
    return s1, s2


okS = True
range_bound = []
range_exact = []
b1_bound_fail = []
b2_bound_fail = []
b1_exact_fail = []
b2_exact_fail = []
MMAX = 3000
for mm in range(2, MMAX + 1):
    s1, s2 = sig(mm)
    n = mm + 1
    HH = Fraction(mm * mm * (2 * mm + 3), 12 * (mm + 1))
    # closed forms
    if mm % 2 == 0:
        cf2 = Fraction(mm * (mm + 2) * (2 * mm - 1), 12 * (mm + 1))
        cf1 = Fraction(mm * (mm + 2) * (5 * mm * mm - 2 * mm + 2), 24 * (mm + 1) * (2 * mm - 1))
    else:
        cf2 = Fraction((mm - 1) * (2 * mm - 3), 12)
        cf1 = Fraction((mm - 1) * (5 * mm * mm - 4 * mm - 3), 24 * (2 * mm - 1))
    # sum over odd j of j(j+1)/n
    alt = sum(Fraction(j * (j + 1), n) for j in range(1, mm, 2))
    if not (s2 == cf2 == alt and s1 == cf1 and s1 <= s2 <= HH):
        okS = False
        print("   A9 FAIL at m =", mm)
    m0 = Fraction(mm * mm, 2 * mm - 1)
    br1b = (mm * mm - m0 * m0) / 2 - 2 * HH
    br2b = mm * (mm - m0) - 2 * HH
    br1e = (mm * mm - m0 * m0) / 2 - 2 * s1
    br2e = mm * (mm - m0) - 2 * s2
    # the polynomial reformulations
    P1 = mm * mm - 7 * mm + 1
    P2 = 2 * mm * mm - 4 * mm - 3
    if (br1b > 0) != (P1 > 0) or (br2b > 0) != (P2 > 0):
        okS = False
        print("   A10 equivalence FAIL at m =", mm)
    # exact identities:  br1b = m^3 (m^2-7m+1) / (6 (m+1)(2m-1)^2),   br2b = m^2 (2m^2-4m-3)/(6(m+1)(2m-1))
    if br1b != Fraction(mm ** 3 * P1, 6 * (mm + 1) * (2 * mm - 1) ** 2) or br2b != Fraction(mm * mm * P2, 6 * (mm + 1) * (2 * mm - 1)):
        okS = False
        print("   A10 identity FAIL at m =", mm)
    if br1b <= 0:
        b1_bound_fail.append(mm)
    if br2b <= 0:
        b2_bound_fail.append(mm)
    if br1e <= 0:
        b1_exact_fail.append(mm)
    if br2e <= 0:
        b2_exact_fail.append(mm)
check("A9  Sig1, Sig2 closed forms (both parities), Sig1 <= Sig2 <= m^2(2m+3)/(12(m+1)), m = 2..%d (exact)" % MMAX, okS)
print("A10 brackets with the Hermite-Hadamard bound: bracket1 <= 0 exactly for m in", b1_bound_fail, "; bracket2 <= 0 exactly for m in", b2_bound_fail)
print("A10 brackets with the exact sums Sig1, Sig2:  bracket1 <= 0 exactly for m in", b1_exact_fail, "; bracket2 <= 0 exactly for m in", b2_exact_fail)
check("A10a with the bound: both brackets > 0 for 7 <= m <= %d, bracket1 <= 0 for m = 2..6" % MMAX,
      b1_bound_fail == [2, 3, 4, 5, 6] and b2_bound_fail == [2])
check("A10b with the exact sums: both brackets > 0 for 3 <= m <= %d" % MMAX, b1_exact_fail == [2] and b2_exact_fail == [2])

# symbolic versions of A9, A10
r_ = sp.symbols("r", positive=True, integer=True)
i_ = sp.symbols("i", integer=True)
sum_odd = sp.simplify(sp.summation((2 * i_ - 1) * (2 * i_), (i_, 1, r_)))               # sum over odd j = 1..2r-1 of j(j+1)
check("A9s sum_{i=1}^r (2i-1)(2i) = r(r+1)(4r-1)/3", sp.simplify(sum_odd - r_ * (r_ + 1) * (4 * r_ - 1) / 3) == 0)
# even m = 2r: sum = m(m+2)(2m-1)/12 ; odd m = 2r+1: sum = (m-1)(m+1)(2m-3)/12 ; bound m^2(2m+3)/12
ev = sp.expand((r_ * (r_ + 1) * (4 * r_ - 1) / 3).subs(r_, ms / 2) - ms * (ms + 2) * (2 * ms - 1) / 12)
od = sp.expand((r_ * (r_ + 1) * (4 * r_ - 1) / 3).subs(r_, (ms - 1) / 2) - (ms - 1) * (ms + 1) * (2 * ms - 3) / 12)
gap_ev = sp.expand(ms ** 2 * (2 * ms + 3) / 12 - ms * (ms + 2) * (2 * ms - 1) / 12)
gap_od = sp.expand(ms ** 2 * (2 * ms + 3) / 12 - (ms - 1) * (ms + 1) * (2 * ms - 3) / 12)
check("A9s closed forms for both parities; Hermite-Hadamard gap = m/6 (even m), (6m^2+2m-3)/12 (odd m)",
      ev == 0 and od == 0 and sp.simplify(gap_ev - ms / 6) == 0 and sp.simplify(gap_od - (6 * ms ** 2 + 2 * ms - 3) / 12) == 0)
# Hermite-Hadamard itself for f(t) = t(t+1): (1/2) int_{j-1}^{j+1} f - f(j) = 1/3 >= 0
t_, j_ = sp.symbols("t j")
hh = sp.simplify(sp.integrate(t_ * (t_ + 1), (t_, j_ - 1, j_ + 1)) / 2 - j_ * (j_ + 1))
check("A9s (1/2) int_{j-1}^{j+1} t(t+1) dt - j(j+1) = 1/3 >= 0 and (1/2) int_0^m t(t+1) dt = m^2(2m+3)/12",
      hh == sp.Rational(1, 3) and sp.simplify(sp.integrate(t_ * (t_ + 1), (t_, 0, ms)) / 2 - ms ** 2 * (2 * ms + 3) / 12) == 0)
HHs = ms ** 2 * (2 * ms + 3) / (12 * (ms + 1))
b1 = sp.factor(sp.simplify((ms ** 2 - mu0 ** 2) / 2 - 2 * HHs))
b2 = sp.factor(sp.simplify(ms * (ms - mu0) - 2 * HHs))
print("     bracket1 with the bound =", b1)
print("     bracket2 with the bound =", b2)
check("A10s bracket1(bound) = m^3 (m^2-7m+1)/(6(m+1)(2m-1)^2), bracket2(bound) = m^2 (2m^2-4m-3)/(6(m+1)(2m-1))",
      sp.simplify(b1 - ms ** 3 * (ms ** 2 - 7 * ms + 1) / (6 * (ms + 1) * (2 * ms - 1) ** 2)) == 0
      and sp.simplify(b2 - ms ** 2 * (2 * ms ** 2 - 4 * ms - 3) / (6 * (ms + 1) * (2 * ms - 1))) == 0)
check("A10s 3(m-1)(3m-1)(m+1) - (2m+3)(2m-1)^2 = m(m^2-7m+1);  6(m^2-1) - (2m+3)(2m-1) = 2m^2-4m-3",
      sp.expand(3 * (ms - 1) * (3 * ms - 1) * (ms + 1) - (2 * ms + 3) * (2 * ms - 1) ** 2 - ms * (ms ** 2 - 7 * ms + 1)) == 0
      and sp.expand(6 * (ms ** 2 - 1) - (2 * ms + 3) * (2 * ms - 1) - (2 * ms ** 2 - 4 * ms - 3)) == 0)
# roots: m^2 - 7m + 1 > 0 for m > (7+sqrt 45)/2 = 6.854.., 2m^2-4m-3 > 0 for m > 1 + sqrt(10)/2 = 2.58..
print("     roots: m^2-7m+1 = 0 at", [sp.N(r, 8) for r in sp.solve(ms ** 2 - 7 * ms + 1, ms)], "; 2m^2-4m-3 = 0 at", [sp.N(r, 8) for r in sp.solve(2 * ms ** 2 - 4 * ms - 3, ms)])
# mu_k <= m-k  <=>  k <= m-1
kk = sp.symbols("k")
check("A9s (m-k) - mu_k = (m-k)(m-1-k)/(2m-1)  (so mu_k <= m-k for 0 <= k <= m-1, with equality only at k = m-1)",
      sp.simplify((ms - kk) - (ms ** 2 - kk ** 2) / (2 * ms - 1) - (ms - kk) * (ms - 1 - kk) / (2 * ms - 1)) == 0)

# ------------------------------------------------------------------ A11: exact brackets in closed form (both parities)
S1e = ms * (ms + 2) * (5 * ms ** 2 - 2 * ms + 2) / (24 * (ms + 1) * (2 * ms - 1))
S2e = ms * (ms + 2) * (2 * ms - 1) / (12 * (ms + 1))
S1o = (ms - 1) * (5 * ms ** 2 - 4 * ms - 3) / (24 * (2 * ms - 1))
S2o = (ms - 1) * (2 * ms - 3) / 12
b1e = sp.factor(sp.simplify((ms ** 2 - mu0 ** 2) / 2 - 2 * S1e))
b2e = sp.factor(sp.simplify(ms * (ms - mu0) - 2 * S2e))
b1o = sp.factor(sp.simplify((ms ** 2 - mu0 ** 2) / 2 - 2 * S1o))
b2o = sp.factor(sp.simplify(ms * (ms - mu0) - 2 * S2o))
print("A11 exact brackets, even m: bracket1 =", b1e, "; bracket2 =", b2e)
print("A11 exact brackets, odd m:  bracket1 =", b1o, "; bracket2 =", b2o)
check("A11 even m: bracket1 = m(8m^4-17m^3-6m^2-4m+4)/(12(m+1)(2m-1)^2), bracket2 = m(m-2)(2m^2+1)/(6(m+1)(2m-1))",
      sp.simplify(b1e - ms * (8 * ms ** 4 - 17 * ms ** 3 - 6 * ms ** 2 - 4 * ms + 4) / (12 * (ms + 1) * (2 * ms - 1) ** 2)) == 0
      and sp.simplify(b2e - ms * (ms - 2) * (2 * ms ** 2 + 1) / (6 * (ms + 1) * (2 * ms - 1))) == 0)
check("A11 odd m:  bracket1 = (m-1)(8m^3+7m^2+2m-3)/(12(2m-1)^2), bracket2 = (m-1)(2m^2+8m-3)/(6(2m-1))",
      sp.simplify(b1o - (ms - 1) * (8 * ms ** 3 + 7 * ms ** 2 + 2 * ms - 3) / (12 * (2 * ms - 1) ** 2)) == 0
      and sp.simplify(b2o - (ms - 1) * (2 * ms ** 2 + 8 * ms - 3) / (6 * (2 * ms - 1))) == 0)
# 8m^4-17m^3-6m^2-4m+4 > 0 for m >= 3 (real): shift m = 3 + y, all coefficients positive
ysym = sp.symbols("y")
shifted = sp.Poly(sp.expand((8 * ms ** 4 - 17 * ms ** 3 - 6 * ms ** 2 - 4 * ms + 4).subs(ms, 3 + ysym)), ysym)
check("A11 8m^4-17m^3-6m^2-4m+4 has only positive coefficients in y = m-3 (so it is > 0 for m >= 3); value at m = 2 is -36",
      all(c > 0 for c in shifted.all_coeffs()) and (8 * 16 - 17 * 8 - 6 * 4 - 8 + 4) == -36, "coefficients in y: %s" % shifted.all_coeffs())

# ------------------------------------------------------------------ A7b: sinh(x)/x increasing
xs = sp.symbols("x", positive=True)
num = sp.series(xs * sp.cosh(xs) - sp.sinh(xs), xs, 0, 12).removeO()
check("A7b x cosh x - sinh x = sum_j x^(2j+1) (1/(2j)! - 1/(2j+1)!) has nonnegative Taylor coefficients (sinh x/x increasing, tanh B <= B)",
      all(sp.simplify(num.coeff(xs, 2 * j + 1) - (sp.Rational(1, sp.factorial(2 * j)) - sp.Rational(1, sp.factorial(2 * j + 1)))) == 0 for j in range(0, 6))
      and all(num.coeff(xs, 2 * j + 1) >= 0 for j in range(0, 6)))

print("SYMBOLIC", "ALL OK" if bad == 0 else "FAILURES: %d" % bad)
sys.exit(0 if bad == 0 else 1)

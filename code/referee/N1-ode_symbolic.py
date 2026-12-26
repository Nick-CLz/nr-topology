#!/usr/bin/env python3
"""N1-ode, part 1: computer algebra for steps 1 and 7 of notes/NEGATIVE-SHIFTS-handoff.md.

Everything here is re-derived from the generating function (C + w + 1/w)^m; nothing is imported
from the provers' scripts.  Each block prints PASS/FAIL; the last line is a summary.

Notation: v = m^2 - nu, zeta = 4/C^2 - 1, z = C^2/4, dot = C d/dC = 2 z d/dz, b = dot g / g.
"""
import sympy as sp
from fractions import Fraction
from math import comb

ok_all = True


def report(name, cond):
    global ok_all
    ok_all = ok_all and bool(cond)
    print(("PASS  " if cond else "FAIL  ") + name)


C, w, m, nu, v, z, zeta = sp.symbols('C w m nu v z zeta')

# ---------------------------------------------------------------- a1: the ODE from the generating function
u = C + w + 1 / w
F = u ** m
lhs = (C ** 2 - 4) * sp.diff(F, C, 2) + (1 - 2 * m) * C * sp.diff(F, C) + m ** 2 * F
wd = lambda X: w * sp.diff(X, w)
res = sp.simplify((lhs - wd(wd(F))) / u ** (m - 2))
report("a1  (C^2-4)F_CC + (1-2m)C F_C + m^2 F = (w d/dw)^2 F for F = (C+w+1/w)^m, symbolic m", res == 0)

# power series recurrence a_{j+2} = a_j ((m-j)^2 - nu) / (4 (j+1)(j+2))
N = 14
for parity, name in ((0, "g_e"), (1, "g_o")):
    a = {parity: sp.Integer(1)}
    j = parity
    while j + 2 <= N + 4:
        a[j + 2] = sp.factor(a[j] * ((m - j) ** 2 - nu) / (4 * (j + 1) * (j + 2)))
        j += 2
    g = sum(a[j] * C ** j for j in a)
    r = sp.expand((C ** 2 - 4) * sp.diff(g, C, 2) + (1 - 2 * m) * C * sp.diff(g, C) + (m ** 2 - nu) * g)
    low = [sp.simplify(r.coeff(C, j)) for j in range(0, N + 1)]
    report("a1  recurrence for %s: ODE residual vanishes up to C^%d (symbolic m, nu)" % (name, N),
           all(c == 0 for c in low))


# ---------------------------------------------------------------- a2: g_k is a positive multiple of g_e / g_o
def gk_exact(mm, k):
    """coefficients of g_k(C) = [w^k](C + w + 1/w)^m as a dict degree -> int"""
    out = {}
    for j in range(0, mm + 1):
        r = mm - j - k
        if r >= 0 and r % 2 == 0:
            out[j] = comb(mm, j) * comb(mm - j, r // 2)
    return out


def series_exact(mm, nuq, parity, deg):
    a = {parity: Fraction(1)}
    j = parity
    while j + 2 <= deg:
        a[j + 2] = a[j] * (Fraction((mm - j) ** 2) - nuq) / (4 * (j + 1) * (j + 2))
        j += 2
    return a


good = True
cnt = 0
for mm in range(1, 41):
    for k in range(0, mm + 1):
        gk = gk_exact(mm, k)
        parity = (mm - k) % 2
        ser = series_exact(mm, Fraction(k * k), parity, mm + 6)
        lead = gk[parity]
        expect = comb(mm, (mm - k) // 2) if parity == 0 else mm * comb(mm - 1, (mm - 1 - k) // 2)
        good &= (lead == expect and lead > 0)
        for j in range(parity, mm + 7, 2):
            good &= (ser.get(j, 0) * lead == gk.get(j, 0))
        # brute-force check of gk_exact itself for small m by expanding the Laurent polynomial
        cnt += 1
report("a2  g_k = binom(m,(m-k)/2) g_e(.;k^2) or m binom(m-1,(m-1-k)/2) g_o(.;k^2), exact, m<=40 (%d pairs); "
       "series terminates at degree m-k" % cnt, good)

good = True
for mm in range(1, 9):
    P = sp.expand((C + w + 1 / w) ** mm * w ** mm)
    for k in range(0, mm + 1):
        ck = sp.Poly(P.coeff(w, mm + k), C)
        d = gk_exact(mm, k)
        mine = sp.Poly(sum(val * C ** j for j, val in d.items()), C)
        good &= (ck == mine)
report("a2  closed formula for the coefficients of g_k against a direct expansion, m<=8", good)

# ---------------------------------------------------------------- a3: Liouville form
phi = sp.symbols('phi')
psi = sp.Function('psi')
gphi = sp.sin(phi) ** m * psi(phi)
# d/dC = -(1/(2 sin phi)) d/dphi for C = 2 cos phi
dC = lambda X: -sp.diff(X, phi) / (2 * sp.sin(phi))
Cphi = 2 * sp.cos(phi)
ode = (Cphi ** 2 - 4) * dC(dC(gphi)) + (1 - 2 * m) * Cphi * dC(gphi) + (m ** 2 - nu) * gphi
# claim: ode = -sin^m (psi'' - (m(m+1)/sin^2 - nu) psi)
target = -sp.sin(phi) ** m * (sp.diff(psi(phi), phi, 2) - (m * (m + 1) / sp.sin(phi) ** 2 - nu) * psi(phi))
res = sp.simplify(sp.expand_trig(sp.simplify((ode - target) / sp.sin(phi) ** m)))
report("a3  C = 2cos(phi), g = sin^m(phi) psi  =>  psi'' = (m(m+1)/sin^2(phi) - nu) psi", res == 0)

# ---------------------------------------------------------------- a4: Wronskian (Abel)
W = (1 - C ** 2 / 4) ** (m - sp.Rational(1, 2))
res = sp.simplify(sp.diff(W, C) / W - (2 * m - 1) * C / (C ** 2 - 4))
report("a4  W = (1-C^2/4)^(m-1/2) solves W' = -(1-2m)C/(C^2-4) W, W(0) = 1", res == 0 and W.subs(C, 0) == 1)

# ---------------------------------------------------------------- b1: Riccati equation
g = sp.Function('g')
gC = sp.diff(g(C), C)
gCC_from_ode = ((2 * m - 1) * C * gC - v * g(C)) / (C ** 2 - 4)
b_expr = C * gC / g(C)
dotb = (C * sp.diff(b_expr, C)).subs(sp.Derivative(g(C), (C, 2)), gCC_from_ode)
zetaC = 4 / C ** 2 - 1
res = sp.simplify(zetaC * dotb - (v - zetaC * b_expr ** 2 - (2 * m - 1 - zetaC) * b_expr))
report("b1  Riccati (R): zeta*dot b = v - zeta b^2 - (2m-1-zeta) b", res == 0)

# ---------------------------------------------------------------- b2: derived equations
# Treat b, b1 = db/dv, b2 = d^2 b/dv^2 as independent symbols; dot acts through (R) and its v-derivatives.
b, b1, b2 = sp.symbols('b b1 b2')
dzeta = -2 * (zeta + 1)                      # dot zeta
dotb_ = (v - zeta * b ** 2 - (2 * m - 1 - zeta) * b) / zeta
dotb1_ = (1 - 2 * zeta * b * b1 - (2 * m - 1 - zeta) * b1) / zeta
dotb2_ = (-2 * zeta * b1 ** 2 - 2 * zeta * b * b2 - (2 * m - 1 - zeta) * b2) / zeta


def dot(X):
    return (sp.diff(X, b) * dotb_ + sp.diff(X, b1) * dotb1_ + sp.diff(X, b2) * dotb2_ + sp.diff(X, zeta) * dzeta)


def dv(X):
    """total derivative with respect to v at fixed C (b -> b1, b1 -> b2); only for expressions without b2"""
    assert not X.has(b2)
    return sp.diff(X, v) + sp.diff(X, b) * b1 + sp.diff(X, b1) * b2


# consistency of the rules: d/dv commutes with dot
report("b2  rule check: d/dv(dot b) = dot(db/dv)", sp.simplify(dv(dotb_) - dotb1_) == 0)
report("b2  rule check: d/dv(dot b1) = dot b2", sp.simplify(dv(dotb1_) - dotb2_) == 0)
res = sp.simplify(sp.diff(zetaC, C) * C - dzeta.subs(zeta, zetaC))
report("b2  dot zeta = -2(zeta+1)", res == 0)

eta = b1
eps = b / (v * eta) - 1
omega = b * sp.sqrt(zeta / v)
eps_v = dv(eps)
wfun = eps / v - eps_v
coef = (v / b) * (1 + 2 * eps) - zeta * b

report("b2  eta: zeta*dot eta = 1 - 2 zeta b eta - (2m-1-zeta) eta", sp.simplify(zeta * dot(eta) - (1 - 2 * zeta * b * eta - (2 * m - 1 - zeta) * eta)) == 0)
report("b2  eps: zeta*dot eps = (1+eps)(zeta b - v eps/b)", sp.simplify(zeta * dot(eps) - (1 + eps) * (zeta * b - v * eps / b)) == 0)
report("b2  omega: zeta*dot omega = omega (v/b - zeta b - 2m)", sp.simplify(zeta * dot(omega) - omega * (v / b - zeta * b - 2 * m)) == 0)
report("b2  eps_v: zeta*dot eps_v + coef eps_v = (omega^2 - eps^2)/b, coef = (v/b)(1+2eps) - zeta b",
       sp.simplify(zeta * dot(eps_v) + coef * eps_v - (omega ** 2 - eps ** 2) / b) == 0)
report("b2  w = eps/v - eps_v: zeta*dot w + coef w = 2 eps^2/b",
       sp.simplify(zeta * dot(wfun) + coef * wfun - 2 * eps ** 2 / b) == 0)

# sigma = v d/dv log b = v eta / b ;  d sigma/d nu = -d sigma/dv
sigma = v * eta / b
dsig_dnu = -dv(sigma)
report("d1  sigma = 1/(1+eps)", sp.simplify(sigma - 1 / (1 + eps)) == 0)
report("d1  d sigma/d nu = sigma^2 eps_v", sp.simplify(dsig_dnu - sigma ** 2 * eps_v) == 0)
report("d1  sigma(1-sigma)/v - d sigma/d nu = sigma^2 (eps/v - eps_v) = sigma^2 w",
       sp.simplify(sigma * (1 - sigma) / v - dsig_dnu - sigma ** 2 * wfun) == 0)

# ---------------------------------------------------------------- c: derivative at a touching point
c0 = (2 * m + 1) / 3
# B1
f1 = sp.sqrt(v / zeta) - b
val = sp.simplify((zeta * dot(f1)).subs(b, sp.sqrt(v / zeta)) - 2 * m * sp.sqrt(v / zeta))
report("c1  B1: at b = sqrt(v/zeta): zeta*dot(sqrt(v/zeta) - b) = 2m sqrt(v/zeta)", val == 0)
# B2
f2 = v / (zeta + c0) - b
val = sp.simplify((zeta * dot(f2)).subs(b, v / (zeta + c0)) - v * (zeta * v + sp.Rational(4, 3) * (m - 1) * c0) / (zeta + c0) ** 2)
report("c1  B2: at b = v/(zeta+c0): zeta*dot(v/(zeta+c0) - b) = v (zeta v + 4(m-1)c0/3)/(zeta+c0)^2", val == 0)
cc = sp.symbols('cc')
f2g = v / (zeta + cc) - b
val = sp.simplify((zeta * dot(f2g)).subs(b, v / (zeta + cc)) - v * (zeta * (v + 2 * m + 1 - 3 * cc) + (2 * m - 1 - cc) * cc) / (zeta + cc) ** 2)
report("c1  B2 with a general constant c: ... = v (zeta (v+2m+1-3c) + (2m-1-c)c)/(zeta+c)^2", val == 0)
# B3
h = v - zeta * b ** 2 - m * b
val = sp.simplify(zeta * dot(h) + (2 * zeta * b + m) * h - m * b * (2 * zeta * b + m - 1 - zeta))
report("c1  B3: zeta*dot h + (2 zeta b + m) h = m b (2 zeta b + m - 1 - zeta), h = v - zeta b^2 - m b", val == 0)
# at h = 0 and B2 (v > b(zeta+c0)):  zeta b + m > zeta + c0, hence 2 zeta b + m - 1 - zeta > zeta + (m-1)/3
val = sp.simplify(2 * (zeta + c0 - m) + m - 1 - zeta - (zeta + (m - 1) / 3))
report("c1  B3: 2(zeta + c0 - m) + m - 1 - zeta = zeta + (m-1)/3", val == 0)
# B4
f4 = omega - eps
E = sp.symbols('E')  # common value eps = omega
expr = zeta * dot(f4)
# eliminate b1 through eps = omega:  b1 = b/(v(1+omega))
expr_at = sp.simplify(expr.subs(b1, b / (v * (1 + omega))))
val = sp.simplify(expr_at - 2 * sp.sqrt(zeta / v) * h)
report("c1  B4: at eps = omega: zeta*dot(omega - eps) = 2 sqrt(zeta/v) (v - zeta b^2 - m b)", val == 0)
# (i)
val0 = sp.simplify((zeta * dot(eps)).subs(b1, b / v) - zeta * b)            # eps = 0  <=> b1 = b/v
val1 = sp.simplify((zeta * dot(eps)).subs(b1, b / (2 * v)) - 2 * (zeta * b ** 2 - v) / b)   # eps = 1
report("c2  (i): at eps = 0: zeta*dot eps = zeta b;  at eps = 1: zeta*dot eps = 2(zeta b^2 - v)/b", val0 == 0 and val1 == 0)
# (ii)
L = v / (4 * c0)
valL = sp.simplify((zeta * dot(eps)).subs(b1, b / (v * (1 + L))) - (1 + L) * (zeta * b ** 2 - v * L) / b)
report("c2  (ii): at eps = L = v/(4c0) = 3v/(8m+4): zeta*dot eps = (1+L)(zeta b^2 - v L)/b", valL == 0 and sp.simplify(L - 3 * v / (8 * m + 4)) == 0)
val = sp.simplify(v ** 2 / (4 * c0) - zeta * v ** 2 / (zeta + c0) ** 2 - v ** 2 * (zeta - c0) ** 2 / (4 * c0 * (zeta + c0) ** 2))
report("c2  (ii): v^2/(4c0) - zeta v^2/(zeta+c0)^2 = v^2 (zeta-c0)^2/(4 c0 (zeta+c0)^2) >= 0", val == 0)
# eta, b
report("c3  at b = 0: zeta*dot b = v;  at eta = 0: zeta*dot eta = 1",
       sp.simplify((zeta * dotb_).subs(b, 0) - v) == 0 and sp.simplify((zeta * dotb1_).subs(b1, 0) - 1) == 0)
# (iii): right-hand sides at a touching point
# eps_v and w are affine in b2 = d^2 b/dv^2; eliminate b2 through eps_v = 0 resp. w = 0
b2_at_epsv0 = sp.solve(sp.together(eps_v), b2)
b2_at_w0 = sp.solve(sp.together(wfun), b2)
ok_iii = (len(b2_at_epsv0) == 1 and len(b2_at_w0) == 1)
if ok_iii:
    va = sp.simplify((zeta * dot(eps_v)).subs(b2, b2_at_epsv0[0]) - (omega ** 2 - eps ** 2) / b)
    vb = sp.simplify((zeta * dot(wfun)).subs(b2, b2_at_w0[0]) - 2 * eps ** 2 / b)
    ok_iii = (va == 0 and vb == 0)
report("c2  (iii): at eps_v = 0: zeta*dot eps_v = (omega^2-eps^2)/b;  at w = 0: zeta*dot w = 2 eps^2/b", ok_iii)

# ---------------------------------------------------------------- c: expansions at C -> 0 (in z = C^2/4)
# b = sum beta_i z^i solves 2z(1-z) b_z = v z - (1-z) b^2 - (2m-1) z b + (1-z) b   [zeta = (1-z)/z, dot = 2z d/dz]
ORD = 6
betas = sp.symbols('beta1:%d' % (ORD + 1))
bser = sum(betas[i] * z ** (i + 1) for i in range(ORD))
eq = sp.expand(2 * z * (1 - z) * sp.diff(bser, z) - (v * z - (1 - z) * bser ** 2 - (2 * m - 1) * z * bser + (1 - z) * bser))
sol = {}
for i in range(1, ORD + 1):
    ci = eq.coeff(z, i).subs(sol)
    sol[betas[i - 1]] = sp.factor(sp.solve(ci, betas[i - 1])[0])
bser = sum(sol[betas[i]] * z ** (i + 1) for i in range(ORD))
# cross-check with the power series of g_e
gser = 1
a = sp.Integer(1)
for i in range(0, ORD + 1):
    a = a * (i ** 2 - m * i + v / 4) / ((i + 1) * (i + sp.Rational(1, 2)))
    gser += a * z ** (i + 1)
bfromg = sp.series(2 * z * sp.diff(gser, z) / gser, z, 0, ORD + 1).removeO()
report("c   series of b from (R) equals 2z g_z/g from the power series of g_e (to z^%d)" % ORD,
       sp.simplify(sp.expand(bfromg - bser)) == 0)
print("      b = " + " + ".join("(%s) z^%d" % (sp.factor(sol[betas[i]]), i + 1) for i in range(3)) + " + ...")


def ser(X, n=4):
    return sp.series(X, z, 0, n).removeO()


eta_s = sp.diff(bser, v)
eps_s = sp.expand(ser(sp.cancel(bser / (v * eta_s)) - 1, 5))
eps_v_s = sp.diff(eps_s, v)
w_s = sp.expand(eps_s / v - eps_v_s)
zz = (1 - z) / z
f2_s = sp.expand(ser(v * z / (1 - z + c0 * z) - bser, 5))
h_s = sp.expand(ser(v - zz * bser ** 2 - m * bser, 3))
om2_s = sp.expand(ser(bser ** 2 * zz / v, 4))        # omega^2
print("      eta   = %s" % sp.factor(eta_s.coeff(z, 1)), "z + (%s) z^2 + ..." % sp.factor(eta_s.coeff(z, 2)))
print("      eps   = (%s) z + (%s) z^2 + (%s) z^3 + ..." % tuple(sp.factor(eps_s.coeff(z, i)) for i in (1, 2, 3)))
print("      eps_v = (%s) z + (%s) z^2 + ..." % tuple(sp.factor(eps_v_s.coeff(z, i)) for i in (1, 2)))
print("      w     = (%s) z + (%s) z^2 + (%s) z^3 + ..." % tuple(sp.factor(w_s.coeff(z, i)) for i in (1, 2, 3)))
print("      v/(zeta+c0) - b = (%s) z + (%s) z^2 + (%s) z^3 + ..." % tuple(sp.factor(f2_s.coeff(z, i)) for i in (1, 2, 3)))
print("      h = v - zeta b^2 - m b = (%s) + (%s) z + ..." % tuple(sp.factor(h_s.coeff(z, i)) for i in (0, 1)))
print("      omega^2 = (%s) z + (%s) z^2 + ..." % tuple(sp.factor(om2_s.coeff(z, i)) for i in (1, 2)))

report("c   start: b ~ v z (>0), eta ~ z (>0)", sol[betas[0]] == v and eta_s.coeff(z, 1) == 1)
# B1 start: sqrt(v/zeta) - b > 0  <=>  v/zeta - b^2 > 0 (both sides positive);  v/zeta = v z/(1-z)
b1start = sp.expand(ser(v * z / (1 - z) - bser ** 2, 3))
report("c   start B1: v/zeta - b^2 = v z + O(z^2), i.e. sqrt(v/zeta) - b ~ sqrt(v z) > 0",
       b1start.coeff(z, 0) == 0 and sp.simplify(b1start.coeff(z, 1) - v) == 0)
report("c   start B2: v/(zeta+c0) - b = (v^2/3) z^2 + O(z^3): z-coefficient 0, z^2-coefficient v^2/3 > 0",
       f2_s.coeff(z, 1) == 0 and sp.simplify(f2_s.coeff(z, 2) - v ** 2 / 3) == 0)
report("c   start B3: h -> v > 0", h_s.coeff(z, 0) == v)
report("c   start (i): eps = (v/3) z + O(z^2) > 0, and eps -> 0 < 1, eps -> 0 < 3v/(8m+4)", sp.simplify(eps_s.coeff(z, 1) - v / 3) == 0)
report("c   start B4: omega^2 = v z + ..., eps^2 = O(z^2): omega - eps ~ sqrt(v z) > 0", om2_s.coeff(z, 1) == v)
report("c   start (iii) lower: eps_v = z/3 + O(z^2) > 0", eps_v_s.coeff(z, 1) == sp.Rational(1, 3))
w1 = sp.simplify(w_s.coeff(z, 1))
w2 = sp.factor(w_s.coeff(z, 2))
print("      (iii) upper: z-coefficient of w = %s ; z^2-coefficient of w = %s" % (w1, w2))
report("c   start (iii) upper: the z-coefficient of w vanishes identically, the z^2-coefficient is (2/45) v > 0",
       w1 == 0 and sp.simplify(w2 - sp.Rational(2, 45) * v) == 0)

# ---------------------------------------------------------------- e: expansion at C -> 2 (zeta -> 0), level v/(2m-1)
lev = v / (2 * m - 1)
val = sp.simplify((zeta * dotb_).subs(b, lev) - zeta * lev * (1 - lev))
report("e   at b = v/(2m-1): zeta*dot b = zeta b (1-b)  (sign of 1 - v/(2m-1))", val == 0)
val = sp.simplify((zeta * dotb_).subs({b: 1, v: 2 * m - 1}))
report("e   v = 2m-1: b == 1 solves (R)", val == 0)
# regular part of the expansion at zeta = 0: b = B0 + B1 zeta + ...  (valid as an asymptotic expansion up to
# order < m - 1/2, the singular solution contributes zeta^(m-1/2))
B0, B1, B2s = sp.symbols('B0 B1 B2s')
bz = B0 + B1 * zeta + B2s * zeta ** 2
# dot b = b_zeta * dot zeta
eqz = sp.expand(zeta * sp.diff(bz, zeta) * dzeta - (v - zeta * bz ** 2 - (2 * m - 1 - zeta) * bz))
s0 = sp.solve(eqz.coeff(zeta, 0), B0)[0]
s1 = sp.solve(eqz.coeff(zeta, 1).subs(B0, s0), B1)[0]
report("e   regular expansion at C = 2: b = v/(2m-1) + B1 zeta + ..., B1 = b0(1-b0)/(2m-3), b0 = v/(2m-1)",
       sp.simplify(s0 - lev) == 0 and sp.simplify(s1 - lev * (1 - lev) / (2 * m - 3)) == 0)
eps2 = sp.series(((s0 + s1 * zeta) / (v * sp.diff(s0 + s1 * zeta, v)) - 1), zeta, 0, 2).removeO()
print("      eps near C = 2 (m >= 2):  eps = (%s) zeta + ..." % sp.factor(eps2.coeff(zeta, 1)))

# ---------------------------------------------------------------- d2: algebra of the consequences
s, s0_, t, x = sp.symbols('sigma sigma0 t x')
# eps(0) <= eps/t  (eps/v nonincreasing in v, v = m^2 t at x, v = m^2 at x = 0)  <=>  sigma0 >= t sigma/(1 - x^2 sigma)
e_ = 1 / s - 1
lower_s0 = sp.simplify(1 / (1 + e_ / t))
report("d2  1/(1 + eps/t) = t sigma/(t sigma + 1 - sigma) = t sigma/(1 - x^2 sigma) for t = 1 - x^2",
       sp.simplify(lower_s0 - t * s / (t * s + 1 - s)) == 0 and sp.simplify((t * s + 1 - s - (1 - x ** 2 * s)).subs(t, 1 - x ** 2)) == 0)
mu_at_bound = (s - t * (t * s / (1 - x ** 2 * s))) / x ** 2
val = sp.simplify((mu_at_bound - s * (1 + t - s) / (1 - x ** 2 * s)).subs(t, 1 - x ** 2))
report("d2  [sigma - t*sigma0]/x^2 at sigma0 = t sigma/(1 - x^2 sigma) equals sigma(1+t-sigma)/(1 - x^2 sigma)", val == 0)

print()
print("SUMMARY N1-ode_symbolic:", "ALL PASS" if ok_all else "SOME FAIL")

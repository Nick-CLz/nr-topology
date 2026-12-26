"""N5-falsify_h_step7_symbolic.py -- computer algebra for the first-zero (barrier) arguments of step 7.

usage: python3 N5-falsify_h_step7_symbolic.py

Notation of the handoff: z = C^2/4, zeta = 4/C^2 - 1 = 1/z - 1, dot = C d/dC = 2z d/dz, v = m^2 - nu,
b = b_e = dot g_e / g_e, eta = db/dv, sigma = v eta/b, eps = 1/sigma - 1, c0 = (2m+1)/3.

Part A (identities, b and its derivatives treated as free symbols; only the Riccati equation (R) is used):
  (R)   zeta*dot b = v - zeta b^2 - (2m-1-zeta) b                       [checked on the series in part B]
  A1    zeta*dot eps = (1+eps)(zeta b - v eps/b)
  A2    B1: at b = sqrt(v/zeta):       zeta*dot( sqrt(v/zeta) - b ) = 2m sqrt(v/zeta)
  A3    B2: at b = v/(zeta+c0):        zeta*dot( v/(zeta+c0) - b ) = v [zeta v + c0 (4m-4)/3]/(zeta+c0)^2
  A4    B3: at h := v - zeta b^2 - m b = 0:   zeta*dot h = m b (2 zeta b - zeta + m - 1),
            and h = 0 together with B2 gives zeta b > zeta - (m-1)/3, so the bracket is > zeta + (m-1)/3
  A5    B4: at eps = omega := b sqrt(zeta/v):  zeta*dot(omega - eps) = 2 sqrt(zeta/v) (v - zeta b^2 - m b)
  A6    (iii): eps_v = d eps/dv satisfies  zeta*dot eps_v + coef eps_v = (omega^2 - eps^2)/b,
               w = eps/v - eps_v satisfies zeta*dot w + coef w = 2 eps^2/b,   coef = (v/b)(1+2 eps) - zeta b
Part B (expansions at C -> 0 from the power series of g_e, symbolic in m and v):
  the leading terms of b, eps, eps_v, w and of the barrier functions, to see that each strict inequality holds for
  small C.  The first order terms of w cancel, so its z^2 coefficient is needed.
Part C (step 1): the Liouville form psi'' = (m(m+1)/sin^2 - nu) psi for g = sin(phi)^m psi, C = 2 cos(phi).
"""
import sympy as sp

m, v, z = sp.symbols('m v z', positive=True)
ok = True


def report(name, expr):
    global ok
    e = sp.simplify(expr)
    good = (e == 0)
    ok = ok and good
    print(("PASS " if good else "FAIL ") + name + ("" if good else "   residual: %s" % e))


# ---------------------------------------------------------------- part A
zeta = sp.symbols('zeta', positive=True)
b, eta, eta_v = sp.symbols('b eta eta_v', positive=True)      # b, db/dv, d^2 b/dv^2 at a point
c0 = (2 * m + 1) / 3
dzeta = -2 * (zeta + 1)                                      # dot zeta
db = (v - zeta * b**2 - (2 * m - 1 - zeta) * b) / zeta       # dot b from (R)
# (R) differentiated in v:  zeta dot eta = 1 - 2 zeta b eta - (2m-1-zeta) eta
deta = (1 - 2 * zeta * b * eta - (2 * m - 1 - zeta) * eta) / zeta
# and once more: zeta dot eta_v = -2 zeta eta^2 - 2 zeta b eta_v - (2m-1-zeta) eta_v
deta_v = (-2 * zeta * eta**2 - 2 * zeta * b * eta_v - (2 * m - 1 - zeta) * eta_v) / zeta

eps = b / (v * eta) - 1
deps = sp.diff(eps, b) * db + sp.diff(eps, eta) * deta
report("A1  zeta*dot eps = (1+eps)(zeta b - v eps/b)", zeta * deps - (1 + eps) * (zeta * b - v * eps / b))

f1 = sp.sqrt(v / zeta) - b
df1 = sp.diff(f1, zeta) * dzeta - db
report("A2  B1 at equality: zeta*dot f = 2m sqrt(v/zeta)", (zeta * df1).subs(b, sp.sqrt(v / zeta)) - 2 * m * sp.sqrt(v / zeta))

f2 = v / (zeta + c0) - b
df2 = sp.diff(f2, zeta) * dzeta - db
report("A3  B2 at equality: zeta*dot f = v [zeta v + c0 (4m-4)/3]/(zeta+c0)^2",
       (zeta * df2).subs(b, v / (zeta + c0)) - v * (zeta * v + c0 * (4 * m - 4) / 3) / (zeta + c0)**2)

h = v - zeta * b**2 - m * b
dh = sp.diff(h, zeta) * dzeta + sp.diff(h, b) * db
# on h = 0 replace v by zeta b^2 + m b
report("A4a B3 at h = 0: zeta*dot h = m b (2 zeta b - zeta + m - 1)",
       (zeta * dh).subs(v, zeta * b**2 + m * b) - m * b * (2 * zeta * b - zeta + m - 1))
# h = 0 and b (zeta + c0) < v  <=>  b (zeta + c0) < zeta b^2 + m b  <=>  zeta b > zeta + c0 - m = zeta - (m-1)/3
report("A4b c0 - m = -(m-1)/3", c0 - m + (m - 1) / 3)

om = b * sp.sqrt(zeta / v)
dom = sp.diff(om, zeta) * dzeta + sp.diff(om, b) * db
expr = zeta * (dom - deps)
# at eps = omega:  b/(v eta) - 1 = omega  <=>  eta = b/(v (1 + omega))
expr_at = expr.subs(eta, b / (v * (1 + om)))
report("A5  B4 at eps = omega: zeta*dot(omega - eps) = 2 sqrt(zeta/v) (v - zeta b^2 - m b)",
       expr_at - 2 * sp.sqrt(zeta / v) * (v - zeta * b**2 - m * b))

# eps_v: eps = b/(v eta) - 1 with b = b(v), eta = b_v, eta_v = b_vv
eps_v = eta / (v * eta) - b / (v**2 * eta) - b * eta_v / (v * eta**2)
deps_v = sp.diff(eps_v, b) * db + sp.diff(eps_v, eta) * deta + sp.diff(eps_v, eta_v) * deta_v
coef = (v / b) * (1 + 2 * eps) - zeta * b
report("A6a zeta*dot eps_v + coef eps_v = (omega^2 - eps^2)/b", zeta * deps_v + coef * eps_v - (om**2 - eps**2) / b)
w = eps / v - eps_v
dw = deps / v - deps_v
report("A6b zeta*dot w + coef w = 2 eps^2/b", zeta * dw + coef * w - 2 * eps**2 / b)

# ---------------------------------------------------------------- part B
N = 5                                              # orders z^0 .. z^N of g_e
nu = m**2 - v
terms = [sp.Integer(1)]
for s in range(1, N + 1):
    terms.append(sp.expand(terms[-1] * ((m - 2 * (s - 1))**2 - nu)) )
ge = sum(sp.expand(terms[s]) * z**s / sp.factorial(2 * s) for s in range(N + 1))
dge = 2 * z * sp.diff(ge, z)                       # dot g_e
bser = sp.series(dge / ge, z, 0, N).removeO()
bser = sp.expand(bser)
zt = 1 / z - 1
# (R) on the series, up to the order that the truncation allows
R = sp.series(zt * 2 * z * sp.diff(bser, z) - (v - zt * bser**2 - (2 * m - 1 - zt) * bser), z, 0, N - 1).removeO()
report("B0  the series of b satisfies (R) up to O(z^%d)" % (N - 1), sp.expand(R))


def coeffs(expr, order):
    s = sp.series(expr, z, 0, order).removeO()
    s = sp.expand(s)
    return [sp.factor(s.coeff(z, i)) for i in range(order)]


cb = coeffs(bser, 4)
print("b       = (%s) z + (%s) z^2 + (%s) z^3 + ..." % (cb[1], cb[2], cb[3]))
eta_ser = sp.diff(bser, v)
eps_ser = sp.series(bser / (v * eta_ser) - 1, z, 0, 4).removeO()
ce = coeffs(eps_ser, 4)
print("eps     = (%s) z + (%s) z^2 + (%s) z^3 + ..." % (ce[1], ce[2], ce[3]))
epsv_ser = sp.diff(sp.expand(eps_ser), v)
cev = coeffs(epsv_ser, 3)
print("eps_v   = (%s) z + (%s) z^2 + ..." % (cev[1], cev[2]))
w_ser = sp.expand(sp.expand(eps_ser) / v - epsv_ser)
cw = coeffs(w_ser, 4)
print("w = eps/v - eps_v = (%s) z + (%s) z^2 + (%s) z^3 + ..." % (cw[1], cw[2], cw[3]))
report("B1  the z^1 coefficient of w vanishes", cw[1])
print("     z^2 coefficient of w: %s" % cw[2])
# barrier functions near 0
B2ser = coeffs(1 - bser * (zt + c0) / v, 3)
print("B2: 1 - b (zeta + c0)/v = (%s) + (%s) z + (%s) z^2 + ..." % (B2ser[0], B2ser[1], B2ser[2]))
B3ser = coeffs((v - zt * bser**2 - m * bser) / v, 2)
print("B3: (v - zeta b^2 - m b)/v = (%s) + (%s) z + ..." % (B3ser[0], B3ser[1]))
# B1 and B4: b/sqrt(v/zeta) = b sqrt(zeta/v) = omega ~ sqrt(v z); eps/omega ~ sqrt(v z)/3
om2 = coeffs(bser**2 * zt / v, 3)
print("omega^2 = zeta b^2/v = (%s) z + (%s) z^2 + ...   (B1: omega < 1;  B4: eps^2 = (%s) z^2 + ... < omega^2)"
      % (om2[1], om2[2], sp.factor(ce[1]**2)))
# d = b_o - b_e: first order term
go_a3 = ((m - 1)**2 - nu) / 24                      # g_o = C (1 + a3 C^2 + ...), a3 C^2 = 4 a3 z
bo1 = sp.expand(8 * go_a3)                         # b_o = 1 + 8 a3 z + ...
d1 = sp.factor(sp.expand(bo1 - cb[1]).subs(v, m**2 - sp.Symbol('nu')))
print("d = b_o - b_e = 1 + (%s) z + ...   [expected -(2 m^2 + 2 m - 1 - 2 nu)/3]" % d1)
report("B2  first order term of d", sp.expand(bo1 - cb[1] + (2 * m**2 + 2 * m - 1 - 2 * nu) / 3))

# sign of the z^2 coefficient of w for 0 < v <= m^2, m >= 1: print it as a polynomial in v
p = sp.Poly(sp.expand(cw[2] * 45), v)
print("     45 * (z^2 coefficient of w) as a polynomial in v: %s" % p.as_expr())
# ---------------------------------------------------------------- part C: the Liouville form quoted in step 1
# With C = 2 cos(phi) (C in (0,2) <-> phi in (0, pi/2)) and g = sin(phi)^m psi(phi) the equation
# (C^2-4) g'' + (1-2m) C g' + (m^2-nu) g = 0 becomes psi'' = (m(m+1)/sin(phi)^2 - nu) psi.
phi = sp.symbols('phi', positive=True)
nuC = sp.Symbol('nu')
psi = sp.Function('psi')
Cphi = 2 * sp.cos(phi)
gphi = sp.sin(phi)**m * psi(phi)
dg = sp.diff(gphi, phi) / sp.diff(Cphi, phi)                 # dg/dC
d2g = sp.diff(dg, phi) / sp.diff(Cphi, phi)                  # d^2 g/dC^2
lhs = (Cphi**2 - 4) * d2g + (1 - 2 * m) * Cphi * dg + (m**2 - nuC) * gphi
target = -sp.sin(phi)**m * (sp.diff(psi(phi), phi, 2) - (m * (m + 1) / sp.sin(phi)**2 - nuC) * psi(phi))
report("C1  Liouville form: ODE = -sin^m (psi'' - (m(m+1)/sin^2 - nu) psi)", sp.simplify(sp.expand((lhs - target) / sp.sin(phi)**m)))
print("ALL PASS" if ok else "SOME FAILED")

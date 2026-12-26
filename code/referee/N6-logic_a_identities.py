# N6-logic, script a: EXACT (sympy) re-derivation of every identity on which the chain of
# notes/NEGATIVE-SHIFTS-handoff.md rests.  Independent of the provers' scripts: the differential
# identities of step 7 are derived here from the three equations for b, eta = db/dv, theta = d eta/dv
# (not by formal differentiation of the eps-equation), and the expansions from the power series.
# Run time: about 20 s.  Every check prints OK or FAIL; the last line counts the failures.
import sympy as sp

fails = 0
def check(name, expr):
    global fails
    ok = sp.simplify(expr) == 0
    if not ok:
        ok = sp.simplify(sp.expand(sp.together(expr))) == 0
    if not ok:
        fails += 1
    print(('OK   ' if ok else 'FAIL ') + name)

z, v, m = sp.symbols('z v m', positive=True)
zeta = (1 - z) / z                      # zeta = 4/C^2 - 1, z = C^2/4
dot = lambda f: 2 * z * sp.diff(f, z)   # dot = C d/dC = 2 z d/dz

# ---------------------------------------------------------------- step 1
print('--- step 1: equation, power series, Liouville form, Wronskian, Riccati')
C, w, nu = sp.symbols('C w nu')
for mm in range(2, 9):
    for k in range(0, mm + 1):
        g = sum(sp.factorial(mm) / (sp.factorial(l) * sp.factorial(l + k) * sp.factorial(mm - 2 * l - k)) * C ** (mm - 2 * l - k)
                for l in range(0, (mm - k) // 2 + 1))
        res = sp.expand((C ** 2 - 4) * sp.diff(g, C, 2) + (1 - 2 * mm) * C * sp.diff(g, C) + (mm ** 2 - k ** 2) * g)
        assert res == 0, (mm, k)
        # coefficient of w^k in (C + w + 1/w)^m
        full = sp.expand((C + w + 1 / w) ** mm)
        assert sp.expand(full.coeff(w, k) - g) == 0
        # proportional to the even / odd power series with nu = k^2
        if (mm - k) % 2 == 0:
            ser = sum(sp.prod([(mm - 2 * i) ** 2 - k ** 2 for i in range(s)]) * (C ** 2 / 4) ** s / sp.factorial(2 * s) for s in range(0, mm + 2))
            assert sp.expand(g - g.subs(C, 0) * ser) == 0 and g.subs(C, 0) > 0
        else:
            ser = C * sum(sp.prod([(mm - 1 - 2 * i) ** 2 - k ** 2 for i in range(s)]) * (C ** 2 / 4) ** s / sp.factorial(2 * s + 1) for s in range(0, mm + 2))
            assert sp.expand(g - sp.diff(g, C).subs(C, 0) * ser) == 0 and sp.diff(g, C).subs(C, 0) > 0
        assert sp.Rational(2) * sp.diff(g, C).subs(C, 2) / g.subs(C, 2) == sp.Rational(mm ** 2 - k ** 2, 2 * mm - 1)
        assert g.subs(C, 2) == sp.binomial(2 * mm, mm + k)
print('OK   g_k solves the equation with nu = k^2, is the coefficient of w^k, is a positive multiple of the even/odd series,')
print('     g_k(2) = binom(2m, m+k), beta_k(2) = (m^2-k^2)/(2m-1)      (m = 2..8, all k)')

# recurrence of the power series: coefficient of C^j
j, qj, qj2 = sp.symbols('j q_j q_j2')
check('recurrence: j(j-1) + (1-2m) j + m^2 = (m-j)^2', j * (j - 1) + (1 - 2 * m) * j + m ** 2 - (m - j) ** 2)

# Liouville form: g(C) = sin^m(phi) psi(phi), C = 2 cos(phi)
phi = sp.symbols('phi', positive=True)
for mm in (2, 3, 5):
    psi = sp.Function('psi')(phi)
    gphi = sp.sin(phi) ** mm * psi
    dC = lambda f: sp.diff(f, phi) / (-2 * sp.sin(phi))
    ode = (4 * sp.cos(phi) ** 2 - 4) * dC(dC(gphi)) + (1 - 2 * mm) * 2 * sp.cos(phi) * dC(gphi) + (mm ** 2 - nu) * gphi
    target = -sp.sin(phi) ** mm * (sp.diff(psi, phi, 2) - (mm * (mm + 1) / sp.sin(phi) ** 2 - nu) * psi)
    check('Liouville form psi\'\' = (m(m+1)/sin^2 - nu) psi   (m = %d)' % mm, sp.trigsimp(sp.expand(ode - target)))

# Wronskian (Abel): W' = (2m-1) C/(C^2-4) W, W(0) = 1
Cp = sp.symbols('C', positive=True)
Wr = (1 - Cp ** 2 / 4) ** (m - sp.Rational(1, 2))
check('Wronskian (1-C^2/4)^(m-1/2) solves (C^2-4) W\' = (2m-1) C W', (Cp ** 2 - 4) * sp.diff(Wr, Cp) - (2 * m - 1) * Cp * Wr)

# Riccati: b = C g'/g
gf = sp.Function('g')(Cp)
g2 = (-(1 - 2 * m) * Cp * sp.diff(gf, Cp) - v * gf) / (Cp ** 2 - 4)          # g'' from the equation
bb = Cp * sp.diff(gf, Cp) / gf
dotb = (Cp * sp.diff(bb, Cp)).subs(sp.Derivative(gf, (Cp, 2)), g2)
zetaC = 4 / Cp ** 2 - 1
check('Riccati (R): zeta dot b = v - zeta b^2 - (2m-1-zeta) b', zetaC * dotb - (v - zetaC * bb ** 2 - (2 * m - 1 - zetaC) * bb))
check('dot zeta = -2(zeta+1)', dot(zeta) + 2 * (zeta + 1))

# ---------------------------------------------------------------- step 3 (a): d = b_o - b_e
print('--- step 3(a): the difference d = b_o - b_e')
b, bo = sp.symbols('b b_o', positive=True)
R = lambda B: v - zeta * B ** 2 - (2 * m - 1 - zeta) * B          # zeta * dot B for a solution of (R)
check('zeta dot d = -(zeta(b_o+b_e) + 2m-1-zeta) d', R(bo) - R(b) + (zeta * (bo + b) + 2 * m - 1 - zeta) * (bo - b))
check('at d = 1: zeta dot d = -(2 zeta b_e + 2m-1)', (R(bo) - R(b)).subs(bo, b + 1) + (2 * zeta * b + 2 * m - 1))

# ---------------------------------------------------------------- step 7
print('--- step 7: barriers and the equations for eps = 1/sigma - 1')
eta, th = sp.symbols('eta theta_', positive=True)       # eta = db/dv, theta_ = d eta/dv
A_ = 2 * zeta * b + 2 * m - 1 - zeta
zb = R(b)                                               # zeta dot b
zeta_eta = 1 - A_ * eta                                 # d/dv of (R)
zeta_th = -2 * zeta * eta ** 2 - A_ * th                # d^2/dv^2 of (R)
# confirm the last two by differentiating (R) formally in v
bv = sp.Function('bF')(v)
Rv = v - zeta * bv ** 2 - (2 * m - 1 - zeta) * bv
d1 = sp.diff(Rv, v).subs(sp.Derivative(bv, v), eta).subs(bv, b)
check('d/dv (R):   zeta dot eta = 1 - (2 zeta b + 2m-1-zeta) eta', d1 - zeta_eta)
d2 = sp.diff(Rv, v, 2).subs(sp.Derivative(bv, (v, 2)), th).subs(sp.Derivative(bv, v), eta).subs(bv, b)
check('d2/dv2 (R): zeta dot theta = -2 zeta eta^2 - (2 zeta b + 2m-1-zeta) theta', d2 - zeta_th)

def zdot(expr):
    """zeta * dot(expr) for an expression in z, v, b, eta, theta_ along a solution of (R)."""
    return sp.diff(expr, z) * 2 * z * zeta + sp.diff(expr, b) * zb + sp.diff(expr, eta) * zeta_eta + sp.diff(expr, th) * zeta_th

sigma = v * eta / b
eps = 1 / sigma - 1
check('zeta dot sigma = (v/b)(1-sigma) - zeta b sigma', zdot(sigma) - ((v / b) * (1 - sigma) - zeta * b * sigma))
check('zeta dot eps = (1+eps)(zeta b - v eps/b)', zdot(eps) - (1 + eps) * (zeta * b - v * eps / b))
check('  at sigma = 1/2:  zeta dot sigma = (v - zeta b^2)/(2b)   [> 0 by B1]', (zdot(sigma) - (v - zeta * b ** 2) / (2 * b)).subs(eta, b / (2 * v)))
check('  at sigma = 1:    zeta dot sigma = -zeta b               [< 0]', (zdot(sigma) + zeta * b).subs(eta, b / v))
om = b * sp.sqrt(zeta / v)
check('zeta dot omega = sqrt(zeta v)(1-omega^2) - 2 m omega', zdot(om) - (sp.sqrt(zeta * v) * (1 - om ** 2) - 2 * m * om))
# B1
U1 = sp.sqrt(v / zeta)
check('B1: at b = sqrt(v/zeta): zeta dot(sqrt(v/zeta) - b) = 2m sqrt(v/zeta)', zeta * dot(U1) - R(U1) - 2 * m * U1)
# B2
c0 = (2 * m + 1) / sp.Integer(3)
U2 = v / (zeta + c0)
check('B2: at b = v/(zeta+c0): (zeta+c0)^2/v * zeta dot(U - b) = zeta v + c0 (4m-4)/3', (zeta * dot(U2) - R(U2)) * (zeta + c0) ** 2 / v - (zeta * v + c0 * (4 * m - 4) / 3))
check('B2: v^2 zeta/(zeta+c0)^2 <= v^2/(4 c0): (zeta+c0)^2 - 4 zeta c0 = (zeta-c0)^2', (zeta + c0) ** 2 - 4 * zeta * c0 - (zeta - c0) ** 2)
check('B2: v^2/(4 c0) = 3 v^2/(8m+4)', v ** 2 / (4 * c0) - 3 * v ** 2 / (8 * m + 4))
# B3
G3 = v - zeta * b ** 2 - m * b
check('B3: on {G = 0}: zeta dot G = m b (2 zeta b + m - 1 - zeta)', (zdot(G3)).subs(v, b * (zeta * b + m)) - m * b * (2 * zeta * b + m - 1 - zeta))
check('B3: zeta + 2 c0 - m - 1 = zeta + (m-1)/3', zeta + 2 * c0 - m - 1 - (zeta + (m - 1) / sp.Integer(3)))
# B4: f = omega - eps at eps = omega
f4 = zdot(om) - zdot(eps)
eta_at = sp.solve(sp.Eq(eps, om), eta)[0]
check('B4: at eps = omega: zeta dot(omega - eps) = 2 sqrt(zeta/v)(v - zeta b^2 - m b)', f4.subs(eta, eta_at) - 2 * sp.sqrt(zeta / v) * (v - zeta * b ** 2 - m * b))
# (ii)
Gam = sp.symbols('Gamma', positive=True)
eta_G = sp.solve(sp.Eq(eps, Gam), eta)[0]
check('(ii): at eps = Gamma: zeta dot eps = (1+Gamma)(zeta b^2 - v Gamma)/b', zdot(eps).subs(eta, eta_G) - (1 + Gam) * (zeta * b ** 2 - v * Gam) / b)
# (iii): eps_v = d eps/dv with db/dv = eta, d eta/dv = theta_
epsv = sp.diff(eps, v) + sp.diff(eps, b) * eta + sp.diff(eps, eta) * th
coef = (v / b) * (1 + 2 * eps) - zeta * b
check('(iii): zeta dot eps_v + coef eps_v = (omega^2 - eps^2)/b,  coef = (v/b)(1+2eps) - zeta b', zdot(epsv) + coef * epsv - (om ** 2 - eps ** 2) / b)
wv = eps / v - epsv
check('(iii): w = eps/v - eps_v:  zeta dot w + coef w = 2 eps^2/b', zdot(wv) + coef * wv - 2 * eps ** 2 / b)
dsig_dnu = -(sp.diff(sigma, v) + sp.diff(sigma, b) * eta + sp.diff(sigma, eta) * th)
check('(iii): d sigma/d nu = sigma^2 eps_v', dsig_dnu - sigma ** 2 * epsv)
check('(iii): sigma(1-sigma)/v - d sigma/d nu = sigma^2 w', sigma * (1 - sigma) / v - dsig_dnu - sigma ** 2 * wv)

# ---------------------------------------------------------------- expansions at z -> 0
print('--- expansions at C -> 0 (from the power series; N terms)')
N = 7
def series_even():
    tot, term = sp.Integer(1), sp.Integer(1)
    for s in range(1, N):
        term = term * ((m - 2 * (s - 1)) ** 2 - (m ** 2 - v))
        tot += term * z ** s / sp.factorial(2 * s)
    return tot
def series_odd_over_C():
    tot, term = sp.Integer(1), sp.Integer(1)
    for s in range(1, N):
        term = term * ((m - 1 - 2 * (s - 1)) ** 2 - (m ** 2 - v))
        tot += term * z ** s / sp.factorial(2 * s + 1)
    return tot
ser = lambda f, n: sp.series(f, z, 0, n).removeO()
Ge, Go = series_even(), series_odd_over_C()
b_s = sp.expand(ser(2 * z * sp.diff(sp.log(Ge), z), 5))
bo_s = sp.expand(ser(1 + 2 * z * sp.diff(sp.log(Go), z), 4))
check('b_e = v z - v(v+2m-2)/3 z^2 + ...', b_s.coeff(z, 1) - v) ; check('     (second coefficient)', b_s.coeff(z, 2) + v * (v + 2 * m - 2) / 3)
check('1 - (b_o - b_e) = (2v+2m-1)/3 z + ...', (1 - (bo_s - b_s)).coeff(z, 0)); check('     (first coefficient)', (1 - (bo_s - b_s)).coeff(z, 1) - (2 * v + 2 * m - 1) / 3)
eta_s = sp.diff(b_s, v)
sig_s = sp.expand(ser(v * eta_s / b_s, 4))
eps_s = sp.expand(ser(b_s / (v * eta_s) - 1, 4))
check('eps = v z/3 + ...', eps_s.coeff(z, 1) - v / 3)
epsv_s = sp.diff(eps_s, v)
check('eps_v = z/3 + ...  (positive near 0)', epsv_s.coeff(z, 1) - sp.Rational(1, 3))
w_s = sp.expand(eps_s / v - epsv_s)
check('eps/v - eps_v: coefficient of z vanishes', w_s.coeff(z, 1)); check('eps/v - eps_v = (2v/45) z^2 + ...', w_s.coeff(z, 2) - 2 * v / 45)
B2_s = sp.expand(ser(v * z / (1 - (1 - c0) * z) - b_s, 4))
check('v/(zeta+c0) - b: coefficient of z vanishes', B2_s.coeff(z, 1)); check('v/(zeta+c0) - b = (v^2/3) z^2 + ...', B2_s.coeff(z, 2) - v ** 2 / 3)
om2_s = sp.expand(ser((1 - z) / z * b_s ** 2 / v, 3))
check('omega^2 = v z + ... (so omega ~ sqrt(v z) > eps ~ v z/3 near 0)', om2_s.coeff(z, 1) - v)
print('     sigma = 1 - v z/3 + ...:', sp.factor(sig_s.coeff(z, 0)), ',', sp.factor(sig_s.coeff(z, 1)))

# ---------------------------------------------------------------- step 6
print('--- step 6: the formula for G\'')
x, a, s0 = sp.symbols('x a sigma0', positive=True)
t = 1 - x ** 2
Af = sp.Function('A')(x)
sf = sp.Function('sigma')(x)
D = (1 - a * x) / t
U = 2 * a * x - 1 + 2 * x ** 2 * D * sf
mu = s0 + (sf - s0) / x ** 2
om_ = (1 - a * x) * Af
Gfun = -sp.diff(om_, x) - 2 * s0 * x * om_
Gp = sp.diff(Gfun, x)
rule1 = {sp.Derivative(Af, x): -2 * x * sf * Af / t}
A2 = sp.diff(-2 * x * sf * Af / t, x).subs(rule1)
Gp = Gp.subs(sp.Derivative(Af, (x, 2)), A2).subs(rule1)
target = -(2 * x * Af / t) * (a * sf + x * mu * U - 2 * x * D * (sf + t * sp.diff(sf, x) / (2 * x)))
check('G\' = -(2xA/t)[a sigma + x mu U - 2xD(sigma + t sigma\'/(2x))], lambda = 2 sigma0 arbitrary constant', Gp - target)
check('(x omega)\' = -A U', (sp.diff(x * om_, x)).subs(rule1) + Af * U)
# consequence of (iii): upper bound for mu_j
sg = sp.symbols('s', positive=True)
check('sigma/x^2 - t [t sigma/(1-x^2 sigma)]/x^2 = sigma(1+t-sigma)/(1-x^2 sigma)', sg / x ** 2 - t * (t * sg / (1 - x ** 2 * sg)) / x ** 2 - sg * (1 + t - sg) / (1 - x ** 2 * sg))
check('sigma/x^2 - t sigma/x^2 = sigma (lower end, sigma(0) = sigma)', sg / x ** 2 - t * sg / x ** 2 - sg)
check('1/sigma(0) <= 1 + (1-sigma)/(t sigma)  <=>  sigma(0) >= t sigma/(1 - x^2 sigma)', 1 + (1 - sg) / (t * sg) - (1 - x ** 2 * sg) / (t * sg))

# ---------------------------------------------------------------- step 8
print('--- step 8: the elementary inequality')
dl = sp.symbols('delta', positive=True)
Dx = (1 - a * x) / (1 - x ** 2)
check('case U<0: a - (3/2) x (1 - 2ax - 2x^2 D) - 3xD = a - (9/2) x + 6 a x^2', a - sp.Rational(3, 2) * x * (1 - 2 * a * x - 2 * x ** 2 * Dx) - 3 * x * Dx - (a - sp.Rational(9, 2) * x + 6 * a * x ** 2))
check('(1+t-s)/(1-x^2 s) - 3/2 = [(1-2s) + x^2(3s-2)]/(2(1-x^2 s))', (1 + t - sg) / (1 - x ** 2 * sg) - sp.Rational(3, 2) - ((1 - 2 * sg) + x ** 2 * (3 * sg - 2)) / (2 * (1 - x ** 2 * sg)))
check('s(1+t-s)/(1-x^2 s) - s = t s (1-s)/(1-x^2 s)   (mu* >= sigma)', sg * (1 + t - sg) / (1 - x ** 2 * sg) - sg - t * sg * (1 - sg) / (1 - x ** 2 * sg))
J, S_, smin = sp.symbols('J S s_min', positive=True)
lhs_case2 = a * S_ + x * S_ * (2 * a * x - 1 + 2 * x ** 2 * Dx * S_) - 2 * x * Dx * (2 * S_ - S_ ** 2 / J)
check('case U>=0: a S + x S U - 2xD(2S - S^2/J) = S [a(1+2x^2) - x - 2xD(2 - S(x^2 + 1/J))]', lhs_case2 - S_ * (a * (1 + 2 * x ** 2) - x - 2 * x * Dx * (2 - S_ * (x ** 2 + 1 / J))))
Gs = lambda s_: a * (1 + 2 * x ** 2) - x - 2 * x * Dx * (2 - s_ * (1 + 2 * x ** 2))
cpol = 1 - 3 * x + x ** 2 + 4 * x ** 3
upol = 2 - (2 * x ** 2 - 1) ** 2
check('t G|_{s_min=1/2} = (1-x) c(x) - delta u(x),  a = 1 - delta', ((1 - x ** 2) * Gs(sp.Rational(1, 2))).subs(a, 1 - dl) - ((1 - x) * cpol - dl * upol))
check('c(x) = 64/343 + 3x/49 + (x - 3/7)^2 (4x + 31/7)', cpol - (sp.Rational(64, 343) + 3 * x / 49 + (x - sp.Rational(3, 7)) ** 2 * (4 * x + sp.Rational(31, 7))))
print('     c\'(x) = 12x^2 + 2x - 3; c\'(3/7) =', sp.diff(cpol, x).subs(x, sp.Rational(3, 7)), '; c(3/5) =', cpol.subs(x, sp.Rational(3, 5)), '; c(5/6) =', cpol.subs(x, sp.Rational(5, 6)),
      '; u(5/6) =', upol.subs(x, sp.Rational(5, 6)))
r_ = sp.symbols('r', positive=True)
tt = sp.symbols('t', positive=True)
check('layer: 2 - (3-2t)/(1+r) = (2r - 1 + 2t)/(1+r)   (s_min = 1/(1+r), 1+2x^2 = 3-2t)', 2 - (3 - 2 * tt) / (1 + r_) - (2 * r_ - 1 + 2 * tt) / (1 + r_))
check('2xD = 2x/(1+x) + 2 delta x^2/t', (2 * x * Dx).subs(a, 1 - dl) - (2 * x / (1 + x) + 2 * dl * x ** 2 / (1 - x ** 2)))
mm_ = sp.symbols('m', positive=True)
th_m = (8 * mm_ + 4) / (3 * mm_ ** 2)
check('delta/theta_m = 3/8 - 3(3m+1)/(2(m+1)(8m+4))   (< 3/8)', (1 / (mm_ + 1)) / th_m - (sp.Rational(3, 8) - 3 * (3 * mm_ + 1) / (2 * (mm_ + 1) * (8 * mm_ + 4))))
check('interface 7->8: 1/(1 + 3 m^2 t/(8m+4)) = theta_m/(theta_m + t)', 1 / (1 + 3 * mm_ ** 2 * tt / (8 * mm_ + 4)) - th_m / (th_m + tt))

# ---------------------------------------------------------------- step 3
print('--- step 3: the two brackets')
mu0 = mm_ ** 2 / (2 * mm_ - 1)
lam = mm_ - mu0
check('lam (mu0 + lam/2) = (m^2 - mu0^2)/2', lam * (mu0 + lam / 2) - (mm_ ** 2 - mu0 ** 2) / 2)
check('(m^2-mu0^2)/2 = m^2 (m-1)(3m-1)/(2(2m-1)^2)', (mm_ ** 2 - mu0 ** 2) / 2 - mm_ ** 2 * (mm_ - 1) * (3 * mm_ - 1) / (2 * (2 * mm_ - 1) ** 2))
HH = mm_ ** 2 * (2 * mm_ + 3) / (12 * (mm_ + 1))
check('first bracket with Sig1 <= HH:  = m^3 (m^2 - 7m + 1)/(6(m+1)(2m-1)^2)', (mm_ ** 2 - mu0 ** 2) / 2 - 2 * HH - mm_ ** 3 * (mm_ ** 2 - 7 * mm_ + 1) / (6 * (mm_ + 1) * (2 * mm_ - 1) ** 2))
check('second bracket with Sig2 <= HH: = m^2 (2m^2 - 4m - 3)/(6(m+1)(2m-1))', mm_ * (mm_ - mu0) - 2 * HH - mm_ ** 2 * (2 * mm_ ** 2 - 4 * mm_ - 3) / (6 * (mm_ + 1) * (2 * mm_ - 1)))
check('(1/2) int_0^m t(t+1) dt = m^2 (2m+3)/12', sp.integrate(tt * (tt + 1), (tt, 0, mm_)) / 2 - mm_ ** 2 * (2 * mm_ + 3) / 12)
q_, p_, Bs = sp.symbols('q p B', positive=True)
S1, S2 = sp.symbols('Sig1 Sig2', positive=True)
Bexpr = mu0 * q_ + mm_ * p_
check('lam q (B + lam q/2) - 2q(q Sig1 + p Sig2) = q[q((m^2-mu0^2)/2 - 2 Sig1) + p(m(m-mu0) - 2 Sig2)]',
      lam * q_ * (Bexpr + lam * q_ / 2) - 2 * q_ * (q_ * S1 + p_ * S2) - q_ * (q_ * ((mm_ ** 2 - mu0 ** 2) / 2 - 2 * S1) + p_ * (mm_ * (mm_ - mu0) - 2 * S2)))
check('m tau = B + lam q', mm_ * (q_ + p_) - (Bexpr + lam * q_))

print('FAILURES:', fails)

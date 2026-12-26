# EXACT (sympy): the identities behind the ODE lemma of the new section, in the notation of my draft.
#   dot = C d/dC,  z = C^2/4,  zeta = (1-z)/z,  v = m^2 - nu,  b = dot G / G,  eta = d_v b,  eps = b/(v eta) - 1,  omega = b sqrt(zeta/v).
import sympy as sp
z, v, m = sp.symbols('z v m', positive=True)
zeta = (1 - z) / z
dot = lambda f: sp.simplify(2 * z * sp.diff(f, z))          # C d/dC = 2 z d/dz
assert sp.simplify(dot(zeta) + 2 * (zeta + 1)) == 0
# generic solution of the Riccati equation: treat b, eta, eps_v ... as symbols and their dots through the equations
b, eta, epsv = sp.symbols('b eta epsv', positive=True)
A = 2 * zeta * b + 2 * m - 1 - zeta
zb = v - zeta * b ** 2 - (2 * m - 1 - zeta) * b              # zeta * dot b   (R)
zeta_eta = 1 - A * eta                                       # zeta * dot eta (derivative of (R) in v)
ok = 0
# (E) eps = b/(v eta) - 1:   zeta dot eps = (1+eps)(zeta b - v eps / b)
eps = b / (v * eta) - 1
zeps = (1 + eps) * (zb / b - zeta_eta / eta)                 # zeta * dot eps via logarithmic derivative
assert sp.simplify(zeps - (1 + eps) * (zeta * b - v * eps / b)) == 0; ok += 1
# omega = b sqrt(zeta/v):  zeta dot omega = sqrt(zeta v)(1-omega^2) - 2 m omega
om = b * sp.sqrt(zeta / v)
zom = om * (zb / b + sp.Rational(1, 2) * (-2 * (zeta + 1)))  # zeta*dot(om) = om (zeta dot b / b + dot zeta / 2)
assert sp.simplify(zom - (sp.sqrt(zeta * v) * (1 - om ** 2) - 2 * m * om)) == 0; ok += 1
# B2: f = v/(zeta+c0) - b at f = 0
c0 = (2 * m + 1) / sp.Integer(3)
U = v / (zeta + c0)
expr = sp.simplify(((zeta * dot(U)) - zb.subs(b, U)) * (zeta + c0) ** 2 / v - (zeta * v + c0 * (4 * m - 4) / 3))
assert expr == 0; ok += 1
# B3: G = v - zeta b^2 - m b ;  zeta dot G at G = 0 equals m b (2 zeta b + m - 1 - zeta)
zG = 2 * zeta * (zeta + 1) * b ** 2 - (2 * zeta * b + m) * zb
vG0 = b * (zeta * b + m)                                     # v on {G = 0}
assert sp.simplify(zG.subs(v, vG0) - m * b * (2 * zeta * b + m - 1 - zeta)) == 0; ok += 1
# B4: f = omega - eps at f = 0 :  zeta dot f = 2 sqrt(zeta/v) (v - zeta b^2 - m b)
E_ = sp.symbols('E_', positive=True)                        # eps as an independent symbol
zeps_s = (1 + E_) * (zeta * b - v * E_ / b)
assert sp.simplify((zom - zeps_s).subs(E_, om) - 2 * sp.sqrt(zeta / v) * (v - zeta * b ** 2 - m * b)) == 0; ok += 1
# N2: at eps = Gamma:  -zeta dot eps = (1+eps)(v Gamma - zeta b^2)/b
Gam = sp.symbols('Gamma', positive=True)
assert sp.simplify(-zeps_s.subs(E_, Gam) - (1 + Gam) * (v * Gam - zeta * b ** 2) / b) == 0; ok += 1
# N3: eps_v equation and varpi = eps/v - eps_v equation.  eta = b/(v(1+eps)).
eta_s = b / (v * (1 + E_))
# d/dv of zeta dot eps, with d_v b = eta, d_v eps = epsv
d_v = lambda expr: sp.diff(expr, v) + sp.diff(expr, b) * eta_s + sp.diff(expr, E_) * epsv
lhs = d_v(zeps_s)                                            # = zeta * dot(eps_v)
coef = (v / b) * (1 + 2 * E_) - zeta * b
assert sp.simplify(lhs + coef * epsv - (zeta * b / v - E_ ** 2 / b)) == 0; ok += 1
#   and zeta b / v - eps^2/b = (omega^2 - eps^2)/b
assert sp.simplify(zeta * b / v - om ** 2 / b) == 0; ok += 1
varpi = sp.symbols('varpi')
zvarpi = zeps_s / v - (-(coef) * epsv + zeta * b / v - E_ ** 2 / b)          # zeta*dot(eps/v) - zeta*dot(eps_v)
assert sp.simplify(zvarpi.subs(epsv, E_ / v - varpi) + coef * varpi - 2 * E_ ** 2 / b) == 0; ok += 1
# level v/(2m-1):  at b = v/(2m-1):  -zeta dot b = zeta b (b - 1)
lv = v / (2 * m - 1)
assert sp.simplify(-zb.subs(b, lv) - zeta * lv * (lv - 1)) == 0; ok += 1
# d = bo - b:  zeta dot d = -(zeta (bo + b) + 2m-1-zeta) d ; at d = 1: = -(2 zeta b + 2m - 1)
bo = sp.symbols('bo', positive=True)
zbo = v - zeta * bo ** 2 - (2 * m - 1 - zeta) * bo
assert sp.simplify(zbo - zb + (zeta * (bo + b) + 2 * m - 1 - zeta) * (bo - b)) == 0; ok += 1
assert sp.simplify((zbo - zb).subs(bo, b + 1) + (2 * zeta * b + 2 * m - 1)) == 0; ok += 1
print('identities verified:', ok)
# ---- expansions at z -> 0 ----
N = 6
def series_G(odd):
    s_, term, tot = sp.symbols('s_'), sp.Integer(1), sp.Integer(1)
    for s in range(1, N):
        base = (m - 2 * (s - 1)) if not odd else (m - 1 - 2 * (s - 1))
        term = term * (base ** 2 - (m ** 2 - v))
        tot += term * z ** s / sp.factorial(2 * s + (1 if odd else 0))
    return tot
G = series_G(False); Go = series_G(True)
ser = lambda f, n=4: sp.series(f, z, 0, n).removeO()
bser = ser(2 * z * sp.diff(sp.log(G), z), 5)
boser = ser(1 + 2 * z * sp.diff(sp.log(Go), z), 4)
print('b    =', sp.factor(bser.coeff(z, 1)), '* z +', sp.factor(bser.coeff(z, 2)), '* z^2 + ...')
etaser = sp.diff(bser, v)
epsser = ser(bser / (v * etaser) - 1, 4)
print('eps  =', sp.factor(epsser.coeff(z, 1)), '* z +', sp.factor(epsser.coeff(z, 2)), '* z^2 + ...')
print('eps_v leading:', sp.factor(sp.diff(epsser, v).coeff(z, 1)), '* z')
vp = sp.expand(epsser / v - sp.diff(epsser, v))
print('eps/v - eps_v =', sp.factor(vp.coeff(z, 1)), '* z +', sp.factor(vp.coeff(z, 2)), '* z^2 + ...')
B2 = ser(v * z / (1 - (1 - c0) * z) - bser, 4)
print('v/(zeta+c0) - b =', sp.factor(B2.coeff(z, 1)), '* z +', sp.factor(B2.coeff(z, 2)), '* z^2 + ...')
dser = sp.expand(boser - bser)
print('bo - b =', dser.coeff(z, 0), '+ (', sp.factor(dser.coeff(z, 1)), ') z + ...')
assert sp.simplify(bser.coeff(z, 1) - v) == 0 and sp.simplify(bser.coeff(z, 2) + v * (v + 2 * m - 2) / 3) == 0
assert sp.simplify(epsser.coeff(z, 1) - v / 3) == 0 and sp.simplify(vp.coeff(z, 1)) == 0 and sp.simplify(vp.coeff(z, 2) - 2 * v / 45) == 0
assert sp.simplify(B2.coeff(z, 1)) == 0 and sp.simplify(B2.coeff(z, 2) - v ** 2 / 3) == 0
assert dser.coeff(z, 0) == 1 and sp.simplify(dser.coeff(z, 1) + (2 * v + 2 * m - 1) / 3) == 0
print('expansions verified')

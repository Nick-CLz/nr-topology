# U1 / s1: every algebraic identity of Sections 9.1-9.4 derived again with sympy, from the definitions in the text (own code)
import sympy as sp, time
from math import factorial
t0 = time.time()
n_ok = 0
def ok(name, expr):
    global n_ok
    e = sp.simplify(sp.together(sp.expand(expr)))
    if e != 0:
        e = sp.simplify(sp.radsimp(e))
    assert e == 0, (name, e)
    n_ok += 1; print('ok ', name)

# --- 9.1
H, r, s, C = sp.symbols('H r s C', positive=True)
Cr = (H + 1 + r**2) / r
ok('dlogC/dlog r', r * sp.diff(sp.log(Cr), r) - (r**2 - H - 1) / (r**2 + H + 1))
def g(m, k, X): return sum(sp.Integer(factorial(m)) / (factorial(l) * factorial(l + k) * factorial(m - 2*l - k)) * X**(m - 2*l - k) for l in range((m - k)//2 + 1))
w = sp.symbols('w')
for m in range(1, 9):
    P = sp.Poly(sp.expand((C*w + w**2 + 1)**m), w)          # w^m (C + w + 1/w)^m
    for k in range(m + 1):
        assert sp.expand(P.coeff_monomial(w**(m + k)) - g(m, k, C)) == 0
        fk = sum(sp.Integer(factorial(m)) / (factorial(l) * factorial(l + k) * factorial(m - 2*l - k)) * r**(2*l + k) * (H + 1 + r**2)**(m - 2*l - k) for l in range((m - k)//2 + 1))
        assert sp.simplify(sp.expand(fk / r**m) - sp.expand(g(m, k, Cr))) == 0
    assert g(m, m, C) == 1
    if m >= 2: assert sp.Poly(g(m, 0, C), C).coeff_monomial(C**(m-2)) == m*(m-1) and sp.Poly(g(m, 0, C), C).LC() == 1
print('ok  g_k = coefficient of w^k in (C+w+1/w)^m; f_k/w = g_k(C(r)); g_m = 1; terms C^m and m(m-1)C^(m-2) of g_0, m <= 8'); n_ok += 1

# --- 9.2
m, x, rho, W, b, bm1, ka, k, d, z = sp.symbols('m x rho W beta beta1 kappa k d z', positive=True)
ok('two forms of W^2', (m**2 + (4/C**2 - 1)*(m**2 - x**2)) - (x**2 + 4/C**2*(m**2 - x**2)))
Wx = sp.sqrt(m**2 + rho*(m**2 - x**2)); kap = (m**2 - x**2)/(m + Wx)
ok('W = m + rho kappa', sp.expand((m + rho*kap - Wx)*(m + Wx)))
ok('(46)', sp.expand((rho*kap**2 + 2*m*kap - (m**2 - x**2))*(m + Wx)**2))
# Riccati from (37), as an identity for a generic solution
gf = sp.Function('g')(C); bf = C*sp.diff(gf, C)/gf
g2 = sp.solve(sp.Eq((C**2 - 4)*sp.Symbol('G2') + (1 - 2*m)*C*sp.diff(gf, C) + (m**2 - k**2)*gf, 0), sp.Symbol('G2'))[0]
R = 4/C**2 - 1
ric = R*C*sp.diff(bf, C) - (m**2 - k**2 - R*bf**2 - (2*m - 1 - R)*bf)
ok('Riccati equation', ric.subs(sp.Derivative(gf, (C, 2)), g2))
be = sp.Symbol('B')
ok('omitted terms', (m**2 - k**2 - rho*be**2 - (2*m - 1 - rho)*be) + 0 - ((m**2 - k**2 - rho*be**2 - 2*m*be) + (1 + rho)*be))
# (47): the recursion (38) for true g_{m,k}, checked with polynomials
for mm in range(0, 9):
    for kk in range(mm + 1):
        G0, G1 = g(mm, kk, C), g(mm + 1, kk, C)
        b0 = sp.cancel(C*sp.diff(G0, C)/G0); b1 = sp.cancel(C*sp.diff(G1, C)/G1)
        assert sp.cancel((2*mm + 1 + (4/C**2 - 1)*b0)*b1 - ((mm+1)**2 - kk**2)) == 0
print('ok  first equation of (47) for the true beta_{m,k}, 0 <= k <= m <= 8, as rational functions of C'); n_ok += 1
# Step 1
bp, dl = sp.symbols('bp delta')
eq1 = (2*m + 1 + rho*b)*bp - ((m + 1)**2 - k**2); eq2 = (2*m - 1 + rho*(b - dl))*b - (m**2 - k**2)
ok('Step 1: difference of the two equations', (eq1 - eq2) - ((2*m + 1 + rho*b)*(bp - b) - (2*m + 1 - (2 + rho*dl)*b)))
ok('Step 1: upper', (2*m + 1 + rho*b) - (2*m + 1 - (2 + rho*dl)*b) - (2 + rho*(1 + dl))*b)
ok('Step 1: lower', (2*m + 1 - (2 + rho*dl)*b) + (2*m + 1 + rho*b) - (4*m + 2 - (2 - rho*(1 - dl))*b))
# Step 2
ok('(48)', ((2*m - 1 + rho*(b - dl))*b - (2*m + rho*ka)*ka) - ((2*m + rho*(b + ka))*(b - ka) - (1 + rho*dl)*b))
Cz = 2*z/(1 - z); rz = 4/Cz**2 - 1
ok('z: C/(C+2)', Cz/(Cz + 2) - z); ok('z: 2/(C+2)', 2/(Cz + 2) - (1 - z)); ok('z: 2/C', 2/Cz - (1 - z)/z); ok('z^2 rho', z**2*rz - (1 - 2*z))
ok('1+rho-(1-z)rho', 1 + rz - (1 - z)*rz - (1 + z*rz)); ok('1+z rho', 1 + z*rz - (1 - z)/z)
ok('(i): equivalence', ((1 - z)*(2*m + rz*(b + ka)) - (1 + rz)*b) - ((1 - z)/z)*(z*(2*m + rz*ka) - b))
ok('kappa >= z d from W = 2m/C', (m*d)/(m + 2*m/Cz) - z*d)
ok('z(2m+rho z d)', z*(2*m + rz*z*d) - (2*z*m + (1 - 2*z)*d)); ok('... - d', 2*z*m + (1 - 2*z)*d - d - 2*z*(m - d))
ok('W^2 - (2m/C)^2', (k**2 + 4/C**2*(m**2 - k**2)) - 4*m**2/C**2 - k**2*(1 - 4/C**2))
xi = sp.symbols('xi', positive=True)
mu = lambda j: 1 + 1/(2*j - 3)
lhs = mu(m + 1)*(2*m + 1 - mu(m)*xi) - (2*m + 2 - (m + 1)/m*xi)
ok('(ii): m >= 3', lhs*(2*m - 1) - (2 - (5*m - 3)/(m*(2*m - 3))*xi))
ok('(ii): m = 1', sp.Rational(3, 2)*(3 - 2*xi) - (4 - 2*xi) - (sp.Rational(1, 2) - xi)); ok('(ii): m = 2', sp.Rational(4, 3)*(5 - sp.Rational(3, 2)*xi) - (6 - sp.Rational(3, 2)*xi) - sp.Rational(1, 2)*(sp.Rational(4, 3) - xi))
ok('mu_3, mu_4 agree with the formula', sp.Rational(4, 3) - mu(3)); ok('W/m in terms of k/m', (k**2 + 4/C**2*(m**2 - k**2))/m**2 - (4/C**2 + (1 - 4/C**2)*(k/m)**2))
# Corollary
ok('kappa_0', m**2/(m + 2*m/C) - m*C/(C + 2)); ok('kappa_0, 2nd form', m*C/(C + 2) - (m - 2*m/(C + 2)))
ok('W dkappa/dx = -x', sp.expand((Wx*sp.diff(kap, x) + x)*(m + Wx)**2))
ok("chi'", sp.diff(3*sp.log(C/2) - 5*sp.log((C + 2)/4), C) - (6 - 2*C)/(C*(C + 2)))
ok('int 2/(C(C+2))', sp.diff(sp.log(C/2) - sp.log((C + 2)/4), C) - 2/(C*(C + 2)))
assert sp.simplify(sp.logcombine(3*sp.log(2) - 5*sp.log(sp.Rational(3, 2)) - sp.log(sp.Rational(256, 243)), force=True)) == 0
print('identities:', n_ok, f'  {time.time() - t0:.0f} s')

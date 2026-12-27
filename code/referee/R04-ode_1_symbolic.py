#!/usr/bin/env python3
"""R04-ode, part 1: EXACT (computer algebra) checks of Section 9.3 of paper/main.tex.

Checks, with sympy, every differential equation / identity / expansion that is used in
  eq:odeC, Lemma lem:even, eq:riccati, eq:bexp, Lemma lem:exponent (Steps 1-9), Lemma lem:bobe.

Method for the differential identities: b, eta = d b/dv, eta2 = d^2 b/dv^2 are treated as
independent symbols; their "dot" derivatives (dot = C d/dC) are DEFINED by the Riccati equation
and its v-derivatives, and rho-dot = -2(rho+1).  Every identity claimed in the proof is then a
rational identity in (rho, b, eta, eta2, v, m) which sympy reduces to 0.

Run:  python3 code/referee/R04-ode_1_symbolic.py
"""
import sympy as sp

ok_all = True
def check(name, expr):
    global ok_all
    e = sp.simplify(expr)
    good = (e == 0)
    ok_all = ok_all and good
    print(("PASS  " if good else "FAIL  ") + name + ("" if good else "   residual: %s" % e))

def check_all(name, exprs):
    """every expression of the list must simplify to 0 (checked one by one)."""
    global ok_all
    res = [sp.simplify(e) for e in exprs]
    good = all(r == 0 for r in res)
    ok_all = ok_all and good
    print(("PASS  " if good else "FAIL  ") + name + ("" if good else "   residuals: %s" % res))

m, nu, v, C, z, rho = sp.symbols('m nu v C z rho')

# ---------------------------------------------------------------------------
print("== A. eq:odeC: substitution C = 2 cosh y, recurrence, series of Lemma lem:even(i)")
y = sp.symbols('y')
g = sp.Function('g')
# substitution C = 2cosh y : u(y) = g(2cosh y)
Cs = sp.symbols('Cs')
G0, G1, G2 = sp.symbols('G0 G1 G2')            # g, g', g'' at the point C
u1 = 2*sp.sinh(y)*G1
u2 = 4*sp.sinh(y)**2*G2 + 2*sp.cosh(y)*G1
ode_y = u2 - 2*m*sp.cosh(y)/sp.sinh(y)*u1 + (m**2 - nu)*G0
ode_C = ((2*sp.cosh(y))**2 - 4)*G2 + (1 - 2*m)*(2*sp.cosh(y))*G1 + (m**2 - nu)*G0
check("C=2cosh y turns eq:odeC into u''-2m coth(y) u'+(m^2-nu)u=0", sp.simplify((ode_y - ode_C).rewrite(sp.exp)))

# recurrence
N = 14
q = sp.symbols('q0:%d' % (N + 3))
poly = sum(q[j]*C**j for j in range(N + 3))
res = sp.expand((C**2 - 4)*sp.diff(poly, C, 2) + (1 - 2*m)*C*sp.diff(poly, C) + (m**2 - nu)*poly)
good = True
for j in range(N + 1):
    cj = res.coeff(C, j)
    good = good and sp.expand(cj - (((m - j)**2 - nu)*q[j] - 4*(j + 1)*(j + 2)*q[j + 2])) == 0
ok_all = ok_all and good
print(("PASS  " if good else "FAIL  ") + "coefficient of C^j in eq:odeC is ((m-j)^2-nu) q_j - 4(j+1)(j+2) q_{j+2}, j=0..%d" % N)

def ge_series(S, mm=m, nn=nu, zz=z):
    return sum(zz**s/sp.factorial(2*s)*sp.prod([(mm - 2*i)**2 - nn for i in range(s)]) for s in range(S + 1))
def go_over_C_series(S, mm=m, nn=nu, zz=z):
    return sum(zz**s/sp.factorial(2*s + 1)*sp.prod([(mm - 1 - 2*i)**2 - nn for i in range(s)]) for s in range(S + 1))

S = 7
ge = ge_series(S).subs(z, C**2/4)
go = (C*go_over_C_series(S)).subs(z, C**2/4)
for name, gg, top in (("g_e", ge, 2*S), ("g_o", go, 2*S + 1)):
    r = sp.expand((C**2 - 4)*sp.diff(gg, C, 2) + (1 - 2*m)*C*sp.diff(gg, C) + (m**2 - nu)*gg)
    low = [sp.expand(r.coeff(C, j)) for j in range(top)]
    check_all("series of %s solves eq:odeC up to the truncation order (C^%d)" % (name, top - 1), low)
check("g_e(.;m^2) = 1", ge_series(S).subs(nu, m**2) - 1)

# ---------------------------------------------------------------------------
print("== B. Lemma lem:even(ii): g_k is a positive multiple of g_e or g_o (exact, m=2..12, all k)")
w = sp.symbols('w')
good = True
for mm in range(2, 13):
    full = sp.expand((C + w + 1/w)**mm)
    for k in range(0, mm + 1):
        gk = sum(sp.factorial(mm)/(sp.factorial(l)*sp.factorial(l + k)*sp.factorial(mm - 2*l - k))*C**(mm - 2*l - k)
                 for l in range((mm - k)//2 + 1))
        good = good and sp.expand(full.coeff(w, k) - gk) == 0          # multinomial statement
        r = sp.expand((C**2 - 4)*sp.diff(gk, C, 2) + (1 - 2*mm)*C*sp.diff(gk, C) + (mm**2 - k**2)*gk)
        good = good and r == 0
        if (mm - k) % 2 == 0:
            fac = gk.subs(C, 0)
            ser = ge_series(mm, mm, k**2, C**2/4)
            good = good and fac > 0 and sp.expand(gk - fac*ser) == 0
            good = good and fac == sp.factorial(mm)/(sp.factorial((mm - k)//2)*sp.factorial((mm + k)//2))
        else:
            fac = sp.diff(gk, C).subs(C, 0)
            ser = C*go_over_C_series(mm, mm, k**2, C**2/4)
            good = good and fac > 0 and sp.expand(gk - fac*ser) == 0
            good = good and fac == sp.factorial(mm)/(sp.factorial((mm - k - 1)//2)*sp.factorial((mm + k - 1)//2))
ok_all = ok_all and good
print(("PASS  " if good else "FAIL  ") + "g_k = [w^k](C+w+1/w)^m, solves eq:odeC with nu=k^2, equals gamma*g_e or gamma*g_o")
# the recurrence of the proof of (ii) for symbolic m, k, l (Gamma functions):
ks, ls = sp.symbols('k l', positive=True)
gam = lambda kk, ll: sp.gamma(m + 1)/(sp.gamma(ll + 1)*sp.gamma(ll + kk + 1)*sp.gamma(m - 2*ll - kk + 1))
jj = m - 2*ls - ks
check("gamma_{k,l-1}/gamma_{k,l} = l(l+k)/((j+1)(j+2)), j = m-2l-k   (symbolic)",
      sp.gammasimp(gam(ks, ls - 1)/gam(ks, ls)) - ls*(ls + ks)/((jj + 1)*(jj + 2)))
check("(m-j)^2 - k^2 = 4 l (l+k)", sp.expand((m - jj)**2 - ks**2 - 4*ls*(ls + ks)))

# ---------------------------------------------------------------------------
print("== C. Lemma lem:even(iii): equation for Psi = g(2cos phi)/sin^m phi;  (iv): Wronskian")
phi = sp.symbols('phi')
Psi = sp.Function('Psi')(phi)
# g(2cos phi) = Psi sin^m ; express g', g'' through U = Psi sin^m
U = Psi*sp.sin(phi)**m
U1 = sp.diff(U, phi); U2 = sp.diff(U, phi, 2)
Cc = 2*sp.cos(phi)
g1 = U1/(-2*sp.sin(phi))                             # dU/dphi = -2 sin(phi) g'
g2 = (U2 + 2*sp.cos(phi)*g1)/(4*sp.sin(phi)**2)      # U'' = 4 sin^2 g'' - 2 cos g'
ode = (Cc**2 - 4)*g2 + (1 - 2*m)*Cc*g1 + (m**2 - nu)*U
target = -sp.sin(phi)**m*(sp.diff(Psi, phi, 2) - (m*(m + 1)/sp.sin(phi)**2 - nu)*Psi)
check("eq:odeC  <=>  Psi'' = (m(m+1)/sin^2 phi - nu) Psi", sp.simplify(sp.expand(ode - target)))
W = (1 - C**2/4)**(m - sp.Rational(1, 2))
check_all("W=(1-C^2/4)^(m-1/2) solves (C^2-4)W'=(2m-1)CW, W(0)=1", [(C**2 - 4)*sp.diff(W, C) - (2*m - 1)*C*W, W.subs(C, 0) - 1])
ga, gb = sp.Function('ga')(C), sp.Function('gb')(C)
def gpp(f):
    return -((1 - 2*m)*C*sp.diff(f, C) + (m**2 - nu)*f)/(C**2 - 4)
Wr = ga*sp.diff(gb, C) - gb*sp.diff(ga, C)
dWr = sp.diff(Wr, C).subs({sp.diff(ga, C, 2): gpp(ga), sp.diff(gb, C, 2): gpp(gb)})
check("Wronskian of two solutions: (C^2-4)W' = (2m-1) C W", sp.simplify((C**2 - 4)*dWr - (2*m - 1)*C*Wr))
Wser = sp.expand(ge*sp.diff(go, C) - go*sp.diff(ge, C))
Wexp = sp.series(W, C, 0, 2*S).removeO()
check_all("series: g_e g_o' - g_o g_e' = (1-C^2/4)^(m-1/2) up to C^%d" % (2*S - 1),
          [sp.expand(Wser).coeff(C, j) - sp.expand(Wexp).coeff(C, j) for j in range(2*S)])

# ---------------------------------------------------------------------------
print("== D. eq:riccati and eq:bexp")
bf = sp.Function('b')(C)
gsym = sp.symbols('gsym')
g1 = bf*gsym/C
g2 = sp.diff(bf, C)*gsym/C + bf*g1/C - bf*gsym/C**2
check("g'' = g (bdot + b^2 - b)/C^2", g2 - gsym*(C*sp.diff(bf, C) + bf**2 - bf)/C**2)
rhoC = 4/C**2 - 1
ricc = sp.simplify(((C**2 - 4)*g2 + (1 - 2*m)*C*g1 + (m**2 - nu)*gsym)/gsym)
check("eq:odeC  <=>  rho bdot = v - rho b^2 - (2m-1-rho) b",
      sp.simplify(ricc - ((m**2 - nu) - rhoC*bf**2 - (2*m - 1 - rhoC)*bf - rhoC*C*sp.diff(bf, C))))
check("rho-dot = -2(rho+1)", sp.simplify(C*sp.diff(rhoC, C) + 2*(rhoC + 1)))

S2 = 6
gez = ge_series(S2).subs(nu, m**2 - v)
goz = go_over_C_series(S2).subs(nu, m**2 - v)
be_ser = sp.series(2*z*sp.diff(gez, z)/gez, z, 0, 5).removeO()
bo_ser = sp.series(1 + 2*z*sp.diff(goz, z)/goz, z, 0, 4).removeO()
be_ser = sp.expand(be_ser); bo_ser = sp.expand(bo_ser)
check_all("b_e = v z - v(v+2m-2)/3 z^2 + O(z^3)", [be_ser.coeff(z, 0), be_ser.coeff(z, 1) - v, be_ser.coeff(z, 2) + v*(v + 2*m - 2)/3])
check_all("b_o = 1 + ((m-1)^2-nu)/3 z + O(z^2)", [bo_ser.coeff(z, 0) - 1, bo_ser.coeff(z, 1) - ((m - 1)**2 - (m**2 - v))/3])
print("      (for the record)  b_e z^3-coefficient:", sp.factor(be_ser.coeff(z, 3)))
print("      (for the record)  b_o z^2-coefficient:", sp.factor(bo_ser.coeff(z, 2)))

# ---------------------------------------------------------------------------
print("== E. Lemma lem:exponent: the differential identities of Steps 1-9")
b, eta, eta2 = sp.symbols('b eta eta2')
# dots defined by the Riccati equation and its v-derivatives (rho does not depend on v)
bdot = (v - rho*b**2 - (2*m - 1 - rho)*b)/rho
etadot = (1 - (2*rho*b + 2*m - 1 - rho)*eta)/rho                       # eq:eta
eta2dot = (-(2*rho*b + 2*m - 1 - rho)*eta2 - 2*rho*eta**2)/rho          # d/dv of eq:eta
rhodot = -2*(rho + 1)
def dot(F):
    return sp.diff(F, rho)*rhodot + sp.diff(F, b)*bdot + sp.diff(F, eta)*etadot + sp.diff(F, eta2)*eta2dot
def dv(F):
    return sp.diff(F, v) + sp.diff(F, b)*eta + sp.diff(F, eta)*eta2
check("consistency: d/dv(bdot) = etadot  (eq:eta is the v-derivative of eq:riccati)", dv(bdot) - etadot)
check("consistency: d/dv(etadot) = eta2dot", dv(etadot) - eta2dot)
check("Step 1: at b=0, rho bdot = v", (rho*bdot).subs(b, 0) - v)
check("Step 2: at eta=0, rho etadot = 1", (rho*etadot).subs(eta, 0) - 1)
# Step 3
varpi = b*sp.sqrt(rho/v)
check("Step 3 (eq:varpi, first form): rho varpi-dot = sqrt(rho/v) [v - rho b^2 - 2 m b]",
      sp.simplify(rho*dot(varpi) - sp.sqrt(rho/v)*(v - rho*b**2 - 2*m*b)))
vp = sp.symbols('varpi', positive=True)
rr, vv = sp.symbols('rho_p v_p', positive=True)
expr = (rho*dot(varpi) - (sp.sqrt(rho*v)*(1 - (b*sp.sqrt(rho/v))**2) - 2*m*b*sp.sqrt(rho/v))).subs({rho: rr, v: vv})
check("Step 3 (eq:varpi, second form): = sqrt(rho v)(1-varpi^2) - 2 m varpi", sp.simplify(expr))
check("Step 3: at varpi=1 the derivative of 1-varpi is 2m/rho",
      sp.simplify((-dot(varpi)).subs({rho: rr, v: vv}).subs(b, sp.sqrt(vv/rr)) - 2*m/rr))
# Step 4
c0 = sp.Rational(1, 3)*(2*m + 1)
f1 = v/(rho + c0) - b
d1 = sp.simplify((rho*dot(f1)).subs(b, v/(rho + c0)))
paper_mid = 2*v*rho*(rho + 1)/(rho + c0)**2 - v + rho*v**2/(rho + c0)**2 + (2*m - 1 - rho)*v/(rho + c0)
c0s = sp.symbols('c0')
gen = (2*v*rho*(rho + 1)/(rho + c0s)**2 - v + rho*v**2/(rho + c0s)**2 + (2*m - 1 - rho)*v/(rho + c0s))
check("Step 4: rho f1-dot at f1=0, first displayed form", sp.simplify(d1 - paper_mid))
check("Step 4: second form v[rho(v+2m+1-3c0)+c0(2m-1-c0)]/(rho+c0)^2 (generic c0)",
      sp.simplify(gen - v*(rho*(v + 2*m + 1 - 3*c0s) + c0s*(2*m - 1 - c0s))/(rho + c0s)**2))
check("Step 4: third form v[rho v + c0(4m-4)/3]/(rho+c0)^2 for c0=(2m+1)/3",
      sp.simplify(d1 - v*(rho*v + c0*(4*m - 4)/3)/(rho + c0)**2))
check("eq:rb2: v^2/(4 c0) = 3 v^2/(8m+4)", sp.simplify(v**2/(4*c0) - 3*v**2/(8*m + 4)))
# Step 5
eps = b/(v*eta) - 1
check("Step 5 (eq:eps): rho eps-dot = (1+eps)(rho b - v eps/b)", sp.simplify(rho*dot(eps) - (1 + eps)*(rho*b - v*eps/b)))
E = sp.symbols('E')
eps_rhs = (1 + E)*(rho*b - v*E/b)/rho      # eps-dot as a function of the value E of eps
check("Step 5: at eps=0, rho eps-dot = rho b", rho*eps_rhs.subs(E, 0) - rho*b)
check("Step 5: at eps=1, derivative of 1-eps is 2(v-rho b^2)/(rho b)", sp.simplify(-eps_rhs.subs(E, 1) - 2*(v - rho*b**2)/(rho*b)))
# Step 6
e0 = sp.symbols('eps0')
check("Step 6: at eps=eps0, derivative of eps0-eps is (1+eps0)(v eps0 - rho b^2)/(rho b)",
      sp.simplify(-eps_rhs.subs(E, e0) - (1 + e0)*(v*e0 - rho*b**2)/(rho*b)))
# Step 7
f2 = v - rho*b**2 - m*b
vz = rho*b**2 + m*b                           # value of v at a zero of f2
check("Step 7: at f2=0, rho bdot = -(m-1-rho) b", sp.simplify((rho*bdot).subs(v, vz) + (m - 1 - rho)*b))
check("Step 7: at f2=0, rho f2-dot = m b (2 rho b + m - 1 - rho)", sp.simplify((rho*dot(f2)).subs(v, vz) - m*b*(2*rho*b + m - 1 - rho)))
check("Step 7: rho + 2 c0 - m - 1 = rho + (m-1)/3", sp.simplify(rho + 2*c0 - m - 1 - (rho + (m - 1)/sp.Integer(3))))
# Step 8  (at eps = varpi)
X = sp.symbols('X', positive=True)            # common value of eps and varpi; then b = X sqrt(v/rho)
bX = X*sp.sqrt(vv/rr)
lhs = (rr*dot(varpi)).subs({rho: rr, v: vv}).subs(b, bX) - (rr*eps_rhs).subs({rho: rr, v: vv}).subs({E: X}).subs(b, bX)
check("Step 8: at eps=varpi, rho d(varpi-eps) = 2 sqrt(rho v)(1-varpi^2) - 2 m varpi",
      sp.simplify(lhs - (2*sp.sqrt(rr*vv)*(1 - X**2) - 2*m*X)))
check("Step 8: ... = 2 sqrt(rho/v) f2", sp.simplify((2*sp.sqrt(rr*vv)*(1 - X**2) - 2*m*X) - 2*sp.sqrt(rr/vv)*f2.subs({rho: rr, v: vv}).subs(b, bX)))
# Step 9
epsv = dv(eps)
Nn = v/b*(1 + 2*eps) - rho*b
check("Step 9 (eq:epsv): rho epsv-dot + N epsv = (varpi^2 - eps^2)/b", sp.simplify(rho*dot(epsv) + Nn*epsv - (rho*b**2/v - eps**2)/b))
f3 = eps/v - epsv
check("Step 9 (eq:f3): rho f3-dot + N f3 = 2 eps^2/b", sp.simplify(rho*dot(f3) + Nn*f3 - 2*eps**2/b))
sig = v*eta/b
check("final: sigma = 1/(1+eps)", sp.simplify(sig - 1/(1 + eps)))
check("final: d sigma/d nu = sigma^2 eps_v", sp.simplify(-dv(sig) - sig**2*epsv))
check("final: sigma^2 eps/v = sigma(1-sigma)/v", sp.simplify(sig**2*eps/v - sig*(1 - sig)/v))

# ---------------------------------------------------------------------------
print("== F. Lemma lem:exponent: the leading terms at z=0 used in Steps 1-9")
S3 = 7
gez = ge_series(S3).subs(nu, m**2 - v)
bser = sp.series(2*z*sp.diff(gez, z)/gez, z, 0, 6).removeO()
bser = sum(sp.factor(sp.expand(bser).coeff(z, j))*z**j for j in range(6))
etaser = sp.diff(bser, v)
eta2ser = sp.diff(bser, v, 2)
rhoz = (1 - z)/z
def lead(expr, n):
    return sp.series(sp.simplify(expr), z, 0, n).removeO()
check_all("Step 2: eta = z + O(z^2)", [sp.expand(etaser).coeff(z, 0), sp.expand(etaser).coeff(z, 1) - 1])
check("Step 3: varpi^2 = rho b^2/v = v z (1+O(z))", sp.simplify(lead(rhoz*bser**2/v, 2) - v*z))
f1s = lead(v/(rhoz + c0) - bser, 4)
check("Step 4: v/(rho+c0) = v z + v(1-c0) z^2 + O(z^3)", sp.simplify(lead(v/(rhoz + c0), 3) - (v*z + v*(1 - c0)*z**2)))
check_all("Step 4: f1 = v^2 z^2/3 + O(z^3)", [sp.expand(f1s).coeff(z, 0), sp.expand(f1s).coeff(z, 1), sp.expand(f1s).coeff(z, 2) - v**2/3])
eps_s = sp.expand(lead(bser/(v*etaser) - 1, 4))
check_all("Step 5: eps = v z/3 + O(z^2)", [eps_s.coeff(z, 0), eps_s.coeff(z, 1) - v/3])
print("      (for the record)  eps z^2-coefficient:", sp.factor(eps_s.coeff(z, 2)))
check("Step 7: f2 -> v as z->0", sp.simplify(lead(v - rhoz*bser**2 - m*bser, 1) - v))
epsv_s = sp.diff(eps_s, v)
check_all("Step 9: eps_v = z/3 + O(z^2)", [epsv_s.coeff(z, 0), epsv_s.coeff(z, 1) - sp.Rational(1, 3)])
f3_s = sp.expand(eps_s/v - epsv_s)
check_all("Step 9: f3 = (2v/45) z^2 + O(z^3)  (direct expansion, independent of eq:f3)",
          [f3_s.coeff(z, 0), f3_s.coeff(z, 1), f3_s.coeff(z, 2) - 2*v/45])
print("      (for the record)  f3 z^3-coefficient:", sp.factor(f3_s.coeff(z, 3)))
# (for speed the truncations b = bt + O(z^4), eps = eps_s + O(z^4) are used; they determine the orders that are needed)
bt = sum(sp.expand(bser).coeff(z, j)*z**j for j in range(4))
zN = sp.series(sp.cancel(v*z/bt)*(1 + 2*eps_s) - (1 - z)*bt, z, 0, 2).removeO()          # z N = 1 + O(z)
check("Step 9: N = 1/z + O(1)", zN.subs(z, 0) - 1)
check_all("Step 9: 2 eps^2/b = (2v/9) z + O(z^2)",
          [sp.series(2*sp.cancel(eps_s**2/z**2)*sp.cancel(z/bt), z, 0, 1).removeO() - 2*v/9])    # (2 eps^2/b)/z at z=0

# ---------------------------------------------------------------------------
print("== G. Lemma lem:bobe")
be_, bo_ = sp.symbols('b_e b_o')
dd = bo_ - be_
dotbe = (v - rho*be_**2 - (2*m - 1 - rho)*be_)/rho
dotbo = (v - rho*bo_**2 - (2*m - 1 - rho)*bo_)/rho
check("rho d-dot = -d [rho(2 b_e + d) + 2m-1-rho]", sp.simplify(rho*(dotbo - dotbe) + dd*(rho*(2*be_ + dd) + 2*m - 1 - rho)))
check("at d=1: derivative of 1-d is (2 rho b_e + 2m-1)/rho", sp.simplify((-(dotbo - dotbe)).subs(bo_, be_ + 1) - (2*rho*be_ + 2*m - 1)/rho))
goz = go_over_C_series(3).subs(nu, m**2 - v)
boser = sp.series(1 + 2*z*sp.diff(goz, z)/goz, z, 0, 3).removeO()
dser = sp.expand(boser - bt)
check_all("d = 1 - (2v+2m-1)/3 z + O(z^2)", [dser.coeff(z, 0) - 1, dser.coeff(z, 1) + (2*v + 2*m - 1)/3])
# d = C W/(g_e g_o): b_o - b_e = C (g_e g_o' - g_o g_e')/(g_e g_o)   (identity)
A, B, A1, B1 = sp.symbols('A B A1 B1')
check("b_o - b_e = C (g_e g_o' - g_o g_e')/(g_e g_o)", sp.simplify(C*B1/B - C*A1/A - C*(A*B1 - B*A1)/(A*B)))

# ---------------------------------------------------------------------------
print("== H. (referee's own) behaviour at C=2 (rho=0), not needed by (P)")
B0, B1s = sp.symbols('B0 B1')
# b = B0 + B1 rho + o(rho):  rho*bdot = rho*B1*rhodot
lhs = sp.expand(rho*B1s*rhodot)
rhs = sp.expand(v - rho*(B0 + B1s*rho)**2 - (2*m - 1 - rho)*(B0 + B1s*rho))
sol0 = sp.solve(rhs.coeff(rho, 0), B0)[0]
sol1 = sp.solve((rhs - lhs).coeff(rho, 1).subs(B0, sol0), B1s)[0]
print("      b_e(2;nu) = ", sol0, "   coefficient of rho:", sp.factor(sol1))
check("b_e(2;nu) = v/(2m-1)", sol0 - v/(2*m - 1))
check("coefficient of rho: B1 = v(2m-1-v)/((2m-3)(2m-1)^2)", sol1 - v*(2*m - 1 - v)/((2*m - 3)*(2*m - 1)**2))
# consequences (for m >= 3; for m = 2 a term rho^(3/2) enters): eps = rho v/((2m-1)(2m-3)) + ..., so sigma -> 1 and
# v eps_v/eps -> 1 as C -> 2: the upper bound of Lemma lem:exponent(iv) is attained in the limit C -> 2 (and in the limit C -> 0).
bb = sol0 + sol1*rho
eps_at2 = sp.series(bb/(v*sp.diff(bb, v)) - 1, rho, 0, 2).removeO()
check("eps = rho v/((2m-1)(2m-3)) + O(rho^(3/2)) at C=2", eps_at2 - rho*v/((2*m - 1)*(2*m - 3)))

# ---------------------------------------------------------------------------
print("== I. (referee's own) second derivations of two assertions of Lemma lem:exponent(ii)")
# (1) sigma > 1/2 from Step 3 alone: omega := d varpi/dv = sqrt(rho/v) (2 v eta - b)/(2v), so omega > 0 <=> sigma > 1/2, and
#     rho omega-dot + (2 sqrt(rho v) varpi + 2m) omega = sqrt(rho/v) (1 - varpi^2)/2  (> 0 by Step 3); omega ~ sqrt(z/v)/2 near 0.
om = dv(varpi)
check("omega = d varpi/dv = sqrt(rho/v)(2 v eta - b)/(2 v)", sp.simplify((om - sp.sqrt(rho/v)*(2*v*eta - b)/(2*v)).subs({rho: rr, v: vv})))
check("rho omega-dot + (2 sqrt(rho v) varpi + 2m) omega = sqrt(rho/v)(1 - varpi^2)/2",
      sp.simplify((rho*dot(om) + (2*sp.sqrt(rho*v)*varpi + 2*m)*om - sp.sqrt(rho/v)*(1 - varpi**2)/2).subs({rho: rr, v: vv})))
# (2) eta > 0 from a Wronskian identity: with P = (4-C^2)^(1/2-m), w = (4-C^2)^(-m-1/2), eq:odeC reads (P g')' = v w g, hence
#     (P (g g_v' - g' g_v))' = w g^2 and eta = d b/dv = C * int_0^C w g_e^2 / (P g_e^2) > 0  (checked numerically in R04-ode_6_endpoints.py).
#     Done with rational expressions only (sympy does not combine the two powers of 4-C^2 for symbolic m):
#     P'/P = (2m-1) C/(4-C^2) and w = P/(4-C^2), so (P g')' - v w g = P [ g'' + (P'/P) g' - v g/(4-C^2) ].
Pw = (4 - C**2)**(sp.Rational(1, 2) - m)
check("P'/P = (2m-1) C/(4-C^2) for P = (4-C^2)^(1/2-m)", sp.simplify(sp.diff(Pw, C)/Pw - (2*m - 1)*C/(4 - C**2)))
g0s, g1s, g2s = sp.symbols('g0 g1 g2')            # g, g', g''
bracket = g2s + (2*m - 1)*C/(4 - C**2)*g1s - (m**2 - nu)*g0s/(4 - C**2)
odeC_lhs = (C**2 - 4)*g2s + (1 - 2*m)*C*g1s + (m**2 - nu)*g0s
check("self-adjoint form: (P g')' - v w g = -w * [left-hand side of eq:odeC]", sp.simplify(bracket + odeC_lhs/(4 - C**2)))

print()
print("ALL SYMBOLIC CHECKS PASSED" if ok_all else "SOME SYMBOLIC CHECKS FAILED")

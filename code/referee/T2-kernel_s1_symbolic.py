# Independent symbolic checks of the identities in Sections 9.1, 9.2 and Corollary 9.4
import sympy as sp

ok = True
def chk(name, expr):
    global ok
    e = sp.simplify(sp.together(expr))
    good = (e == 0)
    ok &= good
    print(("OK   " if good else "FAIL "), name, "" if good else e)

C, m, k, x, r, H = sp.symbols('C m k x r H', positive=True)

# ---------- g_k from the generating function against the gamma-formula, ODE (37), recursion (38)
from math import factorial
def gpoly(mm, kk):
    return sum(sp.Rational(factorial(mm), factorial(l)*factorial(l+kk)*factorial(mm-2*l-kk))*C**(mm-2*l-kk)
               for l in range((mm-kk)//2+1))
w = sp.symbols('w')
bad = 0
for mm in range(1, 11):
    P = sp.Poly(sp.expand((C*w+w**2+1)**mm), w)      # = w^m (C+w+1/w)^m
    for kk in range(0, mm+1):
        if sp.expand(P.coeff_monomial(w**(mm+kk)) - gpoly(mm, kk)) != 0: bad += 1
        if sp.expand(P.coeff_monomial(w**(mm-kk)) - gpoly(mm, kk)) != 0: bad += 1
        g = gpoly(mm, kk)
        ode = (C**2-4)*sp.diff(g, C, 2) + (1-2*mm)*C*sp.diff(g, C) + (mm**2-kk**2)*g
        if sp.expand(ode) != 0: bad += 1
        # recursion (38)
        G = gpoly(mm+1, kk)
        b = sp.together(C*sp.diff(g, C)/g); B = sp.together(C*sp.diff(G, C)/G)
        if sp.simplify(B*(2*mm+1-(1-4/C**2)*b) - ((mm+1)**2-kk**2)) != 0: bad += 1
print("generating function / ODE / recursion, m<=10: failures =", bad)
ok &= (bad == 0)

# ---------- f_k(r)/r^m = g_k(C(r)),  C(r) = (H+1+r^2)/r
bad = 0
for mm in range(2, 9):
    for kk in range(1, mm+1):
        f = sum(sp.Rational(factorial(mm), factorial(l)*factorial(l+kk)*factorial(mm-2*l-kk))
                * r**(2*l+kk)*(H+1+r**2)**(mm-2*l-kk) for l in range((mm-kk)//2+1))
        if sp.simplify(f/r**mm - gpoly(mm, kk).subs(C, (H+1+r**2)/r)) != 0: bad += 1
print("f_k(r)/r^m = g_k(C(r)), 2<=m<=8: failures =", bad)
ok &= (bad == 0)
Cr = (H+1+r**2)/r
chk("dlogC/dlogr = (r^2-H-1)/(r^2+H+1)", r*sp.diff(Cr, r)/Cr - (r**2-H-1)/(r**2+H+1))

# ---------- (45), (46)
rho = 4/C**2 - 1
W = sp.sqrt(m**2 + rho*(m**2-x**2))
chk("two forms of W^2", m**2 + rho*(m**2-x**2) - (x**2 + 4/C**2*(m**2-x**2)))
kap = (m**2-x**2)/(m+W)
chk("W = m + rho*kappa", sp.radsimp(W - m - rho*kap))
chk("(46)", sp.radsimp(rho*kap**2 + 2*m*kap - (m**2-x**2)))

# ---------- Riccati equation from (37)
g = sp.Function('g')(C)
D = sp.symbols('Delta')
b = C*sp.diff(g, C)/g
bdot = C*sp.diff(b, C)
g2 = sp.solve((C**2-4)*sp.Symbol('g2') + (1-2*m)*C*sp.diff(g, C) + D*g, sp.Symbol('g2'))[0]
expr = rho*bdot - (D - rho*b**2 - (2*m-1-rho)*b)
chk("Riccati", expr.subs(sp.diff(g, C, 2), g2))

# ---------- (47)
K, R, T = sp.symbols('kappa rho T', positive=True)      # R = value of rho
rhodot = C*sp.diff(rho, C)
chk("rho-dot = -2(1+rho)", rhodot + 2*(1+rho))
Kdot = (1+R)*K**2/(m+R*K)
chk("implicit derivative of (46)", (-2*(1+R))*K**2 + 2*R*K*Kdot + 2*m*Kdot)
chk("T", (1+R)*K - R*Kdot - m*(K+R*K)/(m+R*K))
# kappa' directly
Kd2 = sp.simplify(C*sp.diff(kap, C) - ((1+rho)*kap**2/(m+rho*kap)))
vals = [(sp.Rational(3,2), 7, 3), (sp.Rational(1,3), 5, 0), (sp.Rational(17,10), 9, 7)]
for (c0, m0, x0) in vals:
    v = Kd2.subs({C: c0, m: m0, x: x0})
    ok &= abs(sp.N(v, 40)) < 1e-35
    print("  kappa-dot numeric check", c0, m0, x0, sp.N(v, 5))

# ---------- (48)
bb = sp.Function('b')(C)
gd = C*sp.diff(g, C)
f = (gd - bb*g)/C
fdot = C*sp.diff(f, C)
Rb = rho*C*sp.diff(bb, C) - D + rho*bb**2 + (2*m-1-rho)*bb
chk("(48)", (rho*fdot + (2*m-1+rho*bb)*f + Rb*g/C).subs(sp.diff(g, C, 2), g2))

# ---------- (49) and the other choices of b; Delta is eliminated by (46)
e, lam = sp.symbols('e lambda')
Del = R*K**2 + 2*m*K
Tval = m*(K+R*K)/(m+R*K)
def Rcal(b, bdot):
    return R*bdot - Del + R*b**2 + (2*m-1-R)*b
chk("(49)", Rcal(K+e, Kdot) - (-Tval + R*e*(2*K+e) + (2*m-1-R)*e))
chk("R(4k/3)", Rcal(sp.Rational(4,3)*K, sp.Rational(4,3)*Kdot)
    - (sp.Rational(7,9)*Del - sp.Rational(8,9)*m*K - sp.Rational(4,3)*Tval))
chk("R(lambda k)", Rcal(lam*K, lam*Kdot) - ((lam**2-1)*Del - 2*m*lam*(lam-1)*K - lam*Tval))
chk("7/9(4m-4)-8/9 m-4/3 m", sp.Rational(7,9)*(4*m-4)-sp.Rational(8,9)*m-sp.Rational(4,3)*m - sp.Rational(4,9)*(2*m-7))
chk("R(k+1)", Rcal(K+1, Kdot) - (-Tval + 2*R*K + 2*m-1))
chk("R(k+1/3)", Rcal(K+sp.Rational(1,3), Kdot) - (-Tval + R*(sp.Rational(2,3)*K-sp.Rational(2,9)) + (2*m-1)/3))
# b = kappa tanh kappa, upper bound with bdot <= b + kappa^2 - b^2
b0 = sp.symbols('b0')
chk("R(b) with bdot replaced by b+k^2-b^2", Rcal(b0, b0+K**2-b0**2) - ((2*m-1)*b0 - 2*m*K))
u = sp.symbols('u', positive=True)
chk("d/du (u tanh u)", sp.diff(u*sp.tanh(u), u) - (sp.tanh(u)+u-u*sp.tanh(u)**2))
chk("u tanh u = u - 2u/(e^{2u}+1)", sp.simplify((u*sp.tanh(u)).rewrite(sp.exp) - (u - 2*u/(sp.exp(2*u)+1))))
print("4-3log3 =", sp.N(4-3*sp.log(3), 20))
# T in terms of alpha
al = sp.symbols('alpha', positive=True)
chk("T via alpha", Tval.subs(R, al*m/K) - m*(K/m+al)/(1+al))
chk("kappa = Delta/(m(2+alpha))", (Del/(m*(2+al))).subs(R, al*m/K) - K)
chk("(1/(2+a)+a)/(1+a) = (1+a)/(2+a)", (1/(2+al)+al)/(1+al) - (1+al)/(2+al))
chk("(2+a)^2 - 4(1+a) = a^2", (2+al)**2-4*(1+al)-al**2)
chk("last line of (i)", (-m*(sp.Rational(1,2)+al/4) + sp.Rational(4,9)*al*m + (2*m-1)/3)
    - (m*(sp.Rational(4,9)-sp.Rational(1,4))*al + m/6 - sp.Rational(1,3)))

# ---------- (ii): step
xi = sp.symbols('xi', positive=True)
lhs = (2*m-1)*(2*m+2-(m+1)/m*xi) - 2*m*(2*m+1-(2*m-2)/(2*m-3)*xi)     # <= 0 is the claim
chk("induction inequality", lhs - ((5*m-3)/(m*(2*m-3))*xi - 2))
chk("ratio for m+1", 2*m/(2*m-1) - (1+1/(2*(m+1)-3)))
chk("W^2 for C>=2", (4/C**2*m**2 + (1-4/C**2)*k**2) - (k**2+4/C**2*(m**2-k**2)))
# kappa_{m+1} formula
M1 = m+1
K1 = sp.symbols('K1', positive=True)
chk("second formula (50)", K1*(2*m+2+R*K1) - (R*K1**2+2*M1*K1))

# ---------- initial values m=3
for kk, (num, inside) in {2: (5*C, 20+4*C**2), 1: (8*C, 32+C**2)}.items():
    k3 = (9-kk**2)/(3+sp.sqrt(kk**2+4/C**2*(9-kk**2)))
    v = sp.simplify((k3 - num/(3*C+sp.sqrt(inside))).subs(C, sp.Rational(27,10)))
    print("  kappa_{3,%d}:" % kk, sp.N(v, 5))
    ok &= abs(sp.N(v, 30)) < 1e-25
k30 = 9/(3+sp.sqrt(4/C**2*9)); chk("kappa_{3,0}", sp.simplify(k30 - 3*C/(C+2)))
chk("beta_{3,2}", C*sp.diff(gpoly(3,2), C)/gpoly(3,2) - 1)
chk("beta_{3,1}", C*sp.diff(gpoly(3,1), C)/gpoly(3,1) - 2*C**2/(C**2+1))
chk("beta_{3,0}", C*sp.diff(gpoly(3,0), C)/gpoly(3,0) - (3*C**2+6)/(C**2+6))
# the six polynomial inequalities, re-derived
chk("k=2 lower: 20+4C^2-(5C-3C)^2 = 20", (20+4*C**2)-(5*C-3*C)**2 - 20)
chk("k=2 upper", (20*C-9*C)**2 - 9*(20+4*C**2) - (85*C**2-180))
# k=1 lower: 8C(C^2+1) <= 2C^2(3C+sqrt)  <=> 4(C^2+1)-3C^2 <= C sqrt(32+C^2)
chk("k=1 lower", C**2*(32+C**2) - (4*(C**2+1)-3*C**2)**2 - (24*C**2-16))
# k=1 upper: 2C^2(9C+3sqrt) <= 32C(C^2+1) <=> 3C sqrt <= 16(C^2+1)-9C^2
chk("k=1 upper", (16*(C**2+1)-9*C**2)**2 - 9*C**2*(32+C**2) - (40*C**4-64*C**2+256))
chk("k=0 lower", (3*C**2+6)*(C+2) - 3*C*(C**2+6) - 6*(C**2-2*C+2))
chk("k=0 upper", 4*C*(C**2+6) - (3*C**2+6)*(C+2) - (C**3-6*C**2+18*C-12))
p = C**3-6*C**2+18*C-12
print("  last polynomial at 2:", p.subs(C, 2), " derivative:", sp.factor(sp.diff(p, C)), "=", sp.expand(3*((C-2)**2+2)))
print("  40C^4-64C^2+256 discriminant in C^2:", 64**2-4*40*256)
print("  (3/2)^5 =", sp.Rational(3,2)**5, " 2^3 = 8")
print("ALL OK" if ok else "SOMETHING FAILED")

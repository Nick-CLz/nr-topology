#!/usr/bin/env python3
"""
Referee F3-monotone, script 1: EXACT / symbolic checks for Section 6
("Monotonicity in the square of the frequency") and for the remark
"A second proof" in Section 7 of paper/main.tex.

Everything here is computer algebra (sympy) -- no floating point.

  E1  recurrence in the proof of Lemma 6.1(i)
  E2  u(y;p) = 1
  E3  passage (i) -> (ii):  psi = u / sinh^p
  E4  W' = psi^2 and d_nu chi = -W/psi^2 (formal)
  E5  Faa di Bruno sign bookkeeping for exp(G) and for cosh(L), j <= 9
  E6  Fourier coefficients of  pi cosh(a(pi-theta)) / (a sinh(pi a))
  E7  the algebra behind  b = (p^2-nu) * (1/pi) int D/((s+p^2)(s+nu))
  E8  integer p = 1,2,3,4: closed forms in c = coth y; the equation;
      p = 1: the Herglotz formula of the remark, exactly, for all y and nu;
      p = 2,3,4: density on the cut is an explicit positive rational function
  E9  Legendre form of the equation with t = coth y
  E10 terminating case: integer p, formula below Lemma 2.1

Run time: a few seconds.
"""
import sys
import time
import sympy as sp

ok_all = True
T0 = time.time()


def report(name, ok, extra=""):
    global ok_all
    ok_all = ok_all and bool(ok)
    print(f"[{'ok' if ok else 'FAIL'}] {name} {extra}   ({time.time() - T0:.1f}s)", flush=True)


p, kap, l, y, nu, s = sp.symbols('p kappa l y nu s')

# ---------------------------------------------------------------- E1
rho = lambda L: p - kap - 2 * L
lhs1 = sp.expand((rho(l) - p) ** 2 - kap ** 2 - 4 * l * (l + kap))
lhs2 = sp.expand((rho(l - 1) + p) ** 2 - kap ** 2 - 4 * (p - l + 1) * (p - kap - l + 1))
report("E1a (rho_l-p)^2-kappa^2 = 4 l (l+kappa)", lhs1 == 0)
report("E1b (rho_{l-1}+p)^2-kappa^2 = 4 (p-l+1)(p-kappa-l+1)", lhs2 == 0)
ratio = ((-p + l - 1) * (kap - p + l - 1)) / ((kap + l) * l)
res = sp.simplify(l * (l + kap) * ratio - (p - l + 1) * (p - kap - l + 1))
report("E1c l(l+kappa) alpha_l - (p-l+1)(p-kappa-l+1) alpha_{l-1} = 0", res == 0)

# the same on the actual series: coefficient of e^{(rho_l+1)y} in
#   (e^y - e^-y) u'' - 2p (e^y + e^-y) u' + (p^2-kappa^2)(e^y-e^-y) u ,
# u = sum_l alpha_l e^{rho_l y}, for l = 0..8, as identities in (p, kappa)
N = 8
alpha = [sp.Integer(1)]
for L in range(1, N + 2):
    alpha.append(sp.factor(alpha[-1] * ((-p + L - 1) * (kap - p + L - 1)) / ((kap + L) * L)))
bad = 0
for L in range(0, N + 1):
    r_l = p - kap - 2 * L
    r_lm = p - kap - 2 * (L - 1)
    a_l = alpha[L]
    a_lm = alpha[L - 1] if L >= 1 else 0
    coeff = a_l * (r_l ** 2 - 2 * p * r_l + p ** 2 - kap ** 2) \
        + a_lm * (-(r_lm ** 2) - 2 * p * r_lm - (p ** 2 - kap ** 2))
    if sp.simplify(coeff) != 0:
        bad += 1
report("E1d coefficients of e^{(rho_l+1)y}, l=0..8, vanish identically in (p,kappa)", bad == 0)

# ---------------------------------------------------------------- E2
report("E2 alpha_l(kappa=p) = 0 for l=1..9, hence u(y;p) = 1",
       all(sp.simplify(a.subs(kap, p)) == 0 for a in alpha[1:]))

# ---------------------------------------------------------------- E3
# u = psi * S^p with S = sinh y, C = cosh y; differentiate with the chain rule
S_, C_ = sp.symbols('S C', positive=True)
ps0, ps1, ps2 = sp.symbols('psi0 psi1 psi2')  # psi, psi', psi''


def D(expr):
    """d/dy of a polynomial expression in psi0, psi1, S, C (S'=C, C'=S)"""
    return (sp.diff(expr, ps0) * ps1 + sp.diff(expr, ps1) * ps2
            + sp.diff(expr, S_) * C_ + sp.diff(expr, C_) * S_)


uexpr = ps0 * S_ ** p
u1 = D(uexpr)
u2 = D(u1)
eq_i = u2 - 2 * p * (C_ / S_) * u1 + (p ** 2 - kap ** 2) * uexpr
target = S_ ** p * (ps2 - (kap ** 2 + p * (p + 1) / S_ ** 2) * ps0)
d = sp.simplify(sp.expand(sp.powsimp(sp.expand((eq_i - target) / S_ ** p))).subs(C_, sp.sqrt(1 + S_ ** 2)))
report("E3 u''-2p coth u'+(p^2-k^2)u = sinh^p (psi''-(k^2+p(p+1)/sinh^2)psi)", d == 0, f"(difference: {d})")

# ---------------------------------------------------------------- E4
P = sp.Function('P')  # P(y, nu) = psi(y; sqrt(nu))
Q = sp.Function('Q')  # potential p(p+1)/sinh^2 y, independent of nu
W = P(y, nu) * sp.diff(P(y, nu), y, nu) - sp.diff(P(y, nu), y) * sp.diff(P(y, nu), nu)
Wp = sp.diff(W, y)
Pyy = (nu + Q(y)) * P(y, nu)
Pyy_nu = sp.diff(Pyy, nu)
Wp_sub = Wp.subs(sp.Derivative(P(y, nu), (y, 2), nu), Pyy_nu).subs(sp.Derivative(P(y, nu), (y, 2)), Pyy)
Wp_sub = sp.simplify(Wp_sub.doit())
report("E4a W' = psi^2 for W = psi d_nu psi' - psi' d_nu psi", sp.simplify(Wp_sub - P(y, nu) ** 2) == 0,
       f"(W' = {Wp_sub})")
chi = -sp.diff(P(y, nu), y) / P(y, nu)
report("E4b d_nu chi = -W/psi^2", sp.simplify(sp.diff(chi, nu) + W / P(y, nu) ** 2) == 0)

# ---------------------------------------------------------------- E5
t = sp.symbols('t')
J = 9
G = sp.Function('G')
g = sp.symbols('g1:%d' % (J + 1), positive=True)
Lf = sp.Function('L')
ls = sp.symbols('l1:%d' % (J + 1), positive=True)
Cc, Ss = sp.symbols('Ch Sh', positive=True)
okG = True
okL = True
nterms = []
eG = sp.exp(G(t))
cL = sp.cosh(Lf(t))
for j in range(1, J + 1):
    eG = sp.diff(eG, t)
    e = sp.expand(eG / sp.exp(G(t)))
    for i in range(J, 0, -1):
        e = e.subs(sp.Derivative(G(t), (t, i)), (-1) ** i * g[i - 1])
    e = sp.expand((-1) ** j * e)
    poly = sp.Poly(e, *g)
    okG = okG and all(c > 0 for c in poly.coeffs())
    nterms.append(sum(poly.coeffs()))
    cL = sp.diff(cL, t)
    f = cL
    for i in range(J, 0, -1):
        f = f.subs(sp.Derivative(Lf(t), (t, i)), (-1) ** i * ls[i - 1])
    f = f.subs({sp.cosh(Lf(t)): Cc, sp.sinh(Lf(t)): Ss})
    f = sp.expand((-1) ** j * f)
    polyL = sp.Poly(f, Cc, Ss, *ls)
    okL = okL and all(c > 0 for c in polyL.coeffs())
bell = [sp.bell(j) for j in range(1, J + 1)]
report("E5a monomials of (-1)^j d^j e^G / e^G all positive in g_i=(-1)^i G^(i), j<=9; count = Bell numbers",
       okG and nterms == bell, str(nterms))
report("E5b monomials of (-1)^j d^j cosh L all positive in (cosh L, sinh L, l_i=(-1)^i L^(i)), j<=9", okL)

# ---------------------------------------------------------------- E6
a, th = sp.symbols('a theta', positive=True)
kk = sp.symbols('k', integer=True)
# explicit antiderivative of cosh(a(pi-theta)) e^{-ik theta}
anti = sp.exp(-sp.I * kk * th) * (-a * sp.sinh(a * (sp.pi - th)) + sp.I * kk * sp.cosh(a * (sp.pi - th))) / (a ** 2 + kk ** 2)
chk = sp.simplify(sp.expand((sp.diff(anti, th) - sp.cosh(a * (sp.pi - th)) * sp.exp(-sp.I * kk * th)).rewrite(sp.exp)))
val = anti.subs(th, 2 * sp.pi) - anti.subs(th, 0)       # exp(-2 pi i k) = 1 for integer k
coef = sp.pi / (a * sp.sinh(sp.pi * a)) * val / (2 * sp.pi)
dcoef = sp.simplify(sp.expand((coef - 1 / (a ** 2 + kk ** 2)).rewrite(sp.exp)))
report("E6 (1/2pi) int_0^{2pi} [pi cosh(a(pi-th))/(a sinh(pi a))] e^{-ik th} dth = 1/(a^2+k^2), all integers k (a^2=s)",
       chk == 0 and dcoef == 0, f"(antiderivative check: {chk}; difference: {dcoef})")

# ---------------------------------------------------------------- E7
e7 = sp.simplify(p ** 2 / (s * (s + p ** 2)) - nu / (s * (s + nu)) - (p ** 2 - nu) / ((s + p ** 2) * (s + nu)))
report("E7a p^2/(s(s+p^2)) - nu/(s(s+nu)) = (p^2-nu)/((s+p^2)(s+nu))", e7 == 0)
e7b = sp.simplify(1 / (-s - nu) - 1 / (-s) - nu / (s * (s + nu)))
report("E7b 1/(t-nu)-1/t = nu/(s(s+nu)) for t=-s", e7b == 0)

# ---------------------------------------------------------------- E8
# integer p: with z = e^{-2y} = (c-1)/(c+1), c = coth y:
#   psi e^{kappa y} = 2^p (1-z)^{-p} sum_l a_l z^l =: R_p(kappa, c)   (rational)
#   chi = kappa + (c^2-1) d/dc log R_p        (because dc/dy = -(c^2-1))
#   psi'' = (kappa^2 + p(p+1)(c^2-1)) psi  becomes an identity for R_p
kp = sp.symbols('kappa')
c = sp.symbols('c', positive=True)
tau = sp.symbols('tau', positive=True)


def R_closed(pint):
    z = (c - 1) / (c + 1)
    tot = 0
    for L in range(0, pint + 1):
        tot += sp.rf(-pint, L) * sp.rf(kp - pint, L) / (sp.rf(kp + 1, L) * sp.factorial(L)) * z ** L
    return sp.factor(sp.simplify(2 ** pint * (1 - z) ** (-pint) * tot))


def Dy(expr):
    """d/dy for expressions in c (dc/dy = -(c^2-1))"""
    return -(c ** 2 - 1) * sp.diff(expr, c)


chis = {}
for pint in (1, 2, 3, 4):
    R = R_closed(pint)
    # psi = e^{-kappa y} R:  psi'' = e^{-kappa y}(kappa^2 R - 2 kappa R' + R'')
    resid = sp.simplify(kp ** 2 * R - 2 * kp * Dy(R) + Dy(Dy(R)) - (kp ** 2 + pint * (pint + 1) * (c ** 2 - 1)) * R)
    report(f"E8a p={pint}: psi = e^(-kappa y) * {R}  solves Lemma 6.1(ii)", resid == 0)
    chi_p = sp.together(kp - Dy(R) / R)
    chis[pint] = chi_p
    # density on the cut:  Im chi(i tau) = [chi(i tau) - chi(-i tau)]/(2i)
    im = sp.simplify((chi_p.subs(kp, sp.I * tau) - chi_p.subs(kp, -sp.I * tau)) / (2 * sp.I))
    absR2 = sp.simplify(sp.expand(R.subs(kp, sp.I * tau) * R.subs(kp, -sp.I * tau)))
    formula = 4 ** pint * tau / absR2
    report(f"E8b p={pint}: Im chi(-tau^2+i0) = 4^p tau / |psi(y; i tau)|^2", sp.simplify(im - formula) == 0)
    dens = sp.factor(sp.simplify(formula / tau))
    numd, dend = sp.fraction(dens)
    # after c = 1 + e (e>0) all coefficients in (tau, e) should be nonnegative
    e_ = sp.symbols('e', positive=True)
    pn = sp.Poly(sp.expand(numd.subs(c, 1 + e_)), tau, e_)
    pd = sp.Poly(sp.expand(dend.subs(c, 1 + e_)), tau, e_)
    sgn = 1 if pd.coeffs()[0] > 0 else -1
    pos = all(sgn * co > 0 for co in pd.coeffs()) and all(sgn * co > 0 for co in pn.coeffs())
    report(f"      4^p/|psi(y;i tau)|^2 = {dens};  manifestly positive for c>1, tau real", pos)
    # limits tau -> 0 and tau -> oo of 4^p/|psi|^2  (density ~ const*sqrt(s) at 0, ~ sqrt(s) at oo)
    lim0 = sp.simplify(sp.limit(dens, tau, 0))
    limoo = sp.simplify(sp.limit(dens, tau, sp.oo))
    psi0sq = sp.simplify(R.subs(kp, 0) ** 2)
    report(f"      tau->0: {lim0} = 4^p/psi(y;0)^2 > 0;  tau->oo: {limoo}",
           sp.simplify(lim0 - 4 ** pint / psi0sq) == 0 and limoo == 1)

# p = 1: full exact check of the representation, symbolic in c>1 and kappa>0
kpos = sp.symbols('k_', positive=True)
chi1 = chis[1]
report("E8c p=1: chi = kappa + (c^2-1)/(kappa+c)", sp.simplify(chi1 - (kp + (c ** 2 - 1) / (kp + c))) == 0)
half_line = lambda a_: sp.pi / (2 * a_)          # int_0^oo dtau/(tau^2+a^2), a>0
assert sp.simplify(sp.integrate(1 / (tau ** 2 + a ** 2), (tau, 0, sp.oo)) - half_line(a)) == 0


def int_two_poles(numer):
    """int_0^oo numer(tau^2)/((tau^2+c^2)(tau^2+k^2)) dtau for numer of degree <= 1 in tau^2,
    by partial fractions (checked symbolically)"""
    X = sp.symbols('X')
    nX = numer.subs(tau, sp.sqrt(X))
    A_ = sp.simplify(nX.subs(X, -c ** 2) / (kpos ** 2 - c ** 2))
    B_ = sp.simplify(nX.subs(X, -kpos ** 2) / (c ** 2 - kpos ** 2))
    pf = A_ / (X + c ** 2) + B_ / (X + kpos ** 2)
    assert sp.simplify(pf - nX / ((X + c ** 2) * (X + kpos ** 2))) == 0
    return A_ * half_line(c) + B_ * half_line(kpos)


I1 = int_two_poles(tau ** 2 + 1)
rhs = chi1.subs(kp, 0) + 2 * kpos ** 2 / sp.pi * I1
d1c = sp.simplify(rhs - chi1.subs(kp, kpos))
report("E8d p=1: chi(y;nu) = chi(y;0) + (nu/pi) int_0^oo 4^p sqrt(s)|psi(y;i sqrt s)|^-2/(s(s+nu)) ds, exact for all y, nu>0",
       d1c == 0, f"(difference: {d1c})")
b1 = sp.simplify(c - chi1)
report("E8e p=1: b = p coth y - chi = (1-nu)/(c+sqrt(nu)), i.e. G_y(nu) = 1/(c+sqrt(nu))",
       sp.simplify(b1 - (1 - kp ** 2) / (kp + c)) == 0)
# and G_y(nu) = int rho_y(s)/(s+nu) ds with rho_y = sqrt(s)/(pi (s+c^2)):
I2 = 2 / sp.pi * int_two_poles(tau ** 2)
report("E8f p=1: int_0^oo rho_y(s)/(s+nu) ds = 1/(c+sqrt(nu)),  rho_y(s) = 4^p sqrt(s)/(pi (s+p^2)|psi|^2) = sqrt(s)/(pi(s+c^2))",
       sp.simplify(I2 - 1 / (c + kpos)) == 0)

# ---------------------------------------------------------------- E9
tvar = sp.symbols('t')
F = sp.Function('F')
lhs = (1 - tvar ** 2) * sp.diff((1 - tvar ** 2) * sp.diff(F(tvar), tvar), tvar)
rhs = (kap ** 2 + p * (p + 1) * (tvar ** 2 - 1)) * F(tvar)
legendre = (1 - tvar ** 2) * sp.diff(F(tvar), tvar, 2) - 2 * tvar * sp.diff(F(tvar), tvar) \
    + (p * (p + 1) - kap ** 2 / (1 - tvar ** 2)) * F(tvar)
report("E9 with t=coth y the equation of Lemma 6.1(ii) is the associated Legendre equation (degree p, order kappa)",
       sp.simplify((lhs - rhs) / (1 - tvar ** 2) - legendre) == 0)

# ---------------------------------------------------------------- E10
E = sp.symbols('E', positive=True)  # E = e^{y}
okT = True
for m in (1, 2, 3, 4, 5, 6):
    for k in range(0, m + 1):
        hk = sum(sp.binomial(m, L) * sp.binomial(m, L + k) * E ** (m - k - 2 * L) for L in range(0, m - k + 1))
        ser = sum(sp.rf(-m, L) * sp.rf(k - m, L) / (sp.rf(k + 1, L) * sp.factorial(L)) * E ** (-2 * L) for L in range(0, m + 1))
        const = (-1) ** k * sp.rf(-m, k) / sp.factorial(k)
        if const <= 0 or sp.simplify(sp.expand(hk - const * E ** (m - k) * ser)) != 0:
            okT = False
report("E10 integer p=m<=6, 0<=k<=m: h_k = sum_l binom(m,l)binom(m,l+k)e^{(m-k-2l)y} = (positive const) * u(.;k)", okT)

print("\nALL EXACT CHECKS PASSED" if ok_all else "\nSOME EXACT CHECK FAILED")
sys.exit(0 if ok_all else 1)

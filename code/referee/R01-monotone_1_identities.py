"""R01-monotone_1_identities.py -- EXACT (computer algebra) checks of the identities of Section 6.

 A. Lemma lem:ode(i): the coefficient of e^{(rho_l+1)y}, the two brackets, the recurrence.
 B. Lemma lem:ode(ii): passage from the u-equation to the psi-equation.
 C. (eq:psiinf): (1-w)^{-p} F(w;kappa) = 1 + p(p+1)/(kappa+1) w + O(w^2); the same for the y- and
    kappa-derivatives.
 D. W' = psi^2 and d/dnu chi = -W/psi^2 for any solution family of psi'' = (nu + V(y)) psi.
 E. Faa di Bruno: sign pattern of d^j/dnu^j e^G and of d^j/dnu^j (cosh L - 1), orders 1..10.
 F. u(y;p) = 1;  the closed form of b for p = 1;  b(0+;nu) = 0 (Gauss).
 G. t = coth y turns the psi-equation into the associated Legendre equation.
 H. integer p: u(.;k) = k!/(p(p-1)...(p-k+1)) h_k with the finite sum for h_k given after Lemma lem:hk.
"""
import sympy as sp

ok_all = True


def report(name, ok):
    global ok_all
    ok_all = ok_all and bool(ok)
    print(("PASS  " if ok else "FAIL  ") + name)


p, kappa, l, y, w, nu = sp.symbols('p kappa l y w nu')

# ---------------- A ----------------
rho = lambda L: p - kappa - 2 * L
al, alm = sp.symbols('alpha_l alpha_lm1')
# equation times 2 sinh y = e^y - e^{-y}:
#   (e^y - e^-y)(u'' + (p^2-kappa^2)u) - 2p (e^y + e^-y) u'
# contribution of alpha_l e^{rho_l y} to e^{(rho_l+1)y}:  (rho_l^2 + p^2 - kappa^2) - 2 p rho_l
# contribution of alpha_{l-1} e^{rho_{l-1} y} to e^{(rho_{l-1}-1)y} = e^{(rho_l+1)y}: -(rho^2+p^2-kappa^2) - 2 p rho
cl = (rho(l) ** 2 + p ** 2 - kappa ** 2) - 2 * p * rho(l)
clm = -(rho(l - 1) ** 2 + p ** 2 - kappa ** 2) - 2 * p * rho(l - 1)
report("A1 bracket of alpha_l      = (rho_l-p)^2-kappa^2 = 4 l (l+kappa)",
       sp.expand(cl - ((rho(l) - p) ** 2 - kappa ** 2)) == 0 and sp.expand(cl - 4 * l * (l + kappa)) == 0)
report("A2 bracket of alpha_{l-1}  = -[(rho_{l-1}+p)^2-kappa^2] = -4 (p-l+1)(p-kappa-l+1)",
       sp.expand(clm + ((rho(l - 1) + p) ** 2 - kappa ** 2)) == 0
       and sp.expand(clm + 4 * (p - l + 1) * (p - kappa - l + 1)) == 0)
ratio = (-p + l - 1) * (kappa - p + l - 1) / ((kappa + l) * l)      # alpha_l/alpha_{l-1} from (eq:u)
report("A3 recurrence: l(l+kappa) ratio - (p-l+1)(p-kappa-l+1) = 0",
       sp.simplify(l * (l + kappa) * ratio - (p - l + 1) * (p - kappa - l + 1)) == 0)
# the Pochhammer ratio itself
a_l = lambda L: sp.rf(-p, L) * sp.rf(kappa - p, L) / (sp.rf(kappa + 1, L) * sp.factorial(L))
okA4 = True
for L in range(1, 9):
    okA4 = okA4 and sp.simplify(a_l(L) / a_l(L - 1) - ratio.subs(l, L)) == 0
report("A4 alpha_l/alpha_{l-1} from the Pochhammer symbols, l = 1..8", okA4)
# full check of the ODE on the series, coefficient by coefficient (coefficient of e^{(rho_L+1)y}
# in 2 sinh(y) * [u'' - 2p coth(y) u' + (p^2-kappa^2) u], with the actual Pochhammer coefficients)
x = sp.symbols('x', positive=True)          # x = e^{y}
okA5 = True
for L in range(0, 13):
    coef = a_l(L) * cl.subs(l, L) + (a_l(L - 1) * clm.subs(l, L) if L >= 1 else 0)
    okA5 = okA5 and sp.simplify(coef) == 0
report("A5 coefficient of e^{(rho_L+1)y} in 2 sinh(y)*(u-equation) vanishes, L = 0..12", okA5)
# and a direct substitution of a truncated series for numerical parameters (exact rationals):
# the residual must consist of the single truncation term e^{(rho_N-1)y}
okA6 = True
for (pv, kv) in [(sp.Rational(7, 3), sp.Rational(1, 2)), (sp.Rational(5, 2), sp.Rational(9, 4)), (3, 0), (4, 6)]:
    N = 6
    us = sum(a_l(L).subs({p: pv, kappa: kv}) * x ** (pv - kv - 2 * L) for L in range(N + 1))
    Dy_ = lambda f: sp.expand(x * sp.diff(f, x))   # d/dy
    res = sp.expand((x - 1 / x) * (Dy_(Dy_(us)) + (pv ** 2 - kv ** 2) * us) - 2 * pv * (x + 1 / x) * Dy_(us))
    res = sp.expand(res / x ** (pv - kv - 2 * N - 1))
    okA6 = okA6 and sp.diff(res, x) == 0
report("A6 truncated series (N=6) for 4 rational (p,kappa): only the truncation term survives", okA6)

# ---------------- B ----------------
psi = sp.Function('psi')(y)
uu = psi * sp.sinh(y) ** p
lhs = sp.diff(uu, y, 2) - 2 * p * sp.coth(y) * sp.diff(uu, y) + (p ** 2 - kappa ** 2) * uu
target = sp.sinh(y) ** p * (sp.diff(psi, y, 2) - (kappa ** 2 + p * (p + 1) / sp.sinh(y) ** 2) * psi)
diffB = sp.simplify((lhs - target).rewrite(sp.exp))
report("B  u-equation = sinh^p(y) * [psi'' - (kappa^2 + p(p+1)/sinh^2 y) psi]", diffB == 0)

# ---------------- C ----------------
ser = sp.series((1 - w) ** (-p) * (1 + a_l(1) * w + a_l(2) * w ** 2), w, 0, 2).removeO()
report("C1 (1-w)^{-p}F = 1 + p(p+1)/(kappa+1) w + O(w^2)",
       sp.simplify(ser - (1 + p * (p + 1) / (kappa + 1) * w)) == 0)
# consistency with the psi-equation: psi = e^{-kappa y}(1 + c w), w=e^{-2y}:  (kappa+2)^2 c = kappa^2 c + 4p(p+1)
c = sp.symbols('c')
solc = sp.solve(sp.Eq((kappa + 2) ** 2 * c, kappa ** 2 * c + 4 * p * (p + 1)), c)[0]
report("C2 the same coefficient from the psi-equation", sp.simplify(solc - p * (p + 1) / (kappa + 1)) == 0)

# ---------------- D ----------------
V = sp.Function('V')(y)
Psi = sp.Function('Psi')(y, nu)
Wr = Psi * sp.diff(Psi, nu, y) - sp.diff(Psi, y) * sp.diff(Psi, nu)
dW = sp.diff(Wr, y)
# impose Psi_yy = (nu+V) Psi and its nu-derivative
rule_yy = (nu + V) * Psi
dW = dW.subs(sp.Derivative(Psi, (y, 2), nu), sp.diff(rule_yy, nu)).subs(sp.Derivative(Psi, nu, (y, 2)), sp.diff(rule_yy, nu))
dW = dW.subs(sp.Derivative(Psi, (y, 2)), rule_yy)
report("D1 W' = psi^2 for W = psi d_nu psi' - psi' d_nu psi", sp.simplify(dW - Psi ** 2) == 0)
chi = -sp.diff(Psi, y) / Psi
report("D2 d_nu chi = -W/psi^2", sp.simplify(sp.diff(chi, nu) + Wr / Psi ** 2) == 0)
report("D3 Riccati: chi' = chi^2 - (nu+V)",
       sp.simplify(sp.diff(chi, y).subs(sp.Derivative(Psi, (y, 2)), rule_yy) - (chi ** 2 - (nu + V))) == 0)

# ---------------- E ----------------
okE1 = True
okE2 = True
t = sp.symbols('t')
G = sp.Function('G')(t)
Lf = sp.Function('L')(t)
JMAX = 10
g = sp.symbols('g1:%d' % (JMAX + 1), positive=True)      # g_i stands for (-1)^i G^{(i)} > 0
lam = sp.symbols('lam1:%d' % (JMAX + 1), positive=True)  # lam_i stands for (-1)^i L^{(i)} > 0
ch, sh = sp.symbols('ch sh', positive=True)               # cosh L, sinh L >= 0
eG = sp.exp(G)
cur = eG
curL = sp.cosh(Lf)
for j in range(1, JMAX + 1):
    cur = sp.diff(cur, t)
    expr = sp.expand(cur / eG)
    for i in range(JMAX, 0, -1):
        expr = expr.subs(sp.Derivative(G, (t, i)), (-1) ** i * g[i - 1])
    poly = sp.Poly(sp.expand((-1) ** j * expr), *g)
    okE1 = okE1 and all(cf > 0 for cf in poly.coeffs())
    # number of terms = number of integer partitions of j, sum of coefficients = Bell number
    okE1 = okE1 and sum(poly.coeffs()) == sp.bell(j) and len(poly.coeffs()) == sp.npartitions(j)
    # weights: every monomial has total weight j
    for mon in poly.monoms():
        okE1 = okE1 and sum((i + 1) * e for i, e in enumerate(mon)) == j
    curL = sp.diff(curL, t)
    exprL = sp.expand(curL)
    for i in range(JMAX, 0, -1):
        exprL = exprL.subs(sp.Derivative(Lf, (t, i)), (-1) ** i * lam[i - 1])
    exprL = exprL.subs({sp.cosh(Lf): ch, sp.sinh(Lf): sh})
    polyL = sp.Poly(sp.expand((-1) ** j * exprL), *(lam + (ch, sh)))
    okE2 = okE2 and all(cf > 0 for cf in polyL.coeffs())
report("E1 (-1)^j d^j e^G / e^G is a polynomial with positive coefficients in g_i=(-1)^i G^(i), weight j, j<=10", okE1)
report("E2 (-1)^j d^j (cosh L - 1) has positive coefficients in (-1)^i L^(i), cosh L, sinh L, j<=10", okE2)

# ---------------- F ----------------
report("F1 alpha_l(kappa=p) = 0 for l=1..8, hence u(y;p)=1",
       all(sp.simplify(a_l(L).subs(kappa, p)) == 0 for L in range(1, 9)))
# p = 1: u = e^{(1-kappa)y}(1 + (1-kappa)/(1+kappa) w),  b = (1-kappa^2) tanh y/(1+kappa tanh y)
u1 = sp.exp((1 - kappa) * y) * (1 + (1 - kappa) / (1 + kappa) * sp.exp(-2 * y))
b1 = sp.diff(sp.log(u1), y)
report("F2 p=1: b = (1-nu) tanh y / (1 + sqrt(nu) tanh y)",
       sp.simplify((b1 - (1 - kappa ** 2) * sp.tanh(y) / (1 + kappa * sp.tanh(y))).rewrite(sp.exp)) == 0)
# Gauss: F_w(1)/F(1) = ab/(c-a-b-1) = (p-kappa)/2, hence b(0+) = (p-kappa) - 2 (p-kappa)/2 = 0
a_, b_, c_ = -p, kappa - p, kappa + 1
report("F3 b(0+;nu)=0: ab/(c-a-b-1) = (p-kappa)/2", sp.simplify(a_ * b_ / (c_ - a_ - b_ - 1) - (p - kappa) / 2) == 0)

# ---------------- G ----------------
tt = sp.symbols('t')
X = sp.Function('X')(tt)
# d/dy = (1-t^2) d/dt  for t = coth y
Dy = lambda f: (1 - tt ** 2) * sp.diff(f, tt)
eq_psi = Dy(Dy(X)) - (kappa ** 2 + p * (p + 1) * (tt ** 2 - 1)) * X          # 1/sinh^2 = t^2-1
legendre = sp.diff((1 - tt ** 2) * sp.diff(X, tt), tt) + (p * (p + 1) - kappa ** 2 / (1 - tt ** 2)) * X
report("G  psi-equation = (1-t^2) * associated Legendre operator (degree p, order kappa), t=coth y",
       sp.simplify(eq_psi - (1 - tt ** 2) * legendre) == 0)

# ---------------- H ----------------
okH = True
for m in range(1, 7):
    for k in range(0, m + 1):
        hk = sum(sp.binomial(m, L) * sp.binomial(m, L + k) * x ** (m - k - 2 * L) for L in range(0, m - k + 1))
        uk = sum(a_l(L).subs({p: m, kappa: k}) * x ** (m - k - 2 * L) for L in range(0, m + 1))
        const = sp.factorial(k) / sp.prod([m - i for i in range(k)])
        okH = okH and sp.simplify(uk - const * hk) == 0 and const > 0
report("H  integer p=m<=6: u(.;k) = k!/(m(m-1)...(m-k+1)) * h_k, 0<=k<=m", okH)

print()
print("ALL PASS" if ok_all else "SOME CHECK FAILED")

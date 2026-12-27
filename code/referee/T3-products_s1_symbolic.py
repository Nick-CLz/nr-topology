# Independent symbolic check of Step 1, the splitting, (siglam) and the form Omega = x sigma E
# for Proposition 9.7.  Everything is derived from the definitions (S, A, omega, G).
import sympy as sp

x, nu = sp.symbols('x nu', positive=True)
t = 1 - x**2


def zero_radical(expr, Ss, rs):
    """Decide expr == 0 where expr is rational in x, nu, r_j and the independent radicals S_j,
    S_j^2 = 1-(1-r_j^2)x^2 : reduce numerator modulo these relations."""
    num, den = sp.fraction(sp.together(expr))
    num = sp.expand(num)
    for S, r in zip(Ss, rs):
        rel = S**2 - (1 - (1 - r**2) * x**2)
        num = sp.rem(sp.Poly(num, S), sp.Poly(rel, S)).as_expr()
        num = sp.expand(num)
    return sp.simplify(num) == 0


def D(expr, Ss, rs):
    """total x-derivative, with S_j' = -(1-r_j^2) x / S_j"""
    d = sp.diff(expr, x)
    for S, r in zip(Ss, rs):
        d += sp.diff(expr, S) * (-(1 - r**2) * x / S)
    return d


# ---- the radical relation itself, from an honest sqrt
r0 = sp.symbols('r0', positive=True)
Shon = sp.sqrt(1 - (1 - r0**2) * x**2)
print("S' formula from honest sqrt:", sp.simplify(sp.diff(Shon, x) + (1 - r0**2) * x / Shon) == 0)

# ---- kappa(zeta; m x) = m A(x) with zeta = 2 r
m = sp.symbols('m', positive=True)
C = 2 * r0
W = sp.sqrt((m * x)**2 + sp.Integer(4) / C**2 * (m**2 - (m * x)**2))
kap = (m**2 - (m * x)**2) / (m + W)
A0 = r0 * t / (r0 + Shon)
vals = [{r0: sp.Rational(1, 7), x: sp.Rational(2, 5), m: 9}, {r0: sp.Rational(9, 5), x: sp.Rational(7, 8), m: 11},
        {r0: 1, x: sp.Rational(1, 3), m: 8}, {r0: 2, x: 1, m: 8}, {r0: 2, x: 0, m: 8}]
print("kappa(2r;mx) - m A(x) at sample points (exact simplification):",
      [sp.simplify((kap - m * A0).subs(v)) for v in vals])

for J in (1, 2, 3):
    rs = sp.symbols('r1:%d' % (J + 1), positive=True)
    Ss = sp.symbols('S1:%d' % (J + 1), positive=True)
    A = [r * t / (r + S) for r, S in zip(rs, Ss)]
    u = [r / S for r, S in zip(rs, Ss)]
    sig = [1 + w for w in u]
    lamj = [1 + r for r in rs]
    lam = sum(lamj)
    s = sum(sig)
    ok1 = all(zero_radical(D(A[j], Ss, rs) / A[j] + x * sig[j] / t, Ss, rs) for j in range(J))
    ok2 = all(zero_radical(D(sig[j], Ss, rs) - x * u[j] * (1 - u[j]**2) / t, Ss, rs) for j in range(J))
    ok3 = all(zero_radical((1 - u[j]**2) / t - (1 - rs[j]**2) / Ss[j]**2, Ss, rs) for j in range(J))
    ok3b = all(zero_radical((1 - rs[j]**2) * t - (Ss[j]**2 - rs[j]**2), Ss, rs) for j in range(J))
    F = sp.prod(A)
    omega = (nu - x) * F
    domega = D(omega, Ss, rs)
    ok4 = zero_radical(domega / F + 1 + (nu - x) * x * s / t, Ss, rs)
    G = -domega - lam * x * omega
    ok5 = zero_radical(G / F - (1 + (nu - x) * x * (s / t - lam)), Ss, rs)
    print("J=%d: A'/A %s, sigma' %s, (1-u^2)/t %s, (1-r^2)t %s, omega' %s, G %s" % (J, ok1, ok2, ok3, ok3b, ok4, ok5))
    Gform = F * (1 + (nu - x) * x * (s / t - lam))
    lhs = -t * D(Gform, Ss, rs) / F
    rhs1 = x * s - (nu - 2 * x) * (s - lam * t) + x**2 * (nu - x) * (
        (s**2 - sum(a**2 * (2 - b) for a, b in zip(sig, u))) / t - lam * s)
    # check at the level of logarithmic derivative to keep expression small
    dlogF = sum(-x * a / t for a in sig)
    br = 1 + (nu - x) * x * (s / t - lam)
    dsig = sum(x * b * (1 - b**2) / t for b in u)
    dbr = (nu - 2 * x) * (s / t - lam) + (nu - x) * x * (dsig / t + 2 * x * s / t**2)
    lhs2 = -t * (dlogF * br + dbr)
    # treat u_j as free symbols: identity is polynomial in u_j
    U = sp.symbols('U1:%d' % (J + 1), positive=True)
    sub = dict(zip(u, U))
    lhs3 = lhs2.subs(sub)
    rhs3 = rhs1.subs(sub)
    ok6 = sp.simplify(sp.together(lhs3 - rhs3)) == 0
    Om = [x * sig[j] - (nu - 2 * x) * (sig[j] - lamj[j] * t)
          - x**2 * (nu - x) * sig[j] * (sig[j] * (1 - u[j]) / t + lamj[j]) for j in range(J)]
    X = {}
    for i in range(J):
        for j in range(J):
            if i != j:
                X[i, j] = x**2 * (nu - x) * (sig[i] * (sig[j] / t - lamj[j]) + sig[j] * (sig[i] / t - lamj[i]))
    rhs_split = sum(Om) + sp.Rational(1, 2) * sum(X.values())
    ok7 = sp.simplify(sp.together((rhs_split - rhs1).subs(sub))) == 0
    print("      -tG'/F formula %s, splitting with factor 1/2 over ordered pairs %s" % (ok6, ok7))
    if J <= 2:
        ok8 = zero_radical(lhs - rhs_split, Ss, rs)
        print("      direct check from the definition of G (radicals reduced) %s" % ok8)

# --- (siglam)
r, S = sp.symbols('r S', positive=True)
sg = 1 + r / S
la = 1 + r
e1 = sg - la * t - ((1 + r) * x**2 + r * (1 - S) / S)
e2 = sg - la * t - (1 + r) * x**2 * (S + r) * (1 + S - r) / (S * (1 + S))
print("siglam first equality:", sp.simplify(e1) == 0, " second:", zero_radical(e2, [S], [r]))
# --- Omega = x sigma E
B1 = (1 + r) * (1 - r / (1 + S))
B2 = 1 + r + (1 - r**2) / S**2
E = 1 - (nu - 2 * x) * x * B1 - x * (nu - x) * B2
uu = r / S
Om = x * sg - (nu - 2 * x) * (sg - la * t) - x**2 * (nu - x) * sg * (sg * (1 - uu) / t + la)
print("Omega = x sigma E:", zero_radical(Om - x * sg * E, [S], [r]))
print("identity 2+2u+u-u^3=(1+u)^2(2-u):", sp.expand((1 + r)**2 * (2 - r) - (2 + 2 * r + r - r**3)) == 0)

# --- Step 4 lower bound identity:  Omega_i + X_ij/2 - RHS  = -(nu-2x)(sig_i-lam_i t) + x^2(nu-x) sig_i u_i^2/t
ri, rj, ui, uj = sp.symbols('ri rj ui uj', positive=True)
si, sj, li, lj = 1 + ui, 1 + uj, 1 + ri, 1 + rj
Omi = x * si - (nu - 2 * x) * (si - li * t) - x**2 * (nu - x) * si * (si * (1 - ui) / t + li)
Xij = x**2 * (nu - x) * (si * (sj / t - lj) + sj * (si / t - li))
RHS = x * si - x**2 * (nu - x) * si * ((1 - sj) / t + li + lj / 2 + li * sj / (2 * si))
print("Step 4 identity:", sp.simplify(sp.together(Omi + Xij / 2 - RHS + (nu - 2 * x) * (si - li * t)
                                                  - x**2 * (nu - x) * si * ui**2 / t)) == 0)

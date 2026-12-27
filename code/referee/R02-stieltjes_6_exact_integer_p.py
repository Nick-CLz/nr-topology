"""R02-stieltjes, script 6: EXACT (sympy) verification of Lemma lem:stieltjes for integer p = 1,...,5,
by a route different from the one in the paper (partial fractions instead of the keyhole contour).

For integer p the series (eq:u) terminates and
    psi(y;kappa) = 2^p e^{-kappa y} P(kappa; c) / (kappa+1)_p,      c = coth y > 1,
with a polynomial P, monic of degree p in kappa.  The script verifies with exact computer algebra:

 E1. the equation psi'' = (kappa^2 + p(p+1)/sinh^2 y) psi, kappa a symbol (so: complex kappa);
 E2. the Wronskian identity eq:wronski, as an identity of rational functions of (tau, w), kappa = i tau;
 E3. P(.;c) is a Hurwitz polynomial for every c > 1 (all zeros in Re kappa < 0): the Hurwitz
     determinants are polynomials in c - 1 with nonnegative coefficients and positive constant term
     (or have no root in (1,oo), by exact root counting);
 E4. the final formula.  With Q(s) = P(i sqrt s) P(-i sqrt s) = prod_j (s + kappa_j^2) the density is
         rho_y(s) = sqrt(s) prod_{i<p} (s+i^2) / (pi Q(s)),
     and by E3 and int_0^oo sqrt(s) ds/((s+a)(s+nu)) = pi/(sqrt a + sqrt nu) (principal roots, sqrt(kappa_j^2) = -kappa_j):
         (p^2-nu) int_0^oo rho_y(s)/(s+nu) ds = (p^2-kappa^2) sum_j A_j/(kappa - kappa_j),   kappa = sqrt(nu),
         A_j = prod_{i<p} (i^2 - kappa_j^2) / Q'(-kappa_j^2).
     The sum over the zeros kappa_j of P is evaluated exactly as a trace on the companion matrix of P
     and compared with  b = p c - kappa + (d/dy P)/P,  d/dy c = -(c^2-1).
     p <= 3: c is a symbol; p = 4, 5: c in {11/10, 3/2, 4, 25}.
"""
import time
import sympy as sp

t0 = time.time()
kappa, w, c, tau, s, r, e = sp.symbols('kappa w c tau s r e')

def Fpoly(p, kap):
    return sum(sp.rf(-p, l) * sp.rf(kap - p, l) / (sp.rf(kap + 1, l) * sp.factorial(l)) * w ** l for l in range(0, p + 1))

def Dop(f, kap):
    # d/dy acting on  e^{-kap y} f(w),  w = e^{-2y}, written on the coefficient f
    return -kap * f - 2 * w * sp.diff(f, w)

for p in range(1, 6):
    psit = (1 - w) ** (-p) * Fpoly(p, kappa)                       # psi = 2^p e^{-kappa y} psit
    # E1
    res = Dop(Dop(psit, kappa), kappa) - (kappa ** 2 + 4 * p * (p + 1) * w / (1 - w) ** 2) * psit
    e1 = sp.simplify(sp.together(res)) == 0
    # E2
    a = psit.subs(kappa, sp.I * tau); b_ = psit.subs(kappa, -sp.I * tau)
    da = Dop(a, sp.I * tau); db = Dop(b_, -sp.I * tau)
    e2 = sp.simplify(sp.together(a * db - da * b_ - 2 * sp.I * tau)) == 0
    # the polynomial P
    P = sp.factor(sp.simplify(sp.rf(kappa + 1, p) * psit.subs(w, (c - 1) / (c + 1))))
    P = sp.Poly(sp.expand(P), kappa)
    assert P.degree() == p and P.LC() == 1
    coeffs = P.all_coeffs()                                         # a_0 = 1, a_1, ..., a_p (polynomials in c)
    # E3: Hurwitz determinants
    def a_(i):
        return coeffs[i] if 0 <= i <= p else sp.Integer(0)
    Hm = sp.Matrix(p, p, lambda i, j: a_(2 * (j + 1) - (i + 1)))
    e3 = True; how = []
    for k in range(1, p + 1):
        d = sp.expand(Hm[:k, :k].det())
        dd = sp.Poly(sp.expand(d.subs(c, 1 + e)), e)
        cf = dd.all_coeffs()
        if all(x >= 0 for x in cf) and cf[-1] > 0:
            how.append('coeff')
        else:
            pc = sp.Poly(d, c)
            nroots = pc.count_roots(1, sp.oo)
            ok = (nroots == 0) and d.subs(c, 2) > 0
            how.append('sturm' if ok else 'FAIL')
            e3 = e3 and ok
    # E4
    Pe = P.as_expr()
    Qs = sp.Poly(sp.expand((Pe.subs(kappa, r) * Pe.subs(kappa, -r))), r)
    # even polynomial in r: substitute r^2 = -s
    Qexpr = sum(cf * (-s) ** (mon[0] // 2) for mon, cf in Qs.terms())
    assert all(mon[0] % 2 == 0 for mon, _ in Qs.terms())
    Qprime = sp.diff(Qexpr, s)
    dPdy = -(c ** 2 - 1) * sp.diff(Pe, c)
    def check_formula(cval):
        sub = (lambda x: x) if cval is None else (lambda x: x.subs(c, cval))
        cf = [sub(x) for x in coeffs]
        # companion matrix of P (monic)
        M = sp.zeros(p, p)
        for i in range(p - 1):
            M[i + 1, i] = 1
        for i in range(p):
            M[i, p - 1] = -cf[p - i]
        I = sp.eye(p)
        M2 = M * M
        num = I
        for i in range(1, p):
            num = num * (i * i * I - M2)
        Qp_poly = sp.Poly(sub(Qprime), s)
        den = sp.zeros(p, p)
        for mon, cfq in Qp_poly.terms():
            den += cfq * (-M2) ** mon[0]
        A = num * den.inv()
        lhs = (p * p - kappa ** 2) * (A * (kappa * I - M).inv()).trace()
        rhs = p * (c if cval is None else cval) - kappa + sub(dPdy) / sub(Pe)
        return sp.simplify(sp.together(lhs - rhs)) == 0
    if p <= 3:
        e4 = check_formula(None); e4how = "symbolic c"
    else:
        e4 = all(check_formula(v) for v in [sp.Rational(11, 10), sp.Rational(3, 2), sp.Integer(4), sp.Integer(25)])
        e4how = "c in {11/10, 3/2, 4, 25}"
    print("p=%d: P = %s" % (p, sp.sstr(sp.collect(Pe, kappa))))
    print("      E1 (ODE, symbolic kappa): %s | E2 (Wronskian = 2 i tau 4^p): %s | E3 (Hurwitz for all c>1): %s %s | E4 (Stieltjes formula, %s): %s   [%.1f s]"
          % (e1, e2, e3, how, e4how, e4, time.time() - t0))

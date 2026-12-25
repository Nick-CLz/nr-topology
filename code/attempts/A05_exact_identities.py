"""A05_exact_identities.py -- EXACT (sympy, rational arithmetic) checks of the structural identities used in A05.

(E1) Rodrigues/Laplace identity:  [w^k] (X + (u/2)(w + 1/w))^m = m!/(m+k)! * u^k * P_m^{(k)}(X)   (mod u^2 = X^2 - 1)
(E2) consequence:  h_k(y) = 2^m m!/(m+k)! * sinh(y)^(m-k) * P_m^{(k)}(coth y),  checked as an identity of Laurent
     polynomials in q = e^y  (multiply through by (2 sinh y)^(m-k) etc.)
(E3) p_k(x) = sum_b C(m,b) C(m,b+k) x^b:  leading coefficient C(m,k), next coefficient C(m,k) * m(m-k)/(k+1)
     (so the sum of the a_{k,i} = -roots is m(m-k)/(k+1)); p_k palindromic.
(E4) ODE  h_k'' - 2 m coth(y) h_k' + (m^2 - k^2) h_k = 0   (as Laurent polynomial identity after multiplying by sinh y)
(E5) Riccati for N_k = m - k - h_k'/h_k:  N' = N^2 + 2 (k + m eps) N - 2 m (m-k) eps,  eps = coth y - 1
     (equivalent to E4; checked independently as a polynomial identity)
(E6) three-term recurrence  (m+k+1) h_{k+1} + 2k cosh(y) h_k - (m-k+1) h_{k-1} = 0
(E7) the zeros of p_k are real, negative, simple and interlace those of p_{k+1}  (Sturm sequences / exact root isolation)
(E8) second differences of d_k = (1-k/n) cosh((m-k) tau):  n D_j = 2 (u+1)(cosh tau - 1) cosh(u tau) + 2 sinh(tau) sinh(u tau), u = m-j
"""
import sympy as sp

q, X, w, x = sp.symbols('q X w x')
ok_all = True

def h_poly(m, k):
    """h_k as a Laurent polynomial in q = e^y."""
    return sum(sp.binomial(m, b) * sp.binomial(m, b + k) * q ** (2 * b + k - m) for b in range(m - k + 1))

for m in range(1, 9):
    P = sp.legendre(m, X)
    for k in range(0, m + 1):
        # ---- E1: coefficient of w^k of (X + (u/2)(w+1/w))^m, as polynomial in X and u, reduced mod u^2 = X^2-1
        u = sp.Symbol('u')
        expr = sp.expand((X + (u / 2) * (w + 1 / w)) ** m * w ** m)          # polynomial in w
        ck = sp.Poly(expr, w).coeff_monomial(w ** (m + k))
        ck = sp.expand(ck)
        # reduce mod u^2 - (X^2-1): write ck = sum_j a_j(X) u^j
        pc = sp.Poly(ck, u)
        red = 0
        for (j,), a in pc.terms():
            red += a * (X ** 2 - 1) ** (j // 2) * u ** (j % 2)
        rhs = sp.Rational(sp.factorial(m), sp.factorial(m + k)) * sp.diff(P, X, k)
        rhs_pc = sp.expand(rhs * (X ** 2 - 1) ** (k // 2)) * u ** (k % 2)
        e1 = sp.expand(red - rhs_pc) == 0
        # ---- E2: with X = coth y = (q^2+1)/(q^2-1), sinh y = (q^2-1)/(2q)
        cothy = (q ** 2 + 1) / (q ** 2 - 1)
        sinhy = (q ** 2 - 1) / (2 * q)
        rhs2 = 2 ** m * sp.Rational(sp.factorial(m), sp.factorial(m + k)) * sinhy ** (m - k) * sp.diff(P, X, k).subs(X, cothy)
        e2 = sp.simplify(sp.together(h_poly(m, k) - rhs2)) == 0
        # ---- E3
        pk = sp.Poly(sum(sp.binomial(m, b) * sp.binomial(m, b + k) * x ** b for b in range(m - k + 1)), x)
        co = pk.all_coeffs()
        e3 = (co[0] == sp.binomial(m, k)) and (co == co[::-1])
        if m - k >= 1:
            e3 = e3 and (sp.Rational(co[1], co[0]) == sp.Rational(m * (m - k), k + 1))
        # ---- E4 (y-derivative = q d/dq)
        h = h_poly(m, k)
        d1 = sp.expand(q * sp.diff(h, q)); d2 = sp.expand(q * sp.diff(d1, q))
        e4 = sp.expand((d2 + (m ** 2 - k ** 2) * h) * (q ** 2 - 1) - 2 * m * (q ** 2 + 1) * d1) == 0
        # ---- E5: N = m-k - d1/h ; N' = q dN/dq ; identity times h^2 (q^2-1)
        N = (m - k) - d1 / h
        eps = cothy - 1
        e5 = sp.simplify(sp.together(q * sp.diff(N, q) - (N ** 2 + 2 * (k + m * eps) * N - 2 * m * (m - k) * eps))) == 0
        # ---- E6
        e6 = True
        if 1 <= k <= m:
            hp = h_poly(m, k + 1) if k + 1 <= m else 0
            e6 = sp.expand((m + k + 1) * hp + k * (q + 1 / q) * h - (m - k + 1) * h_poly(m, k - 1)) == 0
        good = e1 and e2 and e3 and e4 and e5 and e6
        ok_all = ok_all and good
        if not good:
            print("FAIL at m,k =", m, k, (e1, e2, e3, e4, e5, e6))
print("E1-E6 (m = 1..8, all k): all identities hold exactly:", ok_all)

# ---- E7: exact real-root counting and interlacing
ok7 = True
for m in range(2, 13):
    roots_prev = None
    for k in range(0, m):
        pk = sp.Poly(sum(sp.binomial(m, b) * sp.binomial(m, b + k) * x ** b for b in range(m - k + 1)), x)
        nreal = sp.Poly(pk, x).count_roots(-sp.oo, 0)          # number of real roots in (-oo, 0], Sturm (with multiplicity counted once)
        sqf = sp.gcd(pk, pk.diff(x)).degree() == 0              # squarefree  => simple roots
        ok7 = ok7 and (nreal == m - k) and sqf
        iso = pk.intervals(eps=sp.Rational(1, 10 ** 12))        # disjoint rational isolating intervals
        rts = [iv[0] for iv in iso]
        if roots_prev is not None:
            # strict interlacing: between consecutive roots of p_{k-1} lies exactly one root of p_k
            a = roots_prev                                    # isolating intervals for k-1 (sorted)
            for i, (lo, hi) in enumerate(rts):
                ok7 = ok7 and (a[i][1] < lo) and (hi < a[i + 1][0])
        roots_prev = rts
print("E7 (m = 2..12): p_k has m-k simple negative roots, interlacing those of p_{k-1} (exact isolation):", ok7)

# ---- E8
tau, uu, nn = sp.symbols('tau u n', positive=True)
d = lambda u_: (u_ + 1) / nn * sp.cosh(u_ * tau)          # d_k with u = m-k : c_k = (n-k)/n = (u+1)/n
lhs = nn * (d(uu + 1) - 2 * d(uu) + d(uu - 1))
rhs = 2 * (uu + 1) * (sp.cosh(tau) - 1) * sp.cosh(uu * tau) + 2 * sp.sinh(tau) * sp.sinh(uu * tau)
print("E8: n*D_j formula:", sp.simplify(sp.expand((lhs - rhs).rewrite(sp.exp))) == 0)

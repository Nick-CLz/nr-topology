"""B01_identities.py -- EXACT (sympy, rational/symbolic) checks of the algebra used in the blow-up proof.

For n = 3..12 (m = n-1), k = 1..m, with the homogeneous polynomials
    Ghat_k(t,u,w) = sum_b  m!/((b+k)! b! (m-2b-k)!) (t w)^b (u+t)^(m-2b-k)
we verify symbolically:
 (1) Fourier form: coefficient of z^(-k) in (H+1+x xb - xb z - x/z)^m is (-1)^k x^k Ghat_k(x xb, 1+H, 1).
 (2) Ghat_k is homogeneous of degree m-k in (t,u,w); all coefficients of Ghat_k are >= 0 (hence also those
     of d/dt Ghat_k), and the b=0 part is C(m,k)(u+t)^(m-k).
 (3) boundary values: Ghat_k(t,u,0) = C(m,k)(u+t)^(m-k)  [S_alpha],  Ghat_k(t,0,0) = C(m,k) t^(m-k)  [S_inf],
     Ghat_k(0,u,w) = C(m,k) u^(m-k)  [power sums].
 (4) scaling identity (one summand):  (lam a)^k Ghat_k(lam^2 a ab, 1+H, 1)
                                        = lam^(2m-k) a^k Ghat_k(a ab, (1+H)/lam^2, 1/lam^2).
 (5) chart change:  Ghat_k(sig, alpha, eps) = alpha^(m-k) Ghat_k(sig/alpha, 1, eps/alpha).
 (6) on a regular n-gon z_j = c w^j the functions F_k and Psi_k vanish identically in the parameters
     (sum_j w^(jk) = 0 checked exactly in Q[X]/(Phi_n)).
Everything is exact; no floating point.  Runtime: a few seconds.
"""
import sympy as sp

t, u, w, H, lam, x, xb, z, al, ep, sig, a, ab = sp.symbols('t u w H lam x xb z alpha eps sigma a ab')


def Ghat(m, k, T, U, W):
    return sum(sp.Integer(sp.factorial(m)) / (sp.factorial(b + k) * sp.factorial(b) * sp.factorial(m - 2 * b - k))
               * (T * W) ** b * (U + T) ** (m - 2 * b - k) for b in range((m - k) // 2 + 1))


ok_all = True
for n in range(3, 13):
    m = n - 1
    res = {i: True for i in range(1, 7)}
    # (1) Fourier form
    A = H + 1 + x * xb
    P = sp.expand((A * z - xb * z ** 2 - x) ** m)          # = z^m (A - xb z - x/z)^m
    Pz = sp.Poly(P, z)
    for k in range(1, m + 1):
        coeff = Pz.coeff_monomial(z ** (m - k))             # coefficient of z^(-k) in (A - xb z - x/z)^m
        target = (-1) ** k * x ** k * Ghat(m, k, x * xb, 1 + H, 1)
        res[1] &= sp.expand(coeff - target) == 0
        G = sp.expand(Ghat(m, k, t, u, w))
        # (2) homogeneity, sign of coefficients
        res[2] &= sp.expand(Ghat(m, k, lam * t, lam * u, lam * w) - lam ** (m - k) * G) == 0
        pol = sp.Poly(G, t, u, w)
        res[2] &= all(c > 0 for c in pol.coeffs())
        res[2] &= all(sum(mon) == m - k for mon in pol.monoms())
        # (3) boundary values
        res[3] &= sp.expand(Ghat(m, k, t, u, 0) - sp.binomial(m, k) * (u + t) ** (m - k)) == 0
        res[3] &= sp.expand(Ghat(m, k, t, 0, 0) - sp.binomial(m, k) * t ** (m - k)) == 0
        res[3] &= sp.expand(Ghat(m, k, 0, u, w) - sp.binomial(m, k) * u ** (m - k)) == 0
        # (4) scaling identity
        lhs = (lam * a) ** k * Ghat(m, k, lam ** 2 * a * ab, 1 + H, 1)
        rhs = lam ** (2 * m - k) * a ** k * Ghat(m, k, a * ab, (1 + H) / lam ** 2, 1 / lam ** 2)
        res[4] &= sp.simplify(sp.expand(lhs - rhs)) == 0
        # (5) chart change
        res[5] &= sp.simplify(sp.expand(Ghat(m, k, sig, al, ep) - al ** (m - k) * Ghat(m, k, sig / al, 1, ep / al))) == 0
    # (6) F_k and Psi_k vanish on polygons for all parameters: sum_j w^(jk) = 0 in Q(w), 1 <= k <= n-1
    X = sp.symbols('X')
    Phi = sp.Poly(sp.cyclotomic_poly(n, X), X)
    for k in range(1, m + 1):
        s = sp.Poly(sum(X ** ((j * k) % n) for j in range(n)), X)
        res[6] &= s.rem(Phi).is_zero
    print(f"n={n}: (1) Fourier form {res[1]}  (2) homogeneous, coefficients > 0 {res[2]}  (3) boundary systems {res[3]}"
          f"  (4) scaling identity {res[4]}  (5) chart change {res[5]}  (6) power sums of polygon vanish {res[6]}")
    ok_all &= all(res.values())
print("ALL EXACT CHECKS PASSED" if ok_all else "SOME CHECK FAILED")

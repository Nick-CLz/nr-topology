"""S4-index-structure_identities.py -- EXACT (sympy) checks of the algebraic identities used in Section 9
(sec:degree) of paper/main.tex.  a_j and conj(a_j) are independent commuting symbols a_j, b_j.

 (A) E_k of eq:Epoly equals (-1)^k * [coefficient of z^{-k}] of f_x(z) = sum_j (H + (z-x_j)(1/z - conj x_j))^m
     (Lemma lem:fourier), n = 2..6.
 (B) equivariance Phi_k(lambda a) = lambda^k Phi_k(a) for |lambda| = 1 (a -> lambda a, b -> b/lambda), all real (eps,s).
 (C) the three sides of the square: s = 0, eps = 0, s = 1.
 (D) the identity behind Lemma lem:rank:
        E_k(rho a; H) = rho^(2m-k) (1+delta)^(m-k) Phi_k(a; eps, s),  eps = 1/(1+H), delta = (1+H)/rho^2, s = delta/(1+delta)
     as an identity in a, b (NOT only for |a| = 1), rho, H.
 (E) d_x E[i x] = (i k E_k)_k   (Euler identity for the weight of the S^1 action).
 (F) n = 3:  E_1 = 2 sum x_j (H+1+|x_j|^2),  E_2 = sum x_j^2   (the system S_{H+1} up to the factor 2).
 (G) conjugation and permutation symmetry of Phi; homogeneity of F (eq:Ffamily).
 (H) c_m(O(1)+...+O(m)) = m! h^m: coefficient of h^m in prod (1 + k h).
"""
import sys
import time
from math import factorial

import sympy as sp

t0 = time.time()
ok_all = True


def check(name, cond):
    global ok_all
    ok_all &= bool(cond)
    print(('PASS ' if cond else 'FAIL ') + name)


def gam(m, k, b):
    return sp.Integer(factorial(m)) / (factorial(b) * factorial(b + k) * factorial(m - 2 * b - k))


def Fk(a, b, k, kappa, delta):
    n = len(a)
    m = n - 1
    return sum(a[j] ** k * sum(gam(m, k, q) * kappa ** q * (a[j] * b[j]) ** q * (delta + a[j] * b[j]) ** (m - 2 * q - k)
                               for q in range((m - k) // 2 + 1)) for j in range(n))


def Phik(a, b, k, eps, s):
    n = len(a)
    m = n - 1
    return sum(a[j] ** k * sum(gam(m, k, q) * eps ** q * (s * (1 - s)) ** q * (a[j] * b[j]) ** q
                               * (s + (1 - s) * a[j] * b[j]) ** (m - 2 * q - k)
                               for q in range((m - k) // 2 + 1)) for j in range(n))


H, eps, s, rho, lam, z, kappa, delta = sp.symbols('H eps s rho lambda z kappa delta')

for n in range(2, 7):
    m = n - 1
    a = sp.symbols('a1:%d' % (n + 1))
    b = sp.symbols('b1:%d' % (n + 1))
    E = [Fk(a, b, k, 1, H + 1) for k in range(1, m + 1)]
    Phi = [Phik(a, b, k, eps, s) for k in range(1, m + 1)]

    # (A) Fourier coefficients; one point suffices (the system is a sum over points), do it for the generic point a1
    f1 = sp.expand((H + (z - a[0]) * (1 / z - b[0])) ** m * z ** m)      # polynomial in z, degree 2m
    P = sp.Poly(f1, z)
    okA = True
    for k in range(1, m + 1):
        coeff = P.coeff_monomial(z ** (m - k))                           # coefficient of z^{-k} of f
        # single-point E_k: a^k sum_b gam ...  (the n-point formula with exponent m, one point)
        sgl = a[0] ** k * sum(gam(m, k, q) * (a[0] * b[0]) ** q * (H + 1 + a[0] * b[0]) ** (m - 2 * q - k)
                              for q in range((m - k) // 2 + 1))
        okA &= sp.expand(coeff - (-1) ** k * sgl) == 0
    check('(A) n=%d: E_k = (-1)^k [z^-k] f_x' % n, okA)

    # (B) equivariance
    subs = {a[j]: lam * a[j] for j in range(n)}
    subs.update({b[j]: b[j] / lam for j in range(n)})
    okB = all(sp.expand(sp.simplify(Phi[k - 1].subs(subs, simultaneous=True) - lam ** k * Phi[k - 1])) == 0
              for k in range(1, m + 1))
    check('(B) n=%d: Phi_k(lambda a) = lambda^k Phi_k(a)' % n, okB)

    # (C) sides
    okC = True
    for k in range(1, m + 1):
        bk = sp.binomial(m, k)
        okC &= sp.expand(Phi[k - 1].subs(s, 0) - bk * sum(a[j] ** k * (a[j] * b[j]) ** (m - k) for j in range(n))) == 0
        okC &= sp.expand(Phi[k - 1].subs(s, 1) - bk * sum(a[j] ** k for j in range(n))) == 0
        okC &= sp.expand(Phi[k - 1].subs(eps, 0)
                         - bk * sum(a[j] ** k * (s + (1 - s) * a[j] * b[j]) ** (m - k) for j in range(n))) == 0
    check('(C) n=%d: sides s=0 (S_inf), s=1 (power sums), eps=0 (S_alpha)' % n, okC)

    # (D) identity of Lemma lem:rank, for arbitrary a (not only on the sphere)
    epsv = 1 / (1 + H)
    delv = (1 + H) / rho ** 2
    sv = delv / (1 + delv)
    okD = True
    xs = [rho * a[j] for j in range(n)]
    xb = [rho * b[j] for j in range(n)]
    for k in range(1, m + 1):
        lhs = Fk(xs, xb, k, 1, H + 1)
        rhs = rho ** (2 * m - k) * (1 + delv) ** (m - k) * Phik(a, b, k, epsv, sv)
        okD &= sp.simplify(sp.together(lhs - rhs)) == 0
    check('(D) n=%d: E_k(rho a;H) = rho^(2m-k)(1+delta)^(m-k) Phi_k(a;eps,s) for ALL a in C^n' % n, okD)

    # (E) Euler identity: d_x E_k [i x] = i k E_k
    okE = True
    for k in range(1, m + 1):
        d = sum(sp.I * a[j] * sp.diff(E[k - 1], a[j]) - sp.I * b[j] * sp.diff(E[k - 1], b[j]) for j in range(n))
        okE &= sp.expand(d - sp.I * k * E[k - 1]) == 0
    check('(E) n=%d: d_xE[ix] = (i k E_k)' % n, okE)

    # (G) symmetries and homogeneity
    okG = True
    swap = {a[j]: b[j] for j in range(n)}
    swap.update({b[j]: a[j] for j in range(n)})
    for k in range(1, m + 1):
        conjPhi = sum(b[j] ** k * sum(gam(m, k, q) * eps ** q * (s * (1 - s)) ** q * (a[j] * b[j]) ** q
                                      * (s + (1 - s) * a[j] * b[j]) ** (m - 2 * q - k)
                                      for q in range((m - k) // 2 + 1)) for j in range(n))
        okG &= sp.expand(Phi[k - 1].subs(swap, simultaneous=True) - conjPhi) == 0
        perm = {a[j]: a[(j + 1) % n] for j in range(n)}
        perm.update({b[j]: b[(j + 1) % n] for j in range(n)})
        okG &= sp.expand(Phi[k - 1].subs(perm, simultaneous=True) - Phi[k - 1]) == 0
        Fgen = Fk(a, b, k, kappa, delta)
        Fsc = Fk([lam * q for q in a], [lam * q for q in b], k, lam ** 2 * kappa, lam ** 2 * delta)
        okG &= sp.expand(Fsc - lam ** (2 * m - k) * Fgen) == 0
        # eq:PhiF
        okG &= sp.simplify(sp.together(Phik(a, b, k, eps, delta / (1 + delta))
                                       - (1 + delta) ** (-(m - k)) * Fk(a, b, k, eps * delta, delta))) == 0
    check('(G) n=%d: conjugation, permutation, homogeneity of F, eq:PhiF' % n, okG)

# (F) n = 3
a = sp.symbols('a1:4')
b = sp.symbols('b1:4')
E1 = sp.expand(Fk(a, b, 1, 1, H + 1))
E2 = sp.expand(Fk(a, b, 2, 1, H + 1))
check('(F) n=3: E_1 = 2 sum x(H+1+|x|^2)', sp.expand(E1 - 2 * sum(a[j] * (H + 1 + a[j] * b[j]) for j in range(3))) == 0)
check('(F) n=3: E_2 = sum x^2', sp.expand(E2 - sum(a[j] ** 2 for j in range(3))) == 0)
alpha = sp.symbols('alpha')
S1 = sum(a[j] * (alpha + a[j] * b[j]) ** (2 - 1) for j in range(3))
S2 = sum(a[j] ** 2 * (alpha + a[j] * b[j]) ** 0 for j in range(3))
check('(F) n=3: (E_1, E_2) = (2 S_1, S_2) of S_alpha at alpha = H+1',
      sp.expand(E1 - 2 * S1.subs(alpha, H + 1)) == 0 and sp.expand(E2 - S2.subs(alpha, H + 1)) == 0)
# n = 3: Phi does not depend on eps at all
Phi3 = [sp.expand(Phik(a, b, k, eps, s)) for k in (1, 2)]
check('(F) n=3: Phi(.;eps,s) is independent of eps', all(sp.diff(p, eps) == 0 for p in Phi3))

# (H) top Chern class
h = sp.symbols('h')
for m in range(1, 9):
    c = sp.Poly(sp.expand(sp.prod([1 + k * h for k in range(1, m + 1)])), h).coeff_monomial(h ** m)
    ok_all &= (c == factorial(m))
check('(H) c_m(O(1)+...+O(m)) = m! h^m for m = 1..8', ok_all)

print('ALL PASS' if ok_all else 'SOME FAILED', ' (exact symbolic; %.1f s)' % (time.time() - t0))
sys.exit(0 if ok_all else 1)

#!/usr/bin/env python3
"""
Referee R08-topneg, script 2.

Part I (EXACT, integer / rational arithmetic at random Gaussian-rational points; n = 6..40).
 For x_j = (p_j + i q_j)/d and rational H >= -1 (including H = -1 exactly):
 (1) E_k(x;H) is computed from its DEFINITION, as (-1)^k times the coefficient of z^{-k} of the Laurent
     polynomial sum_j (H + (z - x_j)(1/z - conj x_j))^m, by repeated multiplication of Laurent polynomials
     with Gaussian-integer coefficients (independently of the coefficients gamma_{k,l});
 (2) the right-hand side of (eq:EPsi), ||x||^k D^{m-k} (1+c)^{l_k} Psi_k(a;beta,s), is evaluated exactly
     from (eq:Psi) and the chart of Section 9.6 (||x||^k a_j^k = x_j^k and |a_j|^2 = |x_j|^2/||x||^2 are
     Gaussian rationals); the two sides must agree EXACTLY for every k = 1..m;
 (3) the inverse formulas of the chart recover ||x||^2, D and H exactly; 0 <= beta < 1, 0 < s < 1, and
     beta = 0 exactly when H = -1;
 (4) the Laurent polynomial has degree <= m (no terms of order > m by construction of the product), and
     the coefficient of z^{+k} is the complex conjugate of that of z^{-k}.

Part II (NUMERICAL, mpmath 80 digits).
 (5) regular n-gons (random labelling, rotation, radius): E_k = 0 for every real H (also H < -1), and
     Psi_k = 0 for (beta,s) in the closed square, corners included.

No file is read or written.  Run time: about 10 s.
"""
from fractions import Fraction as Fr
from math import factorial
import random
import mpmath as mp

random.seed(20261227)

def gamma(m, k, l):
    return factorial(m) // (factorial(l) * factorial(l + k) * factorial(m - 2 * l - k))

# ---- Gaussian integers / rationals as pairs ----
def gmul(u, v):
    return (u[0] * v[0] - u[1] * v[1], u[0] * v[1] + u[1] * v[0])

def gpow(u, k):
    r = (1, 0)
    for _ in range(k):
        r = gmul(r, u)
    return r

def laurent_power_sum(X, A, d, m):
    """sum_j (A_j - d*conj(X_j) z - d*X_j / z)^m  as dict exponent -> Gaussian integer  (this is d^{2m} * P(z))"""
    total = {}
    for Xj, Aj in zip(X, A):
        tri = {0: (Aj, 0), 1: (-d * Xj[0], d * Xj[1]), -1: (-d * Xj[0], -d * Xj[1])}
        poly = {0: (1, 0)}
        for _ in range(m):
            new = {}
            for e1, c1 in poly.items():
                for e2, c2 in tri.items():
                    pr = gmul(c1, c2)
                    old = new.get(e1 + e2, (0, 0))
                    new[e1 + e2] = (old[0] + pr[0], old[1] + pr[1])
            poly = new
        for e, cf in poly.items():
            old = total.get(e, (0, 0))
            total[e] = (old[0] + cf[0], old[1] + cf[1])
    return total

ok = True
cases = 0
for n in (6, 7, 8, 9, 10, 11, 12, 13, 16, 21, 30, 40):
    m = n - 1
    for (d, span) in ((1, 3), (7, 9), (50, 4)):        # ||x|| of order 5, 2, 0.1
        X = [(random.randint(-span, span), random.randint(-span, span)) for _ in range(n)]
        if n == 7:
            X[0] = (0, 0); X[2] = X[1]                 # a point at the origin, a repeated point
        if all(v == (0, 0) for v in X):
            X[0] = (1, 2)
        N = Fr(sum(v[0] ** 2 + v[1] ** 2 for v in X), d * d)          # ||x||^2
        for h in (-d * d, -d * d + 1, -((d * d) // 2), 0, 3 * d * d + 2, 1000 * d * d):   # H = h/d^2 >= -1
            H = Fr(h, d * d)
            assert H >= -1
            A = [h + d * d + v[0] ** 2 + v[1] ** 2 for v in X]        # d^2 (H + 1 + |x_j|^2)
            lp = laurent_power_sum(X, A, d, m)
            # (4) degree and reality
            ok = ok and all(abs(e) <= m for e in lp)
            ok = ok and all(lp.get(e, (0, 0)) == (lp.get(-e, (0, 0))[0], -lp.get(-e, (0, 0))[1]) for e in range(1, m + 1))
            # chart
            D = 1 + H + N
            beta = (1 + H) / D
            c = N / D ** 2
            s = c / (1 + c)
            ok = ok and (0 <= beta < 1) and (0 < s < 1) and ((beta == 0) == (H == -1))
            cc = s / (1 - s)
            ok = ok and (cc == c) and ((1 - beta) / cc == D) and ((1 - beta) ** 2 / cc == N) and (beta * (1 - beta) / cc == 1 + H)
            for k in range(1, m + 1):
                L = (m - k) // 2
                cf = lp.get(-k, (0, 0))
                E_def = (Fr((-1) ** k * cf[0], d ** (2 * m)), Fr((-1) ** k * cf[1], d ** (2 * m)))
                re = Fr(0); im = Fr(0)
                for v in X:
                    t = Fr(v[0] ** 2 + v[1] ** 2, d * d) / N                      # |a_j|^2
                    inner = sum(gamma(m, k, l) * s ** l * (1 - s) ** (L - l) * t ** l * (beta + (1 - beta) * t) ** (m - 2 * l - k)
                                for l in range(L + 1))
                    xk = gpow(v, k)                                               # d^k x_j^k = ||x||^k a_j^k d^k
                    re += Fr(xk[0], d ** k) * inner
                    im += Fr(xk[1], d ** k) * inner
                fac = D ** (m - k) * (1 + c) ** L
                rhs = (fac * re, fac * im)
                good = (E_def == rhs)
                ok = ok and good
                cases += 1
                if not good:
                    print("MISMATCH", n, k, d, H)
print(f"Part I  (EXACT): eq:EPsi, chart and inverse, {cases} cases (n = 6..40, every k, H >= -1 incl. H = -1): "
      f"{'all identities hold exactly' if ok else 'FAILURE'}")

# ---------------- Part II ----------------
mp.mp.dps = 80

def E_numeric(x, H, m):
    M = 2 * m + 3
    vals = []
    for t in range(M):
        z = mp.expjpi(mp.mpf(2 * t) / M)
        vals.append(sum((H + abs(z - xj) ** 2) ** m for xj in x))
    return [(-1) ** k * sum(vals[t] * mp.expjpi(mp.mpf(2 * t * k) / M) for t in range(M)) / M for k in range(1, m + 1)]

def Psi(a, beta, s, m):
    out = []
    for k in range(1, m + 1):
        L = (m - k) // 2
        tot = mp.mpc(0)
        for aj in a:
            t = abs(aj) ** 2
            tot += aj ** k * sum(gamma(m, k, l) * s ** l * (1 - s) ** (L - l) * t ** l * (beta + (1 - beta) * t) ** (m - 2 * l - k)
                                 for l in range(L + 1))
        out.append(tot)
    return out

worstE = mp.mpf(0); worstP = mp.mpf(0)
for n in (3, 4, 5, 6, 9, 12):
    m = n - 1
    perm = list(range(n)); random.shuffle(perm)
    phi = mp.mpf(random.uniform(0, 6.28))
    for R in (mp.mpf('0.2'), mp.mpf(1), mp.mpf('3.5')):
        x = [R * mp.expj(phi + 2 * mp.pi * perm[j] / n) for j in range(n)]
        for H in (mp.mpf(-7), mp.mpf('-1.5'), mp.mpf(-1), mp.mpf('-0.4'), mp.mpf(0), mp.mpf(5)):
            E = E_numeric(x, H, m)
            size = sum((abs(H) + (1 + abs(v)) ** 2) ** m for v in x)
            worstE = max(worstE, max(abs(e) for e in E) / size)
    a = [mp.expj(phi + 2 * mp.pi * perm[j] / n) / mp.sqrt(n) for j in range(n)]
    for beta in (0, mp.mpf('0.3'), 1):
        for s in (0, mp.mpf('0.6'), 1):
            worstP = max(worstP, max(abs(p) for p in Psi(a, mp.mpf(beta), mp.mpf(s), m)))
print(f"Part II (NUMERICAL, 80 digits): regular n-gons, n = 3..12: max |E_k|/size over real H (incl. H < -1) = "
      f"{mp.nstr(worstE, 3)};  max |Psi_k| on the closed square incl. corners = {mp.nstr(worstP, 3)}")
tol = mp.mpf(10) ** -70
print("ALL PASS" if (ok and worstE < tol and worstP < tol) else "SOME CHECK FAILED")

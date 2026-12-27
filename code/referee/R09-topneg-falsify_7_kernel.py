"""R09-topneg-falsify, part 7: the pair kernel for small n.

usage:  python3 R09-topneg-falsify_7_kernel.py exact [n1 n2 ...]     (default 5 6 7)
        python3 R09-topneg-falsify_7_kernel.py numeric [n1 n2 ...]   (default 3 4 5 6 7)

"exact" (EXACT arithmetic, independent of the interval computation of the paper
and of its theorem on cosine sums).  With m = n-1 let T(C) be the symmetric
Toeplitz matrix of order m with entries 1/m (diagonal) and
beta_k(C)/(m^2-k^2) = C g_k'(C)/(g_k(C)(m^2-k^2)), 1 <= k < m.
 (1) T(C) is positive definite for all C > 0:  T(C) is centrosymmetric and
     splits into two blocks (symmetric and antisymmetric vectors).  Their
     determinants are rational functions of C with denominators that are
     products of the g_k (positive for C > 0).  Sturm's theorem shows that the
     numerators have no zero in (0,oo); so no eigenvalue changes its sign, and
     T(2) is positive definite (exact leading minors).
 (2) P_i(theta) = sum_{|k|<m} c_k (m^2-k^2)^{2i} e^{ik theta} > 0 for all theta
     and all i >= 1:  for i <= i0 by Sturm's theorem in x = cos theta, and for
     i > i0 because 2 sum_{1<=k<m} c_k (1-k^2/m^2)^{2i} < 1 (decreasing in i).
 By (1), (2), the theorem of Fejer and Riesz and Schur's product theorem,
     V(C1,C2,theta) = F_n(theta)
         + sum_{i>=1} 1/(2i)! sum_{|k|<m} c_k (m^2-k^2)^{2i} P_k^{2i} e^{ik theta} > 0
 (the argument of Section 9.2 of the paper, which I checked by hand).  With
 Propositions prop:criterion and prop:negative (ii) this proves Theorem
 thm:negshift for these n and H >= -1.
"numeric": minimum of V(C1,C2,theta)/(cosh(m tau)-1) over C1 > C2 > 0, theta,
 which shows the margin; also the kernels of the limit systems s = 1.
"""
import os
for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS", "MKL_NUM_THREADS"):
    os.environ.setdefault(_v, "1")
import math
import sys
import time
from fractions import Fraction

t00 = time.time()
mode = sys.argv[1] if len(sys.argv) > 1 else "exact"
ns = [int(v) for v in sys.argv[2:]]


def gam(m, k, l):
    return math.factorial(m) // (math.factorial(l) * math.factorial(l + k) * math.factorial(m - 2 * l - k))


if mode == "exact":
    import sympy as sp
    from sympy.polys.matrices import DomainMatrix

    X = sp.symbols("X")
    K = sp.QQ.frac_field(X)
    C = K.gens[0]
    for n in (ns or [5, 6, 7]):
        t0 = time.time()
        m = n - 1
        t = [K(sp.Rational(1, m))]
        for k in range(1, m):
            g = K(0); gp = K(0)
            for l in range((m - k) // 2 + 1):
                e = m - 2 * l - k
                g += gam(m, k, l) * C ** e
                if e:
                    gp += gam(m, k, l) * e * C ** (e - 1)
            t.append(C * gp / g / (m * m - k * k))
        q = m // 2
        # basis e_i + e_{m-1-i} (i < q), and e_q if m is odd; e_i - e_{m-1-i}
        sym_basis = [((i, 1), (m - 1 - i, 1)) for i in range(q)] + ([((q, 1),)] if m % 2 else [])
        ant_basis = [((i, 1), (m - 1 - i, -1)) for i in range(q)]
        ok = True
        for name, basis in (("symmetric", sym_basis), ("antisymmetric", ant_basis)):
            r = len(basis)
            M = [[sum((sa * sb * t[abs(i - j)] for (i, sa) in u for (j, sb) in v), K(0)) for v in basis] for u in basis]
            D = DomainMatrix(M, (r, r), K).det()
            num = sp.Poly(sp.numer(sp.together(K.to_sympy(D))), X)
            den = sp.Poly(sp.denom(sp.together(K.to_sympy(D))), X)
            if den.eval(1) < 0:
                num, den = -num, -den
            # powers of X are positive on (0,oo)
            cn = num.all_coeffs()
            z = 0
            while cn[-1] == 0:
                cn.pop(); z += 1
            num0 = sp.Poly(cn, X)
            nroots = num0.count_roots(0, None)
            allpos_den = all(c >= 0 for c in den.all_coeffs())
            # T(2) positive definite on this block: exact leading minors
            t2 = [sp.Rational(1, m)]
            for k in range(1, m):
                g = sum(gam(m, k, l) * sp.Integer(2) ** (m - 2 * l - k) for l in range((m - k) // 2 + 1))
                gp = sum(gam(m, k, l) * (m - 2 * l - k) * sp.Integer(2) ** (m - 2 * l - k)
                         for l in range((m - k) // 2 + 1))
                t2.append(sp.Rational(gp, g * (m * m - k * k)))
            M2 = sp.Matrix(r, r, lambda a, b: sum(sa * sb * t2[abs(i - j)] for (i, sa) in basis[a] for (j, sb) in basis[b]))
            minors = [M2[:s, :s].det() for s in range(1, r + 1)]
            good = (nroots == 0 and allpos_den and num0.eval(2) > 0 and all(v > 0 for v in minors))
            ok &= good
            mn = min(float(num0.eval(v) * v ** z / den.eval(v)) for v in
                     [sp.Rational(i, 20) for i in range(1, 400)])
            print("n=%d  (1) %-13s block of order %d: det = X^%d N(X)/Den(X), deg N = %d, zeros of N in [0,oo): %d, coefficients of Den >= 0: %s, "
                  "leading minors at C=2 positive: %s;  min of det on a grid %.3e -> %s"
                  % (n, name, r, z, num0.degree(), nroots, allpos_den, all(v > 0 for v in minors), mn, "OK" if good else "FAILS"))
        # (2)
        c = [Fraction(n - k, n) for k in range(m + 1)]
        i0 = 1
        while 2 * sum(c[k] * Fraction(m * m - k * k, m * m) ** (2 * i0) for k in range(1, m)) >= 1:
            i0 += 1
        bad = []
        x = sp.symbols("x")
        for i in range(1, i0):
            P = sp.Integer(m) ** (4 * i) + 2 * sum(sp.Rational(n - k, n) * sp.Integer(m * m - k * k) ** (2 * i) * sp.chebyshevt(k, x)
                                                  for k in range(1, m))
            P = sp.Poly(sp.expand(P * n), x)
            if P.count_roots(-1, 1) != 0 or P.eval(0) <= 0:
                bad.append(i)
        ok &= not bad
        print("n=%d  (2) P_i > 0 on the circle for 1 <= i < %d by Sturm: %s; for i >= %d: 2 sum c_k (1-k^2/m^2)^{2i} <= %.6f < 1"
              % (n, i0, "all" if not bad else "FAILS for i = %s" % bad, i0,
                 float(2 * sum(c[k] * Fraction(m * m - k * k, m * m) ** (2 * i0) for k in range(1, m)))))
        print("n=%d  => kernel V > 0 for all C1 > C2 > 0 and all theta: %s   (%.1f s)" % (n, "PROVED (exact)" if ok else "NOT PROVED", time.time() - t0))

else:
    import numpy as np
    from scipy.optimize import minimize

    rng = np.random.default_rng(77)

    def logg(n, lc):
        """log g_k(C), k = 0..m, for arrays lc = log C (shape (N,)) -> (N,m+1)."""
        m = n - 1
        out = np.empty((lc.size, m + 1))
        for k in range(m + 1):
            terms = np.array([math.log(gam(m, k, l)) + (m - 2 * l - k) * lc for l in range((m - k) // 2 + 1)])
            mx = terms.max(axis=0)
            out[:, k] = mx + np.log(np.exp(terms - mx).sum(axis=0))
        return out

    for n in (ns or [3, 4, 5, 6, 7]):
        t0 = time.time()
        m = n - 1
        ck = 1 - np.arange(m + 1) / n
        kk = np.arange(1, m + 1)

        def ratio(l2, tau, th):
            """V / (cosh(m tau)-1) at log C2 = l2, tau = log(C1/C2) > 0."""
            Lk = logg(n, l2 + tau) - logg(n, l2)
            F = 1 + 2 * (ck[1:] * np.cos(np.outer(th, kk))).sum(axis=1)
            A = 2 * np.sinh(m * tau / 2) ** 2
            S = 2 * (ck[1:] * 2 * np.sinh(Lk[:, 1:] / 2) ** 2 * np.cos(np.outer(th, kk))).sum(axis=1)
            return (F + A + S) / A

        N = 400000
        l2 = rng.uniform(-8, 6, N)
        tau = 10 ** rng.uniform(-3, 1, N)
        th = np.where(rng.random(N) < 0.5, rng.uniform(0, np.pi, N),
                      2 * np.pi * rng.integers(1, max(2, n // 2 + 1), N) / n + 10 ** rng.uniform(-4, -0.5, N) * rng.choice([-1, 1], N))
        r = ratio(l2, tau, th)
        o = np.argsort(r)[:40]
        best = (r[o[0]], l2[o[0]], tau[o[0]], th[o[0]])
        for i in o[::4]:
            res = minimize(lambda z: ratio(np.array([z[0]]), np.array([10 ** z[1]]), np.array([z[2]]))[0],
                           [l2[i], np.log10(tau[i]), th[i]], method="Nelder-Mead", options=dict(maxiter=3000, xatol=1e-9, fatol=1e-13))
            if res.fun < best[0] and -4 < res.x[1] < 1.2:
                best = (res.fun, res.x[0], 10 ** res.x[1], res.x[2])
        # limit system s = 1: V = cosh(m l) - 1 + F_n + 2 (cosh t - 1) sum_{m-k odd} c_k cos k theta, t <= l
        odd = np.array([(m - k) % 2 for k in kk])
        ll = 10 ** rng.uniform(-3, 1, N); tt = ll * np.where(rng.random(N) < 0.3, 1.0, rng.uniform(0, 1, N))
        A = 2 * np.sinh(m * ll / 2) ** 2
        F = 1 + 2 * (ck[1:] * np.cos(np.outer(th, kk))).sum(axis=1)
        V1 = (F + A + 4 * np.sinh(tt / 2) ** 2 * (ck[1:] * odd * np.cos(np.outer(th, kk))).sum(axis=1)) / A
        print("n=%d: min of V/(cosh(m tau)-1): %.6f at C2 = %.5g, C1/C2 = %.6g, theta/(2 pi/n) = %.5f;  limit s=1: min %.6f (lower bound of the paper 1-1/m = %.4f)   (%.1f s)"
              % (n, best[0], math.exp(best[1]), math.exp(best[2]), best[3] * n / (2 * np.pi), V1.min(), 1 - 1.0 / m, time.time() - t0))
print("time %.1f s" % (time.time() - t00))

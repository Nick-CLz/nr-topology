"""A7-literature: compare the project's polynomials with those in the published AFTD post OP-3583 (15 Dec 2026).

All arithmetic is exact (integers / Fractions).  What is compared:

  project  Q_j(theta) = sum_{|k|<=m-j} (n-|k|) C(m-|k|,j) C(m+|k|,j) e^{ik theta},  n = m+1            (paper, eq. Q)
  project  T_N^lam    = sum_{|k|<=N} (lam+1)_{N-|k|}/(N-|k|)! * (lam)_{N+|k|}/(N+|k|)! e^{ik theta}      (paper, eq. T)
  AFTD     K_0 = Fejer kernel of order p+1,  K_{k+1} = ((p-k)^2 - A) K_k,  A = -d^2/dtheta^2             (angular ladder)
  AFTD     T_n(r) = (n+k+1-r) R_{k+1}(n-r) R_{k+1}(n+r),  R_a(j) = prod_{h<j} (a+h)/(h+1),  n = p-k     (test coefficients)
  AFTD     K_k = (k!)^2/(p+1) * Phi_theta(T_n)

Claims tested, for p = m <= PMAX, all k = j:
  (1) the r-th cosine coefficient of K_k obtained from the recursion equals (k!)^2/(p+1) * T_n(r);
  (2) T_n(r) equals the coefficient of Q_k (project);
  (3) T_n(r) = (k+1) * coefficient of T_{p-k}^{k+1} (project).
Also (4): the Newton-basis product prod_{i<k} ((p-i)^2 - r^2) equals (k!)^2 C(p-r,k) C(p+r,k).
Also (5): x^l with x = p^2 - r^2 is a combination with nonnegative coefficients of the Newton products of (4), whereas the
  Newton products are NOT combinations with nonnegative coefficients of powers of x.  This is the exact logical relation
  between Q_j >= 0 and the lemma of Khandhawit-Nikolov (powers of p^2-k^2) / of the 'triangularly tapered' proof.
"""
from fractions import Fraction as F
from math import comb, factorial

PMAX = 24

def rising(a, s):
    r = F(1)
    for i in range(s):
        r *= F(a) + i
    return r

def R(a, j):
    if j < 0:
        return F(0)
    r = F(1)
    for h in range(j):
        r *= F(a + h, h + 1)
    return r

def main():
    bad = [0] * 5
    cnt = 0
    for p in range(1, PMAX + 1):
        coef = [F(p + 1 - r, p + 1) for r in range(p + 1)]      # Fejer weights 1 - r/(p+1)
        for k in range(p + 1):
            n = p - k
            for r in range(p + 1):
                T = (n + k + 1 - r) * R(k + 1, n - r) * R(k + 1, n + r) if r <= n else F(0)
                Q = (p + 1 - r) * comb(p - r, k) * comb(p + r, k)
                bad[0] += coef[r] != F(factorial(k) ** 2, p + 1) * T
                bad[1] += T != Q
                if r <= n:
                    lam = k + 1
                    t = rising(lam + 1, n - r) / factorial(n - r) * rising(lam, n + r) / factorial(n + r)
                    bad[2] += T != (k + 1) * t
                pr = 1
                for i in range(k):
                    pr *= (p - i) ** 2 - r * r
                bad[3] += pr != factorial(k) ** 2 * comb(p - r, k) * comb(p + r, k)
                cnt += 1
            coef = [((p - k) ** 2 - r * r) * coef[r] for r in range(p + 1)]
    print("coefficients compared:", cnt, " mismatches (1)-(4):", bad[:4])

    # (5): expand x^l in the Newton basis N_k(x) = prod_{i<k} (x - x_{p-i}),  x_{p-i} = p^2-(p-i)^2  (nodes in increasing order)
    neg_pow, neg_newton = 0, None
    for p in range(1, 13):
        nodes = [p * p - (p - i) ** 2 for i in range(p + 1)]     # 0 = x_p < x_{p-1} < ... < x_0 = p^2
        for l in range(0, 13):
            # divided differences of x^l at the first nodes
            col = [F(x) ** l for x in nodes]
            dd = [col[0]]
            work = col[:]
            for s in range(1, p + 1):
                work = [(work[i + 1] - work[i]) / (nodes[i + s] - nodes[i]) for i in range(len(work) - 1)]
                dd.append(work[0])
            neg_pow += sum(d < 0 for d in dd)
        # monomial coefficients of N_k
        poly = [F(1)]
        for k in range(1, p + 1):
            c = nodes[k - 1]
            poly = [(poly[i - 1] if i > 0 else 0) - c * (poly[i] if i < len(poly) else 0) for i in range(len(poly) + 1)]
            if neg_newton is None and any(a < 0 for a in poly):
                neg_newton = (p, k, [str(a) for a in poly])
    print("negative Newton coefficients of x^l (p<=12, l<=12):", neg_pow)
    print("first Newton product with a negative monomial coefficient (p, k, coefficients of x^0, x^1, ...):", neg_newton)

if __name__ == "__main__":
    main()

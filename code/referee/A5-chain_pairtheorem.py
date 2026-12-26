"""A5-chain, part 7: EXACT checks of the algebra in my re-derivation of the pair theorem (Appendix of referee/A5-chain.md).
The pair theorem was given to me; this is a cross-check, not part of the assignment.  Everything in rational arithmetic.

 (1) sum_{|k|<=m} (n-|k|) prod_{i<j}((m-i)^2-k^2) e^{ik th} = n prod_{i<j}((m-i)^2 + d^2/dth^2) F_n = j!^2 Q_j = j!^2 (j+1) T_{m-j}^{(j+1)}
 (2) ODE:  u'' - 2m coth(y) u' + (m^2-kappa^2) u = 0 for the finite sum u(y;kappa) (coefficient recursion, kappa rational)
 (3) lambda T_N = (lambda+N) sum g(k) e^{ik th} - sum |k| g(k) e^{ik th} and the two hypergeometric forms in t = sin^2(th/2)
 (4) sum of squares T_N = sum_i kappa_i [C_i^{(mu)}(cos th/2)/C_i^{(mu)}(1)]^2 with the closed form of kappa_i; signs of kappa_i
 (5) the two instances of Whipple's transformation that are used
 (6) the telescoping recursion that proves the closed form of G_2     (7) the inversion formula and the telescoping sum behind it
 (8) the intermediate formula for kappa_i, positivity of X_i, both 4F3 balanced     (9) the Newton form of the weighted cosine sum (A.3)
"""
from fractions import Fraction as Q
from math import comb, factorial as F
import time

T0 = time.time()


def poch(a, s):
    out = Q(1)
    for l in range(s):
        out *= a + l
    return out


def hyp(num, den, M):
    """terminating hypergeometric sum at 1, s = 0..M"""
    tot, term = Q(0), Q(1)
    for s in range(M + 1):
        tot += term
        for a in num:
            term *= a + s
        for b in den:
            if term != 0:
                term /= b + s
        term /= s + 1
    return tot


def cos_poly(k, NN):
    """cos(k th) as a polynomial in t = sin^2(th/2): sum_s (-k)_s (k)_s / ((1/2)_s s!) t^s"""
    return [poch(Q(-k), s) * poch(Q(k), s) / (poch(Q(1, 2), s) * F(s)) for s in range(NN + 1)]


def add(p, q, c=1):
    return [a + c * b for a, b in zip(p, q)]


def Tcoef(lam, N, k):
    return poch(lam + 1, N - k) / F(N - k) * poch(lam, N + k) / F(N + k)


# (1)
for n in range(2, 16):
    m = n - 1
    for j in range(m + 1):
        for k in range(m + 1):
            prod = 1
            for i in range(j):
                prod *= (m - i) ** 2 - k ** 2
            left = (n - k) * prod
            qj = (n - k) * comb(m - k, j) * comb(m + k, j) if k <= m - j else 0
            assert left == F(j) ** 2 * qj
            if k <= m - j:
                assert qj == (j + 1) * Tcoef(Q(j + 1), m - j, k)
print('(1) operator form and T_N form of Q_j: n <= 15')

# (2) coefficients a_b of e^{(m-kappa-2b) y}:  4 b (b+kappa) a_b = 4 (m-b+1)(m-kappa-b+1) a_{b-1}; and the ODE itself multiplied by sinh y
for m in range(1, 9):
    for kap in (Q(0), Q(1, 3), Q(1), Q(5, 2), Q(m), Q(7, 5)):
        a = [poch(Q(-m), b) * poch(kap - m, b) / (poch(kap + 1, b) * F(b)) for b in range(m + 1)] + [Q(0)]
        if kap.denominator == 1 and kap <= m:               # u(y;k) = h_k(y)/C(m,k)
            k = int(kap)
            assert all(a[b] * comb(m, k) == (comb(m, b) * comb(m, b + k) if b + k <= m else 0) for b in range(m + 1))
        for b in range(1, m + 1):
            assert 4 * b * (b + kap) * a[b] == 4 * (m - b + 1) * (m - kap - b + 1) * a[b - 1]
        # (e^y - e^{-y}) [u'' + (m^2-kappa^2) u] - 2m (e^y + e^{-y}) u' = 0, coefficient of e^{(m-kappa-2b+1) y}
        ex = lambda b: m - kap - 2 * b
        for b in range(m + 2):
            A = (ex(b) ** 2 + m * m - kap ** 2 - 2 * m * ex(b)) * a[b] if b <= m else 0
            B = (-(ex(b - 1) ** 2 + m * m - kap ** 2) - 2 * m * ex(b - 1)) * a[b - 1] if b >= 1 else 0
            assert A + B == 0
print('(2) ODE for u(y;kappa): m <= 8, integer and non-integer kappa')

# (3), (4)
lams = [Q(1), Q(2), Q(3), Q(4), Q(7), Q(5, 2), Q(4, 3), Q(11)]
ncoef = 0
for lam in lams:
    mu, gam = (lam + 1) / 2, lam + 1
    for N in range(1, 11):
        g = lambda k: poch(lam, N - k) * poch(lam, N + k) / (F(N - k) * F(N + k))
        T = [Q(0)] * (N + 1)
        G1 = [Q(0)] * (N + 1)
        G2 = [Q(0)] * (N + 1)
        for k in range(N + 1):
            cp = cos_poly(k, N)
            w = 1 if k == 0 else 2
            T = add(T, cp, w * Tcoef(lam, N, k))
            G1 = add(G1, cp, w * g(k))
            G2 = add(G2, cp, w * k * g(k))
        assert [lam * x for x in T] == [(lam + N) * a - b for a, b in zip(G1, G2)]
        c1 = poch(lam, N) * poch(lam + Q(1, 2), N) / (F(N) * poch(Q(1, 2), N))
        assert G1 == [c1 * poch(Q(-N), s) * poch(N + lam, s) / (poch(lam + Q(1, 2), s) * F(s)) for s in range(N + 1)]
        c2 = poch(lam, N) * poch(lam, N + 1) / (lam * F(N) * F(N - 1))
        assert G2 == [c2 * poch(Q(-N), s) * poch(N + lam, s) / (poch(Q(1, 2), s) * poch(lam + 1, s)) for s in range(N + 1)]
        q = [poch(lam + 1, i) / F(i) for i in range(N + 1)]
        tot = [Q(0)] * (N + 1)
        for i in range(N + 1):
            M = N - i
            Phi1 = hyp([Q(-M), N + lam + i, lam + 1 + i, lam / 2 + 1 + i], [lam + Q(1, 2) + i, (lam + 1) / 2 + i, lam + 2 * i + 2], M)
            Phi2 = hyp([Q(-M), N + lam + i, Q(1 + i), lam / 2 + 1 + i], [Q(1, 2) + i, (lam + 1) / 2 + i, lam + 2 * i + 2], M)
            assert Phi1 == poch(Q(1, 2) + i, M) / poch(lam + Q(1, 2) + i, M) * Phi2                       # (5) first use
            if M >= 2:
                # Psi written with the factor (2-M)_s: it terminates at s = M-2
                Psi, ok = Q(0), True
                for s in range(M - 1):
                    term = (poch(Q(-M), s) * poch(Q(2 - M), s) * poch(Q(i + 1), s) * poch(lam / 2 + 1 + i, s)
                            / (poch(lam + 2 * i + 2, s) * poch(Q(3, 2) - M, s) * poch((3 - lam) / 2 - M, s) * F(s)))
                    ok &= term > 0
                    Psi += term
                assert ok and Psi > 0
                assert Phi1 == poch((lam - 1) / 2, M) * poch(Q(-1, 2), M) / (poch(lam + Q(1, 2) + i, M) * poch((lam + 1) / 2 + i, M)) * Psi
                assert Phi1 <= 0 and (Phi1 < 0) == (lam > 1)                                                # (5) second use
            kap = (poch(lam, N) * (lam + N) / (lam * F(N))
                   * (-1) ** i * poch(Q(-N), i) * poch(N + lam, i) * poch(lam / 2 + 1, i) / (F(i) * poch(lam + 1 + i, i) * poch((lam + 1) / 2, i))
                   * poch(lam + Q(1, 2) + i, M) / poch(Q(1, 2), N) * F(i) * (q[i] - q[N - 1]) * Phi1)
            assert kap >= 0 and (i != N or kap > 0) and (i != N - 1 or kap == 0)
            # Clausen: the square is 3F2(-i, i+2mu, mu; 2mu, mu+1/2; t)
            sq = [poch(Q(-i), s) * poch(i + 2 * mu, s) * poch(mu, s) / (poch(2 * mu, s) * poch(mu + Q(1, 2), s) * F(s)) for s in range(N + 1)]
            # direct square of C_i(cos phi)/C_i(1) = 2F1(-i, i+2mu; mu+1/2; (1-cos phi)/2) is checked through the 3-term recurrence at 3 points
            tot = add(tot, sq, kap)
            ncoef += 1
        assert tot == T
print('(3),(4),(5) hypergeometric forms, sum of squares, sign of kappa_i, both Whipple transformations: %d coefficients, 8 values of lambda, N <= 10' % ncoef)

# Clausen's formula for the normalised Gegenbauer polynomials: compare values with the three-term recurrence, exactly
for mu in (Q(1), Q(3, 2), Q(2), Q(7, 3)):
    for x in (Q(1, 3), Q(-2, 5), Q(9, 10), Q(0)):
        C = [Q(1), 2 * mu * x]
        C1 = [Q(1), 2 * mu]
        for i in range(1, 12):
            C.append((2 * (i + mu) * x * C[i] - (i + 2 * mu - 1) * C[i - 1]) / (i + 1))
            C1.append((2 * (i + mu) * C1[i] - (i + 2 * mu - 1) * C1[i - 1]) / (i + 1))
        t = 1 - x * x
        for i in range(12):
            s3 = sum(poch(Q(-i), s) * poch(i + 2 * mu, s) * poch(mu, s) / (poch(2 * mu, s) * poch(mu + Q(1, 2), s) * F(s)) * t ** s for s in range(i + 1))
            assert (C[i] / C1[i]) ** 2 == s3
print('    Clausen square formula against the three-term recurrence: i <= 11, 4 values of mu, 4 points')
# (6) proof of the closed form of G_2:  p_s(k) = (k+s-1)!/(k-s)!  (0 for k < s),  A_s = sum_{k>=1} k^2 g(k) p_s(k)
nrec = 0
for lam in lams:
    for N in range(1, 11):
        g = lambda k: poch(lam, N - k) * poch(lam, N + k) / (F(N - k) * F(N + k)) if 0 <= k <= N else Q(0)
        p = lambda s, k: Q(F(k + s - 1), F(k - s)) if k >= s and k >= 1 else Q(0)
        tau = lambda k: (N + k) * (N - k + lam) * g(k)
        for k in range(1, N + 1):
            # cos k th = sum_s (-1)^s k p_s(k) t^s / ((1/2)_s s!)
            assert cos_poly(k, N) == [(-1) ** s * k * p(s, k) / (poch(Q(1, 2), s) * F(s)) for s in range(N + 1)]
            assert tau(k + 1) == (N - k) * (N + k + lam) * g(k)
            for s in range(N + 1):
                assert (tau(k) * (k - s) * p(s, k) - tau(k + 1) * (k + 1 - s) * p(s, k + 1)
                        == g(k) * p(s, k) * (2 * (lam + s) * k * k - 2 * s * N * (N + lam)))
                assert p(s + 1, k) == (k * k - s * s) * p(s, k)
                nrec += 1
        A = [sum(k * k * g(k) * p(s, k) for k in range(1, N + 1)) for s in range(N + 1)]
        assert A[0] == tau(1) / (2 * lam)
        for s in range(N):
            assert A[s + 1] == (s + 1) * (N - s) * (N + lam + s) / (lam + s + 1) * A[s]
        c2 = poch(lam, N) * poch(lam, N + 1) / (lam * F(N) * F(N - 1))
        assert [2 * (-1) ** s * A[s] / (poch(Q(1, 2), s) * F(s)) for s in range(N + 1)] == \
               [c2 * poch(Q(-N), s) * poch(N + lam, s) / (poch(Q(1, 2), s) * poch(lam + 1, s)) for s in range(N + 1)]
print('(6) telescoping recursion behind the closed form of G_2: %d instances' % nrec)

# (7) inversion  a'_s t^s = sum_{i<=s} (-1)^i C(s,i) / ((lam+1+i)_i (lam+2i+2)_{s-i}) f_i(t)  and the telescoping sum it reduces to
for lam in lams:
    mu = (lam + 1) / 2
    ap = lambda s: poch(mu, s) / (poch(lam + 1, s) * poch(mu + Q(1, 2), s))
    S = 10
    f = [[poch(Q(-i), s) * poch(i + lam + 1, s) / F(s) * ap(s) for s in range(S + 1)] for i in range(S + 1)]
    for s in range(S + 1):
        tot = [Q(0)] * (S + 1)
        for i in range(s + 1):
            tot = add(tot, f[i], (-1) ** i * comb(s, i) / (poch(lam + 1 + i, i) * poch(lam + 2 * i + 2, s - i)))
        assert tot == [ap(s) if l == s else Q(0) for l in range(S + 1)]
for G in (Q(2), Q(3), Q(7, 2), Q(13, 3), Q(20)):
    for pp in range(1, 12):
        U = lambda l: Q(comb(pp - 1, l)) / poch(G + l + 1, pp) if 0 <= l <= pp - 1 else Q(0)
        for l in range(pp + 1):
            assert comb(pp, l) * (G + 2 * l) / poch(G + l, pp + 1) == U(l) + U(l - 1)
        assert sum((-1) ** l * comb(pp, l) * (G + 2 * l) / poch(G + l, pp + 1) for l in range(pp + 1)) == 0
print('(7) inversion formula (8 values of lambda, s <= 10) and the telescoping sum (5 values of G, p <= 11)')

# (8) the intermediate formula  lam kappa_i = X_i [ (lam+N) A_1 (lam+1)_i/(lam+1/2)_i Phi_1 - A_2 i!/(1/2)_i Phi_2 ]  against the final one
for lam in lams:
    for N in range(1, 11):
        A1 = poch(lam, N) * poch(lam + Q(1, 2), N) / (F(N) * poch(Q(1, 2), N))
        A2 = poch(lam, N) * poch(lam, N + 1) / (lam * F(N) * F(N - 1))
        q = [poch(lam + 1, i) / F(i) for i in range(N + 1)]
        assert all(q[i] < q[i + 1] for i in range(N))
        for i in range(N + 1):
            M = N - i
            X = ((-1) ** i * poch(Q(-N), i) * poch(N + lam, i) * poch(lam / 2 + 1, i)
                 / (F(i) * poch(lam + 1 + i, i) * poch((lam + 1) / 2, i)))
            assert X > 0
            Phi1 = hyp([Q(-M), N + lam + i, lam + 1 + i, lam / 2 + 1 + i], [lam + Q(1, 2) + i, (lam + 1) / 2 + i, lam + 2 * i + 2], M)
            Phi2 = hyp([Q(-M), N + lam + i, Q(1 + i), lam / 2 + 1 + i], [Q(1, 2) + i, (lam + 1) / 2 + i, lam + 2 * i + 2], M)
            # balanced (Saalschuetzian): sum of lower parameters = 1 + sum of upper parameters
            assert (lam + Q(1, 2) + i) + ((lam + 1) / 2 + i) + (lam + 2 * i + 2) == 1 + (-M) + (N + lam + i) + (lam + 1 + i) + (lam / 2 + 1 + i)
            assert (Q(1, 2) + i) + ((lam + 1) / 2 + i) + (lam + 2 * i + 2) == 1 + (-M) + (N + lam + i) + (1 + i) + (lam / 2 + 1 + i)
            mid = X * ((lam + N) * A1 * poch(lam + 1, i) / poch(lam + Q(1, 2), i) * Phi1 - A2 * F(i) / poch(Q(1, 2), i) * Phi2)
            fin = (X * (lam + N) * poch(lam, N) * poch(lam + Q(1, 2) + i, M) / (F(N) * poch(Q(1, 2), N)) * F(i) * (q[i] - q[N - 1]) * Phi1)
            assert mid == fin
print('(8) intermediate and final formula for lambda*kappa_i, X_i > 0, both 4F3 balanced')

# (9) A.3 end to end: for exact rational data phi(k^2), Newton form = Fejer-weighted cosine sum
import random
random.seed(3)
for n in range(2, 12):
    m = n - 1
    phi = {k: Q(random.randint(1, 50), random.randint(1, 9)) for k in range(m)}
    phi[m] = Q(0)
    nodes = [Q((m - i) ** 2) for i in range(m + 1)]
    dd = [phi[m - i] for i in range(m + 1)]
    lead = [dd[0]]
    for lev in range(1, m + 1):
        dd = [(dd[i + 1] - dd[i]) / (nodes[i + lev] - nodes[i]) for i in range(m + 1 - lev)]
        lead.append(dd[0])
    aj = [(-1) ** j * lead[j] for j in range(m + 1)]
    assert aj[0] == 0
    for k in range(m + 1):
        left = Q(n - k, n) * phi[k]
        right = sum(aj[j] * F(j) ** 2 * (n - k) * comb(m - k, j) * comb(m + k, j) for j in range(1, m - k + 1)) / n
        assert left == right
print('(9) Newton form of the weighted cosine sum: n <= 11, random rational data')
print('ALL PASSED  %.1f s' % (time.time() - T0))

# Referee A1-monotone: ingredients of an ALTERNATIVE to Steps 1-2 of notes/PROOF-all-n.md (see the report, section "A second proof").
# L(nu) = (m^2-nu) G(nu),  G(nu) = (1/pi) int_0^oo Delta(s) ds/((s+nu)(s+m^2)),  Delta > 0.  Since 1/(s+k^2) are the Fourier coefficients of a
# positive function, (G(k^2))_{k in Z} is a positive definite sequence, hence so are its powers (Schur product), and
#    sum_{|k|<=m} (n-|k|) L_k^{2r} e^{ik theta} = [ P_{2r} * (positive kernel) ](theta),   P_s(theta) = sum_{|k|<=m} (n-|k|)(m^2-k^2)^s e^{ik theta}.
# So  sum c_|k| (cosh L_k - 1) e^{ik theta} >= 0  follows from P_{2r} >= 0 (r >= 1) alone, and P_s = sum_j B_{s,j} j!^2 Q_j with B >= 0.
# Usage: python3 A1-monotone_schur.py
#   A  NUMERICAL (400 digits): Toeplitz matrices [G((i-j)^2)] are positive definite (all LDL^T pivots > 0), size 2m+1
#   B  EXACT: (m^2-nu)^s = sum_j B_{s,j} prod_{i<j}(nu_i-nu) at nu = k^2 with integers B_{s,j} >= 0, B_{s,0} = 0
#   C  EXACT (Sturm): P_s > 0 on [0,pi), >= 0 at pi, for s = 1..6
#   D  NUMERICAL: the single terms sum (n-|k|) L_k^{2r} e^{ik theta} are >= 0
import time
from fractions import Fraction as Fr
from math import comb, factorial
from mpmath import mp, mpf

t0 = time.time()
src = open(__file__.replace('_schur.py', '_theorem.py')).read()          # own exact Sturm / Chebyshev helpers of this referee
helpers = src[src.index("def cheb_table"):src.index("if mode == 'link'")]
exec(helpers, globals().update({'gcd': __import__('math').gcd}) or globals())

# G(m^2) = -L'(m^2) must be computed exactly (see dlog): a finite-difference derivative gave a spurious negative pivot at m = 14,
# y1 = 0.01, where the pivots are about 7e-55 G(0).  With the exact derivative 80, 400 and 700 digits agree.
mp.dps = 400


def u_log(m, kap, y):
    x = mp.exp(-2 * y)
    tot = mpf(0)
    a = mpf(1)
    p = mpf(1)
    for b in range(m + 1):
        tot += a * p
        a = a * (b - m) * (kap - m + b) / ((kap + 1 + b) * (b + 1))
        p *= x
    assert tot > 0
    return mp.log(tot) + (m - kap) * y


# ------------------------------------------------------------------ A
cnt = 0
mnp = None
for m in (1, 2, 3, 5, 8, 14):
    for (y1, y2) in (('1', '0'), ('0.01', '0'), ('0.5', '0.2'), ('2', '1.9'), ('6', '0.3'), ('4', '3')):
        y1, y2 = mpf(y1), mpf(y2)

        def L(kap):
            return u_log(m, kap, y1) - u_log(m, kap, y2)

        def dlog(y):     # exact: d/dkappa log u at kappa = m, where a_b = 0 and a_b' = (-m)_b/(b (m+1)_b) for b >= 1
            x, tot, w = mp.exp(-2 * y), -y, mpf(1)
            for b in range(1, m + 1):
                w = w * (b - 1 - m) / (m + b)
                tot += w * x**b / b
            return tot
        M = 2 * m
        G = []
        for k in range(M + 1):
            if k == m:
                G.append(-(dlog(y1) - dlog(y2)) / (2 * m))
            else:
                G.append(L(mpf(k)) / (m * m - k * k))
        A = [[G[abs(i - j)] for j in range(M + 1)] for i in range(M + 1)]
        for c in range(M + 1):
            assert A[c][c] > 0, (m, y1, y2, c)
            r = A[c][c] / G[0]
            mnp = r if mnp is None else min(mnp, r)
            for i in range(c + 1, M + 1):
                f = A[i][c] / A[c][c]
                for j in range(c, M + 1):
                    A[i][j] -= f * A[c][j]
        cnt += 1
print("A ok: Toeplitz(G(k^2)), |k| <= 2m, positive definite in", cnt, "cases, m <= 14; smallest pivot/G(0) =", mp.nstr(mnp, 4))

# ------------------------------------------------------------------ B
cnt = 0
for m in range(1, 25):
    nu = [(m - i)**2 for i in range(m + 1)]
    B = [1] + [0] * m                                  # (m^2-nu)^0
    for s in range(1, 9):
        # (m^2-nu) N_j = N_{j+1} + (m^2-nu_j) N_j ;  N_{m+1} vanishes at all nodes nu = k^2, 0 <= k <= m
        B = [(B[j - 1] if j else 0) + (m * m - nu[j]) * B[j] for j in range(m + 1)]
        assert B[0] == 0 and min(B) >= 0
        for k in range(m + 1):
            assert (m * m - k * k)**s == sum(B[j] * factorial(j)**2 * comb(m - k, j) * comb(m + k, j) for j in range(m + 1))
            cnt += 1
print("B ok (EXACT): (m^2-k^2)^s = sum_j B_{s,j} j!^2 C(m-k,j) C(m+k,j), B >= 0, B_{s,0} = 0:", cnt, "identities, m <= 24, s <= 8")

# ------------------------------------------------------------------ C
cnt = 0
for m in range(1, 17):
    T = cheb_table(m)
    for s in range(1, 7):
        p = cos_poly([Fr((m + 1 - k) * (m * m - k * k)**s) for k in range(m + 1)], T)
        while len(p) > 1 and p[-1] == 0:
            p.pop()
        assert p[0] >= 0 and sum(p) > 0
        assert sturm(p) == 0, (m, s)
        cnt += 1
print("C ok (EXACT): P_s > 0 on [0,pi) and >= 0 at pi:", cnt, "pairs (m,s), m <= 16, s <= 6")

# ------------------------------------------------------------------ D
mp.dps = 40
mn = None
cnt = 0
for m in (2, 5, 11, 24):
    n = m + 1
    for (y1, y2) in (('1', '0'), ('0.01', '0'), ('0.5', '0.2'), ('2', '1.9'), ('6', '0.3'), ('4', '3')):
        Lk = [u_log(m, mpf(k), mpf(y1)) - u_log(m, mpf(k), mpf(y2)) for k in range(m)] + [mpf(0)]
        for r in (1, 2, 3, 5, 10):
            w = [(n - k) * (Lk[k] / Lk[0])**(2 * r) for k in range(m + 1)]
            for i in range(0, 4 * n + 1):
                th = mp.pi * i / (4 * n)
                v = (w[0] + 2 * sum(w[k] * mp.cos(k * th) for k in range(1, m + 1))) / n
                cnt += 1
                mn = v if mn is None else min(mn, v)
                assert v > -mpf(10)**(-35)
print("D ok (NUMERICAL): (1/n) sum (n-|k|) (L_k/L_0)^{2r} e^{ik theta} >= 0 at", cnt, "points; minimum", mp.nstr(mn, 5))
print("time %.1f s" % (time.time() - t0))

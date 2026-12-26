"""A7-literature: exact comparison (rational arithmetic) of the coefficients

    A_k(lam, N) = (lam+1)_{N-|k|} (lam)_{N+|k|} / ((N-|k|)! (N+|k|)!)

of the paper with the sequence `op3583_planar_test k n l` published in the
AFTD Lean files (15 Dec 2026), which is defined there for a REAL parameter k:

    op3583_rising a j        = prod_{i<j} (a+i)/(i+1)
    op3583_slice k n l       = rising k (n-l) * rising k (n+l)   (l <= n)
    op3583_planar_test k n l = (n+k+1-l) * op3583_slice (k+1) n l

Claim checked: op3583_planar_test (lam-1) N l = lam * A_l(lam, N).
Second part: exact Sturm-type check that the cosine polynomial is >= 0 is NOT
repeated here (other referees do that); only a numerical look at the minimum
for non-integer lam is printed, labelled NUMERICAL.
"""
from fractions import Fraction as F
from math import factorial
import mpmath as mp


def poch(a, n):
    r = F(1)
    for i in range(n):
        r *= a + i
    return r


def A(lam, N, k):
    k = abs(k)
    return poch(lam + 1, N - k) * poch(lam, N + k) / (factorial(N - k) * factorial(N + k))


def rising(a, j):
    r = F(1)
    for i in range(j):
        r *= (a + i) / F(i + 1)
    return r


def planar_test(k, n, l):
    if l > n:
        return F(0)
    return (n + k + 1 - l) * rising(k + 1, n - l) * rising(k + 1, n + l)


bad = 0
count = 0
lams = [F(1), F(3, 2), F(7, 5), F(2), F(5, 2), F(29, 10), F(3), F(22, 7), F(9, 2), F(17, 3), F(10)]
for lam in lams:
    for N in range(0, 21):
        for l in range(0, N + 1):
            count += 1
            if planar_test(lam - 1, N, l) != lam * A(lam, N, l):
                bad += 1
print("EXACT: coefficients compared", count, "mismatches", bad)

# hypergeometric quotient form, used when searching for the sum in the literature
bad2 = 0
count2 = 0
for lam in lams:
    for N in range(0, 15):
        for k in range(0, N + 1):
            lhs = A(lam, N, k) / A(lam, N, 0)
            rhs = poch(F(-N), k) * poch(N + lam, k) / (poch(F(N + 1), k) * poch(-N - lam, k))
            count2 += 1
            if lhs != rhs:
                bad2 += 1
print("EXACT: quotient form A_k/A_0 = (-N)_k (N+lam)_k / ((N+1)_k (-N-lam)_k):", count2, "mismatches", bad2)

mp.mp.dps = 30
print("NUMERICAL (30 digits, 2001 grid points): min over theta of T_N^lam / T_N^lam(0)")
for lam in [F(3, 2), F(5, 2), F(1, 1), F(9, 10), F(1, 2)]:
    for N in [3, 6, 10]:
        c = [mp.mpf(A(lam, N, k).numerator) / A(lam, N, k).denominator for k in range(N + 1)]
        tot = c[0] + 2 * sum(c[1:])
        m = min((c[0] + 2 * sum(c[k] * mp.cos(k * mp.pi * i / 2000) for k in range(1, N + 1))) / tot for i in range(2001))
        print("  lam", lam, "N", N, "min", mp.nstr(m, 8))

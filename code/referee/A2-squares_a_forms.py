# A2-squares, part (a) of Step 3 of notes/PROOF-all-n.md. EXACT arithmetic only.
#  a1  Q_j = (j+1) T_N  (lambda=j+1, N=m-j), and the Newton product = j!^2 C(m-k,j) C(m+k,j)
#  a2  lambda T_N = (lambda+N) sum g - sum |k| g, coefficientwise
#  a3  cos(k theta) = 2F1(-k,k;1/2;t)
#  a4  sum g(k)e^{ik theta} = C_{2N}^{(lambda)}(cos(theta/2)) = prefactor * 2F1
#  a5  sum |k|g(k)e^{ik theta} = prefactor * 3F2
#  a6  the telescoping proof: every line, every boundary term, the base case s=0, the recursion for A_s
#  a7  a telescoping proof of the FIRST form as well (my addition)
import importlib.util
import os
import sys
import time
from fractions import Fraction as F

_p = os.path.join(os.path.dirname(os.path.abspath(__file__)), 'A2-squares_lib.py')
_s = importlib.util.spec_from_file_location('a2lib', _p)
L = importlib.util.module_from_spec(_s)
_s.loader.exec_module(L)
rf, fact, binom, padd, pmul, pad, peq = L.rf, L.fact, L.binom, L.padd, L.pmul, L.pad, L.peq
H = F(1, 2)
t0 = time.time()

# ---------------------------------------------------------------- a1
cnt = 0
for n in range(2, 61):
    m = n - 1
    for j in range(0, m + 1):
        N = m - j
        lam = F(j + 1)
        for k in range(0, m + 1):
            pr = 1
            for i in range(j):
                pr *= (m - i) ** 2 - k * k
            q = (n - k) * binom(m - k, j) * binom(m + k, j)
            assert pr == fact(j) ** 2 * binom(m - k, j) * binom(m + k, j)
            if k > m - j:
                assert q == 0
                continue
            cnt += 1
        if n <= 26:
            for k in range(0, N + 1):
                q = (n - k) * binom(m - k, j) * binom(m + k, j)
                assert q == (j + 1) * L.T_coeff(N, lam, k)
print('a1  Newton product and support |k|<=m-j: all n<=60;  Q_j=(j+1)T_N: all n<=26, all j,k  OK  %.1fs' % (time.time() - t0))

lams = [F(1), F(2), F(3), F(4), F(5), F(7), F(9), F(12), F(3, 2), F(4, 3), F(22, 7), F(1001, 1000), F(101, 3), F(1, 2), F(1, 3), F(2, 3)]
NMAX = 12

# ---------------------------------------------------------------- a3
for k in range(0, 31):
    c = L.cos_k(k)
    h = [rf(F(-k), s) * rf(F(k), s) / (rf(H, s) * fact(s)) for s in range(k + 1)]
    assert peq(c, h)
print('a3  cos(k theta)=2F1(-k,k;1/2;t): k<=30 OK')

# ---------------------------------------------------------------- a2, a4, a5
cnt = 0
for lam in lams:
    for N in range(1, NMAX + 1):
        gg = [L.g(N, lam, k) for k in range(N + 1)]
        for k in range(N + 1):
            assert lam * L.T_coeff(N, lam, k) == (lam + N) * gg[k] - k * gg[k]
        S0 = [F(0)]
        S1 = [F(0)]
        for k in range(N + 1):
            w = 1 if k == 0 else 2
            S0 = padd(S0, L.cos_k(k), gg[k] * w)
            S1 = padd(S1, L.cos_k(k), k * gg[k] * w)
        # Gegenbauer polynomial from its recurrence, as polynomial in t = 1-x^2, x = cos(theta/2)
        G = L.even_x_to_t(L.gegenbauer(2 * N, lam))
        assert peq(S0, G)
        pre0 = rf(lam, N) * rf(lam + H, N) / (fact(N) * rf(H, N))
        h0 = [pre0 * rf(F(-N), s) * rf(N + lam, s) / (rf(lam + H, s) * fact(s)) for s in range(N + 1)]
        assert peq(S0, h0)
        pre1 = rf(lam, N) * rf(lam, N + 1) / (lam * fact(N) * fact(N - 1))
        h1 = [pre1 * rf(F(-N), s) * rf(N + lam, s) * rf(F(1), s) / (rf(H, s) * rf(lam + 1, s) * fact(s)) for s in range(N + 1)]
        assert peq(S1, h1)
        T = L.T_poly(N, lam)
        assert peq([lam * v for v in T], padd([(lam + N) * v for v in h0], h1, -1))
        cnt += 1
print('a2/a4/a5  split and both hypergeometric forms: %d pairs (lambda,N), N<=%d OK  %.1fs' % (cnt, NMAX, time.time() - t0))


# ---------------------------------------------------------------- a6
def p(s, k):
    """p_s(k)=(k+s-1)!/(k-s)!, k>=1, s>=0, with 1/(negative)! = 0"""
    assert k >= 1 and s >= 0
    return 0 if k < s else F(fact(k + s - 1), fact(k - s))


cnt = 0
for lam in lams:
    for N in range(1, NMAX + 1):
        gg = {k: L.g(N, lam, k) for k in range(0, N + 1)}
        gg[N + 1] = F(0)

        def tt(k):
            return (N + k) * (N - k + lam) * gg[k]

        # shift formula, k=1..N (at k=N both sides 0, with g(N+1)=0)
        for k in range(1, N + 1):
            assert tt(k + 1) == (N - k) * (N + k + lam) * gg[k]
        A = {}
        B = {}
        for s in range(0, N + 2):
            for k in range(1, N + 1):
                P0 = (k - s) * p(s, k)
                P1 = (k + 1 - s) * p(s, k + 1)
                # P_s(k+1) = (k+s) p_s(k), also at k=s-1 (both sides 0) and k<s-1
                assert P1 == (k + s) * p(s, k)
                lhs = tt(k) * P0 - tt(k + 1) * P1
                rhs = gg[k] * p(s, k) * (2 * (lam + s) * k * k - 2 * s * N * (N + lam))
                assert lhs == rhs, (lam, N, s, k)
                # p_{s+1} = (k^2-s^2) p_s
                assert p(s + 1, k) == (k * k - s * s) * p(s, k)
                # (-k)_s (k)_s = (-1)^s k p_s(k)
                assert rf(F(-k), s) * rf(F(k), s) == (-1) ** s * k * p(s, k)
            # boundary terms
            if s >= 1 and s <= N:
                assert (s - s) * p(s, s) == 0
            if s == 0:
                assert (1 - 0) * p(0, 1) == 1
            assert tt(N + 1) == 0
            A[s] = sum((k * k * gg[k] * p(s, k) for k in range(1, N + 1)), F(0))
            B[s] = sum((gg[k] * p(s, k) for k in range(1, N + 1)), F(0))
        assert 2 * lam * A[0] == tt(1)
        assert tt(1) == rf(lam, N) * rf(lam, N + 1) / (fact(N) * fact(N - 1))
        for s in range(1, N + 2):
            assert (lam + s) * A[s] == s * N * (N + lam) * B[s]          # summed telescoping relation, s>=1
        for s in range(0, N + 1):
            assert B[s + 1] == A[s] - s * s * B[s]                       # p_{s+1}=(k^2-s^2)p_s summed against g
            assert B[s + 1] * N * (N + lam) == (N - s) * (N + lam + s) * A[s]
            assert A[s + 1] == (s + 1) * (N - s) * (N + lam + s) / (lam + s + 1) * A[s]
        # the summed relation is FALSE at s=0 without the boundary term
        assert lam * A[0] != 0
        # reassembled series
        ser = [2 * (-1) ** s * A[s] / (rf(H, s) * fact(s)) for s in range(N + 1)]
        S1 = [F(0)]
        for k in range(1, N + 1):
            S1 = padd(S1, L.cos_k(k), 2 * k * gg[k])
        assert peq(ser, S1)
        cnt += 1
print('a6  telescoping proof incl. boundary terms k=s, k=N+1, base case s=0, recursion for A_s: %d pairs OK  %.1fs' % (cnt, time.time() - t0))

# ---------------------------------------------------------------- a7  (referee's addition)
# pi_s(k)=prod_{r=0}^{s-1}(k^2-r^2);  U_s(k)=(k-1/2)(k-s)(k-s+1)...(k+s-1)  (2s factors after the first; U_0=k-1/2)
# tt(k)U_s(k)-tt(k+1)U_s(k+1) = 2 g(k) pi_s(k) [ (lam+s+1/2)k^2 - (s+1/2)N(N+lam) + lam s/2 ],  k=-N..N, both boundary terms 0
cnt = 0
for lam in lams:
    for N in range(1, NMAX + 1):
        gg = {k: L.g(N, lam, k) for k in range(-N, N + 1)}
        gg[N + 1] = F(0)

        def tt(k):
            return (N + k) * (N - k + lam) * gg[k]

        def U(s, k):
            r = F(k) - H
            for q in range(k - s, k + s):
                r *= q
            return r

        def pi_(s, k):
            r = F(1)
            for q in range(s):
                r *= k * k - q * q
            return r

        G = {}
        for s in range(0, N + 2):
            for k in range(-N, N + 1):
                assert tt(k) * U(s, k) - (N - k) * (N + k + lam) * gg[k] * U(s, k + 1) == 2 * gg[k] * pi_(s, k) * ((lam + s + H) * k * k - (s + H) * N * (N + lam) + lam * s / 2)
            assert tt(-N) == 0
            G[s] = sum((gg[k] * pi_(s, k) for k in range(-N, N + 1)), F(0))
        for s in range(0, N + 1):
            assert (lam + s + H) * G[s + 1] == (s + H) * (N - s) * (N + lam + s) * G[s]
        assert G[0] == rf(2 * lam, 2 * N) / fact(2 * N) == rf(lam, N) * rf(lam + H, N) / (fact(N) * rf(H, N))
        cnt += 1
print('a7  telescoping proof of the first form (referee addition): %d pairs OK  %.1fs' % (cnt, time.time() - t0))
print('ALL OK')

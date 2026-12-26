#!/usr/bin/env python3
"""
F6-sceptic, part f.  Independent EXACT re-verification of the computer-assisted step of
Proposition negative(ii) of paper/main.tex:

    for 5 <= n <= 29 (m = n-1) the symmetric Toeplitz matrix T(C) of order m with diagonal 1/m and
    entries beta_k(C)/(m^2-k^2) at |i-j| = k, 1 <= k < m, is positive definite for every 0 < C <= 2,
    where beta_k(C) = C g_k'(C)/g_k(C), g_k(C) = sum_l gamma_{k,l} C^{m-2l-k}.

This is my own implementation (it shares no code with code/check_proof.py; beta_k is computed from
g_k and g_k' directly, the scale is 2^64, the stepping is different, the elimination works on the
full matrix and asserts exact divisibility).

Method.  beta_k is nondecreasing in C.  For dyadic a < b let
    L_k <= 2^64 t_k(a),   U_k >= 2^64 t_k(b)      (integers; t_k = beta_k/(m^2-k^2)),
then for a <= C <= b:  2^64 t_k(C) in [L_k, U_k].  Write 2^64 T(C) = M + E with the integer matrix
M (diagonal floor(2^64/m), off-diagonal L_k) and 0 <= E_ij <= U_k - L_k (diagonal: 0 <= E_ii < 1).
Then ||E|| <= R := max row sum of the bounds, and T(C) is positive definite if M - R*I is.
Positive definiteness of the integer matrix M - R*I is decided by Bareiss elimination
(all leading principal minors > 0).  For a = 0 the limits beta_k(0+) in {0,1} are used.

Run:  python3 F6-sceptic_f_shifts.py [n ...]        (default: 5 ... 24;  25 ... 29 take longer)
"""
import sys
import time
from math import factorial

SCALE = 1 << 64
DEN = 1 << 22          # dyadic grid for C


def gammas(m):
    return [[factorial(m) // (factorial(l) * factorial(l + k) * factorial(m - 2 * l - k))
             for l in range((m - k) // 2 + 1)] for k in range(m + 1)]


def t_bounds(m, G, A):
    """floor and ceiling of 2^64 * beta_k(A/DEN)/(m^2-k^2) for k = 1..m-1 (exact integer arithmetic)."""
    lo, hi = [None], [None]
    pa = [1]
    pd = [1]
    for _ in range(m + 1):
        pa.append(pa[-1] * A)
        pd.append(pd[-1] * DEN)
    for k in range(1, m):
        num = 0
        den = 0
        for l, g in enumerate(G[k]):
            e = m - 2 * l - k
            term = g * pa[e] * pd[2 * l]          # = DEN^(m-k) * gamma * C^e
            den += term
            num += e * term                        # C g'(C) contributes e * gamma * C^e
        assert den > 0
        n_ = SCALE * num
        d_ = (m * m - k * k) * den
        lo.append(n_ // d_)
        hi.append(-((-n_) // d_))
    return lo, hi


def bareiss_posdef(M):
    """True iff all leading principal minors of the integer symmetric matrix M are positive."""
    n = len(M)
    M = [row[:] for row in M]
    prev = 1
    for k in range(n):
        p = M[k][k]
        if p <= 0:
            return False
        for i in range(k + 1, n):
            for j in range(k + 1, n):
                v = M[i][j] * p - M[i][k] * M[k][j]
                q, r = divmod(v, prev)
                assert r == 0
                M[i][j] = q
        prev = p
    return True


def selftest():
    assert bareiss_posdef([[2, 1], [1, 2]])
    assert not bareiss_posdef([[1, 2], [2, 1]])
    assert not bareiss_posdef([[1, 1, 0], [1, 2, 3], [0, 3, 1]])
    assert bareiss_posdef([[4, 1, 0], [1, 3, 1], [0, 1, 2]])
    # beta_k(2) = (m^2-k^2)/(2m-1) exactly
    for m in (4, 9, 17):
        lo, hi = t_bounds(m, gammas(m), 2 * DEN)
        for k in range(1, m):
            assert lo[k] * (2 * m - 1) <= SCALE <= hi[k] * (2 * m - 1)


def certify(n):
    m = n - 1
    G = gammas(m)
    a = 0
    L = [None] + [0 if (m - k) % 2 == 0 else SCALE // (m * m - k * k) for k in range(1, m)]   # limits at C -> 0
    step = DEN // 16
    pieces = 0
    diag = SCALE // m
    while a < 2 * DEN:
        b = min(2 * DEN, a + step)
        Lb, Ub = t_bounds(m, G, b)
        width = [1] + [Ub[k] - L[k] for k in range(1, m)]
        assert min(width) >= 0
        R = max(sum(width[abs(i - j)] for j in range(m)) for i in range(m))
        M = [[(diag - R) if i == j else L[abs(i - j)] for j in range(m)] for i in range(m)]
        if bareiss_posdef(M):
            pieces += 1
            a, L = b, Lb
            step = step + step // 2 + 1
        else:
            step //= 3
            if step == 0:
                raise AssertionError("n=%d: no certificate at C=%r" % (n, a / DEN))
    return pieces


if __name__ == '__main__':
    selftest()
    ns = [int(x) for x in sys.argv[1:]] or list(range(5, 25))
    t0 = time.time()
    out = {}
    for n in ns:
        out[n] = certify(n)
        print("n=%2d: T(C) positive definite on (0,2], certified on %d intervals   (%.0f s)" % (n, out[n], time.time() - t0),
              flush=True)
    print("all requested n certified:", sorted(out))

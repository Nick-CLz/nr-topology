# A2-squares: end-to-end check of what Step 2 needs from Step 3, straight from the definition of Q_j. EXACT arithmetic.
# usage: python3 A2-squares_f_endtoend.py nmin nmax
# For every n in [nmin,nmax], every j=0..m (m=n-1):
#   f1  Q_j(theta)=sum_{|k|<=m-j}(n-|k|)C(m-|k|,j)C(m+|k|,j)e^{ik theta}, as polynomial in t=sin^2(theta/2), equals
#         (j+1) sum_i kappa_i [C_i^{((j+2)/2)}(cos(theta/2))/C_i(1)]^2  with kappa_i computed from the FINAL formula of the text
#         (Psi for i<=N-2, 0 for i=N-1, Phi_1=1 for i=N), N=m-j, lambda=j+1;
#   f2  all kappa_i >= 0, kappa_{N-1}=0, kappa_N>0;
#   f3  Q_m=n (N=0), Q_{m-1} = n(n-1)... = (j+1)*2 lam(lam+1)cos^2(theta/2) (N=1): zero at theta=pi, so ">0" would be false there;
#   f4  independent of the squares: at t=1 (theta=pi) and t=0 the values agree.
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
nmin, nmax = (int(sys.argv[1]), int(sys.argv[2])) if len(sys.argv) > 2 else (2, 22)


def kappa_text(N, lam, i):
    """the formula of the text, literally (Psi truncated at s=M-2)"""
    if i == N - 1:
        return F(0)
    M = N - i
    qi = rf(lam + 1, i) / fact(i)
    qN = rf(lam + 1, N - 1) / fact(N - 1)
    pre = rf(lam, N) * (lam + N) / (lam * fact(N)) * (-1) ** i * rf(F(-N), i) * rf(N + lam, i) * rf(lam / 2 + 1, i)
    pre /= fact(i) * rf(lam + 1 + i, i) * rf((lam + 1) / 2, i)
    pre *= rf(lam + H + i, M) / rf(H, N) * fact(i) * (qi - qN)
    if i == N:
        return pre
    psi = F(0)
    term = F(1)
    for s in range(0, M - 1):
        psi += term
        term = term * (-M + s) * (2 - M + s) * (i + 1 + s) * (lam / 2 + 1 + i + s)
        term = term / ((lam + 2 * i + 2 + s) * (F(3, 2) - M + s) * ((3 - lam) / 2 - M + s) * (s + 1)) if s < M - 2 else F(0)
    phi1 = rf((lam - 1) / 2, M) * rf(-H, M) / (rf(lam + H + i, M) * rf((lam + 1) / 2 + i, M)) * psi
    return pre * phi1


pairs = coef = 0
for n in range(nmin, nmax + 1):
    m = n - 1
    for j in range(0, m + 1):
        N = m - j
        lam = F(j + 1)
        Q = [F(0)]
        for k in range(0, N + 1):
            Q = padd(Q, L.cos_k(k), F((n - k) * binom(m - k, j) * binom(m + k, j) * (1 if k == 0 else 2)))
        if N == 0:
            assert Q == [n]
            pairs += 1
            continue
        R = [F(0)]
        for i in range(N + 1):
            kp = kappa_text(N, lam, i)
            assert kp >= 0 and (i != N or kp > 0) and (i != N - 1 or kp == 0)
            if i <= N - 2:
                assert (kp > 0) == (j >= 1)
            sq, _ = L.geg_sq_normalised(i, (lam + 1) / 2)
            R = padd(R, sq, (j + 1) * kp)
            coef += 1
        assert peq(Q, R), (n, j)
        if N == 1:
            assert peq(Q, [2 * lam * lam * (lam + 1), -2 * lam * lam * (lam + 1)])      # (j+1)*2 lam(lam+1)(1-t)
        pairs += 1
print('n=%d..%d: %d pairs (n,j), %d coefficients: Q_j = (j+1) sum kappa_i (square), kappa_i>=0 from the final formula. ALL OK  %.1fs' % (nmin, nmax, pairs, coef, time.time() - t0))

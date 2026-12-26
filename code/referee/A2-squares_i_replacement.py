# A2-squares: exact check, line by line, of the gap-free formulation of Step 3 recommended by the referee.
#  i1  G(k)=(N+k)(N-k+lam)g(k) (-N<=k<=N), G(N+1):=0:  G(k+1)=(N-k)(N+k+lam)g(k) for -N<=k<=N, G(-N)=0, G(1)=N(N+lam)g(0)
#      = (lam)_N (lam)_{N+1}/(N!(N-1)!);  telescoping over k=1..N for EVERY s>=0: lower boundary (1-s)p_s(1) = [s=0]
#  i2  A_s=s!(-1)^s(-N)_s(N+lam)_s/(lam+1)_s A_0  (from (lam+s)A_s=sN(N+lam)B_s, s>=1, and B_{s+1}=A_s-s^2 B_s, s>=0)
#  i3  Whipple division free (W') as a polynomial identity in ALL parameters a,b,c,d,e, n<=4 (symbolic)
#  i4  Psi_i := sum_{s=0}^{M} (-M)_s(2-M)_s(i+1)_s(lam/2+1+i)_s/((lam+2i+2)_s s!) ((lam-1)/2)_{M-s}(-1/2)_{M-s}, M=N-i,
#      equals (lam+1/2+i)_M ((lam+1)/2+i)_M Phi_1 for all M>=0, all lam>0 (no exceptional value), and
#      kappa_i = q_N N!/(N-i)! (N+lam)_i(lam/2+1)_i /((lam+1+i)_i ((lam+1)/2)_N (1/2)_N) (q_i-q_{N-1}) Psi_i   for ALL 0<=i<=N
#  i5  kappa_N = ((lam+1)_N)^2 (lam/2)_N/(N! (1/2)_N ((lam+1)/2)_N)
#  i6  parameters of the first use of Whipple, written out
#  i7  worked example lam=2,N=3 (n=5,j=1): 40+60cos+36cos2+14cos3 = 2 + (12/7)x^2 + (1024/7)((7x^3-3x)/4)^2, x=cos(theta/2)
import importlib.util
import os
import time
from fractions import Fraction as F
from sympy import QQ, ring

_p = os.path.join(os.path.dirname(os.path.abspath(__file__)), 'A2-squares_lib.py')
_s = importlib.util.spec_from_file_location('a2lib', _p)
L = importlib.util.module_from_spec(_s)
_s.loader.exec_module(L)
rf, fact, binom, padd, pmul, pad, peq = L.rf, L.fact, L.binom, L.padd, L.pmul, L.pad, L.peq
H = F(1, 2)
t0 = time.time()
lams = [F(1), F(2), F(3), F(4), F(5), F(7), F(9), F(13), F(3, 2), F(4, 3), F(22, 7), F(1001, 1000), F(101, 3), F(1, 2), F(1, 3), F(99, 100)]


def p(s, k):
    return F(0) if k < s else F(fact(k + s - 1), fact(k - s))


cnt = 0
for lam in lams:
    for N in range(1, 13):
        g = {k: L.g(N, lam, k) for k in range(-N, N + 1)}
        G = {k: (N + k) * (N - k + lam) * g[k] for k in range(-N, N + 1)}
        G[N + 1] = F(0)
        for k in range(-N, N + 1):
            assert G[k + 1] == (N - k) * (N + k + lam) * g[k]
        assert G[-N] == 0
        assert G[1] == N * (N + lam) * g[0] == rf(lam, N) * rf(lam, N + 1) / (fact(N) * fact(N - 1)) == rf(lam, N) * lam * rf(lam + 1, N) / (fact(N) * fact(N - 1))
        A, B = {}, {}
        for s in range(0, N + 3):
            assert (1 - s) * p(s, 1) == (1 if s == 0 else 0)
            tel = F(0)
            for k in range(1, N + 1):
                assert (k + 1 - s) * p(s, k + 1) == (k + s) * p(s, k)
                d = G[k] * (k - s) * p(s, k) - G[k + 1] * (k + 1 - s) * p(s, k + 1)
                assert d == 2 * g[k] * p(s, k) * ((lam + s) * k * k - s * N * (N + lam))
                tel += d
            assert tel == (G[1] if s == 0 else 0)
            A[s] = sum((k * k * g[k] * p(s, k) for k in range(1, N + 1)), F(0))
            B[s] = sum((g[k] * p(s, k) for k in range(1, N + 1)), F(0))
        assert 2 * lam * A[0] == G[1]
        for s in range(0, N + 2):
            assert B[s + 1] == A[s] - s * s * B[s]
            if s >= 1:
                assert (lam + s) * A[s] == s * N * (N + lam) * B[s]
            assert A[s] == fact(s) * (-1) ** s * rf(F(-N), s) * rf(N + lam, s) / rf(lam + 1, s) * A[0]
        cnt += 1
print('i1/i2 telescoping with k from 1 for every s: %d pairs OK  %.1fs' % (cnt, time.time() - t0))

# i3 fully symbolic (W')
R, a, b, c, d, e = ring('a,b,c,d,e', QQ)


def prf(x, n):
    r = R.one
    for i in range(n):
        r = r * (x + i)
    return r


for n in range(0, 5):
    f = a + b + c - n + 1 - d - e
    lhs = rhs = R.zero
    for s in range(n + 1):
        w = prf(R(-n), s) * prf(a, s) * QQ(1, fact(s)) * prf(d + s, n - s)            # multiplied by (d)_n
        lhs += w * prf(b, s) * prf(c, s) * prf(e + s, n - s) * prf(f + s, n - s)
        rhs += w * prf(d - b, s) * prf(d - c, s) * prf(e - a, n - s) * prf(f - a, n - s)
    assert lhs == rhs
    # control: a wrong balance is detected
    if n >= 1:
        f2 = f + 1
        l2 = r2 = R.zero
        for s in range(n + 1):
            w = prf(R(-n), s) * prf(a, s) * QQ(1, fact(s)) * prf(d + s, n - s)
            l2 += w * prf(b, s) * prf(c, s) * prf(e + s, n - s) * prf(f2 + s, n - s)
            r2 += w * prf(d - b, s) * prf(d - c, s) * prf(e - a, n - s) * prf(f2 - a, n - s)
        assert l2 != r2
print("i3 (W') as polynomial identity in a,b,c,d,e: n<=4 OK (control with wrong balance fails)  %.1fs" % (time.time() - t0))

cnt = 0
for lam in lams:
    q = [rf(lam + 1, i) / fact(i) for i in range(0, 14)]
    for N in range(1, 13):
        ref = L.kappa_by_elimination(N, lam)
        for i in range(0, N + 1):
            M = N - i
            Psi = F(0)
            for s in range(0, M + 1):
                term = rf(F(-M), s) * rf(F(2 - M), s) * rf(F(i + 1), s) * rf(lam / 2 + 1 + i, s) / (rf(lam + 2 * i + 2, s) * fact(s)) * rf((lam - 1) / 2, M - s) * rf(-H, M - s)
                if M >= 2 and s >= M - 1:
                    assert term == 0
                elif M >= 2 and lam >= 1:
                    assert term <= 0 and (term < 0) == (lam > 1)
                Psi += term
            Phi1 = L.hyp1([F(-M), N + lam + i, lam + 1 + i, lam / 2 + 1 + i], [lam + H + i, (lam + 1) / 2 + i, lam + 2 * i + 2], M)
            Phi2 = L.hyp1([F(-M), N + lam + i, F(1 + i), lam / 2 + 1 + i], [H + i, (lam + 1) / 2 + i, lam + 2 * i + 2], M)
            assert Psi == rf(lam + H + i, M) * rf((lam + 1) / 2 + i, M) * Phi1
            # i6 first use of Whipple: a=N+lam+i, b=lam+1+i, c=lam/2+1+i, d=lam+2i+2, e=lam+1/2+i, f=(lam+1)/2+i
            aa, bb, cc, dd, ee, ff = N + lam + i, lam + 1 + i, lam / 2 + 1 + i, lam + 2 * i + 2, lam + H + i, (lam + 1) / 2 + i
            assert aa + bb + cc - M + 1 == dd + ee + ff
            assert (dd - bb, dd - cc, aa + 1 - M - ee, aa + 1 - M - ff) == (1 + i, lam / 2 + 1 + i, H + i, (lam + 1) / 2 + i)
            assert rf(ee - aa, M) == (-1) ** M * rf(H + i, M) and rf(ff - aa, M) == (-1) ** M * rf((lam + 1) / 2 + i, M)
            assert rf(lam + H + i, M) * Phi1 == rf(H + i, M) * Phi2
            ci = q[N] * F(fact(N), fact(N - i)) * rf(N + lam, i) * rf(lam / 2 + 1, i) / (rf(lam + 1 + i, i) * rf((lam + 1) / 2, N) * rf(H, N))
            assert ci > 0
            assert ci * (q[i] - q[N - 1]) * Psi == ref[i], (lam, N, i)
            if i == N:
                assert Psi == 1
                assert ref[i] == rf(lam + 1, N) ** 2 * rf(lam / 2, N) / (fact(N) * rf(H, N) * rf((lam + 1) / 2, N))
            cnt += 1
print('i4/i5/i6 single formula for kappa_i, no exceptional lambda: %d coefficients OK  %.1fs' % (cnt, time.time() - t0))

# i7
T3 = [F(0)]
for k, v in enumerate((40, 60, 36, 14)):
    T3 = padd(T3, L.cos_k(k), F(v))
assert peq(T3, L.T_poly(3, F(2)))
sq = L.even_x_to_t(pmul([0, F(-3, 4), 0, F(7, 4)], [0, F(-3, 4), 0, F(7, 4)]))
assert peq(sq, L.geg_sq_normalised(3, F(3, 2))[0])
rhs = padd(padd([F(2)], [F(1), F(-1)], F(12, 7)), sq, F(1024, 7))
assert peq(T3, rhs) and L.kappa_by_elimination(3, F(2)) == [2, F(12, 7), 0, F(1024, 7)]
assert [5 * 16, 4 * 3 * 5, 3 * 2 * 6, 2 * 1 * 7] == [80, 60, 36, 14] and [F(v) / 2 for v in (80, 120, 72, 28)] == [40, 60, 36, 14]
print('i7 worked example OK')
print('ALL OK  %.1fs' % (time.time() - t0))

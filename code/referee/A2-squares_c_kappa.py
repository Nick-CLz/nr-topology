# A2-squares, part (c) of Step 3 of notes/PROOF-all-n.md. EXACT rational arithmetic only.
# Reference value: kappa_i obtained by back substitution from T_N (definition) and the squares (Gegenbauer recurrence);
# no hypergeometric formula enters it.
#  c1  reference == two-term expression with Phi_1 and Phi_2 (before any transformation), prefactors included
#  c2  Phi_1 = (1/2+i)_M/(lambda+1/2+i)_M Phi_2 (first use of Whipple); balanced condition of both 4F3
#  c3  reference == simplified formula of the text with i!(q_i-q_{N-1}) Phi_1, for i=0..N
#  c4  signs: (-1)^i(-N)_i>0, q_i increasing, i=N: Phi_1=1, kappa_N>0; i=N-1: kappa=0; i<=N-2: Phi_1<=0, kappa_i>=0
#  c5  all lower parameters (both sides of the first use) are positive, so nothing can vanish there
#  c6  control: the same signs FAIL for lambda<1 (kappa_i<0), so lambda>=1 is really used
import importlib.util
import os
import time
from fractions import Fraction as F

_p = os.path.join(os.path.dirname(os.path.abspath(__file__)), 'A2-squares_lib.py')
_s = importlib.util.spec_from_file_location('a2lib', _p)
L = importlib.util.module_from_spec(_s)
_s.loader.exec_module(L)
rf, fact, binom, padd, pmul, pad, peq = L.rf, L.fact, L.binom, L.padd, L.pmul, L.pad, L.peq
H = F(1, 2)
t0 = time.time()

lams = [F(1), F(2), F(3), F(4), F(5), F(6), F(7), F(9), F(11), F(15), F(3, 2), F(4, 3), F(22, 7), F(1001, 1000), F(10 ** 6 + 1, 10 ** 6), F(101, 3), F(60)]
lams_low = [F(1, 2), F(1, 3), F(9, 10), F(999, 1000), F(1, 100)]
NMAX = 13


def q(lam, i):
    return rf(lam + 1, i) / fact(i)


def phi_params(N, lam, i):
    M = N - i
    p1 = ([F(-M), N + lam + i, lam + 1 + i, lam / 2 + 1 + i], [lam + H + i, (lam + 1) / 2 + i, lam + 2 * i + 2])
    p2 = ([F(-M), N + lam + i, F(1 + i), lam / 2 + 1 + i], [H + i, (lam + 1) / 2 + i, lam + 2 * i + 2])
    return M, p1, p2


def prefactor(N, lam, i):
    M = N - i
    r = rf(lam, N) * (lam + N) / (lam * fact(N))
    r *= (-1) ** i * rf(F(-N), i) * rf(N + lam, i) * rf(lam / 2 + 1, i) / (fact(i) * rf(lam + 1 + i, i) * rf((lam + 1) / 2, i))
    r *= rf(lam + H + i, M) / rf(H, N)
    return r


cnt = 0
zero_kappa = {}
for lam in lams + lams_low:
    for N in range(1, NMAX + 1):
        ref = L.kappa_by_elimination(N, lam)
        S1 = rf(lam, N) * rf(lam + H, N) / (fact(N) * rf(H, N))
        S2 = rf(lam, N) * rf(lam, N + 1) / (lam * fact(N) * fact(N - 1))
        for i in range(0, N + 1):
            M, (u1, l1), (u2, l2) = phi_params(N, lam, i)
            assert sum(l1) == sum(u1) + 1 and sum(l2) == sum(u2) + 1                          # balanced
            assert min(l1) > 0 and min(l2) > 0                                                # c5
            Phi1 = L.hyp1(u1, l1, M)
            Phi2 = L.hyp1(u2, l2, M)
            # c1: series coefficient * inversion coefficient, s=i+r
            com = (-1) ** i * rf(F(-N), i) * rf(N + lam, i) * rf(lam / 2 + 1, i) / (rf((lam + 1) / 2, i) * fact(i) * rf(lam + 1 + i, i))
            two = ((lam + N) * S1 * com * rf(lam + 1, i) / rf(lam + H, i) * Phi1 - S2 * com * fact(i) / rf(H, i) * Phi2) / lam
            assert two == ref[i], (lam, N, i)
            # c2
            assert Phi1 == rf(H + i, M) / rf(lam + H + i, M) * Phi2
            # c3
            form = prefactor(N, lam, i) * fact(i) * (q(lam, i) - q(lam, N - 1)) * Phi1
            assert form == ref[i], (lam, N, i)
            # c4
            assert (-1) ** i * rf(F(-N), i) == F(fact(N), fact(N - i)) > 0
            assert prefactor(N, lam, i) > 0
            dq = q(lam, i) - q(lam, N - 1)
            assert (dq > 0) == (i == N) and (dq == 0) == (i == N - 1) and (dq < 0) == (i <= N - 2)
            if i == N:
                assert Phi1 == 1 and ref[i] > 0
            elif i == N - 1:
                assert ref[i] == 0
            elif lam >= 1:
                assert Phi1 <= 0 and ref[i] >= 0
                assert (Phi1 == 0) == (lam == 1) == (ref[i] == 0)
            else:                                                                              # c6
                assert Phi1 > 0 and ref[i] < 0
            cnt += 1
    # q_i is the Gegenbauer value at 1
    for i in range(0, NMAX + 1):
        assert q(lam, i) == sum(L.gegenbauer(i, (lam + 1) / 2)[1:], L.gegenbauer(i, (lam + 1) / 2)[0]) * 1
print('c1-c5  %d coefficients kappa_i (lambda in %d values, N<=%d, 0<=i<=N): all four expressions agree, all signs as claimed' % (cnt, len(lams) + len(lams_low), NMAX))
print('       kappa_i = 0 for i<=N-2 exactly when lambda = 1;  for 0<lambda<1 every kappa_i with i<=N-2 is NEGATIVE')
# explicit small cases by hand
for lam in lams:
    k1 = L.kappa_by_elimination(1, lam)
    assert k1 == [0, 2 * lam * (lam + 1)]                                   # T_1 = 2 lam(lam+1) cos^2(theta/2)
    k2 = L.kappa_by_elimination(2, lam)
    # M=2,i=0 from (d): Phi_1=((lam-1)/2)_2 (-1/2)_2/((lam+1/2)_2((lam+1)/2)_2), Psi=1
    ph = rf((lam - 1) / 2, 2) * rf(-H, 2) / (rf(lam + H, 2) * rf((lam + 1) / 2, 2))
    assert k2[0] == prefactor(2, lam, 0) * (1 - (lam + 1)) * ph == lam * (lam - 1) * (lam + 1) * (lam + 2) / (6 * (lam + 3)) * 1
    assert k2[1] == 0
print('small cases N=1 (T_1=2lam(lam+1)cos^2(theta/2)) and N=2 (kappa_0=lam(lam-1)(lam+1)(lam+2)/(6(lam+3)), kappa_1=0) OK')
print('ALL OK  %.1fs' % (time.time() - t0))

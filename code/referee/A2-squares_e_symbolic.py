# A2-squares: Step 3 of notes/PROOF-all-n.md symbolically in lambda (exact arithmetic in the field Q(X)).
# usage: python3 A2-squares_e_symbolic.py [Nmax]     (default 7)
#  e1  every identity of (a),(b),(c),(d) as an identity of rational functions of lambda, for all N<=Nmax, 0<=i<=N
#  e2  kappa_i(1+x): numerator and denominator have only nonnegative coefficients in x  => kappa_i>=0 for all real lambda>=1,
#      an independent certificate of the Proposition for N<=Nmax which does not use Whipple's transformation at all
#  e3  manifestly nonnegative closed form for kappa_i, i<=N-2 (division free, valid at lambda=1 too)
#  e4  sharpness: for 0<lambda<1 the inequality T_2>=0 is false: min T_2 = lam(lam+1)(lam+2)(lam-1)/(6(lam+3)) at cos(theta)=-(lam+1)/(lam+3)
import importlib.util
import os
import sys
import time
from fractions import Fraction as F
from sympy import QQ
from sympy.polys.fields import field

_p = os.path.join(os.path.dirname(os.path.abspath(__file__)), 'A2-squares_lib.py')
_s = importlib.util.spec_from_file_location('a2lib', _p)
L = importlib.util.module_from_spec(_s)
_s.loader.exec_module(L)
rf, fact, binom, padd, pmul, pad, peq = L.rf, L.fact, L.binom, L.padd, L.pmul, L.pad, L.peq
NMAX = int(sys.argv[1]) if len(sys.argv) > 1 else 7
t0 = time.time()
K, lam = field('X', QQ)
U = K.one
H = U / 2


def num(v):
    return U * F(v).numerator / F(v).denominator


def shift_coeffs(p):
    """coefficients of p(1+x) for a polynomial p in Q[X]"""
    R = p.ring
    X = R.gens[0]
    q = p.compose(X, X + 1)
    d = q.degree()
    return [q.coeff(X ** k) if k > 0 else q.coeff(1) for k in range(d + 1)]


tot = 0
certs = 0
for N in range(1, NMAX + 1):
    # (a)
    T = L.T_poly(N, lam)
    S0 = [K.zero]
    S1 = [K.zero]
    for k in range(N + 1):
        gk = L.g(N, lam, k)
        assert lam * L.T_coeff(N, lam, k) == (lam + N) * gk - k * gk
        w = 1 if k == 0 else 2
        S0 = padd(S0, L.cos_k(k), gk * w)
        S1 = padd(S1, L.cos_k(k), gk * (w * k))
    assert peq(S0, L.even_x_to_t(L.gegenbauer(2 * N, lam)))
    P0 = rf(lam, N) * rf(lam + H, N) / (rf(H, N) * fact(N))
    P1 = rf(lam, N) * rf(lam, N + 1) / (lam * (fact(N) * fact(N - 1)))
    mN = -N * U
    h0 = [P0 * rf(mN, s) * rf(N + lam, s) / (rf(lam + H, s) * fact(s)) for s in range(N + 1)]
    h1 = [P1 * rf(mN, s) * rf(N + lam, s) * rf(U, s) / (rf(H, s) * rf(lam + 1, s) * fact(s)) for s in range(N + 1)]
    assert peq(S0, h0) and peq(S1, h1)
    assert peq([lam * v for v in T], padd([(lam + N) * v for v in h0], h1, -1))
    # reference kappa by elimination
    ref = L.kappa_by_elimination(N, lam)
    mu = (lam + 1) / 2
    rec = [K.zero]
    for i in range(N + 1):
        # (b)
        sq, v1 = L.geg_sq_normalised(i, mu)
        assert v1 == rf(lam + 1, i) / fact(i)
        assert peq(sq, [rf(-i * U, s) * rf(i + lam + 1, s) * rf(mu, s) / (rf(lam + 1, s) * rf(lam / 2 + 1, s) * fact(s)) for s in range(i + 1)])
        rec = padd(rec, sq, ref[i])
        # (c)
        M = N - i
        a1 = [-M * U, N + lam + i, lam + 1 + i, lam / 2 + 1 + i]
        b1 = [lam + H + i, (lam + 1) / 2 + i, lam + 2 * i + 2]
        a2 = [-M * U, N + lam + i, (1 + i) * U, lam / 2 + 1 + i]
        b2 = [H + i, (lam + 1) / 2 + i, lam + 2 * i + 2]
        assert sum(b1[1:], b1[0]) == sum(a1[1:], a1[0]) + 1 and sum(b2[1:], b2[0]) == sum(a2[1:], a2[0]) + 1
        Phi1 = L.hyp1(a1, b1, M)
        Phi2 = L.hyp1(a2, b2, M)
        assert Phi1 == rf(H + i, M) / rf(lam + H + i, M) * Phi2
        qi = rf(lam + 1, i) / fact(i)
        qN = rf(lam + 1, N - 1) / fact(N - 1)
        pre = rf(lam, N) * (lam + N) / (lam * fact(N))
        pre = pre * ((-1) ** i * rf(mN, i)) * rf(N + lam, i) * rf(lam / 2 + 1, i) / (fact(i) * rf(lam + 1 + i, i) * rf((lam + 1) / 2, i))
        pre = pre * rf(lam + H + i, M) / rf(H, N)
        form = pre * fact(i) * (qi - qN) * Phi1
        assert form == ref[i], (N, i)
        # (d)
        if M >= 2:
            Psi = K.zero
            Sig = K.zero
            for s in range(0, M - 1):
                Psi = Psi + rf(-M * U, s) * rf((2 - M) * U, s) * rf((i + 1) * U, s) * rf(lam / 2 + 1 + i, s) / (rf(lam + 2 * i + 2, s) * rf(num(F(3, 2) - M), s) * rf((3 - lam) / 2 - M, s) * fact(s))
                Sig = Sig + rf(-M * U, s) * rf((2 - M) * U, s) * rf((i + 1) * U, s) * rf(lam / 2 + 1 + i, s) / (rf(lam + 2 * i + 2, s) * fact(s)) * rf((lam - 1) / 2, M - s) * (-rf(-H, M - s))
            assert Phi1 == rf((lam - 1) / 2, M) * rf(-H, M) / (rf(lam + H + i, M) * rf((lam + 1) / 2 + i, M)) * Psi
            # e3
            closed = rf(lam, N) * (lam + N) / (lam * rf(H, N) * rf((lam + 1) / 2, N) * fact(N - i)) * rf(N + lam, i) * rf(lam / 2 + 1, i) / rf(lam + 1 + i, i) * (qN - qi) * Sig
            assert closed == ref[i], (N, i)
        if i == N - 1:
            assert ref[i] == 0
        # e2
        if i != N - 1:
            nu, de = ref[i].numer, ref[i].denom
            cn, cd = shift_coeffs(nu), shift_coeffs(de)
            if cd[-1] < 0:
                cn, cd = [-v for v in cn], [-v for v in cd]
            assert all(v >= 0 for v in cn) and all(v >= 0 for v in cd) and cd[0] > 0, (N, i, cn, cd)
            assert (cn[0] == 0) == (i <= N - 2)            # vanishes at lambda=1 iff i<=N-2
            certs += 1
        tot += 1
    assert peq(rec, T)
    print('N=%d OK  %.1fs' % (N, time.time() - t0))
    sys.stdout.flush()
print('e1/e3  all identities of (a)-(d) hold in Q(lambda) for N<=%d: %d pairs (N,i)' % (NMAX, tot))
print('e2     certificate kappa_i(1+x) = (polynomial with coefficients >=0)/(polynomial with coefficients >=0): %d coefficients' % certs)

# e4 sharpness, N=2
T = L.T_poly(2, lam)                                       # polynomial in t=(1-cos theta)/2
c = -(lam + 1) / (lam + 3)
tt = (1 - c) / 2
val = T[0] + T[1] * tt + T[2] * tt * tt
assert val == lam * (lam + 1) * (lam + 2) * (lam - 1) / (6 * (lam + 3))
assert T[1] + 2 * T[2] * tt == 0
print('e4     min over theta of T_2 = lam(lam+1)(lam+2)(lam-1)/(6(lam+3)) at cos(theta)=-(lam+1)/(lam+3): negative for 0<lam<1, 0 at lam=1')
print('ALL OK  %.1fs' % (time.time() - t0))

#!/usr/bin/env python3
"""A6-falsify, the bridge between statements (2), (3) and (1), in EXACT rational arithmetic.

For rational t_1 > t_2 >= 1 (y_i = log t_i) the numbers  phi(k^2) = cosh L_k - 1 = (h_k(y1)-h_k(y2))^2/(2 h_k(y1)h_k(y2)) are rational.
Tested, with nodes nu_i = (m-i)^2:
  (i)   a_j = (-1)^j phi[nu_0,...,nu_j] >= 0, j = 0..m, and a_0 = 0           (consequence of statement (2); exact signs)
  (ii)  phi(k^2) = sum_j a_j j!^2 binom(m-k,j) binom(m+k,j)                     (Newton interpolation)
  (iii) (n-|k|) binom(m-|k|,j) binom(m+|k|,j) = (j+1) (lam+1)_{N-|k|}(lam)_{N+|k|}/((N-|k|)!(N+|k|)!), lam=j+1, N=m-j
  (iv)  V_0 = cosh mD - cosh L_0 + F_n + (1/n) sum_{j>=1} a_j j!^2 Q_j  at random rational cos(theta)
mode 'hp' does (i) for larger n with 2500-digit fixed point (values below the noise level are reported as undecided).
usage: python3 A6-falsify_newton.py exact n_lo n_hi samples seed | hp n1,n2,... samples seed
"""
import sys, math, random, time
from fractions import Fraction as Fr
from mpmath import mp, mpf, cosh


def hlist(m, X, one):
    h = [0 * one] * (m + 2); h[m] = one
    for k in range(m, 0, -1):
        h[k - 1] = ((m + k + 1) * h[k + 1] + k * X * h[k]) / (m - k + 1)
    return h[:m + 1]


def newton_coeffs(m, phi):
    """phi: list phi(k^2), k=0..m.  returns (-1)^j phi[nu_0..nu_j] via the divided-difference table"""
    nu = [(m - i) ** 2 for i in range(m + 1)]
    d = [phi[m - i] for i in range(m + 1)]
    a = [d[0]]
    for j in range(1, m + 1):
        d = [(d[i + 1] - d[i]) / (nu[i + j] - nu[i]) for i in range(m + 1 - j)]
        a.append(d[0] * (-1) ** j)
    return a


def poch(a, s):
    r = Fr(1)
    for i in range(s): r *= a + i
    return r


def mode_exact(nlo, nhi, samples, seed):
    rng = random.Random(seed); t0 = time.time(); neg = zero = tot = 0; bad = []
    for n in range(nlo, nhi + 1):
        m = n - 1
        for j in range(0, m + 1):                                    # (iii)
            N = m - j; lam = j + 1
            for k in range(N + 1):
                L = (n - k) * math.comb(m - k, j) * math.comb(m + k, j)
                Rr = (j + 1) * poch(lam + 1, N - k) * poch(lam, N + k) / (math.factorial(N - k) * math.factorial(N + k))
                if L != Rr: bad.append(('(iii)', n, j, k))
        for s in range(samples):
            t2 = rng.choice([Fr(1), 1 + Fr(1, 1000), Fr(rng.randint(100, 300), 100), Fr(n), Fr(rng.randint(10, 20 * n), 10)])
            t1 = t2 * rng.choice([1 + Fr(1, 10 ** 6), 1 + Fr(1, 100), Fr(rng.randint(11, 40), 10), Fr(rng.randint(5, 30))])
            A = hlist(m, t1 + 1 / t1, Fr(1)); B = hlist(m, t2 + 1 / t2, Fr(1))
            phi = [(a - b) ** 2 / (2 * a * b) for a, b in zip(A, B)]
            a = newton_coeffs(m, phi); tot += m
            if a[0] != 0: bad.append(('a_0', n, t1, t2))
            neg += sum(1 for v in a[1:] if v < 0); zero += sum(1 for v in a[1:] if v == 0)
            for j, v in enumerate(a[1:], 1):
                if v < 0: bad.append(('a_j<0', n, j, t1, t2, float(v)))
            for k in range(m + 1):                                   # (ii)
                if phi[k] != sum(a[j] * math.factorial(j) ** 2 * math.comb(m - k, j) * math.comb(m + k, j) for j in range(m + 1)):
                    bad.append(('(ii)', n, k))
            # (iv)
            c = Fr(rng.randint(-1000, 1000), 1000); T = [Fr(1), c]
            for k in range(1, m): T.append(2 * c * T[k] - T[k - 1])
            cs = [1 - Fr(k, n) for k in range(m + 1)]
            chL = [(A[k] / B[k] + B[k] / A[k]) / 2 for k in range(m + 1)]
            chD = ((t1 / t2) ** m + (t2 / t1) ** m) / 2
            V0 = chD + 2 * sum(cs[k] * chL[k] * T[k] for k in range(1, m + 1))
            F = 1 + 2 * sum(cs[k] * T[k] for k in range(1, m + 1))
            rhs = chD - chL[0] + F
            for j in range(1, m + 1):
                Q = sum((n - k) * math.comb(m - k, j) * math.comb(m + k, j) * T[k] * (2 if k else 1) for k in range(m - j + 1))
                if Q < 0: bad.append(('Q_j<0', n, j, c))
                rhs += a[j] * math.factorial(j) ** 2 * Q / n
            if V0 != rhs: bad.append(('(iv)', n, t1, t2, c))
            if V0 < F + chD - chL[0] or not chD > chL[0]: bad.append(('(1) fails', n, t1, t2, c))
        if n % 5 == 0 or n == nhi:
            print('n=%d: running: %d coefficients a_j (j>=1), negative %d, zero %d, failures of (i)-(iv) %d, %.1fs' % (n, tot, neg, zero, len(bad), time.time() - t0), flush=True)
    print('TOTAL exact newton: a_j tested %d, negative %d, zero %d, other failures %d %s' % (tot, neg, zero, len(bad), bad[:3]))


class FX:
    """minimal fixed-point numbers for the generic routines above"""
    B = 8300
    __slots__ = ('v',)
    def __init__(s, v): s.v = v
    def __add__(s, o): return FX(s.v + o.v)
    def __sub__(s, o): return FX(s.v - o.v)
    def __mul__(s, o): return FX(s.v * o) if isinstance(o, int) else FX((s.v * o.v) >> FX.B)
    __rmul__ = __mul__
    def __truediv__(s, o): return FX(s.v // o) if isinstance(o, int) else FX((s.v << FX.B) // o.v)


def mode_hp(ns, samples, seed):
    rng = random.Random(seed); t0 = time.time(); mp.prec = FX.B + 100; one = FX(1 << FX.B)
    for n in ns:
        m = n - 1; ln = math.log(n); neg = und = pos = 0
        for s in range(samples):
            y2 = rng.choice([0, 1e-3, rng.uniform(0, 1), rng.uniform(0, 2 * ln), ln]); D = math.exp(rng.uniform(math.log(1e-3), math.log(4)))
            A, B = [hlist(m, FX(int(mp.nint(2 * cosh(mpf(y)) * (1 << FX.B)))), one) for y in (mpf(y2) + mpf(D), y2)]
            phi = [(a - b) * (a - b) / (2 * (a * b)) for a, b in zip(A, B)]
            # error model: phi has relative error <= 2^60 * 2^-B (positive recurrence ~ m ulps; the subtraction a-b loses at most
            # ~ log2(1/(m D tanh y_1)) < 40 bits here) plus 2^60 ulps absolute; it is propagated rigorously through the table.
            nu = [(m - i) ** 2 for i in range(m + 1)]
            d = [phi[m - i].v for i in range(m + 1)]
            e = [(abs(v) >> (FX.B - 60)) + (1 << 60) for v in d]
            for j in range(1, m + 1):
                w = [nu[i] - nu[i + j] for i in range(m + 1 - j)]
                d = [(d[i] - d[i + 1]) // w[i] for i in range(m + 1 - j)]
                e = [(e[i] + e[i + 1]) // w[i] + 2 for i in range(m + 1 - j)]
                # phi[nu_i..nu_{i+j}] = (d_{i+1}-d_i)/(nu_{i+j}-nu_i) = (d_i-d_{i+1})/w_i,  w_i > 0
                val = d[0]
                val = val * (-1) ** j
                if abs(val) <= e[0]: und += 1
                elif val > 0: pos += 1
                else: neg += 1
        print('n=%d hp (2500 digits): %d samples, a_j positive %d, negative %d, undecided %d, %.1fs' % (n, samples, pos, neg, und, time.time() - t0), flush=True)


if __name__ == '__main__':
    mode = sys.argv[1] if len(sys.argv) > 1 else 'exact'
    if mode == 'exact':
        a = [int(v) for v in sys.argv[2:]]; a += [2, 12, 6, 1][len(a):]; mode_exact(*a)
    else:
        ns = [int(v) for v in sys.argv[2].split(',')] if len(sys.argv) > 2 else [60]
        mode_hp(ns, int(sys.argv[3]) if len(sys.argv) > 3 else 5, int(sys.argv[4]) if len(sys.argv) > 4 else 1)

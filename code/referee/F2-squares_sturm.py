#!/usr/bin/env python3
"""Referee F2-squares, part 4: a proof-independent exact test of Proposition "Q" (Q_j >= 0) for m <= 60.

Q_j(theta) is written as a polynomial with integer coefficients in x = cos(theta) (Chebyshev recurrence) and its
distinct real zeros in the half-open interval (-1,1] are counted exactly by a Sturm chain in integer arithmetic
(pseudo-remainders with positive multipliers, primitive parts).  For m <= 24 the count is cross-checked against
sympy's Poly.count_roots on the closed interval [-1,1].
Expected, and checked:
    1 <= j <= m-2 :  no zero in (-1,1] and Q_j(pi) > 0   (so Q_j > 0 for ALL theta, also at theta = pi)
    j = m-1       :  no zero in (-1,1], Q_{m-1}(pi) = 0   (Q_{m-1} = const * cos^2(theta/2))
    j = m         :  Q_m = n
    j = 0         :  Q_0 = n F_n: floor((n-1)/2) distinct zeros in (-1,1), all of even multiplicity (classical;
                     the multiplicity is not tested here, only the number of distinct zeros)
Together with Q_j(0) > 0 this gives Q_j > 0 on (-pi,pi) for 1 <= j <= m <= 60, independently of both proofs.

Run:  python3 F2-squares_sturm.py              m = 1..60   (about 15 s of CPU)
      python3 F2-squares_sturm.py 10 20        m = 10..20
No files are read or written.
"""
import sys
import time
from math import comb, gcd

_T = [[1], [0, 1]]


def cheb(k):
    while len(_T) <= k:
        a = [0] + [2 * c for c in _T[-1]]
        b = _T[-2] + [0] * (len(a) - len(_T[-2]))
        _T.append([u - v for u, v in zip(a, b)])
    return _T[k]


def Q_coeffs(m, j):
    n = m + 1
    return [(n - k) * comb(m - k, j) * comb(m + k, j) for k in range(0, m - j + 1)]


def Q_poly_in_x(m, j):
    """integer coefficients, low degree first"""
    co = Q_coeffs(m, j)
    P = [0] * (m - j + 1)
    P[0] += co[0]
    for k in range(1, m - j + 1):
        for d, c in enumerate(cheb(k)):
            P[d] += 2 * co[k] * c
    return P


def primitive(p):
    g = 0
    for c in p:
        g = gcd(g, c)
    return [c // g for c in p] if g > 1 else p


def strip(p):
    while p and p[-1] == 0:
        p.pop()
    return p


def sturm_chain(P):
    """p0=P, p1=P', p_{i+1} = -(positive multiple of) rem(p_{i-1}, p_i); integer arithmetic."""
    p0 = primitive(strip(list(P)))
    p1 = primitive(strip([i * c for i, c in enumerate(p0)][1:]))
    chain = [p0, p1]
    while len(chain[-1]) > 1:
        p, q = chain[-2], chain[-1]
        r = list(p)
        lq = q[-1]
        dq = len(q) - 1
        while len(r) - 1 >= dq and r:
            lr = r[-1]
            sh = len(r) - 1 - dq
            mult = abs(lq)                      # positive multiplier
            s = lr if lq > 0 else -lr
            r = [mult * c for c in r]
            for i, c in enumerate(q):
                r[i + sh] -= s * c
            assert r[-1] == 0
            r.pop()
            strip(r)
        if not r:
            break                               # chain[-1] is (a multiple of) gcd(P, P')
        chain.append(primitive([-c for c in r]))
    return chain


def ev(p, a):
    r = 0
    for c in reversed(p):
        r = r * a + c
    return r


def variations(chain, a):
    s = [ev(p, a) for p in chain]
    s = [v for v in s if v != 0]
    return sum(1 for u, v in zip(s, s[1:]) if (u > 0) != (v > 0))


def count_roots_half_open(P):
    """distinct real zeros of P in (-1,1]; requires that -1 and 1 are not multiple zeros (checked)."""
    ch = sturm_chain(P)
    assert ev(ch[-1], -1) != 0 and ev(ch[-1], 1) != 0, "an endpoint is a multiple zero"
    return variations(ch, -1) - variations(ch, 1)


def main(mmin, mmax):
    t0 = time.time()
    fails = []
    cnt = 0
    cross = 0
    for m in range(mmin, mmax + 1):
        n = m + 1
        for j in range(0, m + 1):
            P = Q_poly_in_x(m, j)
            v1 = ev(P, 1)                 # theta = 0
            vm1 = ev(P, -1)               # theta = pi
            if v1 <= 0 or vm1 < 0:
                fails.append((m, j, "value at 0 or pi"))
            cnt += 1
            if j == m:
                if P != [n]:
                    fails.append((m, j, "Q_m != n"))
                continue
            nroots = count_roots_half_open(P)
            if j == 0:
                # zeros of the Fejer kernel in (-1,1): theta = 2 pi l/n, 1 <= l < n/2
                if nroots != (n - 1) // 2 or (vm1 == 0) != (n % 2 == 0):
                    fails.append((m, j, "Q_0: %d distinct zeros in (-1,1], expected %d" % (nroots, (n - 1) // 2)))
            elif j == m - 1:
                if not (nroots == 0 and vm1 == 0):
                    fails.append((m, j, "Q_{m-1}: zeros %d, value at pi %s" % (nroots, vm1)))
            else:
                if nroots != 0 or vm1 <= 0:
                    fails.append((m, j, "Q_j has %d zero(s) in (-1,1], value at pi %s" % (nroots, vm1)))
            if m <= 24:
                import sympy as sp
                xs = sp.symbols('x')
                c2 = sp.Poly(P[::-1], xs, domain='ZZ').count_roots(-1, 1)      # closed interval
                if c2 != nroots + (1 if vm1 == 0 else 0):
                    fails.append((m, j, "cross-check with sympy: %d vs %d" % (c2, nroots)))
                cross += 1
        if m % 10 == 0 or m == mmax:
            print("   m <= %d done, %.1f s" % (m, time.time() - t0), flush=True)
    print("Q_j as a polynomial in cos(theta), %d <= m <= %d, 0 <= j <= m: %d polynomials   [EXACT]" % (mmin, mmax, cnt))
    print("   1<=j<=m-2: no zero in [-1,1];  j=m-1: only zero at theta=pi;  j=m: Q_m=n;  j=0: floor((n-1)/2) distinct zeros in (-1,1)")
    print("   cross-checked with sympy count_roots for %d polynomials (m<=24)" % cross)
    if fails:
        print("FAILURES:", fails[:20])
        sys.exit(1)
    print("ALL CHECKS PASSED  (%.1f s)" % (time.time() - t0))


if __name__ == "__main__":
    a = [int(s) for s in sys.argv[1:]]
    if len(a) == 2:
        main(a[0], a[1])
    else:
        main(1, 60)

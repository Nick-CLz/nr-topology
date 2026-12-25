"""Exact polynomial certificates for the convexity of the sequence (d_k) of Theorem thm:convex.

This is the script written by referee R4 during the referee pass of 2026-12-25
(code/referee/R4-explicit_small_n_certificate.py), copied here unchanged apart from this paragraph because
Proposition prop:small of the paper (PC(n) for 3 <= n <= 7; convexity for e^{2 y_2} >= ceil(n^3/16), 8 <= n <= 20)
rests on it.  In the paper the second differences are written Delta_j; here they are D_j.

  default run:  n = 3..7: "(d_k) is convex for ALL pairs y_1 > y_2 >= 0" (relevant to Remark rem:sharpconvex, which
                claims a failure threshold for 3 <= n), with n = 8 as a control where the certificate must fail.
  argument B [nmax]:  n = 8..nmax (default 15; "B 16" takes about 2.5 minutes): certificates on the CONTINUUM
                e^{2 y_2} >= X0, all D > 0, for X0 = 2 n^3 (the range of Theorem thm:convex), X0 = ceil(n^3/10) and
                X0 = ceil(n^3/16).  (A certificate with base X0 covers every X >= X0, so the three are nested.)
  argument C nmin nmax:  the same with the single base X0 = ceil(n^3/16), for nmin <= n <= nmax (default 17..19;
                "C 20 20" takes about 1.5 minutes).

EXACT: the certificates use only integer polynomial arithmetic (sympy Poly over ZZ).  mpmath is used only in the
cross-check (C2) of the polynomial model against the defining sum eq:hk.

Notation: X = e^{2 y_2}, w = e^{D} >= 1 (D = y_1 - y_2), P_k = p_k(X), R_k = p_k(X w^2), e_k = m - k.  Then
    e^{L_k} = w^{-e_k} R_k / P_k,      cosh L_k = (R_k^2 + w^{2 e_k} P_k^2) / (2 w^{e_k} R_k P_k),
    d_0 = (w^{2m} + 1) / (2 w^m),      d_k = (1 - k/n) cosh L_k  (1 <= k <= m),      d_k = 0 (k >= n).
For 1 <= j <= m the second difference D_j = d_{j-1} - 2 d_j + d_{j+1} equals  N_j / Den_j  with
    Den_j = 2 n w^{e_{j-1}} * prod_{k in {j-1, j, j+1}, 1 <= k <= m} R_k P_k   > 0   for X, w > 0,
and N_j the integer polynomial built in numerators().  (D_n = 1/n and D_j = 0 for j > n need no check.)

Certificate: write X = X0 + a, w = 1 + b (X0 a positive integer) and expand N_j in Z[a, b].  If every coefficient
is >= 0, then N_j >= 0 for all a, b >= 0, i.e. D_j >= 0 for ALL y_2 with e^{2 y_2} >= X0 and all D >= 0.
(Sufficient, not necessary.)  For j = 1 we also require a positive coefficient of some pure power b^l, which
gives D_1 > 0 for all D > 0.  With X0 = 1 this is the statement for all y_2 >= 0.

Cross-checks of the construction:
 (C1) N_j / Den_j == D_j computed directly from the definition with exact Fractions, at random rational (X, w);
 (C2) the same D_j agree with mpmath (40 digits) values computed from the defining sum eq:hk for h_k.
Control: for n = 8 and X0 = 1 the certificate must fail for j = 2, and explicit rational points with D_2 < 0 are
exhibited (convexity really fails there).
"""
import os
import random
import sys
import time
from fractions import Fraction
from math import comb

import mpmath as mp
import sympy as sp

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)

a, b = sp.symbols('a b')


def pk_coeffs(m, k):
    return [comb(m, bb) * comb(m, bb + k) for bb in range(m - k + 1)]


def numerators(n, X0=1):
    """Return ({j: N_j}, {j: Den_j}) as sympy Poly in (a, b) over ZZ, where X = X0 + a (X0 a positive integer),
    w = 1 + b; 1 <= j <= m."""
    m = n - 1
    X = sp.Poly(X0 + a, a, b, domain='ZZ')
    w = sp.Poly(1 + b, a, b, domain='ZZ')
    one = sp.Poly(1, a, b, domain='ZZ')
    const = lambda c: sp.Poly(c, a, b, domain='ZZ')
    wpow = [one]
    for _ in range(2 * m + 2):
        wpow.append(wpow[-1] * w)
    Xw2 = X * w * w
    P, R = {}, {}
    for k in range(0, m + 1):
        cs = pk_coeffs(m, k)
        pp, rr = const(0), const(0)
        for c in reversed(cs):                     # Horner
            pp = pp * X + const(c)
            rr = rr * Xw2 + const(c)
        P[k], R[k] = pp, rr
    Ns, Dens = {}, {}
    for j in range(1, m + 1):
        ks = [k for k in (j - 1, j, j + 1) if 1 <= k <= m]     # indices carrying a factor R_k P_k
        emax = m - (j - 1)                                     # e_{j-1}
        N = const(0)
        for k, coef in ((j - 1, 1), (j, -2), (j + 1, 1)):
            if k > m:
                continue                                       # d_n = 0
            other = one
            for l in ks:
                if l != k:
                    other = other * R[l] * P[l]
            if k == 0:                                         # d_0 = (w^{2m} + 1)/(2 w^m), and e_0 = m = emax
                term = const(n) * (wpow[2 * m] + one) * other
            else:
                e = m - k
                term = const(n - k) * (R[k] * R[k] + wpow[2 * e] * P[k] * P[k]) * wpow[emax - e] * other
            N = N + const(coef) * term
        den = const(2 * n) * wpow[emax]
        for l in ks:
            den = den * R[l] * P[l]
        Ns[j], Dens[j] = N, den
    return Ns, Dens


def eval_poly(poly, av, bv):
    """Exact evaluation of a Poly in (a, b) at Fractions av, bv."""
    terms = poly.terms()
    da = max(i for (i, l), c in terms)
    db = max(l for (i, l), c in terms)
    pa = [Fraction(1)]
    for _ in range(da):
        pa.append(pa[-1] * av)
    pb = [Fraction(1)]
    for _ in range(db):
        pb.append(pb[-1] * bv)
    return sum(int(c) * pa[i] * pb[l] for (i, l), c in terms)


def direct_D(n, X, w):
    """D_1..D_m from the definition, exact Fractions (X, w rational, > 0)."""
    m = n - 1
    d = [(w ** m + 1 / w ** m) / 2]
    for k in range(1, m + 1):
        cs = pk_coeffs(m, k)
        Pk = sum(c * X ** i for i, c in enumerate(cs))
        Rk = sum(c * (X * w * w) ** i for i, c in enumerate(cs))
        E = Rk / Pk / w ** (m - k)
        d.append(Fraction(n - k, n) * (E + 1 / E) / 2)
    d += [Fraction(0), Fraction(0)]
    return [d[j - 1] - 2 * d[j] + d[j + 1] for j in range(1, m + 1)]


def mp_D(n, X, w):
    """D_1..D_m with h_k from the defining sum eq:hk, mpmath."""
    m = n - 1
    y2 = mp.log(mp.mpf(X.numerator) / X.denominator) / 2
    y1 = y2 + mp.log(mp.mpf(w.numerator) / w.denominator)
    h = lambda k, y: mp.fsum(comb(m, bb) * comb(m, bb + k) * mp.exp((2 * bb + k - m) * y) for bb in range(m - k + 1))
    d = [mp.cosh(m * (y1 - y2))]
    for k in range(1, m + 1):
        d.append((1 - mp.mpf(k) / n) * mp.cosh(mp.log(h(k, y1) / h(k, y2))))
    d += [mp.mpf(0), mp.mpf(0)]
    return [d[j - 1] - 2 * d[j] + d[j + 1] for j in range(1, m + 1)]


def certify(n, rng, X0=1, verbose=True):
    m = n - 1
    Ns, Dens = numerators(n, X0)
    c1 = c2 = 0
    for _ in range(6 if verbose else 2):                        # cross-checks (C1), (C2)
        X = X0 + Fraction(rng.randint(0, 60000), 1000)
        w = Fraction(rng.randint(1001, 4000), 1000)
        Dd = direct_D(n, X, w)
        Dm = mp_D(n, X, w)
        for j in range(1, m + 1):
            nv = eval_poly(Ns[j], X - X0, w - 1)
            dv = eval_poly(Dens[j], X - X0, w - 1)
            if dv <= 0 or nv / dv != Dd[j - 1]:
                c1 += 1
            ref = mp.mpf(Dd[j - 1].numerator) / Dd[j - 1].denominator
            if abs(Dm[j - 1] - ref) > mp.mpf(10) ** -30 * (1 + abs(ref)):
                c2 += 1
    if verbose:
        print(f'  n={n}: cross-checks at 6 random rational points: (C1) N_j/Den_j vs direct exact D_j: {c1} '
              f'mismatches; (C2) exact D_j vs mpmath from eq:hk: {c2} mismatches')
    ok_all = (c1 == 0 and c2 == 0)
    failing = []
    for j in range(1, m + 1):
        q = Ns[j]
        terms = q.terms()
        nneg = sum(1 for _, c in terms if c < 0)
        den_pos = all(c >= 0 for c in Dens[j].coeffs())         # Den_j has nonnegative coefficients in (a, b)
        extra = ''
        if j == 1:
            pure_pos = any(c > 0 for (i, l), c in terms if i == 0 and l > 0)
            extra = '; some pure power of b has a positive coefficient (D_1 > 0 for D > 0): ' + str(pure_pos)
            if not pure_pos:
                ok_all = False
        low = min(l for (i, l), c in terms)
        if verbose:
            print(f'  n={n} j={j}: {len(terms)} coefficients of N_j({X0}+a, 1+b), negative ones: {nneg}; '
                  f'lowest power of b: {low}; Den_j coefficients all >= 0: {den_pos}{extra}')
        if nneg or not den_pos:
            ok_all = False
            failing.append(j)
    return ok_all, failing


def part_B(nmax, rng, t0):
    """Continuum certificates in the range of Theorem thm:convex and below it, for 8 <= n <= nmax:
    X = X0 + a, a >= 0, with X0 = 2 n^3 (the theorem), X0 = ceil(n^3/10) and X0 = ceil(n^3/16)."""
    print('Part B: exact certificates "D_j >= 0 for all j, D_1 > 0, for ALL e^{2 y_2} >= X0 and ALL D > 0"')
    allok = True
    for n in range(8, nmax + 1):
        row = []
        for label, X0 in (('2 n^3', 2 * n ** 3), ('ceil(n^3/10)', -(-n ** 3 // 10)), ('ceil(n^3/16)', -(-n ** 3 // 16))):
            ok, failing = certify(n, rng, X0=X0, verbose=False)
            row.append(f'X0 = {label} = {X0}: ' + ('CERTIFIED' if ok else f'no certificate (j = {failing})'))
            if label == '2 n^3' and not ok:
                allok = False
        print(f'  n={n}: ' + ';  '.join(row) + f'   [{time.time() - t0:.0f} s]')
    print('Part B: certificate at X0 = 2 n^3 obtained for every n tested:', allok)
    return allok


if __name__ == '__main__':
    mp.mp.dps = 40
    t0 = time.time()
    rng = random.Random(11)
    if len(sys.argv) > 1 and sys.argv[1] == 'B':
        nmax = int(sys.argv[2]) if len(sys.argv) > 2 else 15
        sys.exit(0 if part_B(nmax, rng, t0) else 1)
    if len(sys.argv) > 1 and sys.argv[1] == 'C':
        # one base only, X0 = ceil(n^3/16) (which covers X >= 2 n^3 as well), for nmin <= n <= nmax
        nmin = int(sys.argv[2]) if len(sys.argv) > 2 else 17
        nmax = int(sys.argv[3]) if len(sys.argv) > 3 else 19
        allok = True
        print('Part C: exact certificates "D_j >= 0 for all j, D_1 > 0, for ALL e^{2 y_2} >= ceil(n^3/16), ALL D > 0"')
        for n in range(nmin, nmax + 1):
            X0 = -(-n ** 3 // 16)
            ok, failing = certify(n, rng, X0=X0, verbose=False)
            allok = allok and ok
            print(f'  n={n}: X0 = ceil(n^3/16) = {X0} (2 n^3 = {2 * n ** 3}): '
                  + ('CERTIFIED' if ok else f'no certificate (j = {failing})') + f'   [{time.time() - t0:.0f} s]')
        print('Part C: certificate obtained for every n tested:', allok)
        sys.exit(0 if allok else 1)
    res = {}
    for n in (3, 4, 5, 6, 7, 8):
        ok, failing = certify(n, rng)
        res[n] = ok
        if ok:
            print(f'n={n}: CERTIFIED: D_j >= 0 for all j and D_1 > 0, for ALL y_1 > y_2 >= 0   [{time.time() - t0:.0f} s]')
        else:
            print(f'n={n}: no certificate (failing j: {failing})   [{time.time() - t0:.0f} s]')
        if n == 8:
            # control: the failure is real -- exhibit rational points with D_2 < 0
            w = Fraction(1001, 1000)
            for X, note in ((Fraction(1), 'y_2 = 0'), (Fraction(5), '< 0.011425 n^3 = 5.85'),
                            (Fraction(6), '> 5.85')):
                Dd = direct_D(8, X, w)
                print(f'   control n=8: X = {X} ({note}), w = e^D = 1001/1000:  D_2 = {float(Dd[1]):.6e}, '
                      f'exact sign of D_2: {"negative" if Dd[1] < 0 else "nonnegative"}; '
                      f'all D_j >= 0: {all(v >= 0 for v in Dd)}')
    expected = {3: True, 4: True, 5: True, 6: True, 7: True, 8: False}
    print('summary:', res)
    print('as expected (certificates for n = 3..7, none for n = 8):', res == expected)

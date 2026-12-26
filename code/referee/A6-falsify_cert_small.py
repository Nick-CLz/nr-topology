#!/usr/bin/env python3
"""A6-falsify: exact certificate that ALL the polynomials Q_j needed for the theorem are >= 0, for every n <= n_max.

For n = m+1 the theorem needs Q_j(theta) >= 0 for 1 <= j <= m only, and Q_j = (j+1) T_N with lambda = j+1, N = m-j.  So for n <= n_max
there are finitely many pairs (lambda, N) = (j+1, N), j >= 1, N >= 0, j + N <= n_max - 1.  For each pair:
  * kappa_i from the stated formula, exact rationals, checked to be >= 0;
  * T_N = sum kappa_i [C_i(x)/C_i(1)]^2 checked exactly at N+1 distinct values of x^2 (both sides are polynomials of degree <= N in x^2),
    which proves the identity, hence T_N >= 0;
  * T_N is built from the DEFINITION of Q_j: coefficients (n-|k|) binom(m-|k|,j) binom(m+|k|,j)/(j+1), not from the Pochhammer form.
Together with (-1)^j a_j >= 0 (statement (2)) this gives the theorem for n <= n_max without using the general argument for kappa_i >= 0.
usage: python3 A6-falsify_cert_small.py n_max part parts        (pairs are distributed over `parts` processes)
"""
import sys, os, math, time, importlib.util
from fractions import Fraction as Fr

HERE = os.path.dirname(os.path.abspath(__file__))
spec = importlib.util.spec_from_file_location('sos', os.path.join(HERE, 'A6-falsify_sos_exact.py'))
S = importlib.util.module_from_spec(spec); spec.loader.exec_module(S)


def main():
    nmax, part, parts = (int(v) for v in (sys.argv[1:4] if len(sys.argv) > 3 else (20, 0, 1)))
    pairs = [(j, N) for N in range(0, nmax - 1) for j in range(1, nmax - N)]
    mine = pairs[part::parts]; t0 = time.time(); bad = []; coeffs = 0
    for j, N in mine:
        lam = Fr(j + 1); m = j + N; n = m + 1
        if N == 0:
            if (n - 0) * math.comb(m, j) * math.comb(m, j) <= 0: bad.append((j, N))
            continue
        kap, _ = S.kappa_stated(lam, N, Fr(1)); coeffs += N + 1
        if any(k < 0 for k in kap): bad.append(('negative kappa', j, N))
        co = [Fr((n - k) * math.comb(m - k, j) * math.comb(m + k, j) * (2 if k else 1), j + 1) for k in range(N + 1)]
        for a in range(N + 1):
            x = Fr(a, N + 1); c = 2 * x * x - 1; T0, T1 = Fr(1), c; t = co[0]
            for k in range(1, N + 1):
                t += co[k] * T1; T0, T1 = T1, 2 * c * T1 - T0
            if t != sum(k * s for k, s in zip(kap, S.squares(lam, N, x, Fr(1)))): bad.append(('identity', j, N, a)); break
    print('n <= %d, part %d/%d: %d pairs (j,N), %d coefficients kappa_i, failures %d %s  %.1fs' % (nmax, part, parts, len(mine), coeffs, len(bad), bad[:3], time.time() - t0))


if __name__ == '__main__':
    main()

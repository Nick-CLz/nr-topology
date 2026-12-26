#!/usr/bin/env python3
"""S2-small-n_selftest.py -- referee S2-small-n: tests of my own library before it is used as a certificate.

 1. Kronecker product == schoolbook product on random nonnegative bivariate polynomials (exact).
 2. p_k from the Laurent expansion == binomial formula of eq. (hk), m <= 24 (assert inside p_polys).
 3. Delta_j = N_j / M_j : for n = 3..10 and all j = 1..m, N_j(X,w) / M_j(X,w) (my polynomials, exact Fractions)
    is compared with Delta_j computed from the DEFINITION (h_k by the Laurent table, cosh of a logarithm as
    (R + 1/R)/2) at random rational points (X = u^2 with u rational, any w > 0), also X < 1 and w < 1.
    Also Delta_n = 1/n and Delta_{n+1} = 0.
 4. Taylor shift: N_j(X0 + a, 1 + b) built directly in the shifted variables (binomial expansion of the
    blocks) == Taylor shift of the table of N_j(X, w), for n = 3..9 and X0 in {1, ceil(n^3/16)}.
 5. M_j has nonnegative coefficients and M_j(1,1) > 0 (so M_j > 0 for X, w > 0).

All exact.  Usage: python3 S2-small-n_selftest.py
"""
import importlib.util
import os
import random
import sys
import time
from fractions import Fraction

HERE = os.path.dirname(os.path.abspath(__file__))
spec = importlib.util.spec_from_file_location("s2lib", os.path.join(HERE, "S2-small-n_lib.py"))
L = importlib.util.module_from_spec(spec)
spec.loader.exec_module(L)


def main():
    rng = random.Random(20261226)
    t0 = time.time()

    # 1. Kronecker vs naive
    for trial in range(200):
        dx1, dy1, dx2, dy2 = [rng.randint(0, 7) for _ in range(4)]
        big = rng.choice([1, 10, 10 ** 6, 10 ** 30, 2 ** 200])
        P = L.BP([[rng.randint(0, big) if rng.random() < 0.8 else 0 for _ in range(dy1 + 1)] for _ in range(dx1 + 1)])
        Q = L.BP([[rng.randint(0, big) if rng.random() < 0.8 else 0 for _ in range(dy2 + 1)] for _ in range(dx2 + 1)])
        assert L.kron_mul(P, Q).equals(L.naive_mul(P, Q)), "Kronecker product mismatch"
    print("1. Kronecker product == schoolbook product on 200 random pairs: OK")

    # 2. p_k
    for m in range(1, 25):
        L.p_polys(m, check=True)
    print("2. p_k from (t+1/t+z+1/z)^m == C(m,b)C(m,b+k), m = 1..24: OK")

    # 3. Delta_j = N_j / M_j
    npts = 0
    for n in range(3, 11):
        m = n - 1
        A, Q, wpow = L.blocks_original(n)
        parts, B = L.numerator_parts(n, A, Q, wpow)
        M = L.denominators(n, B, wpow)
        for j in range(1, m + 1):
            assert M[j].is_nonneg() and M[j].evaluate(1, 1) > 0
        pts = [(Fraction(1), Fraction(1001, 1000)), (Fraction(1), Fraction(3, 2)), (Fraction(3, 2), Fraction(2)),
               (Fraction(7, 3), Fraction(11, 10)), (Fraction(1, 2), Fraction(5, 4)), (Fraction(2), Fraction(2, 3)),
               (Fraction(10), Fraction(101, 100))]
        for _ in range(6):
            pts.append((Fraction(rng.randint(1, 40), rng.randint(1, 12)), Fraction(rng.randint(1, 40), rng.randint(1, 12))))
        for (u, w) in pts:
            X = u * u
            dd = L.delta_from_definition(n, u, w)
            for j in range(1, m + 1):
                pp, pm = parts[j]
                val = Fraction(pp.evaluate(X, w) - pm.evaluate(X, w), M[j].evaluate(X, w))
                assert val == dd[j - 1], (n, j, u, w)
            assert dd[n - 1] == Fraction(1, n) and dd[n] == 0
            npts += 1
    print("3. Delta_j == N_j/M_j exactly (definition vs my polynomials), n = 3..10, all j, %d points: OK" % npts)
    print("5. M_j has nonnegative coefficients and M_j(1,1) > 0 for n = 3..10: OK")

    # 4. shifted construction vs Taylor shift
    for n in range(3, 10):
        m = n - 1
        A, Q, wpow = L.blocks_original(n)
        parts, B = L.numerator_parts(n, A, Q, wpow)
        for X0 in (1, -(-n ** 3 // 16)):
            As, Qs, wps = L.blocks_shifted(n, X0)
            parts_s, Bs = L.numerator_parts(n, As, Qs, wps)
            for j in range(1, m + 1):
                Nj = parts[j][0].sub(parts[j][1])
                S1 = L.taylor_shift(Nj, X0)
                S2 = parts_s[j][0].sub(parts_s[j][1])
                assert S1.equals(S2), (n, X0, j)
                # and one direct evaluation
                a, b = Fraction(rng.randint(-3, 9), 7), Fraction(rng.randint(-3, 9), 5)
                assert S1.evaluate(a, b) == Nj.evaluate(X0 + a, 1 + b)
    print("4. shifted blocks == Taylor shift of N_j(X,w), n = 3..9, X0 in {1, ceil(n^3/16)}: OK")
    print("all self tests passed in %.1f s" % (time.time() - t0))


if __name__ == "__main__":
    main()

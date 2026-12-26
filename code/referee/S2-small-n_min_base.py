#!/usr/bin/env python3
"""S2-small-n_min_base.py -- referee S2-small-n: how much slack has the certificate of Proposition prop:small (b)?

For n = 8..NMAX (default 13) the smallest positive integer X0 for which ALL coefficients of N_j(X0 + a, 1 + b)
are nonnegative for every j = 1..m (binary search; the property is monotone in X0, because re-expanding a
polynomial with nonnegative coefficients in a at a + c, c > 0, keeps the coefficients nonnegative).
Compared with the base ceil(n^3/16) used in the paper and with the true (numerical) convexity threshold
C_n^* n^3 (largest zero of I_2, from S2-small-n_failing_index.py / S2-small-n_thresholds.py).
It also evaluates Delta_2 exactly at (X, e^D) = (X0 - 1, 1 + 10^-6): if it is negative, the true threshold lies
in (X0 - 1, X0], i.e. X0 is the sharp integer base.  Exact integer/rational arithmetic (my library S2-small-n_lib.py).

Usage: python3 S2-small-n_min_base.py [NMAX]
"""
import importlib.util
import os
import sys
import time
from fractions import Fraction

HERE = os.path.dirname(os.path.abspath(__file__))
spec = importlib.util.spec_from_file_location("s2lib", os.path.join(HERE, "S2-small-n_lib.py"))
L = importlib.util.module_from_spec(spec)
spec.loader.exec_module(L)

CSTAR = {8: 0.01143, 9: 0.01698, 10: 0.02109, 11: 0.02434, 12: 0.02701, 13: 0.02925, 14: 0.03116,
         15: 0.03281, 16: 0.03425, 17: 0.03552, 18: 0.03664, 19: 0.03765, 20: 0.03855}


def main():
    nmax = int(sys.argv[1]) if len(sys.argv) > 1 else 13
    for n in range(8, nmax + 1):
        t0 = time.time()
        m = n - 1
        A, Q, wpow = L.blocks_original(n)
        parts, B = L.numerator_parts(n, A, Q, wpow)
        Ns = {j: parts[j][0].sub(parts[j][1]) for j in range(1, m + 1)}

        def ok(X0):
            bad = []
            for j in range(1, m + 1):
                S = L.taylor_shift(Ns[j], X0)
                if any(v < 0 for row in S.c for v in row):
                    bad.append(j)
            return bad

        hi = -(-n ** 3 // 16)
        assert not ok(hi)
        lo = 1
        assert ok(lo)
        while hi - lo > 1:
            mid = (lo + hi) // 2
            if ok(mid):
                lo = mid
            else:
                hi = mid
        # is convexity really lost at X0 - 1 ?  exact value of Delta_2 = N_2/M_2 at (X, w) = (X0 - 1, 1 + 10^-6)
        M = L.denominators(n, B, wpow)
        wv = Fraction(10 ** 6 + 1, 10 ** 6)
        d2 = Fraction(Ns[2].evaluate(hi - 1, wv), M[2].evaluate(hi - 1, wv))
        print("n=%2d: smallest integer base with a nonnegative-coefficient certificate: X0 = %d (failing j at X0-1: %s);"
              "  exact Delta_2 at (X, e^D) = (%d, 1+1e-6): %.3e (%s);  paper: ceil(n^3/16) = %d;  C_n^* n^3 ~ %.1f;"
              "  ceil(n^3/18) = %d   [%.1f s]" % (
                  n, hi, ok(hi - 1), hi - 1, float(d2), "negative: convexity fails there" if d2 < 0 else "nonnegative",
                  -(-n ** 3 // 16), CSTAR.get(n, float('nan')) * n ** 3, -(-n ** 3 // 18), time.time() - t0))
        sys.stdout.flush()


if __name__ == "__main__":
    main()

#!/usr/bin/env python3
"""S2-small-n_crosscheck.py -- referee S2-small-n: two further cross-checks of the certificate of prop:small,
run AFTER my own implementation had reproduced the claim.

 (1) n = 11..20, all j = 1..m: my N_j(X,w)/M_j(X,w) equals Delta_j computed from the DEFINITION (h_k from the
     Laurent table of (t+1/t+z+1/z)^m, exact Fractions) at two rational points per n
     (the self test does this for n = 3..10 at 13 points).
 (2) n = 3..10, X0 in {1, ceil(n^3/16)}: the polynomials N_j(X0+a, 1+b) and Den_j produced by the AUTHOR's
     code/certify_convexity.py (sympy Poly over ZZ, Horner in the shifted variables) coincide coefficient by
     coefficient with my tables (Kronecker products in (X, w), then Taylor shift), and with my M_j.

     With the arguments  author NMIN NMAX  only this comparison is run, for NMIN <= n <= NMAX and the single base
     X0 = ceil(n^3/16) (X0 = 1 for n <= 7), i.e. for the polynomials on which Proposition prop:small rests
     (the time is that of the author's sympy construction: about 17 s for "author 11 15", 63 s for "author 16 18",
     103 s for "author 19 19" and 125 s for "author 20 20" on a busy machine; run n = 19 and n = 20 one at a time
     to stay below three minutes per run).

Exact.  Usage: python3 S2-small-n_crosscheck.py            (parts (2) for n = 3..10 and (1))
               python3 S2-small-n_crosscheck.py author NMIN NMAX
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


def load_author():
    spec2 = importlib.util.spec_from_file_location("author_cert", os.path.join(HERE, "..", "certify_convexity.py"))
    AU = importlib.util.module_from_spec(spec2)
    spec2.loader.exec_module(AU)
    return AU


def compare_with_author(AU, n, bases):
    """Number of triples (n, X0, j) for which the author's N_j(X0+a,1+b) and Den_j equal my tables exactly
    (an AssertionError is raised at the first difference)."""
    m = n - 1
    A, Q, wpow = L.blocks_original(n)
    parts, B = L.numerator_parts(n, A, Q, wpow)
    M = L.denominators(n, B, wpow)
    nchecked = 0
    for X0 in bases:
        Ns, Dens = AU.numerators(n, X0)
        for j in range(1, m + 1):
            mine = L.taylor_shift(parts[j][0].sub(parts[j][1]), X0)
            mineM = L.taylor_shift(M[j], X0)
            for poly, tab in ((Ns[j], mine), (Dens[j], mineM)):
                d = {mon: int(c) for mon, c in poly.terms()}
                for i, row in enumerate(tab.c):
                    for l, v in enumerate(row):
                        assert d.get((i, l), 0) == v, (n, X0, j, i, l)
                assert all(i <= tab.dx and l <= tab.dy for (i, l) in d)
            nchecked += 1
    return nchecked


def main_author(nmin, nmax):
    t0 = time.time()
    AU = load_author()
    for n in range(nmin, nmax + 1):
        X0 = 1 if n <= 7 else -(-n ** 3 // 16)
        cnt = compare_with_author(AU, n, (X0,))
        print("(2') n=%d, X0=%d: author's N_j(X0+a,1+b) and Den_j == my tables, coefficient by coefficient, "
              "j = 1..%d (%d pairs): OK   [%.1f s]" % (n, X0, n - 1, cnt, time.time() - t0))
        sys.stdout.flush()


def main():
    t0 = time.time()
    # (2) first (cheap)
    AU = load_author()
    nchecked = 0
    for n in range(3, 11):
        nchecked += compare_with_author(AU, n, (1, -(-n ** 3 // 16)))
    print("(2) author's N_j(X0+a,1+b) and Den_j == my tables, coefficient by coefficient: n = 3..10, "
          "X0 in {1, ceil(n^3/16)}, %d pairs (n, X0, j): OK   [%.1f s]" % (nchecked, time.time() - t0))

    # (1)
    for n in range(11, 21):
        m = n - 1
        A, Q, wpow = L.blocks_original(n)
        parts, B = L.numerator_parts(n, A, Q, wpow)
        M = L.denominators(n, B, wpow)
        for (u, w) in ((Fraction(5, 2), Fraction(11, 10)), (Fraction(n * n, 4), Fraction(1001, 1000))):
            X = u * u
            dd = L.delta_from_definition(n, u, w)
            for j in range(1, m + 1):
                val = Fraction(parts[j][0].evaluate(X, w) - parts[j][1].evaluate(X, w), M[j].evaluate(X, w))
                assert val == dd[j - 1], (n, j)
            assert dd[n - 1] == Fraction(1, n) and dd[n] == 0
        print("(1) n=%d: N_j/M_j == Delta_j (definition) exactly for j = 1..%d at 2 rational points; "
              "Delta_n = 1/n, Delta_{n+1} = 0: OK   [%.1f s]" % (n, m, time.time() - t0))
        sys.stdout.flush()


if __name__ == "__main__":
    if len(sys.argv) == 4 and sys.argv[1] == "author":
        main_author(int(sys.argv[2]), int(sys.argv[3]))
    else:
        main()

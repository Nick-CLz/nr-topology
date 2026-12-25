"""R4-explicit: EXACT test of the conclusion of Theorem thm:convex at RANDOM points and for some larger n.

Same exact-rational method as R4-explicit_exact_convexity.py (X = e^{2 y2} and w = e^D rational, signs of the
second differences D_j decided with Python integers / Fractions; no floating point in any verdict).

Part C1: 2500 random triples (n, X, D): n uniform in 3..40, X = 2 n^3 * (1 + t) with t log-uniform in
         [1e-6, 1e6] (and X = 2 n^3 exactly with probability 1/5), D log-uniform in [1e-8, 50].
Part C2: larger n in {50, 64, 80, 100, 128, 160, 200} at the threshold X = 2 n^3 exactly,
         D in {1e-8, 1e-4, 0.01, 0.1, 0.5, 1, 2, 5}.
Part C3: n = 3..40, y2 -> very large (X = 2 n^3 * 10^30) and D in {1e-8, 1, 50}: the limit sequence of Theorem thm:A.

Run:  python3 R4-explicit_exact_random.py
"""
import importlib.util
import os
import random
import sys
import time
from fractions import Fraction

import mpmath as mp

HERE = os.path.dirname(os.path.abspath(__file__))
_spec = importlib.util.spec_from_file_location('r4_exact', os.path.join(HERE, 'R4-explicit_exact_convexity.py'))
ec = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(ec)

mp.mp.dps = 40


def w_of_D(D):
    """A rational w with log w close to D (D a float)."""
    if D < 0.05:
        den = 10 ** 14
    elif D < 3:
        den = 10 ** 5
    else:
        den = 1
    return Fraction(int(mp.nint(mp.exp(mp.mpf(D)) * den)), den)


def test(n, X, w, cache):
    m = n - 1
    key = (n, X)
    if key not in cache:
        cp = ec.binom_products(m)
        cache.clear()
        cache[key] = (cp, [ec.scaled_eval_h(cp[k], X.numerator, X.denominator) for k in range(m + 1)])
    cp, I2 = cache[key]
    Dj, d, u = ec.second_differences(n, cp, I2, X.numerator, X.denominator, w)
    ok = all(v >= 0 for v in Dj) and Dj[0] > 0 and Dj[n - 1] == Fraction(1, n)
    return ok, Dj


if __name__ == '__main__':
    t0 = time.time()
    rng = random.Random(20261225)
    cache = {}
    fails = 0
    nd = 0
    for it in range(2500):
        n = rng.randint(3, 40)
        if rng.random() < 0.2:
            X = Fraction(2 * n ** 3)
        else:
            t = 10 ** rng.uniform(-6, 6)
            X = 2 * n ** 3 * (1 + Fraction(t).limit_denominator(10 ** 9))
        D = 10 ** rng.uniform(-8, mp.log10(50))
        w = w_of_D(float(D))
        if w <= 1:
            continue
        ok, Dj = test(n, X, w, cache)
        nd += len(Dj)
        if not ok:
            fails += 1
            print('  FAIL', n, float(X), float(ec.Dval(w)), [j + 1 for j, v in enumerate(Dj) if v < 0])
    print(f'C1: 2500 random (n, X >= 2n^3, D): {nd} second differences, failing triples: {fails}   ({time.time() - t0:.1f} s)')

    f2 = 0
    for n in (50, 64, 80, 100, 128, 160, 200):
        X = Fraction(2 * n ** 3)
        mins = None
        for Ds in ('1e-8', '1e-4', '0.01', '0.1', '0.5', '1', '2', '5'):
            w = w_of_D(float(Ds)) if Ds != '1e-8' else Fraction(10 ** 8 + 1, 10 ** 8)
            ok, Dj = test(n, X, w, cache)
            if not ok:
                f2 += 1
                print('  FAIL', n, Ds, [j + 1 for j, v in enumerate(Dj) if v < 0])
        print(f'C2: n={n:3d}, X = 2n^3, 8 values of D: {"all D_j >= 0, D_1 > 0" if not f2 else "FAILURES"}   ({time.time() - t0:.1f} s)')
        if time.time() - t0 > 150:
            print('   (time budget reached)')
            break

    f3 = 0
    for n in range(3, 41):
        X = Fraction(2 * n ** 3 * 10 ** 30)
        for w in (Fraction(10 ** 8 + 1, 10 ** 8), w_of_D(1.0), w_of_D(50.0)):
            ok, Dj = test(n, X, w, cache)
            if not ok:
                f3 += 1
                print('  FAIL', n, float(ec.Dval(w)))
    print(f'C3: n = 3..40, X = 2n^3 * 1e30, D in {{1e-8, 1, 50}}: failing triples: {f3}   ({time.time() - t0:.1f} s)')
    sys.exit(1 if (fails or f2 or f3) else 0)

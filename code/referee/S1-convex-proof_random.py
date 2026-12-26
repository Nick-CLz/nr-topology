#!/usr/bin/env python3
"""Referee S1-convex-proof: EXACT random tests and large-n spot checks of Theorem thm:convex.

Reuses the integer model (class Case) of S1-convex-proof_exact.py; every sign is decided by integer arithmetic.

 (a) random triples: n uniform in 3..40, X = X_n * (1 + t) with t = 0 (one third of the cases), t log-uniform
     in [1e-12, 10] (rational), w = 1 + u with u log-uniform in [1e-9, 1e6] (rational with a random
     denominator): the conclusion (Delta_j >= 0 for 1 <= j <= m, Delta_1 > 0) and eq:Rj.
 (b) the hypothesis is used: random triples with X = X_n / 40 (n >= 12) and w - 1 in [1e-9, 1e-3]: the
     conclusion must FAIL there (the true threshold is X_n/14 ... X_n/17 for these n; see the threshold script).
     This shows that the test can fail.
 (c) large n, X = X_n exactly: n in {50, 64, 81, 100, 128, 150}, w in {1 + 1e-9, 1001/1000, 11/10, 2, 30}:
     the conclusion and eq:Rj.
 (d) side remark: Delta_1 >= Delta_1^0 (not claimed in the paper), exactly, n = 3..24, also below X_n.
 (e) side remark: the set of indices j with Delta_j < 0 at X = 1 (y_2 = 0), w = 1 + 1e-6, n = 4..30, compared
     with the sign pattern of the leading coefficient (D^4/8) [second difference of c_k (m^2-k^2)^2]/(2m-1)^2;
     the identities h_k(0) = C(2m, m-k) and h_k''(0)/h_k(0) = (m^2-k^2)/(2m-1) are checked exactly.

Usage: python3 S1-convex-proof_random.py [number of random triples, default 1500]
"""
import importlib.util
import os
import random
import sys
import time
from fractions import Fraction as Fr
from math import comb

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, '..'))

_spec = importlib.util.spec_from_file_location("s1_exact", os.path.join(HERE, "S1-convex-proof_exact.py"))
ex = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(ex)

_cache = {}


def coefs(n):
    if n not in _cache:
        m = n - 1
        _cache[n] = [[comb(m, b) * comb(m, b + k) for b in range(m - k + 1)] for k in range(m + 1)]
    return _cache[n]


def test(n, X, w):
    """returns (conclusion_ok, Rj_ok, min ratio as float, argmin j)."""
    c = ex.Case(n, X, w, coefs(n))
    m = n - 1
    ok = True
    rok = True
    best = None
    for j in range(1, m):
        q = n - j
        S = c.S(j)
        Z = c.Z(j)
        den3 = c.den[j - 1] * c.den[j] * c.den[j + 1]
        if S < 0 or (j == 1 and S <= 0):
            ok = False
        Rj = ex.R_j(n, j)
        if not S * 2 * c.wwp[q] * X.numerator * Rj.denominator >= \
                Z * (X.numerator * Rj.denominator - m * Rj.numerator * X.denominator) * den3:
            rok = False
        r = ex.to_float(S * 2 * c.wwp[q], den3 * Z)
        if best is None or r < best[0]:
            best = (r, j)
    if c.num[m - 1] < c.den[m - 1]:
        ok = False
    return ok, rok, best[0], best[1]


def rand_w(rng, lo, hi):
    e = rng.uniform(lo, hi)
    den = rng.choice([10**3, 10**6, 10**9, rng.randint(2, 10**5)])
    num = int(round(10**e * den))
    if num < 1:
        den = 10**10
        num = max(1, int(round(10**e * den)))
    return 1 + Fr(num, den)


def main():
    N = int(sys.argv[1]) if len(sys.argv) > 1 else 1500
    rng = random.Random(46)
    t0 = time.time()
    bad = rbad = 0
    worst = None
    for i in range(N):
        n = rng.randint(3, 40)
        xn = ex.X_n(n)
        if i % 3 == 0:
            X = xn
        else:
            e = rng.uniform(-12, 1)
            X = xn * (1 + Fr(max(1, int(round(10**(e + 12)))), 10**12))
        w = rand_w(rng, -9, 6)
        ok, rok, r, j = test(n, X, w)
        bad += (not ok)
        rbad += (not rok)
        if worst is None or r < worst[0]:
            worst = (r, n, j, float(X / xn), float(w))
        if time.time() - t0 > 150:
            N = i + 1
            break
    print(f"(a) {N} random triples (n in 3..40, X >= X_n, w - 1 in [1e-9, 1e6]): conclusion violated {bad} times, "
          f"eq:Rj violated {rbad} times; smallest Delta_j/Delta_j^0 = {worst[0]:.6f} at n = {worst[1]}, "
          f"j = {worst[2]}, X/X_n = {worst[3]:.6g}, w = {worst[4]:.9g};  t = {time.time() - t0:.0f}s", flush=True)

    fails = tot = 0
    rb = 0
    for i in range(60):
        n = rng.randint(12, 40)
        X = ex.X_n(n) / 40
        w = rand_w(rng, -9, -3)
        ok, rok, r, j = test(n, X, w)
        tot += 1
        fails += (not ok)
        rb += (not rok)
    print(f"(b) control, X = X_n/40, n in 12..40, w - 1 in [1e-9, 1e-3]: conclusion fails in {fails} of {tot} "
          f"triples (expected: all); eq:Rj (valid for every X >= 1) violated {rb} times", flush=True)

    lbad = 0
    rows = []
    for n in (50, 64, 81, 100, 128, 150):
        xn = ex.X_n(n)
        for w in (Fr(10**9 + 1, 10**9), Fr(1001, 1000), Fr(11, 10), Fr(2), Fr(30)):
            ok, rok, r, j = test(n, xn, w)
            lbad += (not ok) + (not rok)
            rows.append((n, float(w), r, j))
        print(f"(c) n = {n}: X = X_n = {float(xn):.1f}: "
              + ", ".join(f"w={ww:.4g}: min ratio {r:.4f} (j={j})" for (nn, ww, r, j) in rows if nn == n)
              + f";  t = {time.time() - t0:.0f}s", flush=True)
    print(f"(c) violations of the conclusion or of eq:Rj at large n: {lbad}")

    # (d) side remark of the report: Delta_1 >= Delta_1^0 (i.e. 2 e_1 >= e_2), exactly, also below X_n
    ws = ex.w_list()
    d_bad = d_tot = 0
    for n in range(3, 25):
        xn = ex.X_n(n)
        for X in (xn, xn * (1 + Fr(1, 10**6)), xn * 2, Fr(3 * n**3, 4), Fr(2 * n**3), Fr(1), Fr(3, 2), xn / 3):
            if X < 1:
                continue
            for w in ws:
                c = ex.Case(n, X, w, coefs(n))
                q = n - 1
                d_tot += 1
                if c.S(1) * 2 * c.wwp[q] < c.den[0] * c.den[1] * c.den[2] * c.Z(1):
                    d_bad += 1
    print(f"(d) Delta_1 >= Delta_1^0 (not claimed in the paper; stronger than eq:Rj for j = 1): {d_tot} triples, "
          f"n = 3..24, X in {{X_n, X_n(1+1e-6), 2X_n, 3n^3/4, 2n^3, 1, 3/2, X_n/3}}: violations {d_bad};  "
          f"t = {time.time() - t0:.0f}s", flush=True)

    # (e) which Delta_j are negative at y_2 = 0 (X = 1) for small D?  Leading term: for j >= 2,
    #     Delta_j = (D^4/8) * [second difference at k = j of c_k (m^2-k^2)^2] / (2m-1)^2 + O(D^6),
    #     because h_k'(0) = 0 and h_k''(0)/h_k(0) = (m^2-k^2)/(2m-1)  (variance of a hypergeometric law).
    e_bad = 0
    pattern = {}
    for n in range(4, 31):
        m = n - 1
        cf = coefs(n)
        for k in range(0, m + 1):          # the moment identity, exactly
            N = m - k
            h0 = sum(cf[k])
            h2 = sum(cb * (N - 2 * b) ** 2 for b, cb in enumerate(cf[k]))
            if h0 != comb(2 * m, m - k) or Fr(h2, h0) != Fr(m * m - k * k, 2 * m - 1):
                e_bad += 1

        def f(k):
            return Fr(n - k, n) * (m * m - k * k) ** 2
        pred = [j for j in range(2, m) if f(j - 1) - 2 * f(j) + f(j + 1) < 0]
        c = ex.Case(n, Fr(1), Fr(10**6 + 1, 10**6), cf)
        seen = [j for j in range(1, m) if c.S(j) < 0]
        if pred != seen:
            e_bad += 1
        pattern[n] = seen
    txt = ", ".join(f"n={n}: {pattern[n]}" for n in (7, 8, 10, 11, 14, 15, 20, 30))
    print(f"(e) negative Delta_j at X = 1, w = 1 + 1e-6 (exact) == sign pattern of the D^4 coefficient, n = 4..30: "
          f"mismatches {e_bad};  {txt}", flush=True)
    allok = (bad == 0 and rbad == 0 and rb == 0 and lbad == 0 and fails == tot and d_bad == 0 and e_bad == 0)
    print("ALL RANDOM / LARGE-n EXACT CHECKS PASS" if allok else "SOME CHECK FAILED")
    return 0 if allok else 1


if __name__ == "__main__":
    sys.exit(main())

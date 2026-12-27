#!/usr/bin/env python3
"""P2-own-program, part 6: how much more do the examples give than Proposition prop:degree(ii) claims?

usage:  python3 P2-own-program_6_variants.py  path/to/degree_examples.json

(1) Different coordinates.  Theorem thm:limits(ii) has a zero with pairwise different coordinates; Proposition prop:degree(ii)
    does not say this, and in all vectors of the data file the number a has a multiplicity c >= 3.  Here the c equal numbers a
    are replaced by a, a + 10^-7, ..., a + (c-1) 10^-7, the free radius is computed again, and the new vector (N pairwise
    different coordinates) is tested in integer interval arithmetic (every operation rounded outwards).
(2) Positive coefficients and exact degrees.  The polynomials G_k of the problem have, for H > -1, the exact degree n-1-k and
    only positive coefficients.  In the construction with d-th roots the g_k have gaps.  Here, for some n with d >= 2,
    systems are written down in which every g_k has degree n-1-k and all its n-k coefficients are positive;
    evaluation with 130 digits (numerical).
"""
import importlib.util
import json
import math
import os
import sys
import time

from mpmath import mp, mpf, mpc

P = 192
ONE = 1 << P


def fl(a, b):
    return a // b


def ce(a, b):
    return -((-a) // b)


def load(name):
    path = os.path.join(os.path.dirname(os.path.abspath(__file__)), name)
    spec = importlib.util.spec_from_file_location("part", path)
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


def distinct_variant(ex, U, iroot):
    N, m, f = ex["N"], ex["order"], ex["free"]
    c, A = ex["positive"]
    reals = [A + 1000 * j for j in range(c)]                       # step 1000/U = 10^-7
    neg = ex["negative"]
    pairs = ex["pairs"]
    items = [("p", R, 0) for R in reals] + ([("n", neg, 0)] if neg is not None else []) + [("c", R, T) for R, T in pairs]
    fi = len(items) - len(pairs) + f
    # exact distinctness of the coordinates: positive numbers differ, one negative number, and the pairs are not real
    assert len(set(reals)) == c and all(T > 0 for R, T in pairs)
    dirs = []
    for kind, R, T in items:
        if kind != "c":
            dirs.append([(((-1) ** k if kind == "n" else 1) * ONE,) * 2 for k in range(m + 1)])
            continue
        wr, wi, q = U * U - T * T, 2 * U * T, U * U + T * T
        x, y, d, row = 1, 0, 1, []
        for k in range(m + 1):
            t = ((-1) ** k * 2 * x) * ONE
            row.append((fl(t, d), ce(t, d)))
            x, y, d = x * wr - y * wi, x * wi + y * wr, d * q
        dirs.append(row)
    rat = lambda R, e: (fl(R ** e * ONE, U ** e), ce(R ** e * ONE, U ** e))

    def prod(d, r):
        return d[0] * (r[0] if d[0] >= 0 else r[1]), d[1] * (r[1] if d[1] >= 0 else r[0])

    lo = hi = 0
    for i, (kind, R, T) in enumerate(items):
        if i != fi:
            a, b = prod(dirs[i][m], rat(R, m))
            lo, hi = lo + a, hi + b
    cl, ch = dirs[fi][m]
    if cl > 0:
        nl, nh, el, eh = -hi, -lo, cl, ch
    else:
        assert ch < 0
        nl, nh, el, eh = lo, hi, -ch, -cl
    assert nl > 0
    g = (pairs[f][0] << P) // U
    X = iroot(fl(nl, eh) << (P * (m - 1)), m, g)
    Z = iroot(ce(nh, el) << (P * (m - 1)), m, g) + 1
    # the free radius: different pairs have different (r, T)
    for j, (R, T) in enumerate(pairs):
        for l in range(j):
            if pairs[l][1] == T:
                assert j != f and l != f and pairs[l][0] != R
    # S_{k,p} in floating point to select two exponents, then intervals
    rr = [X / ONE if i == fi else R / U for i, (kind, R, T) in enumerate(items)]
    lr = [math.log(v) for v in rr]
    margin = None
    for k in range(1, m):
        dk = [dirs[i][k][0] / ONE for i in range(len(items))]
        S = [sum(d * math.exp((k + 2 * p) * l) for d, l in zip(dk, lr)) for p in range(m - k + 1)]
        for p, sign in ((S.index(max(S)), 1), (S.index(min(S)), -1)):
            e = k + 2 * p
            lo = hi = 0
            for i, (kind, R, T) in enumerate(items):
                r = rat(R, e) if i != fi else (fl(X ** e, ONE ** (e - 1)), ce(Z ** e, ONE ** (e - 1)))
                a, b = prod(dirs[i][k], r)
                lo, hi = lo + a, hi + b
            v = lo if sign == 1 else -hi
            if v <= 0:
                return False, None, None
            v = v / (1 << (2 * P))
            margin = v if margin is None else min(margin, v)
    return True, margin, X / ONE


def exact_degree_system(n, table, U, p3):
    """x and g_k, 1 <= k <= n-1, all coefficients positive, deg g_k = n-1-k."""
    N, m, d, r = p3.plan(n)
    ex = table[(N, m)]
    f = ex["free"]
    base = p3.vector(ex, U)
    start = len(base) - 2 * len(ex["pairs"]) + 2 * f              # position of the free pair in the list
    rf0 = abs(base[start])
    unit = [base[start] / rf0, base[start + 1] / rf0]
    eps = mpf("1e-6")

    def ys_of(rf):
        ys = list(base)
        ys[start], ys[start + 1] = rf * unit[0], rf * unit[1]
        return ys

    def V(ys, k1, q):                                              # sum_i y_i^k1 |y_i|^(2q/d)
        return mp.fsum((y ** k1).real * abs(y) ** (mpf(2 * q) / d) for y in ys)

    if r >= 2:                                                     # k = dN: coefficients 1, eps, ..., eps (r-1 of them)
        fun = lambda rf: V(ys_of(rf), N, 0) + eps * mp.fsum(V(ys_of(rf), N, q) for q in range(1, r))
        rf = mp.findroot(fun, (rf0, rf0 * (1 + eps)), solver="secant", tol=mpf(10) ** -240)
    else:
        rf = rf0
    ys = ys_of(rf)
    x = []
    for y in ys:
        rad, arg = mp.root(abs(y), d), mp.arg(y)
        x += [rad * mp.expjpi((arg / mp.pi + 2 * l) / d) for l in range(d)]
    x += [mpc(0)] * r
    g = []
    la = [mp.log(abs(y)) for y in ys]
    pw = [[mp.exp(mpf(2 * q) / d * l) for l in la] for q in range(n - 1)]
    yk = [mpc(1)] * N
    for k in range(1, n):
        D = n - 1 - k
        co = [mpf(1)] * (D + 1)
        if k % d == 0:
            yk = [a * b for a, b in zip(yk, ys)]
            if k // d == N:
                co = [mpf(1)] + [eps] * D
            else:
                re = [z.real for z in yk]
                S = [mp.fdot(re, pw[q]) for q in range(D + 1)]
                R = mp.fsum(S)
                q = S.index(min(S)) if R > 0 else S.index(max(S))
                assert R * S[q] < 0
                co[q] += -R / S[q]
        g.append(co)
    st = lambda v: mp.nstr(v, 100)
    return json.dumps({"n": n, "x": [[st(z.real), st(z.imag)] for z in x], "g": [[st(a) for a in co] for co in g]}), rf - rf0


def main():
    with open(sys.argv[1]) as fh:
        data = json.load(fh)
    U = data["unit"]
    p1 = load("P2-own-program_1_intervals.py")
    p3 = load("P2-own-program_3_systems.py")
    t0 = time.time()
    good, low = 0, None
    for ex in data["examples"]:
        ok, mar, rf = distinct_variant(ex, U, p1.iroot)
        good += ok
        if not ok:
            print("   not admissible after the change:", ex["N"], ex["order"])
        elif low is None or mar < low[0]:
            low = (mar, ex["N"], ex["order"])
    print("(1) c-fold number a replaced by c different numbers: %d of %d vectors still admissible of the stated order," % (good, len(data["examples"])))
    print("    with pairwise different coordinates; smallest margin %.6e for N=%d, order %d   (%.1f s)" % (low + (time.time() - t0,)))
    print("    multiplicities c in the data file: smallest %d" % min(e["positive"][0] for e in data["examples"]))
    table = {(e["N"], e["order"]): e for e in data["examples"]}
    print("(2) all coefficients positive and deg g_k = n-1-k:")
    for n in (119, 120, 200, 263):
        t0 = time.time()
        text, shift = exact_degree_system(n, table, U, p3)
        s = json.loads(text)
        allpos = all(mpf(a) > 0 for co in s["g"] for a in co)
        exact = all(len(co) == n - k for k, co in enumerate(s["g"], start=1))
        res = p3.evaluate(text)
        print("    n = %d: (N, d, r) = %s, all coefficients positive: %s, degrees exactly n-1-k: %s, change of the free radius %s, largest relative residual %s, irregular: %s   (%.1f s)" % (
            n, (p3.plan(n)[0], p3.plan(n)[2], p3.plan(n)[3]), allpos, exact, mp.nstr(shift, 3), mp.nstr(res["residual"], 3), res["irregular"], time.time() - t0))


if __name__ == "__main__":
    main()

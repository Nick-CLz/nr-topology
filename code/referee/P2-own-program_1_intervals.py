#!/usr/bin/env python3
"""P2-own-program, part 1: rigorous decision, for every vector of the data file, whether it is
admissible of the stated order in the sense of the proof of Proposition prop:degree(ii).

usage:  python3 P2-own-program_1_intervals.py  path/to/degree_examples.json  [scale_bits]     (default 192)
        python3 P2-own-program_1_intervals.py  path/to/degree_examples.json  controls         (changed vectors, must be refused)

Written from the text of the paper and the description in the field "about" of the data file only.

Definition that is tested (y has N coordinates, all different from 0; m = order, m = N-1 or N):
  (A) the coordinates do not all have the same modulus;
  (B) complex conjugation permutes them;
  (C) S_{m,0} = 0, and for 1 <= k <= m-1 one of S_{k,0},...,S_{k,m-k} is > 0 and one is < 0,
      S_{k,p} = sum_i y_i^k |y_i|^(2p).

Arithmetic: a real number is a pair (lo, hi) of Python integers that means lo/2^P <= number <= hi/2^P.
Every operation rounds lo downwards and hi upwards.  No floating point number enters a decision.
  * r^e for a decimal r = R/U :  floor and ceiling of the exact quotient R^e 2^P / U^e ;
  * 2 cos(k psi) = 2 Re(w^k) / q^k with w = (U + iT)^2, q = U^2 + T^2 (Gaussian integers, exact) ;
  * the free radius r_f > 0 is the only positive root of
          c a^m + (-1)^m r_0^m + sum_{j<>f} (-1)^m 2cos(m psi_j) r_j^m + (-1)^m 2cos(m psi_f) r_f^m = 0 ;
    the interval for r_f^m comes from interval arithmetic, that for r_f from integer m-th roots
    X^m <= A < (X+1)^m, which are tested as inequalities between integers.
All pairs (k,p) with 1 <= k <= m-1, 0 <= p <= m-k are evaluated, not only a selection.
"""
import copy
import json
import sys
import time


def floordiv(a, b):
    return a // b


def ceildiv(a, b):
    return -((-a) // b)


def iroot(A, m, start):
    """largest integer X >= 0 with X^m <= A; start = any positive guess (Newton, then exact test)."""
    if A == 0:
        return 0
    X = max(1, start)
    for _ in range(4000):
        Y = ((m - 1) * X + A // X ** (m - 1)) // m
        if abs(Y - X) <= 1:
            X = Y
            break
        X = Y
    while X ** m > A:
        X -= 1
    while (X + 1) ** m <= A:
        X += 1
    assert X >= 0 and X ** m <= A < (X + 1) ** m
    return X


def analyse(ex, U, P):
    N, m = ex["N"], ex["order"]
    c, A = ex["positive"]
    neg, f, pairs = ex["negative"], ex["free"], ex["pairs"]
    one = 1 << P
    res = {"N": N, "m": m}

    # --- form of the data -------------------------------------------------------------------------
    ints = [N, m, c, A, f] + [v for pr in pairs for v in pr] + ([neg] if neg is not None else [])
    assert all(type(v) is int for v in ints), "data are not integers"
    assert m in (N - 1, N) and N >= 2
    assert c >= 1 and A > 0 and (neg is None or neg > 0)
    assert all(R > 0 and T > 0 for R, T in pairs)      # T > 0: the two members of a pair are not real
    assert 0 <= f < len(pairs)
    assert c + (0 if neg is None else 1) + 2 * len(pairs) == N, "wrong number of coordinates"
    # (B): a > 0 and -r_0 are real, the pairs are {-r e^{i psi}, -r e^{-i psi}} with r > 0.  Clear by construction.
    # (A): two exactly known moduli are different
    known = [A] + ([neg] if neg is not None else []) + [R for j, (R, T) in enumerate(pairs) if j != f]
    res["A"] = len(set(known)) >= 2
    res["moduli"] = (min(known), max(known))

    # --- directions -------------------------------------------------------------------------------
    sg = [1 if k % 2 == 0 else -1 for k in range(m + 1)]
    dirs = []                                            # dirs[item][k] = (lo, hi) of the sum of k-th powers of directions
    dirs.append([(c << P, c << P)] * (m + 1))
    if neg is not None:
        dirs.append([(sg[k] << P, sg[k] << P) for k in range(m + 1)])
    for R, T in pairs:
        wr, wi, q = U * U - T * T, 2 * U * T, U * U + T * T
        assert wr * wr + wi * wi == q * q                # |w/q| = 1 exactly
        x, y, d = 1, 0, 1
        row = []
        for k in range(m + 1):
            t = sg[k] * 2 * x << P
            row.append((floordiv(t, d), ceildiv(t, d)))
            x, y, d = x * wr - y * wi, x * wi + y * wr, d * q
        dirs.append(row)
    offset = len(dirs) - len(pairs)                      # item number of pair 0
    fi = offset + f

    # --- powers of the known radii -----------------------------------------------------------------
    emax = 2 * m                                         # the largest exponent k + 2p is 2m - 1
    rads = [A] + ([neg] if neg is not None else []) + [R for R, T in pairs]
    pw = []
    for i, R in enumerate(rads):
        if i == fi:
            pw.append(None)
            continue
        row, num, den = [], 1, 1
        for e in range(emax + 1):
            row.append((floordiv(num << P, den), ceildiv(num << P, den)))
            num, den = num * R, den * U
        pw.append(row)

    # --- the free radius from S_{m,0} = 0 ------------------------------------------------------------
    lo = hi = 0                                          # scale 2^(2P): sum of the other terms of S_{m,0}
    for i in range(len(dirs)):
        if i == fi:
            continue
        (dl, dh), (rl, rh) = dirs[i][m], pw[i][m]
        lo += dl * (rl if dl >= 0 else rh)
        hi += dh * (rh if dh >= 0 else rl)
    cl, ch = dirs[fi][m]                                 # (-1)^m 2 cos(m psi_f)
    assert cl > 0 or ch < 0, "coefficient of r_f^m may vanish"
    # r_f^m = -(rest)/coef, as an interval with scale 2^P
    if cl > 0:
        nl, nh, el, eh = -hi, -lo, cl, ch
    else:
        nl, nh, el, eh = lo, hi, -ch, -cl
    assert nl > 0, "the last equation has no positive root r_f"
    ql, qh = floordiv(nl, eh), ceildiv(nh, el)           # (scale 2^(2P))/(scale 2^P) = scale 2^P
    guess = (pairs[f][0] << P) // U
    X = iroot(ql << (P * (m - 1)), m, guess)             # X/2^P <= r_f
    Z = iroot(qh << (P * (m - 1)), m, guess) + 1         # r_f <= Z/2^P
    assert 0 < X < Z
    row_l, row_h, l, h = [one], [one], one, one
    for e in range(emax):
        l, h = floordiv(l * X, one), ceildiv(h * Z, one)
        row_l.append(l)
        row_h.append(h)
    pw[fi] = list(zip(row_l, row_h))
    res["rf"] = (X, Z)
    res["rf_err"] = max(abs(X * U - (pairs[f][0] << P)), abs(Z * U - (pairs[f][0] << P))) / (U << P)
    res["rf_coef"] = float(min(abs(cl), abs(ch)) / one)

    # --- all sums S_{k,p}, 1 <= k <= m-1, 0 <= p <= m-k -----------------------------------------------
    I = range(len(dirs))
    R_lo = [[pw[i][e][0] for i in I] for e in range(emax + 1)]
    R_hi = [[pw[i][e][1] for i in I] for e in range(emax + 1)]
    undecided = 0
    npos = nneg = 0
    margins = []                                         # per k: (margin, relative margin, k, p+, p-)
    mult = [c] + ([1] if neg is not None else []) + [2] * len(pairs)
    norm = []                                            # per k: margin of S_{k,p} / sum_i |y_i|^(k+2p)  (only for the report)
    fail = []
    for k in range(1, m):
        # the lower bound of a product d*r, r >= 0, is dl*rl or dl*rh according to the sign of dl
        dl = [dirs[i][k][0] for i in I]
        dh = [dirs[i][k][1] for i in I]
        best_p = best_n = None
        q_p = q_n = 0
        for p in range(0, m - k + 1):
            e = k + 2 * p
            rl, rh = R_lo[e], R_hi[e]
            s_lo = sum([d * (a if d >= 0 else b) for d, a, b in zip(dl, rl, rh)])
            s_hi = sum([d * (b if d >= 0 else a) for d, a, b in zip(dh, rl, rh)])
            assert s_lo <= s_hi
            w = sum([a * b for a, b in zip(mult, rh)]) << P
            q_p, q_n = max(q_p, s_lo / w), max(q_n, -s_hi / w)
            if s_lo > 0:
                npos += 1
                if best_p is None or s_lo > best_p[0]:
                    best_p = (s_lo, p)
            elif s_hi < 0:
                nneg += 1
                if best_n is None or -s_hi > best_n[0]:
                    best_n = (-s_hi, p)
            else:
                undecided += 1
        if best_p is None or best_n is None:
            fail.append(k)
            continue
        norm.append((min(q_p, q_n), k))
        # relative size: divide by the sum of the absolute values of the terms (upper bounds, only for the report)
        rel = []
        for val, p in (best_p, best_n):
            e = k + 2 * p
            tot = sum([max(abs(a), abs(b)) * r for a, b, r in zip(dl, dh, R_hi[e])])
            rel.append(val / tot)
        margins.append((min(best_p[0], best_n[0]) / (1 << (2 * P)), min(rel), k, best_p[1], best_n[1]))
    # enclosure of S_{m,0} must contain 0, with S_{m,0} of opposite signs at the ends of the interval of r_f
    e = m
    s_lo = sum([dirs[i][m][0] * (pw[i][e][0] if dirs[i][m][0] >= 0 else pw[i][e][1]) for i in I])
    s_hi = sum([dirs[i][m][1] * (pw[i][e][1] if dirs[i][m][1] >= 0 else pw[i][e][0]) for i in I])
    res["Sm0"] = s_lo <= 0 <= s_hi
    res["Sm0_width"] = (s_hi - s_lo) / (1 << (2 * P))
    res["fail"] = fail
    res["undecided"] = undecided
    res["counts"] = (npos, nneg)
    res["margins"] = margins
    res["norm"] = norm
    res["ok"] = bool(res["A"] and res["Sm0"] and not fail)
    return res


def controls(data):
    U = data["unit"]
    ex = {(e["N"], e["order"]): e for e in data["examples"]}

    def run(name, e, expected):
        try:
            r = analyse(e, U, 160)
            ok, why = r["ok"], "no sign change for k = %s" % r["fail"][:8] if r["fail"] else ""
        except AssertionError as err:
            ok, why = False, str(err)
        print("   %-52s admissible: %-5s  %s" % (name, ok, why))
        assert ok == expected

    def change(key, f):
        e = copy.deepcopy(ex[key])
        f(e)
        return e

    run("(45,44) unchanged", ex[45, 44], True)
    run("(117,117) unchanged", ex[117, 117], True)
    run("(45,44), a + 0.0001", change((45, 44), lambda e: e["positive"].__setitem__(1, e["positive"][1] + 10 ** 6)), True)
    run("(45,44), a + 0.002", change((45, 44), lambda e: e["positive"].__setitem__(1, e["positive"][1] + 2 * 10 ** 7)), False)
    run("(45,44), a = 1", change((45, 44), lambda e: e["positive"].__setitem__(1, U)), False)
    run("(59,58) tested for order 59", change((59, 58), lambda e: e.__setitem__("order", 59)), False)
    run("(60,60) tested for order 59", change((60, 60), lambda e: e.__setitem__("order", 59)), False)
    run("(80,80), t_1 replaced by 1.05 t_1", change((80, 80), lambda e: e["pairs"][0].__setitem__(1, e["pairs"][0][1] * 21 // 20)), False)
    run("(80,80), r_0 - 0.01", change((80, 80), lambda e: e.__setitem__("negative", e["negative"] - 10 ** 8)), False)
    run("(80,80) with N = 81", change((80, 80), lambda e: e.__setitem__("N", 81)), False)


def main():
    path = sys.argv[1]
    with open(path) as fh:
        data = json.load(fh)
    if len(sys.argv) > 2 and sys.argv[2] == "controls":
        controls(data)
        return
    P = int(sys.argv[2]) if len(sys.argv) > 2 else 192
    U = data["unit"]
    assert type(U) is int and U > 0
    t0 = time.time()
    allres = []
    print("  N  order   ok  moduli known exactly      |r_f - approx|  min margin (abs)  at k   p+   p-   min margin (rel)  at k  S>0   S<0  undecided")
    for ex in data["examples"]:
        r = analyse(ex, U, P)
        allres.append(r)
        ma = min(r["margins"])
        mr = min(r["margins"], key=lambda t: t[1])
        print("%4d %4d  %5s  [%.6f, %.6f]  %.3e       %.6e   %4d %4d %4d   %.6e   %4d  %5d %5d  %d" % (
            r["N"], r["m"], r["ok"], r["moduli"][0] / U, r["moduli"][1] / U, r["rf_err"],
            ma[0], ma[2], ma[3], ma[4], mr[1], mr[2], r["counts"][0], r["counts"][1], r["undecided"]))
    good = {(r["N"], r["m"]) for r in allres if r["ok"]}
    print()
    print("sums S_{k,p} decided: %d, undecided: %d; values of k: %d" % (
        sum(sum(r["counts"]) for r in allres), sum(r["undecided"] for r in allres), sum(r["m"] - 1 for r in allres)))
    print("scale 2^-%d, %d vectors, %d admissible of the stated order, %.1f s" % (P, len(allres), sum(r["ok"] for r in allres), time.time() - t0))
    a = min((min(r["margins"])[0], r["N"], r["m"], min(r["margins"])[2]) for r in allres)
    b = min((min(q[1] for q in r["margins"]), r["N"], r["m"]) for r in allres)
    print("smallest margin min_k min(max_p S, -min_p S) = %.6e for N=%d, order %d, k=%d" % a)
    print("smallest relative margin (divided by the sum of the moduli of the terms) = %.6e for N=%d, order %d" % b)
    for name, d in (("N-1", 1), ("N", 0)):
        v = min((min(r["norm"])[0], r["N"], r["m"], min(r["norm"])[1]) for r in allres if r["N"] - r["m"] == d)
        print("order %s: smallest margin of S_{k,p} / sum_i |y_i|^(k+2p) = %.4e for N=%d, order %d, k=%d" % ((name,) + v))
    print("largest distance of r_f from the approximation in the file: %.3e" % max(r["rf_err"] for r in allres))
    print("smallest |2cos(m psi_f)| (coefficient of r_f^m): %.4f" % min(r["rf_coef"] for r in allres))
    print("largest width of the enclosure of S_{m,0}: %.2e" % max(r["Sm0_width"] for r in allres))
    nm = sorted(N for N, m in good if m == N - 1)
    nn = sorted(N for N, m in good if m == N)
    print("order N-1:", nm)
    print("order N  :", nn)
    dup = len(allres) - len({(r["N"], r["m"]) for r in allres})
    print("repeated (N, order):", dup)

    # (b) coverage: which n are reached by the two constructions of the paper
    def reached(n):
        out = []
        if n in nm:
            out.append((n, n - 1, None, None))
        for N in nn:
            # n = dN + r with 1 <= r <= d
            for d in range(1, n // N + 1):
                r = n - d * N
                if 1 <= r <= d:
                    out.append((N, N, d, r))
        return out
    top = 3000
    miss = [n for n in range(2, top + 1) if not reached(n)]
    print("n <= %d that are not reached: %s" % (top, miss))
    # for all n >= 60: blocks [59 d + 1, 118 d], d = 2^s, are adjacent; exact statement for the N that occur
    ok = all(N in nn for N in range(59, 118))
    ends = [(59 * 2 ** s + 1, 118 * 2 ** s) for s in range(40)]
    ok2 = ends[0][0] == 60 and all(ends[s + 1][0] == ends[s][1] + 1 for s in range(39))
    ok3 = all((d * N + 1, d * N + d) == (d * N + 1, d * (N + 1)) for d in range(1, 50) for N in range(59, 118))
    print("all N in 59..117 with order N:", ok, "; blocks for d = 1, 2, 4, ... adjacent and starting at 60:", ok2 and ok3,
          "; all N in 45..59 with order N-1:", all(N in nm for N in range(45, 60)))


if __name__ == "__main__":
    main()

#!/usr/bin/env python3
"""P2-own-program, part 2: the same decision as in part 1, by another way, and negative controls.

usage:  python3 P2-own-program_2_direct.py  path/to/degree_examples.json

Here every vector is first written out as a list of N complex numbers y_1,...,y_N (complex intervals of
mpmath.iv, 200 bits), and S_{k,p} = sum_i y_i^k |y_i|^(2p) is evaluated from this list, with |y_i|^2 computed
from the coordinates.  Nothing is simplified (no cosines, no use of multiplicities), so that an error in the
formulas of part 1 (signs, factor 2, multiplicity, meaning of T) would show up here.
For every k two exponents p+ and p- are chosen in floating point; the signs of S_{k,p+}, S_{k,p-} are then decided
with intervals.  The free radius is exp(log(rho)/m) in interval arithmetic.

Negative controls: the same function must refuse vectors that are not admissible.
"""
import copy
import json
import sys
import time

import numpy as np
from mpmath import iv, mp

iv.prec = 200
mp.prec = 200


def lower(x):
    return mp.mpf(x.a)


def upper(x):
    return mp.mpf(x.b)


def coordinates(ex, U):
    """list of N complex intervals; the free radius is computed from sum_i y_i^m = 0."""
    N, m, f = ex["N"], ex["order"], ex["free"]
    c, A = ex["positive"]
    fixed = [iv.mpc(iv.mpf(A) / U, 0)] * c
    if ex["negative"] is not None:
        fixed.append(iv.mpc(-iv.mpf(ex["negative"]) / U, 0))
    unit = []                                       # -e^{+-i psi} for the pairs
    for R, T in ex["pairs"]:
        z = iv.mpc(iv.mpf(U), iv.mpf(T))            # (U + iT)^2/(U^2+T^2) = (U+iT)/(U-iT)
        q = iv.mpf(U) ** 2 + iv.mpf(T) ** 2
        w = z * z
        unit.append((iv.mpc(-w.real / q, -w.imag / q), iv.mpc(-w.real / q, w.imag / q)))
    rest = sum((power(y, m).real for y in fixed), iv.mpf(0))
    for j, (R, T) in enumerate(ex["pairs"]):
        if j != f:
            r = iv.mpf(R) / U
            for u in unit[j]:
                rest += power(iv.mpc(u.real * r, u.imag * r), m).real
    coef = power(unit[f][0], m).real + power(unit[f][1], m).real
    if lower(coef) <= 0 <= upper(coef):
        return None, None
    rho = -rest / coef
    if not lower(rho) > 0:
        return None, None
    rf = iv.exp(iv.log(rho) / m)
    ys = list(fixed)
    for j, (R, T) in enumerate(ex["pairs"]):
        r = rf if j == f else iv.mpf(R) / U
        for u in unit[j]:
            ys.append(iv.mpc(u.real * r, u.imag * r))
    return ys, rf


def power(z, k):
    """z^k for a complex interval, binary powering."""
    res, base = None, z
    while k:
        if k & 1:
            res = base if res is None else res * base
        k >>= 1
        if k:
            base = base * base
    return iv.mpc(1, 0) if res is None else res


def decide(ys, N, m):
    """returns (admissible?, reason, smallest certified |S| among the chosen exponents, k)."""
    if ys is None:
        return False, "last equation has no positive root", None, None
    if len(ys) != N:
        return False, "wrong number of coordinates", None, None
    mod2 = [y.real ** 2 + y.imag ** 2 for y in ys]
    if any(not lower(t) > 0 for t in mod2):
        return False, "a coordinate may be zero", None, None
    if not max(lower(t) for t in mod2) > min(upper(t) for t in mod2):
        return False, "all moduli may be equal", None, None
    # closed under conjugation (as a multiset): every coordinate is matched with a conjugate; besides this test, which uses
    # rounded values, the coordinates were formed as pairs, and the imaginary parts of all sums are tested below
    key = lambda y: (float(mp.mpf(y.real.mid)), float(mp.mpf(y.imag.mid)))
    left = [key(y) for y in ys]
    for a, b in [key(y) for y in ys]:
        near = min(left, key=lambda q: abs(q[0] - a) + abs(q[1] + b))
        if abs(near[0] - a) + abs(near[1] + b) > 1e-14:
            return False, "not closed under conjugation", None, None
        left.remove(near)
    yf = np.array([complex(float(mp.mpf(y.real.mid)), float(mp.mpf(y.imag.mid))) for y in ys])
    af = np.abs(yf) ** 2
    pow_k = [iv.mpc(1, 0)] * N                      # y_i^k
    pmods = [[iv.mpf(1)] for _ in range(N)]
    for i in range(N):
        t = iv.mpf(1)
        for _ in range(m):
            t = t * mod2[i]
            pmods[i].append(t)
    smallest, at = None, None
    for k in range(1, m + 1):
        pow_k = [a * b for a, b in zip(pow_k, ys)]
        if k == m:
            s = sum((a.real for a in pow_k), iv.mpf(0))
            if not (lower(s) <= 0 <= upper(s)) or upper(s) - lower(s) > mp.mpf(10) ** -40:
                return False, "S_{m,0} is not 0", None, None
            break
        ex = yf ** k
        vals = [float(np.sum(ex * af ** p).real) for p in range(m - k + 1)]
        pp, pn = int(np.argmax(vals)), int(np.argmin(vals))
        for p, sign in ((pp, 1), (pn, -1)):
            s = sum((pow_k[i].real * pmods[i][p] for i in range(N)), iv.mpf(0))
            im = sum((pow_k[i].imag * pmods[i][p] for i in range(N)), iv.mpf(0))
            if not (lower(im) <= 0 <= upper(im)):
                return False, "sum is not real, k=%d" % k, None, None
            v = lower(s) if sign == 1 else -upper(s)
            if not v > 0:
                return False, "k=%d: no %s sum" % (k, "positive" if sign == 1 else "negative"), None, None
            if smallest is None or v < smallest:
                smallest, at = v, k
    return True, "", smallest, at


def controls(data):
    """vectors that must be refused."""
    U = data["unit"]
    ex = {(e["N"], e["order"]): e for e in data["examples"]}
    out = []

    def run(name, e):
        ys, _ = coordinates(e, U)
        out.append((name, decide(ys, e["N"], e["order"])[:2]))

    e = copy.deepcopy(ex[(59, 58)]); e["order"] = 59
    run("vector (59,58) tested for order 59 (free radius solved again)", e)
    e = copy.deepcopy(ex[(60, 60)]); e["order"] = 59
    run("vector (60,60) tested for order 59 (free radius solved again)", e)
    e = copy.deepcopy(ex[(45, 44)]); e["positive"][1] += 2 * 10 ** 7        # a + 0.002
    run("vector (45,44) with a replaced by a + 0.002", e)
    e = copy.deepcopy(ex[(45, 44)]); e["positive"][1] = U                    # a = 1
    run("vector (45,44) with a = 1", e)
    e = copy.deepcopy(ex[(80, 80)]); e["pairs"][0][1] = e["pairs"][0][1] * 21 // 20
    run("vector (80,80) with t_1 replaced by 1.05 t_1", e)
    e = copy.deepcopy(ex[(80, 80)]); e["N"] = 81
    run("vector (80,80) with N = 81", e)
    ys, _ = coordinates(ex[(80, 80)], U)
    ys[-1] = iv.mpc(ys[-1].real, -ys[-1].imag)
    out.append(("vector (80,80), last coordinate replaced by its conjugate", decide(ys, 80, 80)[:2]))
    # regular polygon and a regular polygon with one radius changed
    n = 45
    reg = [iv.mpc(iv.cos(2 * iv.pi * j / n), iv.sin(2 * iv.pi * j / n)) for j in range(n)]
    out.append(("regular 45-gon, order 44", decide(reg, n, n - 1)[:2]))
    # d-th roots: order N vector together with a zero coordinate is not a vector of the definition
    ys, _ = coordinates(ex[(59, 59)], U)
    out.append(("vector (59,59) with a zero coordinate added, order 59, N = 60", decide(ys + [iv.mpc(0, 0)], 60, 59)[:2]))
    return out


def main():
    with open(sys.argv[1]) as fh:
        data = json.load(fh)
    U = data["unit"]
    t0 = time.time()
    print("negative controls (every line must say False):")
    for name, r in controls(data):
        print("   %-75s %s" % (name, r))
        assert r[0] is False
    print()
    worst, good, bad = None, [], []
    for ex in data["examples"]:
        ys, rf = coordinates(ex, U)
        ok, why, sm, k = decide(ys, ex["N"], ex["order"])
        if ok:
            good.append((ex["N"], ex["order"]))
            if worst is None or sm < worst[0]:
                worst = (sm, ex["N"], ex["order"], k)
        else:
            bad.append((ex["N"], ex["order"], why))
        if time.time() - t0 > 600:
            raise SystemExit("time limit")
    print("admissible: %d of %d;  refused: %s" % (len(good), len(data["examples"]), bad))
    print("smallest certified |S_{k,p+-}|: %s  for N=%d, order %d, k=%d" % ((mp.nstr(worst[0], 7),) + worst[1:]))
    print("time %.1f s" % (time.time() - t0))


if __name__ == "__main__":
    main()

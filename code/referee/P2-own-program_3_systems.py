#!/usr/bin/env python3
"""P2-own-program, part 3: complete systems for selected n, written down and evaluated.

usage:  python3 P2-own-program_3_systems.py  path/to/degree_examples.json            (all selected n)
        python3 P2-own-program_3_systems.py  path/to/degree_examples.json  dump  n   (print the system for n)
        python3 P2-own-program_3_systems.py  path/to/degree_examples.json  table n   (two-term system for n)
        python3 P2-own-program_3_systems.py  path/to/degree_examples.json  n  236 237 472 473 500   (other values of n)
        python3 P2-own-program_3_systems.py  path/to/degree_examples.json  controls  (test of the function evaluate)

Stage 1 (write_system) produces a text with decimal numbers only: the n coordinates of x and the coefficients of
the polynomials g_1,...,g_{n-1}.  Stage 2 (evaluate) reads this text; it does not know where the numbers come from.
It checks the hypotheses of Proposition prop:degree one by one and evaluates
          E_k(x) = sum_{j=1}^n x_j^k g_k(|x_j|^2),   k = 1,...,n-1,
with |x_j|^2 computed from the coordinates, in 130-digit arithmetic.
"""
import json
import random
import sys
import time

from mpmath import mp, mpf, mpc

WORK, DIGITS = 130, 100                 # working precision, digits that are written down
mp.dps = WORK


def vector(ex, U):
    """the N coordinates y_i as complex numbers, free radius from the last equation."""
    m, f = ex["order"], ex["free"]
    c, A = ex["positive"]
    ys = [mpc(mpf(A) / U)] * c
    if ex["negative"] is not None:
        ys.append(mpc(-mpf(ex["negative"]) / U))
    dirs = []
    for R, T in ex["pairs"]:
        t = mpf(T) / U
        dirs.append(-mpc(1, t) ** 2 / (1 + t * t))
    s = mp.fsum((y ** m).real for y in ys)
    for j, (R, T) in enumerate(ex["pairs"]):
        if j != f:
            s += 2 * (mpf(R) / U) ** m * (dirs[j] ** m).real
    rho = -s / (2 * (dirs[f] ** m).real)
    assert rho > 0
    rf = mp.root(rho, m)
    for j, (R, T) in enumerate(ex["pairs"]):
        r = rf if j == f else mpf(R) / U
        ys += [r * dirs[j], r * mp.conj(dirs[j])]
    return ys


def polynomials_h(ys, m, two_term=False):
    """h_1,...,h_m as lists of coefficients c_{k,0},...,c_{k,m-k}."""
    mod2 = [y.real ** 2 + y.imag ** 2 for y in ys]
    pw = [[mpf(1)] * len(ys)]
    for p in range(m):
        pw.append([a * b for a, b in zip(pw[-1], mod2)])
    hs = []
    yk = [mpc(1)] * len(ys)
    for k in range(1, m + 1):
        yk = [a * b for a, b in zip(yk, ys)]
        re = [z.real for z in yk]
        S = [mp.fdot(re, pw[p]) for p in range(m - k + 1)]
        if k == m:
            hs.append([mpf(1)])
            continue
        pos = mp.fsum(s for s in S if s > 0)
        neg = -mp.fsum(s for s in S if s < 0)
        assert pos > 0 and neg > 0, "k=%d: only one sign" % k
        if two_term:
            # 1 + b tau^q, where S_{k,q} has the sign opposite to S_{k,0}
            q = max(range(len(S)), key=lambda p: -S[p] if S[0] > 0 else S[p])
            assert S[0] * S[q] < 0
            h = [mpf(0)] * (q + 1)
            h[0], h[q] = mpf(1), -S[0] / S[q]
        else:
            h = [neg if s > 0 else (pos if s < 0 else mpf(1)) for s in S]
            h = [a / h[0] for a in h]
        hs.append(h)
    return hs


def plan(n):
    """(N, order, d, r) as in the paper: N = n, order n-1 for n <= 59; else d = 2^s with 59d+1 <= n <= 118d."""
    if n <= 59:
        return n, n - 1, None, None
    d = 1
    while not (59 * d + 1 <= n <= 118 * d):
        d *= 2
    N = (n - 1) // d
    r = n - d * N
    assert 59 <= N <= 117 and 1 <= r <= d
    return N, N, d, r


def write_system(n, table, U, two_term=False):
    N, m, d, r = plan(n)
    ys = vector(table[(N, m)], U)
    hs = polynomials_h(ys, m, two_term)
    if d is None:
        x, g = ys, hs
    else:
        x = []
        for y in ys:
            rad, arg = mp.root(abs(y), d), mp.arg(y)
            x += [rad * mp.expjpi((arg / mp.pi + 2 * l) / d) for l in range(d)]
        x += [mpc(0)] * r
        g = []
        for k in range(1, n):
            if k % d:
                g.append([mpf(1)])
            else:
                h = hs[k // d - 1]
                co = [mpf(0)] * (d * (len(h) - 1) + 1)
                for p, a in enumerate(h):
                    co[d * p] = a
                g.append(co)
    st = lambda v: mp.nstr(v, DIGITS)
    return json.dumps({"n": n, "x": [[st(z.real), st(z.imag)] for z in x], "g": [[st(a) for a in co] for co in g]})


def evaluate(text):
    """independent of the construction: hypotheses, residuals, regularity."""
    s = json.loads(text)
    n = s["n"]
    x = [mpc(mpf(a), mpf(b)) for a, b in s["x"]]
    g = [[mpf(a) for a in co] for co in s["g"]]
    assert len(x) == n and len(g) == n - 1
    slack = []
    for k, co in enumerate(g, start=1):
        assert all(a >= 0 for a in co), "negative coefficient"
        assert co[0] > 0, "g_k(0) = 0"
        deg = max(p for p, a in enumerate(co) if a != 0)
        assert deg <= n - 1 - k, "degree of g_%d too large" % k
        slack.append(n - 1 - k - deg)
    assert len([a for a in g[n - 2] if a != 0]) == 1                     # g_{n-1} is a constant
    assert any(z != 0 for z in x)
    mod2 = [z.real ** 2 + z.imag ** 2 for z in x]
    pmax = max(len(co) for co in g)
    pw = [[mpf(1)] for _ in x]
    for j in range(n):
        for p in range(pmax - 1):
            pw[j].append(pw[j][-1] * mod2[j])
    xk = [mpc(1)] * n
    worst = mpf(0)
    for k in range(1, n):
        xk = [a * b for a, b in zip(xk, x)]
        co = g[k - 1]
        ps = [p for p, a in enumerate(co) if a != 0]
        ca = [co[p] for p in ps]
        val = [mp.fdot(ca, [pw[j][p] for p in ps]) for j in range(n)]
        E = mpc(mp.fdot([z.real for z in xk], val), mp.fdot([z.imag for z in xk], val))
        size = mp.fsum(abs(z) * v for z, v in zip(xk, val))
        worst = max(worst, abs(E) / size)
    mods = sorted(mp.sqrt(t) for t in mod2)
    distinct = len({(mp.nstr(z.real, 40), mp.nstr(z.imag, 40)) for z in x})
    nz = [a for co in g for a in co if a != 0]
    return {"n": n, "residual": worst, "minmod": mods[0], "maxmod": mods[-1], "distinct": distinct,
            "zeros": sum(1 for t in mod2 if t == 0), "slack": (min(slack), max(slack)),
            "coef": (min(nz), max(nz)), "terms": len(nz),
            "irregular": bool(mods[-1] - mods[0] > mpf("1e-6"))}


def controls(table, U):
    """evaluate must notice small changes and violated hypotheses, and accept regular n-gons as zeros."""
    for n in (45, 60, 120):
        s = json.loads(write_system(n, table, U))
        res = lambda t: evaluate(json.dumps(t))
        print("   n = %d: unchanged: residual %s, irregular %s" % (n, mp.nstr(res(s)["residual"], 3), res(s)["irregular"]))
        t = json.loads(json.dumps(s)); t["g"][1][-1] = mp.nstr(mpf(t["g"][1][-1]) * (1 + mpf(10) ** -20), DIGITS)
        a = res(t)["residual"]
        t = json.loads(json.dumps(s)); t["x"][0][0] = mp.nstr(mpf(t["x"][0][0]) * (1 + mpf(10) ** -20), DIGITS)
        b = res(t)["residual"]
        print("      relative change 1e-20 of the last coefficient of g_2: residual %s; of x_1: residual %s" % (mp.nstr(a, 3), mp.nstr(b, 3)))
        assert a > mpf(10) ** -40 and b > mpf(10) ** -40
        t = json.loads(json.dumps(s))
        t["x"] = [[mp.nstr(mp.cospi(mpf(2 * j) / n), DIGITS), mp.nstr(mp.sinpi(mpf(2 * j) / n), DIGITS)] for j in range(n)]
        r = res(t)
        print("      regular n-gon, same polynomials: residual %s, irregular %s" % (mp.nstr(r["residual"], 3), r["irregular"]))
        assert r["residual"] < mpf(10) ** -90 and not r["irregular"]
        for what, f in (("degree of g_{n-2} raised", lambda t: t["g"][n - 3].extend(["1"] * 2)), ("g_4(0) = 0", lambda t: t["g"][3].__setitem__(0, "0")),
                        ("one negative coefficient", lambda t: t["g"][3].__setitem__(-1, "-1"))):
            t = json.loads(json.dumps(s)); f(t)
            try:
                res(t)
            except AssertionError as err:
                print("      %s: refused (%s)" % (what, err))
            else:
                raise SystemExit("not detected: " + what)


def main():
    with open(sys.argv[1]) as fh:
        data = json.load(fh)
    U = data["unit"]
    table = {(e["N"], e["order"]): e for e in data["examples"]}
    if len(sys.argv) > 2 and sys.argv[2] == "controls":
        controls(table, U)
        return
    if len(sys.argv) > 3 and sys.argv[2] == "dump":
        print(write_system(int(sys.argv[3]), table, U))
        return
    if len(sys.argv) > 3 and sys.argv[2] == "table":
        n = int(sys.argv[3])
        s = json.loads(write_system(n, table, U, two_term=True))
        print("n = %d, coordinates (rounded):" % n)
        print(", ".join("%.12f%+.12fi" % (float(a), float(b)) for a, b in s["x"]))
        print("g_k(tau) = 1 + b tau^q:  k: (q, b)")
        print("; ".join("%d: %s" % (k, "constant 1" if len(co) == 1 else "(%d, %s)" % (len(co) - 1, mp.nstr(mpf(co[-1]), 12)))
                        for k, co in enumerate(s["g"], start=1)))
        res = evaluate(json.dumps(s))
        print("largest relative residual %s, irregular: %s" % (mp.nstr(res["residual"], 3), res["irregular"]))
        return
    if len(sys.argv) > 3 and sys.argv[2] == "n":
        ns = [int(v) for v in sys.argv[3:]]
    else:
        rnd = random.Random(20261227)
        two = sorted(rnd.sample(range(200, 501), 2))
        ns = [45, 46, 49, 53, 58, 59, 60, 61, 88, 117, 118, 119, 120] + two
        print("random values of n in [200, 500]:", two)
    print("   n    N  order   d   r  #g_k  coeffs  n-1-k-deg g_k   min coeff   max coeff   |x_j| min..max        zeros  distinct  max_k |E_k|/sum|..|  irregular   time")
    allok = True
    for n in ns:
        for two_term in (False, True):
            t0 = time.time()
            text = write_system(n, table, U, two_term)
            r = evaluate(text)
            N, m, d, rr = plan(n)
            print("%4d %4d %4d  %4s %3s  %4d  %6d   %3d..%-3d       %-10s  %-10s  %.6f..%.6f   %3d    %4d      %-10s          %s    %.1f s%s" % (
                n, N, m, d if d else "-", rr if rr else "-", n - 1, r["terms"], r["slack"][0], r["slack"][1],
                mp.nstr(r["coef"][0], 4), mp.nstr(r["coef"][1], 4), float(r["minmod"]), float(r["maxmod"]),
                r["zeros"], r["distinct"], mp.nstr(r["residual"], 3), r["irregular"], time.time() - t0,
                "   (g_k = 1 + b_k tau^q_k)" if two_term else ""))
            allok &= r["irregular"] and r["residual"] < mpf(10) ** -90
    print("all systems: hypotheses satisfied, residuals < 1e-90, x irregular:", allok)


if __name__ == "__main__":
    main()

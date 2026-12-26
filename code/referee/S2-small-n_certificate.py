#!/usr/bin/env python3
"""S2-small-n_certificate.py -- referee S2-small-n: independent re-computation of the certificate of
Proposition prop:small (paper/main.tex), with my own library S2-small-n_lib.py (written before reading
code/certify_convexity.py).

For each n in the requested range and each j = 1..m (m = n-1) it builds the integer polynomial
N_j(X, w) = Delta_j * M_j with the paper's denominator M_j = 2 n w^(m-j+1) prod_k p_k(X) p_k(X w^2)
(k in {j-1, j, j+1}, 1 <= k <= m), then the table of N_j(X0 + a, 1 + b) and reports
    #coefficients, #negative, #zero, the smallest coefficient,
    for j = 1: the pure powers b^t (a-degree 0) with nonzero coefficient.
X0 = 1 for n <= 7 and X0 = ceil(n^3/16) for n >= 8 unless --X0 is given.

Method "B" (default): build N_j in (X, w), then Taylor-shift.  With --both the table is ALSO built directly
in the shifted variables (binomial expansion of p_k(X0+a) and p_k((X0+a)(1+b)^2)) and the two tables are
compared entry by entry.  Everything is exact integer arithmetic.

Usage: python3 S2-small-n_certificate.py NMIN NMAX [--both] [--X0 value] [--quiet]
"""
import hashlib
import importlib.util
import os
import sys
import time

HERE = os.path.dirname(os.path.abspath(__file__))
spec = importlib.util.spec_from_file_location("s2lib", os.path.join(HERE, "S2-small-n_lib.py"))
L = importlib.util.module_from_spec(spec)
spec.loader.exec_module(L)


def digest(S):
    h = hashlib.sha256()
    for row in S.c:
        h.update((",".join(str(v) for v in row) + ";").encode())
    return h.hexdigest()[:16]


def certify(n, X0, both=False, quiet=False):
    m = n - 1
    t0 = time.time()
    A, Q, wpow = L.blocks_original(n)
    parts, B = L.numerator_parts(n, A, Q, wpow)
    if both:
        As, Qs, wps = L.blocks_shifted(n, X0)
        parts_s, Bs = L.numerator_parts(n, As, Qs, wps)
    ok_all = True
    ok_strict = False
    tot_coef = 0
    tot_zero = 0
    worst = None
    for j in range(1, m + 1):
        Nj = parts[j][0].sub(parts[j][1])
        S = L.taylor_shift(Nj, X0)
        if both:
            S2 = parts_s[j][0].sub(parts_s[j][1])
            assert S.equals(S2), "methods A and B disagree at n=%d j=%d" % (n, j)
        st = L.summarize_shifted(S)
        ncoef = (st["dx"] + 1) * (st["dy"] + 1)
        tot_coef += ncoef
        tot_zero += st["zero"]
        if st["neg"] > 0:
            ok_all = False
        if worst is None or st["minv"] < worst[0]:
            worst = (st["minv"], j)
        # lowest b-degree present (N_j must vanish to second order at w = 1)
        lowb = min(t for row in S.c for t, v in enumerate(row) if v != 0)
        line = "  n=%2d j=%2d  deg(a,b)=(%3d,%3d)  coeffs=%6d  neg=%5d  zero=%5d  min=%s  lowest b-power=%d  sha=%s" % (
            n, j, st["dx"], st["dy"], ncoef, st["neg"], st["zero"],
            (str(st["minv"]) if abs(st["minv"]) < 10 ** 12 else "%.3e" % st["minv"]), lowb, digest(S))
        if j == 1:
            pb = st["pure_b"]
            ok_strict = (len(pb) > 0 and all(v > 0 for _, v in pb))
            line += "\n           pure powers of b in N_1: degrees %s, all positive: %s, coefficient of b^%d = %d" % (
                [t for t, _ in pb][:6] + (["..."] if len(pb) > 6 else []), ok_strict, pb[0][0], pb[0][1])
        if not quiet or st["neg"] > 0 or j == 1:
            print(line)
    print("n=%2d  X0=%d  j=1..%d  total coefficients=%d  zero=%d  all >= 0: %s  pure b-power in N_1: %s  "
          "%s  (%.1f s)" % (n, X0, m, tot_coef, tot_zero, ok_all, ok_strict,
                            "methods A,B agree" if both else "method B only", time.time() - t0))
    sys.stdout.flush()
    return ok_all and ok_strict


def main():
    args = [a for a in sys.argv[1:] if not a.startswith("--")]
    nmin, nmax = int(args[0]), int(args[1])
    both = "--both" in sys.argv
    quiet = "--quiet" in sys.argv
    X0_override = None
    if "--X0" in sys.argv:
        X0_override = int(sys.argv[sys.argv.index("--X0") + 1])
    res = {}
    for n in range(nmin, nmax + 1):
        X0 = X0_override if X0_override is not None else (1 if n <= 7 else -(-n ** 3 // 16))
        res[n] = certify(n, X0, both=both, quiet=quiet)
    print("SUMMARY:", {n: ("CERTIFIED" if v else "FAILS") for n, v in res.items()})


if __name__ == "__main__":
    main()

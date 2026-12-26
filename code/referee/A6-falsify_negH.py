#!/usr/bin/env python3
"""A6-falsify, item (5) continued: directed search.  For H < -1 the system has non-polygonal solutions (positive control of the
search code).  How far up in H do they survive?  If a branch reached H >= 0 the conjecture would be false.

For each n: collect non-polygonal zeros at the starting shift H0 (default -1.5) by the random search, then move the whole population
upwards in H with adaptive steps, re-solving with Levenberg-Marquardt from (a) the previous solutions, (b) randomly perturbed copies,
(c) copies rescaled by random factors (the solution set at fixed H is generically a curve, transversal to scaling).
A member survives if |rho| < 1e-9 and d > 1e-3.  The largest H with survivors is reported.
Then a fresh random search is run at shifts between that value and 0.
usage: python3 A6-falsify_negH.py n [H0] [starts] [seed]
"""
import sys, os, math, time, importlib.util
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
spec = importlib.util.spec_from_file_location('conj', os.path.join(HERE, 'A6-falsify_conjecture.py'))
C = importlib.util.module_from_spec(spec); spec.loader.exec_module(C)


def nonpoly(S, x, iters=250):
    x, r, g = C.lm(S, x, iters=iters); d = C.dist(x)
    ok = (r < 1e-9) & (d > 1e-3) & np.isfinite(r)
    return x[ok], d[ok]


def main():
    n = int(sys.argv[1]); H = float(sys.argv[2]) if len(sys.argv) > 2 else -1.5
    B = int(sys.argv[3]) if len(sys.argv) > 3 else 1500; seed = int(sys.argv[4]) if len(sys.argv) > 4 else 1
    rng = np.random.default_rng(seed + n); t0 = time.time()
    P, d = nonpoly(C.NR(n, H), C.starts(n, H, B, rng))
    print('n=%d  H0=%g: %d non-polygonal zeros from %d random starts (distances d from %.3f to %.3f)' % (n, H, len(P), B, d.min() if len(d) else np.nan, d.max() if len(d) else np.nan))
    step = 0.05; last = (H, P[0] if len(P) else None)
    while len(P) and step > 1e-7 and time.time() - t0 < 40 and H < 1:
        if len(P) > 400: P = P[rng.permutation(len(P))[:400]]
        S = C.NR(n, H + step); k = max(1, 600 // len(P)); X = [P]
        for _ in range(k):
            X.append(P * np.exp(rng.normal(0, 0.1, (len(P), 1))))
            X.append(P * (1 + 0.05 * (rng.standard_normal(P.shape) + 1j * rng.standard_normal(P.shape))))
        Q, d = nonpoly(S, np.concatenate(X))
        if len(Q):
            H += step; P = Q; last = (H, P[int(np.argmax(d))]); step = min(step * 1.5, 0.1)
        else:
            step /= 3
    if last[1] is not None:
        x = last[1]; o = np.argsort(np.angle(x))
        print('   largest H reached with non-polygonal zeros: %.7f (last step %.1e)%s' % (last[0], step, '   *** H >= 0: COUNTEREXAMPLE CANDIDATE ***' if last[0] >= 0 else ''))
        print('   member there: |x_j| =', np.round(np.abs(x[o]), 5), ' arg/pi =', np.round(np.angle(x[o]) / np.pi, 5))
    out = []
    for h in sorted({round(last[0] + v, 4) for v in (0.02, 0.1, 0.3)} | {-0.9, -0.5, -0.2, -0.05, 0.0}):
        if h <= last[0]: continue
        Q, d = nonpoly(C.NR(n, h), C.starts(n, h, B, rng), iters=300); out.append('%g:%d' % (h, len(Q)))
    print('   fresh random search, H : number of non-polygonal zeros in %d starts:  ' % B + '  '.join(out) + '   [%.0fs]' % (time.time() - t0))


if __name__ == '__main__':
    main()

#!/usr/bin/env python3
"""A6-falsify, statement (1): for each sampled pair (y_1,y_2), certify the inequality for ALL theta, not only on a grid.

R(theta) = sum_{|k|<=m} d_|k| e^{ik theta},  d_k = c_k (cosh L_k - 1)/(cosh L_0 - 1) >= 0, d_0 = 1;  statement (1) <=> R >= 0.
 * |theta| <= pi/(2m): cos(k theta) >= 0 for k <= m, hence R >= d_0 = 1.
 * S(theta) = 4 sin^2(theta/2) R(theta) is a trigonometric polynomial of degree <= n with coefficients s_k = 2d_k - d_{k-1} - d_{k+1}.
   On N > 2n equidistant points let c, h be the mid-point and half-range of the values of S; then |S - c| <= M := h/cos(pi n/N)
   everywhere (Ehlich-Zeller) and |S''| <= n^2 M (Bernstein, twice).  With delta = pi/N, for |theta - theta_g| <= delta
       S(theta) >= S(theta_g) - |S'(theta_g)| delta - n^2 M delta^2/2.
   If the right side is > 0 at every grid point theta_g >= pi/(2m) - delta, then R > 0 for all theta.
d_k, s_k are computed with 50 digits (positive recurrence, see A6-falsify_ineq_large.py) and rounded; an a-priori bound for the
floating-point error of the FFTs, 2^-52 * 8 log2(N) * sum of |coefficients|, is subtracted.  N = 16n, 32n, ... until it succeeds (N <= 2^24).
A certified pair satisfies (1) for every theta (rigorous given these error bounds); the (y_1,y_2) are samples.
usage: python3 A6-falsify_alltheta.py n1,n2,... pairs seed
"""
import sys, os, math, random, time, importlib.util
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
spec = importlib.util.spec_from_file_location('large', os.path.join(HERE, 'A6-falsify_ineq_large.py'))
L = importlib.util.module_from_spec(spec); spec.loader.exec_module(L)
L.mp.dps = 50


def certify(n, s):
    """s = s_0..s_n (floats).  Returns (certified?, N/n, lower bound of (n/2) S on the part theta >= pi/(2m))"""
    m = n - 1; k = np.arange(n + 1); f = 16; low = -9
    while f * n <= 2 ** 24:
        N = f * n; a = np.zeros(N); a[0] = s[0]; a[1:n + 1] = 2 * s[1:]          # S = Re sum a_k e^{-ik theta}, S' = Im sum k a_k e^{-ik theta}
        S = np.fft.rfft(a).real; a[:n + 1] *= k; dS = np.fft.rfft(a).imag
        e = 2.0 ** -52 * 8 * math.log2(N); e0 = e * 2 * np.abs(s).sum(); e1 = e * 2 * (k * np.abs(s)).sum()
        dl = math.pi / N; h = (S.max() - S.min()) / 2 + e0; M = h / math.cos(math.pi * n / N)
        j = max(0, math.ceil((math.pi / (2 * m) - dl) / (2 * dl)) - 1)
        low = (S[j:] - np.abs(dS[j:]) * dl).min() - e0 - e1 * dl - n * n * M * dl * dl / 2
        if low > 0: return True, f, low * n / 2
        f *= 2
    return False, f // 2, low * n / 2


def main():
    ns = [int(v) for v in sys.argv[1].split(',')] if len(sys.argv) > 1 else [3, 5, 10, 40]
    P = int(sys.argv[2]) if len(sys.argv) > 2 else 60; rng = random.Random(int(sys.argv[3]) if len(sys.argv) > 3 else 1); T = 0; bad = 0; t0 = time.time()
    for n in ns:
        m = n - 1; ln = math.log(n); ok = 0; mf = 0; low = 9; fails = []
        fixed = [(a, b) for a in (0, 1e-8, 0.05, 1.0, ln, 2 * ln) for b in (1e-12, 1 / n, 0.5)]
        pairs = fixed + [(rng.choice([0, rng.uniform(0, 1), rng.uniform(0, 2.5 * ln)]), math.exp(rng.uniform(math.log(1e-4 / n), math.log(5)))) for _ in range(P)]
        for y2, D in pairs:
            w, okL = L.weights(m, y2, D)
            d = [w[k] * (n - k) / n for k in range(n)] + [L.mp.mpf(0)] * 2
            s = np.array([float(2 * d[0] - 2 * d[1])] + [float(2 * d[k] - d[k - 1] - d[k + 1]) for k in range(1, n + 1)])
            c, f, lo = certify(n, s)
            if c and okL: ok += 1; mf = max(mf, f); low = min(low, lo)
            else: fails.append((y2, D, lo, okL))
        T += ok; bad += len(fails)
        print('n=%5d: %4d pairs, certified for all theta: %4d, not certified: %d %s  (finest grid needed %dn, smallest certified lower bound of (n/2)S: %.2e)  %.1fs'
              % (n, len(pairs), ok, len(fails), fails[:2], mf, low, time.time() - t0), flush=True)
    print('TOTAL certified pairs %d, not certified %d' % (T, bad))


if __name__ == '__main__':
    main()

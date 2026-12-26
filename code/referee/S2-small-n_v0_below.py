#!/usr/bin/env python3
"""S2-small-n_v0_below.py -- referee S2-small-n: last sentence of Remark rem:sharpconvex of paper/main.tex,
    "For n >= 8 and e^{2y_2} below the threshold, V_0 appears to remain positive, but for a different reason."

For each n the script evaluates, in float64 (NUMERICAL EVIDENCE only, nothing here is a proof),
  (1) the pair kernel  V_0(e^{y_1}, e^{y_2}, theta) = cosh(mD) + 2 sum_{k=1}^m c_k cosh(L_k) cos(k theta)
      on the grid  y_2 in {0} + 60 equidistant points of (0, y_max],  e^{2 y_max} = n^3/16  (this contains the whole
      range e^{2y_2} <= C_n^* n^3 < n^3/18 in which convexity fails),  mD on a 50-point geometric grid of [0.01, 60],
      theta = 2 pi p/(8n), p = 0..4n  (this contains the Fejer zeros 2 pi l/n);
      it reports min V_0/(cosh(mD) - 1) over all pairs and over the pairs whose sequence (d_k) is NOT convex;
  (2) the near-diagonal coefficient  W(y, theta) = m^2 + 2 sum_k c_k b_k(y)^2 cos(k theta)  (V_0 = F_n + (D^2/2) W + O(D^3))
      at the Fejer zeros theta = 2 pi l/n, 1 <= l <= n-1, for 400 values of y in (0, y_max]: min W/m^2.
h_k is evaluated by the trusted helper code/nrcore.py (log scale).

Usage: python3 S2-small-n_v0_below.py [n1 n2 ...]      (default: 8 9 10 12 14 16 19 20 30 50 100)
"""
import os
import sys
import time

import numpy as np

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), ".."))
import nrcore  # noqa: E402


def run(n):
    t0 = time.time()
    m = n - 1
    k = np.arange(1, m + 1)
    c = 1 - k / n
    ymax = 0.5 * np.log(n ** 3 / 16.0)
    y2s = np.concatenate([[0.0], np.linspace(0.0, ymax, 61)[1:]])
    mDs = np.geomspace(0.01, 60.0, 50)
    thetas = 2 * np.pi * np.arange(0, 4 * n + 1) / (8 * n)
    cosmat = np.cos(np.outer(k, thetas))                      # (m, T)

    # all radii at once
    Y1 = (y2s[:, None] + mDs[None, :] / m).ravel()
    psi2 = nrcore.log_h(n, y2s)                               # (61, m+1)
    psi1 = nrcore.log_h(n, Y1).reshape(len(y2s), len(mDs), m + 1)
    best = (np.inf, None)
    best_nc = (np.inf, None)
    n_nc = 0
    n_pairs = 0
    jdx = np.arange(n + 1)
    for i, y2 in enumerate(y2s):
        for q, mD in enumerate(mDs):
            D = mD / m
            L = psi1[i, q, 1:] - psi2[i, 1:]                  # k = 1..m
            d = c * np.cosh(L)
            ch = np.cosh(mD)
            V = ch + 2 * d @ cosmat                            # (T,)
            ratio = V / (ch - 1)
            p = int(np.argmin(ratio))
            n_pairs += 1
            # convexity of (d_k)
            dd = np.concatenate([[ch], d, [0.0]])
            dl = dd[:-2] - 2 * dd[1:-1] + dd[2:]
            d0 = (1 - jdx / n) * np.cosh((m - jdx) * D)
            dl0 = d0[:-2] - 2 * d0[1:-1] + d0[2:]
            rel = dl[: m - 1] / dl0[: m - 1]
            tol = np.maximum(1e-7, 2e-13 * ch / dl0[: m - 1])
            nonconvex = bool((rel < -tol).any())
            if ratio[p] < best[0]:
                best = (ratio[p], (y2, mD, p, V[p]))
            if nonconvex:
                n_nc += 1
                if ratio[p] < best_nc[0]:
                    best_nc = (ratio[p], (y2, mD, p, V[p]))

    def fmt(b):
        if b[1] is None:
            return "none"
        y2, mD, p, V = b[1]
        return "%.4e at (e^{2y_2}/n^3, mD, theta) = (%.4f, %.3g, 2pi*%d/%d), V_0 = %.3e" % (
            b[0], np.exp(2 * y2) / n ** 3, mD, p, 8 * n, V)

    # (2) near-diagonal coefficient at the Fejer zeros
    ys = np.linspace(0.0, ymax, 401)[1:]
    _, bk = nrcore.log_h(n, ys, want_b=True)
    th = 2 * np.pi * np.arange(1, n) / n
    W = m * m + 2 * (c[None, :] * bk[:, 1:] ** 2) @ np.cos(np.outer(k, th))      # (len(ys), n-1)
    iy, il = np.unravel_index(np.argmin(W), W.shape)
    print("n=%3d: %d pairs x %d angles, %d pairs non-convex; V_0 > 0 everywhere: %s" % (
        n, n_pairs, len(thetas), n_nc, best[0] > 0))
    print("       min V_0/(cosh mD - 1), all pairs:        %s" % fmt(best))
    print("       min V_0/(cosh mD - 1), non-convex pairs: %s" % fmt(best_nc))
    print("       min over y in (0, y_max], l of W(y, 2 pi l/n)/m^2 = %.4e  (at e^{2y}/n^3 = %.4f, l = %d);  3/(2n) = %.4e   [%.1f s]" % (
        W[iy, il] / m ** 2, np.exp(2 * ys[iy]) / n ** 3, il + 1, 1.5 / n, time.time() - t0))
    sys.stdout.flush()
    return best[0] > 0 and W.min() > 0


if __name__ == "__main__":
    ns = [int(a) for a in sys.argv[1:]] or [8, 9, 10, 12, 14, 16, 19, 20, 30, 50, 100]
    ok = all([run(n) for n in ns])
    print("no nonpositive value of V_0 or of W at a Fejer zero on these grids:", ok)

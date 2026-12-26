#!/usr/bin/env python3
"""S2-small-n_other_weights.py -- referee S2-small-n: scope of the sentence "The exponent 3 cannot be improved by
the convexity method" (Remark rem:sharpconvex).

Remark rem:forced notes that the weights in the pair identity are not forced.  With the weight lambda(r) = r^(2g)
instead of r^(2m) the pair term of two points e^{y_1} > e^{y_2} >= 1 (H = 0) is, up to a positive factor,
      cosh(gD) + 2 sum_k c_k cosh(L_k + (m-g) D) cos(k theta),
so the coefficient sequence becomes d_0 = cosh(gD), d_k = c_k cosh(L_k + (m-g)D), and for D -> 0
      Delta_j = (D^2/2) I_j(g) + O(D^3),   I_j(g) = e_{j-1} - 2 e_j + e_{j+1},  e_0 = g^2,  e_k = c_k (b_k + m - g)^2.
(g = m is the sequence of Theorem thm:convex.)  This script computes, in float64, for several n and g/m, the
infinitesimal convexity threshold  X_g^* = sup{X >= 1 : I_j(g) < 0 for some 1 <= j <= m}  (as a multiple of n^3),
and which j is binding.  NUMERICAL EVIDENCE only (float64, D -> 0 only); it is an exploration of what the remark
does and does not show, not a check of a statement of the paper.

Usage: python3 S2-small-n_other_weights.py
"""
import os
import sys

import numpy as np

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), ".."))
import nrcore  # noqa: E402


def thresholds(n, gs, npts=700):
    m = n - 1
    ymax = 0.5 * np.log(50.0 * n ** 3)
    ys = np.linspace(0.0, ymax, npts + 1)[1:]
    _, bk = nrcore.log_h(n, ys, want_b=True)
    k = np.arange(m + 1)
    c = 1 - k / n
    out = []
    for g in gs:
        e = c[None, :] * (bk + m - g) ** 2
        e[:, 0] = g * g
        e = np.concatenate([e, np.zeros((len(ys), 1))], axis=1)
        I = e[:, :-2] - 2 * e[:, 1:-1] + e[:, 2:]              # j = 1..m
        tol = 1e-9 * (1 + np.abs(e).max())
        neg = I < -tol
        rows = np.where(neg.any(axis=1))[0]
        if len(rows) == 0:
            out.append((g, 0.0, None))
            continue
        last = rows[-1]
        jbind = (np.where(neg[last])[0] + 1).tolist()
        Xs = np.exp(2 * ys[last])
        out.append((g, Xs / n ** 3 if last < len(ys) - 1 else np.inf, jbind[:4] + (["..."] if len(jbind) > 4 else [])))
    return out


def main():
    for n in (50, 100, 300):
        m = n - 1
        gs = [m * t for t in (0.5, 0.8, 0.9, 0.95, 1.0, 1.05, 1.1, 1.2, 1.5, 2.0)]
        print("n = %d: weight exponent g, threshold X_g^*/n^3 for convexity as D -> 0 (inf = not convex up to 50 n^3), binding j" % n)
        for g, C, jb in thresholds(n, gs):
            print("    g/m = %.2f : X_g^*/n^3 = %-10s binding j = %s" % (g / m, ("%.5f" % C) if np.isfinite(C) else "inf", jb))
        # g = m + delta with bounded delta.  At infinity (b_k = m - k) one has exactly
        #   I_1 = (6n-10)/n + 4 delta (n^2-n-1)/n ,   I_m = (2/n)(1 - 2 delta),
        # so convexity at infinity needs  -(6n-10)/(4(n^2-n-1)) <= delta <= 1/2.
        dlo = -(6 * n - 10) / (4.0 * (n * n - n - 1))
        for delta, C, jb in [(g - m, C, jb) for g, C, jb in thresholds(n, [m + d for d in (2 * dlo, 0.5 * dlo, 0.0, 0.25, 0.5, 0.75)])]:
            print("    g = m %+.5f : X_g^*/n^3 = %-10s binding j = %s" % (delta, ("%.5f" % C) if np.isfinite(C) else "inf", jb))


if __name__ == "__main__":
    main()

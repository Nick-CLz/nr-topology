"""R4-explicit: is the sequence (d_k) of Theorem thm:convex EVER non-convex for small n?   (Remark rem:sharpconvex)

EXACT rational arithmetic (routine of R4-explicit_exact_convexity.py; no floating point in any verdict).
For n = 3..8, all second differences D_j (1 <= j <= n) are evaluated on a dense rational grid
    X = e^{2 y2}:  X = 1 exactly (y2 = 0, the unit circle) and 180 values with y2 geometric in [1e-4, y_max(n)],
                   y_max(n) = (1/2) log(2 n^3)  (above which Theorem thm:convex applies),
    w = e^D:       90 values with D geometric in [1e-6, 40].
Reported: the number of grid pairs with some D_j < 0, the first witness, and the smallest value of the scale-free
margin  D_j / (d_{j-1} + d_{j+1})  /  min(1, D^2) / min(1, y1^2)   (float, for information only).
Expected from the hand computation in the report: none for n = 3, 4 (proved); n = 8 is a positive control
(non-convex for small y2).

Run:  python3 R4-explicit_small_n.py
"""
import importlib.util
import os
import sys
import time
from fractions import Fraction
from math import exp, log

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
_spec = importlib.util.spec_from_file_location('r4_exact', os.path.join(HERE, 'R4-explicit_exact_convexity.py'))
ec = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(ec)


def rat(xf, den=10 ** 7):
    return Fraction(xf).limit_denominator(den)


if __name__ == '__main__':
    t0 = time.time()
    Dgrid = np.geomspace(1e-6, 40.0, 90)
    ws = []
    for D in Dgrid:
        if D < 1e-2:
            ws.append(1 + rat(D, 10 ** 9))          # w = 1 + D', D' rational close to D  (log w ~ D)
        else:
            ws.append(rat(exp(D), 10 ** 4))
    for n in range(3, 9):
        m = n - 1
        cp = ec.binom_products(m)
        ymax = 0.5 * log(2 * n ** 3)
        Xs = [Fraction(1)] + [rat(exp(2 * y)) for y in np.geomspace(1e-4, ymax, 180)]
        nbad = 0
        first = None
        worst = None
        npairs = 0
        for X in Xs:
            PX, QX = X.numerator, X.denominator
            I2 = [ec.scaled_eval_h(cp[k], PX, QX) for k in range(m + 1)]
            y2 = 0.5 * log(float(X))
            for w in ws:
                npairs += 1
                Dj, d, u = ec.second_differences(n, cp, I2, PX, QX, w)
                neg = [j + 1 for j, v in enumerate(Dj) if v < 0]
                Dv = log(float(w))
                if neg:
                    nbad += 1
                    if first is None:
                        first = (float(X), Dv, neg)
                for j in range(1, m):
                    r = float(Dj[j - 1] / (d[j - 1] + d[j + 1])) / min(1.0, Dv * Dv) / min(1.0, (y2 + Dv) ** 2)
                    if worst is None or r < worst[0]:
                        worst = (r, float(X), Dv, j)
        msg = f'n={n}: {npairs} pairs (X, D), X in [1, {float(Xs[-1]):.5g}]: pairs with some D_j < 0: {nbad}'
        if first:
            msg += f';  first witness X={first[0]:.6g}, D={first[1]:.3g}, j={first[2]}'
        msg += f';  min normalised margin = {worst[0]:.3g} at X={worst[1]:.5g}, D={worst[2]:.3g}, j={worst[3]}'
        print(msg + f'   [{time.time() - t0:.0f} s]')
    sys.exit(0)

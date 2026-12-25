"""R4-explicit: broad FLOAT sweep for Theorem thm:explicitH and Corollary cor:pairsfar (numerical evidence only).

Uses the trusted helper code/nrcore.py (float64, log-scale evaluation of h_k).
 S1  H = n^3/2 (the threshold of Theorem thm:explicitH) and H = 3 n^3, n = 3..40:
     4000 random pairs (r, s) per (n, H): log(r/sqrt(H+1)), log(s/sqrt(H+1)) uniform in [-6, 6]; one half of the
     pairs has nearly equal radii (|log r/s| log-uniform in [1e-4, 1]).  For each pair the normalised pair kernel
     V_H(r,s,theta)/cosh(m log r/s) is evaluated at theta = 2 pi p/(8n), p = 0..8n-1 (this includes all Fejer zeros),
     and the convexity of the sequence (d_k) at the mapped radii is tested.
     Expected: minimum > 0 and no failure of convexity (float tolerance 1e-11 relative).
 S2  cor:pairsfar at H = 0: both |log r|, |log s| >= (1/2) log(2 n^3), random signs of log r, log s.

Run:  python3 R4-explicit_float_sweep.py
"""
import os
import sys
import time

import numpy as np

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..'))
import nrcore as nc  # noqa: E402


def sweep(n, H, rng, npairs=4000, far_only=False):
    m = n - 1
    k = np.arange(m + 1)
    c = 1 - k / n
    if far_only:           # H = 0, both points far from the unit circle, on either side
        y0 = 0.5 * np.log(2.0 * n ** 3)
        a = y0 + rng.exponential(1.0, npairs) * rng.choice([1e-3, 0.1, 1.0, 5.0], npairs)
        b = y0 + rng.exponential(1.0, npairs) * rng.choice([1e-3, 0.1, 1.0, 5.0], npairs)
        lr = a * rng.choice([-1, 1], npairs)
        ls = b * rng.choice([-1, 1], npairs)
    else:
        base = 0.5 * np.log(H + 1.0)
        lr = base + rng.uniform(-6, 6, npairs)
        ls = base + rng.uniform(-6, 6, npairs)
        half = npairs // 2
        ls[:half] = lr[:half] + rng.choice([-1, 1], half) * 10 ** rng.uniform(-4, 0, half)
    keep = np.abs(lr - ls) > 1e-5
    lr, ls = lr[keep], ls[keep]
    Yr = nc.Ymap(H, np.exp(lr))
    Ys = nc.Ymap(H, np.exp(ls))
    psi_r = nc.log_h(n, Yr)
    psi_s = nc.log_h(n, Ys)
    vmin = np.inf
    nonconvex = 0
    emin = np.inf
    for i in range(len(lr)):
        V = nc.pair_V(n, psi_r[i], psi_s[i], lr[i] - ls[i])
        vmin = min(vmin, V.min())
        emin = min(emin, np.exp(2 * min(Yr[i], Ys[i])))
        # convexity of (d_k) at the mapped radii, normalised by cosh(m (Yr - Ys))
        Dm = m * abs(Yr[i] - Ys[i])
        if Dm > 1e-9:
            L = psi_r[i] - psi_s[i]
            a = np.zeros(m + 4)
            a[:m + 1] = c * np.exp(nc.logcosh(L) - nc.logcosh(Dm))
            a[0] = 1.0
            D2 = a[:-2] - 2 * a[1:-1] + a[2:]
            if (D2 < -1e-11 * a[1:-1].max()).any():
                nonconvex += 1
    return vmin, nonconvex, len(lr), emin


if __name__ == '__main__':
    t0 = time.time()
    rng = np.random.default_rng(2026)
    bad = 0
    print('S1: H >= n^3/2')
    for n in range(3, 41):
        for H in (n ** 3 / 2.0, 3.0 * n ** 3):
            vmin, nonconvex, npairs, emin = sweep(n, H, rng)
            ok = vmin > 0 and nonconvex == 0 and emin >= 2 * n ** 3 * (1 - 1e-12)
            bad += (not ok)
            if n <= 5 or n % 5 == 0 or not ok:
                print(f'  n={n:2d} H={H:10.1f}: pairs={npairs}, min V_H/cosh(m log r/s) = {vmin:.3e}, '
                      f'non-convex sequences: {nonconvex}, min e^(2Y)/(2n^3) = {emin / (2 * n ** 3):.4f}'
                      f'{"" if ok else "   <-- FAIL"}')
    print(f'  elapsed {time.time() - t0:.1f} s')
    print('S2: H = 0, both points at logarithmic distance >= (1/2) log(2n^3) from the unit circle')
    for n in range(3, 41):
        vmin, nonconvex, npairs, emin = sweep(n, 0.0, rng, far_only=True)
        ok = vmin > 0 and nonconvex == 0
        bad += (not ok)
        if n <= 5 or n % 5 == 0 or not ok:
            print(f'  n={n:2d}: pairs={npairs}, min V_0/cosh(m log r/s) = {vmin:.3e}, non-convex sequences: {nonconvex}'
                  f'{"" if ok else "   <-- FAIL"}')
    print(f'TOTAL failing (n, H) cases: {bad}   (elapsed {time.time() - t0:.1f} s)')
    sys.exit(1 if bad else 0)

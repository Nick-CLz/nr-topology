"""A06_scan_W.py -- float scan of W(y, th_l) = m^2 + 2 sum c_k b_k(y)^2 cos(k th_l) over a fine y grid, all l = 1..n-1.
Reports, for each n: min over (y,l) of W/m^2 and where; also min of W/sigma_l/n, and the minimum of A_l(y) (should be >= 0).
Usage: python3 A06_scan_W.py [n1 n2 ...]      (float64; b_k by the Moebius recurrence, DFT by numpy FFT)
"""
import sys, time
import os
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import A06_lib as L


def ygrid(n, ny=1200):
    # log-spaced from 1e-3 to ~ 3 log n + 6 (well beyond e^y ~ n^{3/2}), refined around y ~ O(1)
    ymax = 3 * np.log(n) + 6
    a = np.geomspace(1e-3, ymax, ny)
    b = np.linspace(0.02, min(ymax, 2 * np.log(n) + 3), ny)
    return np.unique(np.r_[a, b])


def scan(n, ny=1200, chunk=400):
    m = n - 1
    ys = ygrid(n, ny)
    l = np.arange(1, n)
    sig = 1.0 / np.sin(np.pi * l / n) ** 2
    best = (np.inf, None, None)
    bestrel = (np.inf, None, None)
    minA = (np.inf, None, None)
    wl1 = (np.inf, None)
    for i0 in range(0, len(ys), chunk):
        yy = ys[i0:i0 + chunk]
        W, A, b = L.W_table(n, yy)
        W = W[:, 1:]; A = A[:, 1:]
        j = np.unravel_index(np.argmin(W), W.shape)
        if W[j] < best[0]:
            best = (W[j], yy[j[0]], int(l[j[1]]))
        R = W / (sig[None, :] * n)
        j = np.unravel_index(np.argmin(R), R.shape)
        if R[j] < bestrel[0]:
            bestrel = (R[j], yy[j[0]], int(l[j[1]]))
        RA = A / sig[None, :]
        j = np.unravel_index(np.argmin(RA), RA.shape)
        if RA[j] < minA[0]:
            minA = (RA[j], yy[j[0]], int(l[j[1]]))
        j = np.argmin(W[:, 0])
        if W[j, 0] < wl1[0]:
            wl1 = (W[j, 0], yy[j])
    return best, bestrel, minA, wl1, len(ys)


if __name__ == '__main__':
    ns = [int(a) for a in sys.argv[1:]] or [3, 4, 5, 6, 7, 8, 10, 12, 15, 19, 25, 40, 60, 100, 150, 250, 400, 607, 1000, 1500, 2000, 3000]
    print("n | min_(y,l) W/m^2  at (y, l) | min_(y,l) W/(n sigma_l) at (y, l) | min_(y,l) A_l/sigma_l at (y,l) | min_y W(y,th_1)/m^2 at y | #y")
    for n in ns:
        t0 = time.time()
        m = n - 1
        best, bestrel, minA, wl1, ny = scan(n, ny=1200 if n <= 1000 else 700)
        print(f"{n:5d} | {best[0]/m**2: .6f} at (y={best[1]:.4f}, l={best[2]}) | {bestrel[0]: .6f} at (y={bestrel[1]:.4f}, l={bestrel[2]})"
              f" | {minA[0]: .3e} at (y={minA[1]:.4f}, l={minA[2]}) | {wl1[0]/m**2: .5f} at y={wl1[1]:.4f} | {ny}  [{time.time()-t0:.1f}s]", flush=True)

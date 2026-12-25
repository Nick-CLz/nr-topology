"""R6-intro-evidence: reproduction diagnostics for the subsection "Experiments" of paper/main.tex (Section 10).

The author's scripts code/scout_regimes.py and code/scout_global.py are run separately (see the referee report);
here we re-create their grids with the SAME formulas and print what the paper's text describes:
 (1) grid sizes and pair counts of the two scans (paper: "2280 pairs", "57-point geometric grid", "410 pairs",
     "40-point geometric grid");
 (2) convexity-threshold experiment (same grid, same tolerance as scout_regimes.convex_threshold), but printing
     whether ANY non-convex pair exists, the largest failing y2 and the first passing grid value (the paper's
     y_n^* is the latter), and the bracket this gives for e^{y*}/n^{3/2} and e^{2y*}/n^3.
Float64 only (same arithmetic as the author's scripts; uses the trusted helper code/nrcore.py).
Run: python3 R6-intro-evidence_reproduce.py
"""
import os, sys
import numpy as np

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..'))
import nrcore as nc


def grids():
    base_g = np.r_[0.0, np.geomspace(1e-3, 12.0, 56)]
    offs_g = np.array([0.003, 0.01, 0.03, 0.1, 0.3, 1.0, 2.0, 4.0, 8.0, 16.0, 32.0, 64.0])
    n_pairs_g = len(base_g) * len(offs_g) + len(base_g) * (len(base_g) - 1) // 2
    print(f"   scout_global: base grid = {{0}} + {len(base_g) - 1}-point geometric grid in [{base_g[1]:g}, {base_g[-1]:g}]"
          f" = {len(base_g)} values of y2; {len(offs_g)} separations; pairs = {len(base_g)}*{len(offs_g)} + C({len(base_g)},2) = {n_pairs_g}")
    alt = 58 * 12 + 58 * 57 // 2
    print(f"   (the paper's wording '{{0}} + 57-point geometric grid' would give 58 values and {alt} pairs, not 2280)")
    for n in (19, 607):
        m = n - 1
        ys = np.unique(np.r_[base_g, (base_g[:, None] + offs_g[None, :] / m).ravel()])
        print(f"   scout_global n={n}: number of distinct radii = {len(ys)}, largest radius y = {ys.max():.6f}")
    base_o = np.r_[0.0, np.geomspace(1e-2, 10.0, 40)]
    offs_o = np.array([0.01, 0.03, 0.1, 0.3, 1.0, 2.0, 4.0, 8.0, 16.0, 32.0])
    print(f"   scout_regimes (Omega): base grid = {{0}} + {len(base_o) - 1}-point geometric grid in [{base_o[1]:g}, {base_o[-1]:g}];"
          f" {len(offs_o)} separations; pairs = {len(base_o) * len(offs_o)}")


def convex_threshold_diag(n):
    m = n - 1
    ygrid = np.geomspace(0.05, 30.0, 140)
    offs = np.array([0.1, 0.3, 1.0, 3.0, 10.0, 30.0]) / m
    ys = np.unique(np.r_[ygrid, (ygrid[:, None] + offs[None, :]).ravel()])
    psi = nc.log_h(n, ys); idx = {float(y): i for i, y in enumerate(ys)}
    k = np.arange(m + 1); c = 1 - k / n
    fails = []
    worst = (0.0, None)
    for yb in ygrid:
        ok = True
        for o in offs:
            i1, i2 = idx[float(yb + o)], idx[float(yb)]
            D = m * (ys[i1] - ys[i2]); L = psi[i1] - psi[i2]
            a = np.zeros(m + 4); a[:m + 1] = c * np.exp(nc.logcosh(L) - nc.logcosh(D)); a[0] = 1.0
            D2 = a[:-2] - 2 * a[1:-1] + a[2:]
            if (D2 < -1e-11 * a[1:-1].max()).any():
                ok = False
            rel = D2.min() / (1 - np.exp(-nc.logcosh(D)))      # min_j D_j / (cosh mD - 1)
            if rel < worst[0]:
                worst = (rel, (float(yb), float(o * m), int(np.argmin(D2)) + 1))
        fails.append(not ok)
    fails = np.array(fails)
    if not fails.any():
        print(f"   n={n:5d}: NO non-convex pair on the whole grid (y2 in [0.05,30]); the script nevertheless prints"
              f" y* = {ygrid[0]:.3f} (grid minimum), e^y*/n^1.5 = {np.exp(ygrid[0]) / n**1.5:.3g}  <-- artefact")
        return
    i_last = int(np.where(fails)[0].max())
    lo, hi = ygrid[i_last], ygrid[i_last + 1]
    holes = int((~fails[:i_last]).sum())
    print(f"   n={n:5d}: last failing y2 = {lo:.3f}, first passing (paper's y*) = {hi:.3f};  e^y/n^1.5 in [{np.exp(lo) / n**1.5:.3g}, {np.exp(hi) / n**1.5:.3g}];"
          f"  e^2y/n^3 in [{np.exp(2 * lo) / n**3:.3g}, {np.exp(2 * hi) / n**3:.3g}];  grid values below y* that pass: {holes};"
          f"  most negative D_j/(cosh mD-1) = {worst[0]:.3g} at (y2,mD,j)={worst[1]}")


if __name__ == '__main__':
    print("(1) grids")
    grids()
    print("(2) convexity threshold with the author's grid and tolerance")
    for n in (3, 4, 5, 6, 7, 8, 19, 50, 100, 300, 607, 1200):
        convex_threshold_diag(n)

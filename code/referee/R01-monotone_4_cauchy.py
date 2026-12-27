"""R01-monotone_4_cauchy.py -- NUMERICAL cross-check of the jets of script 3 by a different method.

The Taylor coefficients t_j = (1/j!) d^j b/d nu^j (y;nu0) are recomputed by Cauchy's formula on the
circle |nu - nu0| = nu0/2 (trapezoidal rule, N = 160 nodes), where b at complex nu is evaluated
with mpmath's hyp2f1 (library evaluation, independent of the summation code in R01-monotone_lib.py):

    b = (p-kappa) - 2 w (ab/c) 2F1(a+1,b+1;c+1;w) / 2F1(a,b;c;w),  a=-p, b=kappa-p, c=kappa+1.

This uses that nu -> b(y;nu) is analytic in the disc |nu-nu0| < nu0 (it is analytic in the plane cut
along (-infinity,0]); the aliasing error of the rule is of relative size 2^-160 ~ 7e-49 times
2^j.  Agreement to >= 25 digits is required, and the signs are tested once more.
"""
import importlib.util
import os
import time
import mpmath as mp

HERE = os.path.dirname(os.path.abspath(__file__))
spec = importlib.util.spec_from_file_location("r01lib", os.path.join(HERE, "R01-monotone_lib.py"))
lib = importlib.util.module_from_spec(spec)
spec.loader.exec_module(lib)

J = 12
N = 160
t0 = time.time()


def b_lib(p, y, nu):
    """b(y;nu) for complex nu via mpmath.hyp2f1."""
    kap = mp.sqrt(nu)                       # principal branch, Re > 0
    w = mp.exp(-2 * y)
    a, b, c = -p, kap - p, kap + 1
    F = mp.hyp2f1(a, b, c, w)
    Fw = a * b / c * mp.hyp2f1(a + 1, b + 1, c + 1, w)
    return (p - kap) - 2 * w * Fw / F


points = [(1.5, 0.3, 1.0), (2.5, 1.0, 6.25), (3.0, 0.5, 2.0), (3.14159, 2.0, 0.3), (4.75, 0.25, 30.0),
          (7.5, 0.8, 10.0), (10.0, 0.15, 4.0), (13.3, 3.0, 100.0), (1.0, 5.0, 0.2), (6.2, 0.1, 50.0)]
# 40 further pseudo-random points (fixed seed): p in [1,15], y in [0.03,8], nu0 in [0.05,200]
import random
rnd = random.Random(20261227)
for _ in range(40):
    points.append((round(1 + 14 * rnd.random() ** 1.5, 3), round(0.03 * (8 / 0.03) ** rnd.random(), 4),
                   round(0.05 * (200 / 0.05) ** rnd.random(), 4)))
worst = mp.mpf(0)
n_bad = 0
for (p, y, nu0) in points:
    ref, _ = lib.b_taylor_fixed(p, y, nu0, J, 90)
    mp.mp.dps = 70
    pm, ym, n0 = mp.mpf(p), mp.mpf(y), mp.mpf(nu0)
    r = n0 / 2
    vals = []
    for k in range(N):
        z = mp.expjpi(mp.mpf(2 * k) / N)
        vals.append(b_lib(pm, ym, n0 + r * z))
    rels = []
    for j in range(0, J + 1):
        s = mp.mpc(0)
        for k in range(N):
            s += vals[k] * mp.expjpi(-mp.mpf(2 * k * j) / N)
        tj = (s / N) / r ** j
        rel = abs(tj - ref[j]) / abs(ref[j]) if ref[j] != 0 else abs(tj)
        rels.append(rel)
        if j >= 1 and not ((-1) ** j * tj.real > 0 and abs(tj.imag) < abs(tj.real) * mp.mpf(10) ** -25):
            n_bad += 1
    worst = max(worst, max(rels))
    print("p=%-8s y=%-5s nu0=%-6s  max rel. deviation jets vs Cauchy (j=0..%d): %s" % (p, y, nu0, J, mp.nstr(max(rels), 3)))
print("sign violations:", n_bad)
print("time %.1fs" % (time.time() - t0))
print("RESULT:", "PASS" if (n_bad == 0 and worst < mp.mpf(10) ** -25) else "FAIL")

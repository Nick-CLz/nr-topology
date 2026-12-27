"""R01-monotone_3_signs_real_p.py -- NUMERICAL (high precision), real p >= 1, integer and non-integer.

Signs of the nu-derivatives of b(y;nu) = d/dy log u(y;sqrt(nu)) (Proposition prop:monotone):

    (i)   (-1)^j d^j b / d nu^j > 0,  1 <= j <= J  (J = 14; J = 30 in part e),
    (ii)  b > 0 for nu < p^2,  b = 0 for nu = p^2  (and b < 0 for nu > p^2).

Method: own summation of the Gauss series of (eq:u) with truncated power series in
delta = kappa - kappa0 (fixed-point integers), then composition with kappa = sqrt(nu0 + eps);
see R01-monotone_lib.py.  Every point is computed twice, with digits1 and digits1+30 digits; the
largest relative difference of the two results over all Taylor coefficients t_1..t_J is reported
(for nu0 = p^2 the value t_0 = 0 is compared absolutely).

usage:  python3 R01-monotone_3_signs_real_p.py [a|b|c|d|e|f]
   a (default): y in {0.2,...,40},     17 values of p (1 ... 80.5), 14 values of nu0
   b:           y in {0.02, 0.05},     10 values of p,               6 values of nu0
   c:           y in {0.001, 0.005},   selected (p, nu0)
   d:           1200 pseudo-random points, p in [1,40], y in [0.02,30], nu0 in [1e-3,1e4] (fixed seed)
   e:           orders up to J = 30 on 54 points
   f:           (outside the paper's range, for information) 0 < p < 1: 125 points
Each part runs in less than a minute.
"""
import importlib.util
import os
import random
import sys
import time
import mpmath as mp

HERE = os.path.dirname(os.path.abspath(__file__))
spec = importlib.util.spec_from_file_location("r01lib", os.path.join(HERE, "R01-monotone_lib.py"))
lib = importlib.util.module_from_spec(spec)
spec.loader.exec_module(lib)

J = 14
part = sys.argv[1] if len(sys.argv) > 1 else "a"
t0 = time.time()
PI = 3.14159265358979


def nu_list_full(p):
    return [0.001, 0.09, 1.0, 2.25, 4.0, 7.3, 16.0, 50.0, p * p / 2, (p - 0.5) ** 2, p * p, (p + 1) ** 2,
            4 * p * p, 2500.0]


def nu_list_small(p):
    return [0.04, 1.0, 5.3, p * p / 3, p * p, 4 * p * p + 1]


points = []
extra_digits = 0
if part == "a":
    for p in [1, 1.1, 1.5, 2, 2.5, 3, PI, 4, 4.75, 6, 7.5, 10, 13.3, 20, 31.4, 50, 80.5]:
        for y in [0.2, 0.7, 1.5, 3, 6, 12, 25, 40]:
            for nu0 in nu_list_full(p):
                points.append((p, y, nu0))
elif part == "b":
    for p in [1, 1.3, 1.5, 2, 2.5, 3.7, 5, 8.25, 12, 20.5]:
        for y in [0.02, 0.05]:
            for nu0 in nu_list_small(p):
                points.append((p, y, nu0))
elif part == "c":
    for (p, nu0) in [(1.5, 0.04), (2, 3.0), (2.3, 5.29), (3.5, 1.0), (4.5, 30.0), (7.7, 9.0), (12.5, 156.25), (20, 2.0)]:
        points.append((p, 0.005, nu0))
    for (p, nu0) in [(1.5, 0.5), (4.25, 2.0), (9.5, 90.25)]:
        points.append((p, 0.001, nu0))
elif part == "d":
    rnd = random.Random(1227)
    for _ in range(1200):
        p = round(1 + 39 * rnd.random() ** 2, 4)
        y = round(0.02 * (30 / 0.02) ** rnd.random(), 5)
        nu0 = round(1e-3 * (1e4 / 1e-3) ** rnd.random(), 6)
        points.append((p, y, nu0))
elif part == "e":
    J = 30
    extra_digits = 20
    for p in [1, 1.5, 2.5, 4, 7.3, 12]:
        for y in [0.1, 1.0, 6.0]:
            for nu0 in [0.3, 4.0, p * p]:
                points.append((p, y, nu0))
elif part == "f":
    for p in [0.05, 0.3, 0.5, 0.75, 0.99]:
        for y in [0.05, 0.3, 1.0, 4.0, 15.0]:
            for nu0 in [0.01, 0.2, p * p, 1.0, 9.0]:
                points.append((p, y, nu0))
else:
    raise SystemExit("unknown part")

n_bad = 0
max_rel = mp.mpf(0)
min_abs = None
bad = []
nterms_total = 0
worst_pt = None
for (p, y, nu0) in points:
    # working digits: 60, plus the digits lost by cancellation:
    #   small y:   the derivatives are of size y^(2j-1) (or y^(2p)), the terms of the series are O(1);
    #   small nu0: the composition with sqrt(nu0+eps) has coefficients of size nu0^(-j);
    #   large p:   terms of the Gauss series up to about 2^p.
    d1 = 60 + extra_digits
    if y < 1:
        d1 += int((2 * J - 1) * mp.log10(1 / mp.mpf(y))) + 1
    if nu0 < 1:
        d1 += int(J * mp.log10(1 / mp.mpf(nu0))) + 1
    if p > 20:
        d1 += int(0.35 * p)
    # exact binary representation of the inputs is used in both runs (floats are dyadic rationals)
    ta, n1 = lib.b_taylor_fixed(p, y, nu0, J, d1)
    tb, n2 = lib.b_taylor_fixed(p, y, nu0, J, d1 + 30)
    nterms_total += n1 + n2
    mp.mp.prec = 200
    for j in range(1, J + 1):
        rel = abs(ta[j] - tb[j]) / abs(tb[j])
        if rel > max_rel:
            max_rel = rel
            worst_pt = (p, y, nu0, j, d1)
        if min_abs is None or abs(tb[j]) < min_abs:
            min_abs = abs(tb[j])
    ok1 = all(((-1) ** j * tb[j] > 0) and ((-1) ** j * ta[j] > 0) for j in range(1, J + 1))
    nu_exact = mp.mpf(nu0)
    p2 = mp.mpf(p) ** 2
    tol0 = mp.mpf(10) ** (-(d1 - 10))
    if nu_exact < p2 and abs(nu_exact - p2) > mp.mpf(10) ** -12 * p2:
        ok2 = tb[0] > 0
    elif nu_exact > p2 and abs(nu_exact - p2) > mp.mpf(10) ** -12 * p2:
        ok2 = tb[0] < 0
    else:
        # nu0 = p^2 up to rounding of the float product: |b| must be of the size of that rounding
        ok2 = abs(tb[0]) <= abs(tb[1]) * abs(nu_exact - p2) * 2 + tol0
    if not (ok1 and ok2):
        n_bad += 1
        if len(bad) < 8:
            bad.append((p, y, nu0, ok1, ok2, [mp.nstr(x, 3) for x in tb]))

print("part %s: %d points (p, y, nu0), orders 1..%d, total series terms %d" % (part, len(points), J, nterms_total))
print("violations of (i) or (ii): %d" % n_bad)
for ex in bad:
    print("   BAD", ex)
print("largest relative difference between the two precisions (all t_1..t_J): %s" % mp.nstr(max_rel, 3))
print("   attained at (p, y, nu0, j, digits1) = %s" % (worst_pt,))
print("smallest |t_j| encountered: %s" % mp.nstr(min_abs, 3))
print("time %.1fs" % (time.time() - t0))
print("RESULT:", "PASS" if (n_bad == 0 and max_rel < mp.mpf(10) ** -25) else "FAIL")

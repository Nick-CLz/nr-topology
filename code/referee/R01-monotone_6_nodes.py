"""R01-monotone_6_nodes.py -- what Sections 4 and 7 take from Section 6, tested at the nodes nu = k^2.

Part 1 (EXACT, p = m = n-1, e^{y_1}, e^{y_2} rational, y_2 = 0 included):
   h_k rational, phi(k^2) = cosh L_k - 1 rational; Newton coefficients a_j = (-1)^j phi[nu_0..nu_j]
   at the nodes nu_i = (m-i)^2:  a_0 = 0, a_j > 0 (1 <= j <= m); and Newton's formula at the nodes
   phi(k^2) = sum_j j!^2 a_j binom(m-k,j) binom(m+k,j), which is (eq:decomp) coefficient by coefficient.

Part 2 (NUMERICAL, 320 digits; real p >= m, integer and non-integer; y_2 = 0 included):
   L_k = log(h_k(y_1)/h_k(y_2)), y_1 > y_2 >= 0:
     L_k >= 0, decreasing in k;  (-1)^j L[nu_0,...,nu_j] > 0 (1 <= j <= m)   [Prop. prop:monotone]
     a_j = (-1)^j phi[nu_0..nu_j] >= 0, phi = cosh L - 1                       [(eq:cm) via Faa di Bruno]
     min over a theta-grid of sum_{|k|<=m} c_k (cosh L_k - 1) e^{ik theta} >= 0  [(eq:toshow)]
   h_k(y) is summed from (eq:hkseries) (own fixed-point code); h_k(0) from the Gamma formula.
"""
import importlib.util
import os
import time
from fractions import Fraction as Fr
from math import comb, factorial
import mpmath as mp

HERE = os.path.dirname(os.path.abspath(__file__))
spec = importlib.util.spec_from_file_location("r01lib", os.path.join(HERE, "R01-monotone_lib.py"))
lib = importlib.util.module_from_spec(spec)
spec.loader.exec_module(lib)

t0 = time.time()
ok_all = True

# ----------------------------------------------------------------- part 1 (exact)
n_cases = 0
bad1 = 0
min_ratio = None
for n in [2, 3, 4, 5, 6, 8, 12, 20, 30, 45]:
    m = n - 1
    for (x1, x2) in [(Fr(2), Fr(1)), (Fr(3, 2), Fr(1)), (Fr(11, 10), Fr(1)), (Fr(5), Fr(2)), (Fr(101, 100), Fr(1)),
                     (Fr(10), Fr(9)), (Fr(7), Fr(3, 2)), (Fr(1000), Fr(1)), (Fr(1001, 1000), Fr(1))]:
        def h(k, x):
            return sum(comb(m, l) * comb(m, l + k) * x ** (m - k - 2 * l) for l in range(0, m - k + 1))
        phi = []
        for k in range(m + 1):
            q = h(k, x1) / h(k, x2)
            phi.append((q + 1 / q) / 2 - 1)
        xs = [Fr((m - i) ** 2) for i in range(m + 1)]
        fs = [phi[m - i] for i in range(m + 1)]
        dd = lib.divided_differences(xs, fs)
        a = [(-1) ** j * dd[j] for j in range(m + 1)]
        ok = a[0] == 0 and all(a[j] > 0 for j in range(1, m + 1))
        # Newton's formula at the nodes = (eq:decomp) coefficient by coefficient
        for k in range(m + 1):
            ok = ok and phi[k] == sum(factorial(j) ** 2 * a[j] * comb(m - k, j) * comb(m + k, j) for j in range(m + 1))
        n_cases += 1
        if not ok:
            bad1 += 1
print("part 1 (exact): %d cases (n in 2..45, 9 pairs e^{y1}, e^{y2}; y2=0 in 6 of them): violations %d" % (n_cases, bad1))
ok_all = ok_all and bad1 == 0

# ----------------------------------------------------------------- part 2 (320 digits)
DIG = 320
BITS = int(DIG * 3.3219281) + 96


def h_fixed(p, k, y):
    """h_k(y), y > 0, from (eq:hkseries), by the fixed-point summation of the lib (order-0 jets)."""
    mp.mp.prec = BITS + 40
    pm, ym = mp.mpf(p), mp.mpf(y)
    w = mp.exp(-2 * ym)
    F, E, _ = lib.FE_fixed(pm, mp.mpf(k), w, 0, BITS)
    Fv = mp.ldexp(mp.mpf(F[0]), -BITS)
    pref = mp.mpf(1)
    for i in range(k):
        pref = pref * (pm - i) / (i + 1)
    return pref * mp.exp((pm - k) * ym) * Fv


def h_any(p, k, y):
    mp.mp.prec = BITS + 40
    if y == 0:
        pm = mp.mpf(p)
        return mp.gamma(2 * pm + 1) * mp.rgamma(pm + k + 1) * mp.rgamma(pm - k + 1)
    return h_fixed(p, k, y)


cases = []
for (n, p) in [(2, 1), (2, 1.5), (3, 2), (3, 2.5), (4, 3.01), (5, 4.3), (8, 7), (8, 9.6), (13, 12), (13, 12.01), (20, 19.5),
               (31, 30), (31, 47.2), (41, 40), (41, 40.5)]:
    ylist = [(0.3, 0), (1.0, 0), (0.4, 0.1), (2.0, 0.5), (6.0, 1.0), (3.0, 2.9), (15.0, 0.1)]
    if n <= 13:
        ylist += [(0.05, 0.02), (0.02, 0)]
    for (y1, y2) in ylist:
        cases.append((n, p, y1, y2))

bad2 = 0
min_rel = None
min_kernel = None
examples = []
for (n, p, y1, y2) in cases:
    m = n - 1
    mp.mp.prec = BITS + 40
    L = []
    for k in range(m + 1):
        L.append(mp.log(h_any(p, k, y1) / h_any(p, k, y2)))
    xs = [mp.mpf((m - i) ** 2) for i in range(m + 1)]
    ddL = lib.divided_differences(xs, [L[m - i] for i in range(m + 1)])
    phi = [mp.cosh(x) - 1 for x in L]
    ddP = lib.divided_differences(xs, [phi[m - i] for i in range(m + 1)])
    a = [(-1) ** j * ddP[j] for j in range(m + 1)]
    # bounds for the rounding errors of the two tables: all node gaps are >= 1, so an error eps of the
    # entries grows at most by the factor 2^j in the j-th column; we allow 4^m.
    errL = mp.mpf(4) ** m * mp.mpf(10) ** (-DIG) * (1 + abs(L[0]))
    errP = mp.mpf(4) ** m * mp.mpf(10) ** (-DIG) * mp.cosh(L[0])
    is_int_p_eq_m = (float(p) == float(m))
    ok = True
    # (ii): L_k > 0 (k < p), L_m = 0 if p = m; decreasing
    for k in range(m + 1):
        if is_int_p_eq_m and k == m:
            ok = ok and abs(L[k]) < errL
        else:
            ok = ok and L[k] > 0
        if k >= 1:
            ok = ok and L[k] < L[k - 1]
    # (i) through divided differences
    for j in range(1, m + 1):
        v = (-1) ** j * ddL[j]
        ok = ok and v > 10 ** 6 * errL
        r = v / errL
        if min_rel is None or r < min_rel:
            min_rel = r
    # a_j >= 0
    for j in range(0, m + 1):
        if j == 0:
            ok = ok and (a[0] > -errP)
        else:
            ok = ok and a[j] > 10 ** 6 * errP
            r = a[j] / errP
            if r < min_rel:
                min_rel = r
    # kernel (eq:toshow) on a theta grid, and (eq:decomp) at three angles
    mp.mp.dps = 30
    c = [mp.mpf(n - k) / n for k in range(m + 1)]
    phis = [mp.mpf(x) for x in phi]

    def lhs(th):
        return phis[0] + 2 * sum(c[k] * phis[k] * mp.cos(k * th) for k in range(1, m + 1))
    NG = 40 * n
    mn = min(lhs(mp.pi * i / NG) for i in range(NG + 1))
    scale = lhs(0)
    ok = ok and mn > -mp.mpf(10) ** -20 * scale
    if min_kernel is None or mn / scale < min_kernel:
        min_kernel = mn / scale
    for th in [mp.mpf(1) / 3, mp.mpf(2), mp.mpf(3)]:
        rhs = mp.mpf(0)
        for j in range(m + 1):
            Qj = sum((n - abs(k)) * comb(m - abs(k), j) * comb(m + abs(k), j) * mp.cos(k * th) for k in range(-(m - j), m - j + 1))
            rhs += mp.factorial(j) ** 2 * mp.mpf(a[j]) * Qj
        rhs /= n
        ok = ok and abs(rhs - lhs(th)) < mp.mpf(10) ** -22 * scale
    if not ok:
        bad2 += 1
        if len(examples) < 6:
            examples.append((n, p, y1, y2))
print("part 2 (%d digits): %d cases (n, p, y1, y2), n up to 41, p >= n-1 integer and non-integer, y2 = 0 included: violations %d"
      % (DIG, len(cases), bad2))
for ex in examples:
    print("   BAD", ex)
print("   smallest |divided difference| / (bound for the rounding error): %s" % mp.nstr(min_rel, 3))
print("   smallest value of min_theta[(eq:toshow)] / value at theta=0: %s" % mp.nstr(min_kernel, 5))
ok_all = ok_all and bad2 == 0

# ----------------------------------------------------------------- part 3 (information: the hypothesis p >= n-1)
# For m-1 < p < m all h_k (k <= m) are still positive, but L_m < 0, and (eq:toshow) can fail.
# h_k is computed here by quadrature of (eq:hk) (independent of the series), 30 digits.
mp.mp.dps = 30


def h_quad(p, k, y):
    f = lambda s: (2 * mp.cosh(y) - 2 * mp.cos(s)) ** p * mp.cos(k * s)
    return (-1) ** k * mp.quad(f, mp.linspace(0, mp.pi, 9)) / mp.pi


print("part 3 (information, 30 digits, h_k by quadrature of (eq:hk)): min over theta of (eq:toshow) / value at theta=0")
found_negative = False
for (n, p, y1, y2) in [(3, 2.0, 0.2, 0.0), (3, 1.9, 0.2, 0.0), (3, 1.1, 0.2, 0.0), (4, 3.0, 0.2, 0.0), (4, 2.5, 0.2, 0.0), (4, 2.05, 0.2, 0.0)]:
    m = n - 1
    pm, a1, a2 = mp.mpf(p), mp.mpf(y1), mp.mpf(y2)
    hv1 = [h_quad(pm, k, a1) for k in range(m + 1)]
    hv2 = [h_quad(pm, k, a2) for k in range(m + 1)]
    assert all(x > 0 for x in hv1 + hv2)
    # the quadrature against the series / Gamma formula
    for k in range(m + 1):
        assert abs(hv1[k] / lib.h_series(pm, k, a1) - 1) < mp.mpf(10) ** -15
        assert abs(hv2[k] / lib.h_series(pm, k, a2) - 1) < mp.mpf(10) ** -15
    L = [mp.log(hv1[k] / hv2[k]) for k in range(m + 1)]
    phi = [mp.cosh(x) - 1 for x in L]
    c = [mp.mpf(n - k) / n for k in range(m + 1)]
    f = lambda th: phi[0] + 2 * sum(c[k] * phi[k] * mp.cos(k * th) for k in range(1, m + 1))
    NG = 720
    vals = [(f(mp.pi * i / NG), i) for i in range(NG + 1)]
    mn, imin = min(vals)
    ratio = mn / f(0)
    print("   n=%d p=%-5s y1=%s y2=%s:  L_k = %s   min/value(0) = %s at theta = %s*pi"
          % (n, p, y1, y2, [mp.nstr(x, 4) for x in L], mp.nstr(ratio, 5), mp.nstr(mp.mpf(imin) / NG, 4)))
    if p >= m:
        ok_all = ok_all and ratio > 0
    elif ratio < 0:
        found_negative = True
print("   (eq:toshow) fails for some p < n-1 (so the hypothesis p >= n-1 of Theorem thm:kernel cannot simply be dropped):", found_negative)
print("time %.1fs" % (time.time() - t0))
print("RESULT:", "PASS" if ok_all else "FAIL")

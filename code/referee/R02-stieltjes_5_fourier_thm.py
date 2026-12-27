"""R02-stieltjes, script 5: Theorem thm:fourier and the claim for p > n-1.  NUMERICAL.

 A. h_k(0) = Gamma(2p+1)/(Gamma(p+k+1) Gamma(p-k+1)) for real p and all integers k >= 0 (also k > p),
    and the series eq:hkseries against the integral eq:hk for y > 0   (mpmath, 25 digits).
 B. Random admissible radii, H in (-1,0) and H >= 0, real p >= n-1 (mpmath, 20 digits):
      f_k > 0 (0 <= k <= m);  Lemma lem:f0 (also across the gap of the admissible set);
      eq:core  sum_k c_k cosh(L_k) e^{ik theta} >= F_n(theta);   V(r,s,theta) > 0.
 C. p > n-1: the n-th Fourier coefficient of theta -> sum_j (H+|e^{i theta}-x_j|^2)^p for a regular
    n-gon equals (-1)^n n r^p h_n(Y(r)) e^{i n theta_1} and is not zero (also for H = 0, r = 1).
 D. Search (scipy least_squares, double precision) for zeros of the Fourier system of orders 1..n-1
    with -1 < H < 0 and admissible radii, for n = 3, 4 and real p >= n-1: every zero found is a regular n-gon.
"""
import os, sys, importlib.util, time, math, random
for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "VECLIB_MAXIMUM_THREADS"):
    os.environ.setdefault(_v, "1")
import numpy as np
from mpmath import mp, mpf, mpc, exp, sinh, cosh, sqrt, pi, quad, cos, sin, log, gamma, rgamma, rf, factorial, acosh

here = os.path.dirname(os.path.abspath(__file__))
spec = importlib.util.spec_from_file_location("r02lib", os.path.join(here, "R02-stieltjes_lib.py"))
L = importlib.util.module_from_spec(spec); spec.loader.exec_module(L)
t0 = time.time()

def h0(p, k):
    return gamma(2 * p + 1) * rgamma(p + k + 1) * rgamma(p - k + 1)

def h_series(p, k, y):
    """eq:hkseries (y > 0), eq. for y = 0 by the Gamma formula."""
    if y == 0:
        return h0(p, k)
    F = L.series_F(p, mpf(k), exp(-2 * y), nder=0)[0]
    return (-1) ** k * rf(-p, k) / factorial(k) * exp((p - k) * y) * F

# ------------------------------------------------------------------ A
mp.dps = 25
worst0 = 0; worst1 = 0
for p in [mpf('0.5'), mpf(1), mpf('1.5'), mpf('2.5'), mpf('3.2'), mpf(4)]:
    for k in range(0, 7):
        # errors are measured relative to the coefficient of order 0 (for integer p and k > p both sides vanish)
        val = (-1) ** k * quad(lambda t: (2 - 2 * cos(t)) ** p * cos(k * t), [0, pi / 2, pi, 3 * pi / 2, 2 * pi]) / (2 * pi)
        ref = h0(p, k)
        worst0 = max(worst0, abs(val - ref) / h0(p, 0))
        for y in [mpf('0.3'), mpf('1.1')]:
            val = (-1) ** k * quad(lambda t: (2 * cosh(y) - 2 * cos(t)) ** p * cos(k * t), [0, pi / 2, pi, 3 * pi / 2, 2 * pi]) / (2 * pi)
            ref = h_series(p, k, y)
            worst1 = max(worst1, abs(val - ref) / h_series(p, 0, y))
print("A. h_k(0) Gamma-formula vs integral: max error %s;  series eq:hkseries vs integral eq:hk (y = 0.3, 1.1): max error %s  (p in {0.5,1,1.5,2.5,3.2,4}, k = 0..6; errors relative to h_0)"
      % (mp.nstr(worst0, 3), mp.nstr(worst1, 3)))
print("   sign example: p = 2.5: h_3(0) = %s > 0,  h_4(0) = %s < 0 (k > p+1: the Gamma formula changes sign)" % (mp.nstr(h0(mpf('2.5'), 3), 8), mp.nstr(h0(mpf('2.5'), 4), 8)))

# ------------------------------------------------------------------ B
mp.dps = 20
random.seed(7)
def Y_of(H, r):
    c = (H + 1 + r * r) / (2 * r)
    if abs(c - 1) < mpf('1e-18'):
        return mpf(0)
    return acosh(c)

def random_admissible(H):
    """a random positive admissible radius; boundary points 1 -+ h with probability 1/5 (if H<0)."""
    H = mpf(H)
    if H < 0:
        hh = sqrt(-H)
        u = random.random()
        if u < 0.1:
            return 1 - hh, mpf(0)
        if u < 0.2:
            return 1 + hh, mpf(0)
    while True:
        r = mpf(math.exp(random.uniform(-2.5, 2.5)))
        if H + (1 - r) ** 2 < 0:
            continue
        Y = Y_of(H, r)
        if Y >= mpf('0.03'):
            return r, Y

thetas = [mpf(j) * pi / 60 for j in range(0, 61)]
nfail = 0; ntests = 0
min_core = None; min_V = None; min_gap = None; min_core_ne = None
for n in (2, 3, 4, 5, 7):
    m = n - 1
    Fn = [sum((1 - mpf(abs(k)) / n) * cos(k * th) for k in range(-m, m + 1)) for th in thetas]
    for p in (mpf(m), mpf(m) + mpf('0.4'), mpf(m) + mpf('3.3')):
        for H in (mpf('-0.95'), mpf('-0.5'), mpf('-0.05'), mpf(0), mpf(2)):
            for _ in range(12):
                r, Yr = random_admissible(H); s, Ys = random_admissible(H)
                if r == s:
                    continue
                if r < s:
                    r, s, Yr, Ys = s, r, Ys, Yr
                hr = [h_series(p, k, Yr) for k in range(0, m + 1)]
                hs = [h_series(p, k, Ys) for k in range(0, m + 1)]
                ntests += 1
                ok = all(v > 0 for v in hr + hs)
                f0r = r ** p * hr[0]; f0s = s ** p * hs[0]
                ok = ok and (f0r > f0s) and (r ** (-2 * p) * f0r < s ** (-2 * p) * f0s)
                Lk = [log(hr[k] / hs[k]) for k in range(0, m + 1)]
                gap = cosh(p * log(r / s)) - cosh(Lk[0])
                ok = ok and gap > 0
                for th, F in zip(thetas, Fn):
                    core = sum((1 - mpf(abs(k)) / n) * cosh(Lk[abs(k)]) * cos(k * th) for k in range(-m, m + 1)) - F
                    V = cosh(p * log(r / s)) + 2 * sum((1 - mpf(k) / n) * cosh(Lk[k]) * cos(k * th) for k in range(1, m + 1))
                    ok = ok and core > -mpf('1e-15') and V > 0
                    min_core = core if min_core is None else min(min_core, core)
                    if Yr != Ys:
                        min_core_ne = core if min_core_ne is None else min(min_core_ne, core)
                    min_V = V if min_V is None else min(min_V, V)
                min_gap = gap if min_gap is None else min(min_gap, gap)
                if not ok:
                    nfail += 1
                    print("   FAILURE at n=%d p=%s H=%s r=%s s=%s" % (n, p, H, r, s))
print("B. %d random admissible pairs (n in {2,3,4,5,7}, p in {m, m+0.4, m+3.3}, H in {-0.95,-0.5,-0.05,0,2}): failures %d;"
      % (ntests, nfail))
print("   min over all of [sum c_k cosh(L_k) e^{ik th} - F_n] = %s (it is 0 when Y(r) = Y(s), e.g. r = 1+h, s = 1-h; min over pairs with Y(r) != Y(s): %s),"
      % (mp.nstr(min_core, 5), mp.nstr(min_core_ne, 5)))
print("   min V = %s,  min [cosh(p log r/s) - cosh L_0] = %s" % (mp.nstr(min_V, 5), mp.nstr(min_gap, 5)))

# ------------------------------------------------------------------ C
mp.dps = 25
worst = 0
print("C. p > n-1, regular n-gon: coefficient of e^{-i n theta}")
for (n, p, H, r, th1) in [(3, mpf('2.5'), mpf('0.3'), mpf('0.8'), mpf('0.4')), (3, mpf('7.2'), mpf(0), mpf(1), mpf('0.1')),
                          (4, mpf('3.01'), mpf(0), mpf('2.3'), mpf(1)), (2, mpf('1.5'), mpf(0), mpf(1), mpf(0)),
                          (5, mpf('4.5'), mpf('1.7'), mpf('0.6'), mpf('0.3')), (3, mpf(4), mpf(0), mpf('1.5'), mpf(0)),
                          (3, mpf('2.000001'), mpf(0), mpf(1), mpf('0.2'))]:
    xs = [r * exp(1j * (th1 + 2 * pi * j / n)) for j in range(n)]
    def Phi(t):
        z = exp(1j * t)
        return sum((H + abs(z - x) ** 2) ** p for x in xs)
    pts = [2 * pi * j / (2 * n) + th1 for j in range(0, 2 * n + 1)]
    coef = quad(lambda t: Phi(t) * exp(1j * n * t), pts) / (2 * pi)      # coefficient of e^{-i n t}
    Y = Y_of(H, r)
    pred = (-1) ** n * n * r ** p * h_series(p, n, Y) * exp(1j * n * th1)
    err = abs(coef - pred) / abs(pred)
    worst = max(worst, err)
    print("   n=%d p=%-9s H=%-4s r=%-4s Y=%s: |coefficient| = %s, rel. diff to (-1)^n n r^p h_n(Y) e^{in th_1}: %s, h_n(Y) = %s"
          % (n, mp.nstr(p, 8), mp.nstr(H, 3), mp.nstr(r, 3), mp.nstr(Y, 4), mp.nstr(abs(coef), 8), mp.nstr(err, 3), mp.nstr(h_series(p, n, Y), 8)))
mn = None
for n in (2, 3, 5, 8):
    for dp in (mpf('1e-6'), mpf('0.3'), mpf(1), mpf('2.6'), mpf(10)):
        p = n - 1 + dp
        for y in (mpf(0), mpf('0.05'), mpf('0.7'), mpf(3)):
            v = h_series(p, n, y)
            q = v / dp           # h_n = O(p-n+1) as p -> n-1
            mn = q if mn is None else min(mn, q)
print("   h_n(y) > 0 for p > n-1 on a grid (n in {2,3,5,8}, p-(n-1) in {1e-6,0.3,1,2.6,10}, y in {0,0.05,0.7,3}): min h_n/(p-n+1) = %s" % mp.nstr(mn, 6))

# ------------------------------------------------------------------ D
from scipy.optimize import least_squares
N = 1024
psi_grid = 2 * np.pi * np.arange(N) / N
cosg = np.cos(psi_grid)
def fk_all(H, p, r, m):
    base = H + 1 + r * r - 2 * r * cosg
    base = np.maximum(base, 0.0)
    c = np.fft.rfft(base ** p).real / N
    return np.array([(-1) ** k * c[k] for k in range(0, m + 1)])

def make_res(H, p, n, sides):
    m = n - 1; hh = math.sqrt(-H)
    def radii(a):
        return np.array([(1 - hh) / (1 + math.exp(-ai)) if sd == 0 else 1 + hh + math.exp(ai) for ai, sd in zip(a, sides)])
    def res(v):
        a = v[:n]; th = v[n:]
        r = radii(a)
        f = np.array([fk_all(H, p, rj, m) for rj in r])        # f[j,k]
        out = []
        for k in range(1, m + 1):
            E = np.sum(f[:, k] * np.exp(1j * k * th)) / np.sum(f[:, k])
            out += [E.real, E.imag]
        return np.array(out)
    return res, radii

rng = np.random.default_rng(3)
summary = {}
for (n, p, H) in [(3, 2.0, -0.2), (3, 2.5, -0.7), (4, 3.0, -0.5), (4, 3.6, -0.1)]:
    found = 0; regular = 0; mixed_found = 0; runs = 0; degenerate = 0
    for trial in range(30):
        sides = [int(rng.integers(0, 2)) for _ in range(n)]
        if trial % 3 == 0:
            sides = [sides[0]] * n
        res, radii = make_res(H, p, n, sides)
        v0 = np.concatenate([rng.uniform(-2, 2, n), rng.uniform(0, 2 * np.pi, n)])
        sol = least_squares(res, v0, xtol=1e-15, ftol=1e-15, gtol=1e-15, max_nfev=300)
        runs += 1
        if np.max(np.abs(sol.fun)) < 1e-9:
            r = radii(sol.x[:n]); th = np.sort(np.mod(sol.x[n:], 2 * np.pi))
            # points that have run to the boundary r -> 0 are not genuine zeros of the system with x != 0 fixed;
            # they are reported separately
            if r.min() < 1e-6 * r.max():
                degenerate += 1
                continue
            found += 1
            d = np.diff(np.concatenate([th, [th[0] + 2 * np.pi]]))
            is_reg = (r.max() - r.min() < 1e-5 * r.max()) and np.max(np.abs(d - 2 * np.pi / n)) < 1e-5
            regular += int(is_reg)
            if len(set(sides)) > 1:
                mixed_found += 1
    summary[(n, p, H)] = (runs, found, regular, mixed_found)
    print("D. n=%d p=%s H=%s: %d runs, zeros found %d, of which regular n-gons %d; zeros with radii on both sides of the gap: %d; runs ending at the boundary (some r_j -> 0): %d"
          % (n, p, H, runs, found, regular, mixed_found, degenerate))
print("time %.1f s" % (time.time() - t0))

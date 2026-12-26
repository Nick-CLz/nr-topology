#!/usr/bin/env python3
"""
F6-sceptic, part d.  Does the argument of paper/main.tex prove too much?
One ingredient is changed at a time; the script reports which link of the chain breaks and,
where a counterexample to the changed statement exists, exhibits it.

  D1  weights c_k other than 1-k/n
  D2  exponent p below n-1 (non-integer just below n-1; integer n-2; n=2 and p<1/2)
  D3  h_k replaced by other positive families
  D4  H < -1
  D5  Theorem cosine from both sides: truncated powers (c-nu)_+^{m-1} (allowed as limits) and
      (c-nu)_+^{m-2} (one order of monotonicity less)

EXACT where stated, otherwise NUMERICAL (float64 on grids, or mpmath with 40 digits).
Run:  python3 F6-sceptic_d_toomuch.py
"""
import sys
from fractions import Fraction as Fr
from math import comb, factorial
import os
for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "VECLIB_MAXIMUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ.setdefault(_v, "1")          # one core only (shared machine)
import numpy as np  # noqa: E402
import mpmath as mp

mp.mp.dps = 40
FAIL = []


def check(name, ok, info=""):
    print(("PASS  " if ok else "FAIL  ") + name + ("   " + info if info else ""))
    if not ok:
        FAIL.append(name)


def info(text):
    print("INFO  " + text)


TH = np.linspace(0.0, np.pi, 2001)


def cos_sum(vals, weights):
    """min over theta of sum_{|k|<=m} weights[k] vals[k] e^{ik theta}."""
    m = len(vals) - 1
    S = weights[0] * vals[0] * np.ones_like(TH)
    for k in range(1, m + 1):
        S = S + 2 * weights[k] * vals[k] * np.cos(k * TH)
    return S


def fejer_w(n):
    return np.array([1 - k / n for k in range(n)])


# =============================================================== D1: weights
print("---- D1: weights")
# (a) pair test: sum_{pairs} 2 w_i w_j V' = (n' - D(0)) sum w_i^2, and D(0) <= n with equality only for Fejer.
#     EXACT illustration: D = |P|^2 normalized, D(0) = |sum a_j|^2 / sum |a_j|^2 <= n (Cauchy-Schwarz).
ok = True
rng = np.random.default_rng(1)
for n in range(2, 12):
    for _ in range(200):
        a = rng.normal(size=n) + 1j * rng.normal(size=n)
        D0 = abs(a.sum()) ** 2 / (abs(a) ** 2).sum()
        ok &= D0 <= n + 1e-9
check("D1a nonnegative kernels |P|^2 of degree <= n-1 with mean 1 have D(0) <= n (2000 random P)", ok,
      "so with other weights the right-hand side (n'-D(0)) sum w_i^2 of the pair identity is > 0: no conclusion")

# (b) the polynomials Q'_j built with other weights (step 'Prop Q' of the proof)
def Qprime_min(n, w, j):
    m = n - 1
    vals = np.array([comb(m - k, j) * comb(m + k, j) if k <= m - j else 0 for k in range(n)], dtype=float)
    return cos_sum(vals, n * w).min()


for name, wf in [("Dirichlet c'_k = 1", lambda n: np.ones(n)),
                 ("c'_k = 1-(k/n)^2", lambda n: np.array([1 - (k / n) ** 2 for k in range(n)])),
                 ("c'_k = (1-k/n)^(1/2)", lambda n: np.array([(1 - k / n) ** 0.5 for k in range(n)])),
                 ("c'_k = (1-k/n)^2", lambda n: np.array([(1 - k / n) ** 2 for k in range(n)]))]:
    bad = []
    for n in range(3, 11):
        w = wf(n)
        fails = [j for j in range(0, n) if Qprime_min(n, w, j) < -1e-9]
        bad.append((n, fails))
    info("%-22s indices j with min Q'_j < 0, n=3..10: %s" % (name, bad))
# EXACT: Q'_{m-1}(theta) = n m [ c'_0 m + c'_1 (m+1) cos(theta) ]  >= 0  iff  c'_1/c'_0 <= m/(m+1) = 1-1/n
ok = True
for n in range(3, 30):
    m = n - 1
    # coefficients of Q'_{m-1}: k=0: C(m,m-1)^2 = m^2 ; k=1: C(m-1,m-1) C(m+1,m-1) = m(m+1)/2
    ok &= (comb(m, m - 1) ** 2 == m * m) and (comb(m - 1, m - 1) * comb(m + 1, m - 1) * 2 == m * (m + 1))
check("D1b EXACT: Q'_{m-1} = n m [c'_0 m + c'_1 (m+1) cos theta]; nonnegative iff c'_1/c'_0 <= 1-1/n (Fejer ratio)", ok)
# sanity: with Fejer weights all Q_j >= 0
ok = all(Qprime_min(n, fejer_w(n), j) > -1e-9 for n in range(2, 14) for j in range(n))
check("D1c control: Fejer weights, min Q_j >= 0 for 2<=n<=13 (theta-grid 2001 points)", ok)

# =============================================================== D2: p below n-1
print("---- D2: exponent p below n-1")


def h_all(y, p, m):
    z = mp.e ** (-2 * y)
    return [(-1) ** k * mp.rf(-p, k) / mp.factorial(k) * mp.e ** ((p - k) * y) * mp.hyp2f1(-p, k - p, k + 1, z)
            for k in range(m + 1)]


# (a) the link that breaks: L(m^2) < 0 < L(nu) for nu < p^2
rows = []
ok_sign = True
for n in (3, 4, 6):
    m = n - 1
    for eps in (mp.mpf('0.05'), mp.mpf('0.5'), mp.mpf('0.95')):
        p = m - eps
        y1, y2 = mp.mpf('1.1'), mp.mpf('0.4')
        h1, h2 = h_all(y1, p, m), h_all(y2, p, m)
        L = [mp.log(h1[k] / h2[k]) for k in range(m + 1)]
        ok_sign &= (L[m] < 0) and all(L[k] > 0 for k in range(m)) and all(h1[k] > 0 for k in range(m + 1))
        rows.append((n, float(p), float(L[m - 1]), float(L[m])))
check("D2a p in (n-2,n-1): all h_k (k<=n-1) are still positive, but L_m < 0 < L_{m-1}: 'L >= 0 on [0,m^2]' fails, "
      "so phi=cosh L-1 is not nonincreasing", ok_sign, "(n,p,L_{m-1},L_m) = %s" % rows[:3])

# (b) does the conclusion (core) survive below p = n-1 ?   Two limiting regimes of the true family:
#     y -> infinity:  L_k ~ (p-k) Delta ;      y -> 0, Delta -> 0:  L_k ~ const (p^2-k^2)
def expo_min(n, p):
    w = fejer_w(n)
    worst = np.inf
    for D in np.concatenate([np.linspace(1e-3, 1, 60), np.linspace(1, 8, 60)]):
        vals = np.cosh((p - np.arange(n)) * D) - 1
        S = cos_sum(vals, w)
        worst = min(worst, S.min() / vals.max())
    return worst


def smally_min(n, p):
    vals = (p * p - np.arange(n) ** 2) ** 2.0
    return cos_sum(vals, fejer_w(n)).min() / vals.max()


def threshold(fun, n):
    lo, hi = 0.0, float(n - 1)          # fun(n, n-1) >= 0 by Theorem cosine
    for _ in range(40):
        mid = 0.5 * (lo + hi)
        if fun(n, mid) < -1e-12:
            lo = mid
        else:
            hi = mid
    return round(hi, 4)


thr_e = [(n, threshold(expo_min, n)) for n in range(2, 9)]
thr_s = [(n, threshold(smally_min, n)) for n in range(2, 9)]
info("regime y->infinity, L_k=(p-k)Delta: cosine sum >= 0 iff p >= p_e(n) (numerically); (n, p_e) = %s" % thr_e)
info("regime y->0, L_k ~ (p^2-k^2): sum c_k (p^2-k^2)^2 e^{ik theta} >= 0 iff p >= p_0(n) (numerically); (n, p_0) = %s" % thr_s)
check("D2b control: at p = n-1 both limiting kernels are >= 0 (2<=n<=8)",
      all(expo_min(n, n - 1) > -1e-12 and smally_min(n, n - 1) > -1e-12 for n in range(2, 9)))
check("D2c n=2: p_e = 1/2 (kernel p^2+(p-1)^2 cos theta at small Delta)", abs(thr_e[0][1] - 0.5) < 1e-3)


# direct scan of the true family h_k for p = m - eps
def h_all0(y, p, m):
    if y == 0:
        return [mp.gamma(2 * p + 1) * mp.rgamma(p + k + 1) * mp.rgamma(p - k + 1) for k in range(m + 1)]
    return h_all(y, p, m)


def true_family_min(n, p):
    m = n - 1
    worst = np.inf
    for y2 in (0, 0.02, 0.1, 0.3, 0.7, 1.5, 3):
        h2 = h_all0(mp.mpf(y2), p, m)
        for D in (0.02, 0.1, 0.4, 1, 2.5):
            h1 = h_all(mp.mpf(y2) + mp.mpf(D), p, m)
            vals = np.array([float(mp.cosh(mp.log(h1[k] / h2[k])) - 1) for k in range(m + 1)])
            worst = min(worst, cos_sum(vals, fejer_w(n)).min() / vals.max())
    return worst


near = {n: true_family_min(n, mp.mpf(n - 1) - mp.mpf('0.02')) for n in (3, 4, 5, 6)}
far = {n: true_family_min(n, mp.mpf(n - 2) + mp.mpf('0.02')) for n in (3, 4, 5, 6)}
check("D2h true family, p = n-1.02: (core) still holds on the scan (35 pairs (y2,Delta) incl. y2=0, 2001 theta); "
      "so just below n-1 only the PROOF stops, the inequality survives", all(v > 0 for v in near.values()),
      "min scaled values %s" % {k_: round(v, 4) for k_, v in near.items()})
check("D2i true family, p = n-2+0.02: (core) is violated (regime y2=0, small Delta)", all(v < 0 for v in far.values()),
      "min scaled values %s" % {k_: round(v, 4) for k_, v in far.items()})

# (c) explicit counterexample to the Fourier statement for n=2, 0<p<1/2 (H=0):
#     f_1 is not injective, so x=(r_1,-r_2) with f_1(r_1)=f_1(r_2), r_1 != r_2 has vanishing first coefficient.
def f1(r, p):
    f = lambda s: (1 + r * r - 2 * r * mp.cos(s)) ** p * mp.cos(s)
    return -mp.quad(f, mp.linspace(0, mp.pi, 9)) / mp.pi


p = mp.mpf('0.3')
r2 = mp.mpf(6)
target = f1(r2, p)
r1 = mp.findroot(lambda r: f1(r, p) - target, (mp.mpf('0.05'), mp.mpf('0.6')), solver='anderson', tol=mp.mpf(10) ** -30)
coef = lambda k: mp.quad(lambda s: (abs(mp.e ** (1j * s) - r1) ** (2 * p) + abs(mp.e ** (1j * s) + r2) ** (2 * p)) * mp.cos(k * s),
                         mp.linspace(0, 2 * mp.pi, 17)) / (2 * mp.pi)
c1 = coef(1)
c2 = coef(2)
check("D2d n=2, p=0.3, H=0: x=(r1,-r2), r1=%s, r2=6 is NOT a regular 2-gon, but its Fourier coefficient of order 1 vanishes"
      % mp.nstr(r1, 12), abs(c1) < mp.mpf(10) ** -25 and abs(r1 - r2) > 1, "|c_1| = %s, c_2 = %s" % (mp.nstr(abs(c1), 3), mp.nstr(c2, 8)))
# monotonicity of f_1 for p in [1/2, 1): no counterexample of this kind there
ok = True
for pp in ('0.5', '0.6', '0.8', '0.99'):
    pp = mp.mpf(pp)
    rs = [mp.mpf(10) ** (mp.mpf(i) / 6 - 2) for i in range(0, 25)]
    v = [f1(r, pp) for r in rs]
    ok &= all(v[i + 1] > v[i] for i in range(len(v) - 1))
check("D2e n=2, p in {0.5,0.6,0.8,0.99}: f_1 increasing on [0.01,100] (grid of 25 points): "
      "the Fourier statement seems to survive for 1/2 <= p < 1, where the proof does not apply", ok)

# (d) integer p = n-2: f_{n-1} = 0 identically; explicit non-regular solutions
#     n=4, p=2, H=0: x=(t,t,u+iv,u-iv), t=1, u real root of u^3+u+1=0, v^2=u^2+1
u = mp.findroot(lambda s: s ** 3 + s + 1, -0.7)
v = mp.sqrt(u * u + 1)
xs = [mp.mpc(1), mp.mpc(1), mp.mpc(u, v), mp.mpc(u, -v)]
vals = [mp.fsum(abs(mp.e ** (2j * mp.pi * i / 11) - x) ** 4 for x in xs) for i in range(11)]
check("D2f n=4, p=2=n-2: sum |z-x_j|^4 is constant on the circle for the non-regular x=(1,1,u+iv,u-iv)",
      max(vals) - min(vals) < mp.mpf(10) ** -30, "u=%s v=%s spread=%s" % (mp.nstr(u, 10), mp.nstr(v, 10), mp.nstr(max(vals) - min(vals), 3)))
ok = all(mp.rf(-(n - 2), n - 1) == 0 for n in range(3, 12))
check("D2g EXACT: for p=n-2 the factor (-p)_{n-1} of h_{n-1} is 0: hypothesis 'f_k>0' of Prop criterion fails", ok)

# =============================================================== D3: other positive families
print("---- D3: other positive families")
# (a) drop the factor r^p: f_k(r) = h_k(Y(r)), H=0, Y(r)=Y(1/r).  Mixed radii rho, 1/rho on the directions
#     of a regular n-gon solve the system; the pair kernel is cosh(log(w(r)/w(s))) F_n(theta) and vanishes.
ok = True
for n in (3, 4, 5, 6):
    m = n - 1
    rho = mp.mpf('1.7')
    rad = [rho if j % 2 == 0 else 1 / rho for j in range(n)]
    Y = lambda r: mp.acosh((1 + r * r) / (2 * r))
    hh = [h_all(Y(r), mp.mpf(m), m) for r in rad]
    for k in range(1, m + 1):
        Ek = mp.fsum(hh[j][k] * mp.e ** (2j * mp.pi * j * k / n) for j in range(n))
        ok &= abs(Ek) < mp.mpf(10) ** -30
check("D3a family f_k = h_k(Y(r)) (factor r^p dropped, H=0): the non-regular x_j = rho^{+-1} omega^j solves "
      "sum_j f_k(r_j) e^{ik theta_j} = 0, k=1..n-1 (n=3..6)", ok,
      "link that breaks: Lemma f0 (no weight makes the zero mode strict; V = cosh(log w(r)/w(s)) F_n vanishes at theta=2pi/n)")

# (b) the dominant exponents: L_k = (p+k) Delta instead of (p-k) Delta
worst = min(cos_sum(np.cosh((n - 1 + np.arange(n)) * 1.0) - 1, fejer_w(n)).min() for n in range(3, 9))
check("D3b family with L_k = (p+k) Delta (dominant instead of recessive exponents): (core) is violated", worst < 0,
      "min over n=3..8 of the cosine sum at Delta=1: %.3g; link that breaks: sign in Prop monotone (W(infinity)=0 needs the recessive solution)" % worst)

# (c) control: L_k = (m-k) tau (the limiting systems of Prop square) satisfies (core)
worst = min(cos_sum(np.cosh((n - 1 - np.arange(n)) * tau) - 1, fejer_w(n)).min()
            for n in range(2, 12) for tau in (0.01, 0.3, 1.0, 2.5))
check("D3c control: L_k = (m-k) tau gives a nonnegative cosine sum (2<=n<=11)", worst > -1e-9, "min %.3g" % worst)

# =============================================================== D4: H < -1
print("---- D4: H < -1")
ok = True
for n in range(3, 10):
    R = mp.mpf('1.3')
    H = -1 - R * R
    if n % 2 == 0:
        dirs = [mp.e ** (1j * mp.mpf(a)) for a in np.cumsum(np.linspace(0.3, 0.9, n // 2))]
        xs = [R * d for d in dirs] + [-R * d for d in dirs]
    else:
        xs = [R * mp.e ** (2j * mp.pi * j / n) for j in range(n)]
        xs[0] = -xs[0]
    vals = [mp.fsum((H + abs(mp.e ** (2j * mp.pi * i / (2 * n + 3)) - x) ** 2) ** (n - 1) for x in xs) for i in range(2 * n + 3)]
    ok &= max(vals) - min(vals) < mp.mpf(10) ** -28 * (1 + abs(vals[0]))
check("D4a Prop negative(i): for H=-1-R^2 the non-regular configurations on |x|=R give a constant sum (n=3..9, R=1.3)", ok)
# which link breaks: (1) not admissible, (2) f_k(R)=0 for m-k odd and f_k changes sign there, (3) 1+H<0
ok = True
for m in range(2, 9):
    for k in range(1, m + 1):
        # f_k(r) = sum_l gamma_{k,l} r^{2l+k} (r^2-R^2)^{m-2l-k};  at r=R only the term with m-2l-k=0 survives
        vanishes = ((m - k) % 2 == 1)
        R = Fr(13, 10)
        val = sum(Fr(factorial(m), factorial(l) * factorial(l + k) * factorial(m - 2 * l - k)) * R ** (2 * l + k) * Fr(0) ** (m - 2 * l - k)
                  for l in range(0, (m - k) // 2 + 1))
        ok &= ((val == 0) == vanishes)
check("D4b EXACT: at the counterexample radius R=sqrt(-1-H): f_k(R)=0 iff m-k is odd; "
      "so 'f_k>0' (Prop criterion) fails, and H+(1-R)^2 = -2R < 0 (not admissible)", ok)
# (3) for admissible radii and H<-1 the zero-mode inequality of Lemma f0 fails (r^{-2p} f_0 is not decreasing)
H = mp.mpf(-30)
h = mp.sqrt(-H)
p = mp.mpf(2)
f0 = lambda r: mp.quad(lambda s: (H + 1 + r * r - 2 * r * mp.cos(s)) ** p, mp.linspace(0, mp.pi, 5)) / mp.pi
ra, rb = (1 + h) * mp.mpf('1.05'), (1 + h) * mp.mpf('1.5')
check("D4c H=-30, p=2: r^{-2p} f_0(r) INCREASES between two admissible radii (second inequality of Lemma f0 fails; "
      "its proof uses r*=(1+H)/r>0)", f0(rb) / rb ** (2 * p) > f0(ra) / ra ** (2 * p),
      "values %s < %s" % (mp.nstr(f0(ra) / ra ** (2 * p), 8), mp.nstr(f0(rb) / rb ** (2 * p), 8)))

# =============================================================== D5: Theorem cosine from both sides
print("---- D5: Theorem cosine, sharpness in the order of monotonicity")
worst_ok = np.inf
failing = {}
for n in range(2, 13):
    m = n - 1
    w = fejer_w(n)
    k2 = np.arange(n) ** 2
    failing[n] = []
    for q in range(0, m):
        worst = np.inf
        for c in np.linspace(m * m / 3000.0, m * m, 3000):
            vals = np.clip(c - k2, 0, None) ** q if q > 0 else (k2 < c).astype(float)
            worst = min(worst, cos_sum(vals, w).min() / vals.max())
        if q == m - 1:
            worst_ok = min(worst_ok, worst)
        if worst < -1e-9:
            failing[n].append(q)
check("D5a truncated powers (c-nu)_+^{m-1}, 0<c<=m^2 (limits of functions with (cm)): cosine sum >= 0, 2<=n<=12, 3000 values of c",
      worst_ok > -1e-9, "min scaled value %.3g" % worst_ok)
check("D5b control that the test can fail: step functions (q=0) give negative sums for every 3<=n<=12",
      all(0 in failing[n] for n in range(3, 13)))
info("degrees q<=m-1 for which some (c-nu)_+^q gives a negative sum: %s" % failing)
info("=> order m of monotonicity is needed for n=3,4 (q=m-2 fails), but for larger n fewer orders seem to suffice "
     "(the hypothesis of Theorem cosine is sufficient, not sharp; the paper does not claim sharpness)")

print()
if FAIL:
    print("FAILED:", FAIL)
    sys.exit(1)
print("all checks of part d passed")

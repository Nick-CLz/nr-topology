"""R7-falsify_d_convex_search.py -- referee R7, part (d1): search for a counterexample to Theorem thm:convex.

Statement attacked (version of the paper at the END of this referee round; the theorem was strengthened while the
round was running):  n >= 3,  X_n := (n-1)(3n^2-13n+16)/4 for n >= 4,  X_3 := 1,  y_1 > y_2 >= 0,  e^{2 y_2} >= X_n,
D = y_1 - y_2, L_k = log(h_k(y_1)/h_k(y_2)),
    d_0 = cosh(m D),  d_k = (1 - k/n) cosh L_k (1 <= k <= m),  d_k = 0 (k >= n)
    ==>  D_j := d_{j-1} - 2 d_j + d_{j+1} >= 0 for all j >= 1,  D_1 > 0,  and  V_0(e^{y_1}, e^{y_2}, theta) >= D_1.
(D_j is called Delta_j in the revised paper.)  The ORIGINAL statement had the threshold e^{2 y_2} >= 2 n^3 and
y_2 > 0; it is the special case X >= 2 n^3 > X_n and is tested with  --threshold old .
Below, THR(n) denotes the threshold in use: X_n (default, --threshold new) or 2 n^3 (--threshold old).

Three independent evaluations:
 (0) self-check of the evaluation of h_k: backward three-term recurrence (all terms positive)
       h_{k-1} = [ (m+k+1) h_{k+1} + 2 k cosh(y) h_k ] / (m-k+1),  h_m = 1, h_{m+1} = 0
     against the defining sum eq:hk (mpmath, 60 digits), against exact rational arithmetic at e^y = 2, 3/2,
     and against nrcore.log_h (float).
 (1) EXACT integer arithmetic at the threshold X = e^{2 y_2} = THR(n) and at X = THR(n) + 1, 2 THR(n) with
     w = e^D rational:  h_k(y_1)/h_k(y_2) = w^{-(m-k)} p_k(X w^2)/p_k(X),  p_k(t) = sum_b C(m,b) C(m,b+k) t^b
     (eq:hk, direct sum; no recurrence).  The sign of every D_j is decided exactly.
 (2) mpmath (80 digits) random search over n in 3..200, X = THR(n) e^E (E = 0 exactly in 30% of the samples,
     tiny E, and E up to 30), D log-uniform in [1e-10, 60]; plus the full threshold grid
     {n = 3..200} x {X = THR(n)} x {25 values of D in [1e-10, 60]}.  For every sample: min_j D_j / (d_{j-1}+2d_j+d_{j+1});
     for one sample in four also V_0(theta) - D_1 >= 0 at theta = pi, at two Fejer zeros and two random angles.
 Any negative D_j with X >= THR(n) would be a counterexample.  Margins are printed, so that the distance from
 failure is visible.

usage: python3 R7-falsify_d_convex_search.py [--threshold new|old] [--samples N] [--seed s] [--nexact N]
"""
import os
import sys
import time
import math
from fractions import Fraction

import numpy as np
import mpmath as mp

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.normpath(os.path.join(HERE, os.pardir)))
import nrcore  # noqa: E402

args = sys.argv[1:]


def opt(name, default, typ):
    if name in args:
        return typ(args[args.index(name) + 1])
    return default


NSAMP = opt('--samples', 12000, int)
SEED = opt('--seed', 4242, int)
NEXACT = opt('--nexact', 48, int)
THR = opt('--threshold', 'new', str)
assert THR in ('new', 'old')
THRNAME = 'X_n' if THR == 'new' else '2n^3'


def thr_frac(n):
    """threshold of thm:convex as an exact rational number."""
    if THR == 'old':
        return Fraction(2 * n ** 3)
    return Fraction(1) if n == 3 else Fraction((n - 1) * (3 * n * n - 13 * n + 16), 4)


def thr_mp(n):
    f = thr_frac(n)
    return mp.mpf(f.numerator) / f.denominator


t0 = time.time()
mp.mp.dps = 80


def h_all(m, y):
    """[h_0(y), ..., h_m(y)] by the backward recurrence."""
    c2 = 2 * mp.cosh(y)
    h = [mp.mpf(0)] * (m + 2)
    h[m] = mp.mpf(1)
    for k in range(m, 0, -1):
        h[k - 1] = ((m + k + 1) * h[k + 1] + k * c2 * h[k]) / (m - k + 1)
    return h[:m + 1]


def h_direct(m, k, y):
    return mp.fsum(math.comb(m, b) * math.comb(m, b + k) * mp.exp((2 * b + k - m) * y) for b in range(m - k + 1))


def seq_d(n, y2, D):
    m = n - 1
    h1 = h_all(m, y2 + D)
    h2 = h_all(m, y2)
    d = [mp.cosh(m * D)]
    for k in range(1, m + 1):
        rho = h1[k] / h2[k]
        d.append((n - k) * (rho + 1 / rho) / (2 * n))
    d += [mp.mpf(0), mp.mpf(0)]
    return d


def margins(d, n):
    """(min_j D_j/(d_{j-1}+2d_j+d_{j+1}), argmin j, D_1/(d_0+2d_1+d_2))"""
    best = (mp.inf, 0)
    for j in range(1, n + 1):
        Dj = d[j - 1] - 2 * d[j] + d[j + 1]
        v = Dj / (d[j - 1] + 2 * d[j] + d[j + 1])
        if v < best[0]:
            best = (v, j)
    D1 = d[0] - 2 * d[1] + d[2]
    return best[0], best[1], D1 / (d[0] + 2 * d[1] + d[2]), D1


# ----------------------------------------------------------------------------------------------- (0) self-check
print("(0) self-check of the evaluation of h_k")
mp.mp.dps = 60
worst = mp.mpf(0)
rng = np.random.default_rng(1)
for m in (1, 2, 3, 5, 18, 60, 199):
    for y in (mp.mpf('0'), mp.mpf('0.013'), mp.mpf('0.7'), mp.mpf('3.1'), mp.mpf('11.5'), mp.mpf('40')):
        h = h_all(m, y)
        for k in sorted(set([0, 1, m // 2, m - 1, m])):
            worst = max(worst, abs(h[k] / h_direct(m, k, y) - 1))
print(f"    recurrence vs defining sum eq:hk (60 digits), m in {{1,2,3,5,18,60,199}}: max rel dev {mp.nstr(worst, 3)}")
ok0 = worst < mp.mpf(10) ** -50
exact_ok = True
for m in (1, 2, 3, 7, 20, 45):
    for ey in (Fraction(2), Fraction(3, 2)):
        c2 = ey + 1 / ey                       # 2 cosh y
        h = [Fraction(0)] * (m + 2)
        h[m] = Fraction(1)
        for k in range(m, 0, -1):
            h[k - 1] = ((m + k + 1) * h[k + 1] + k * c2 * h[k]) / (m - k + 1)
        for k in range(m + 1):
            direct = sum(Fraction(math.comb(m, b) * math.comb(m, b + k)) * ey ** (2 * b + k - m) for b in range(m - k + 1))
            exact_ok &= (h[k] == direct)
print(f"    recurrence == defining sum in exact rational arithmetic (e^y = 2, 3/2; m in {{1,2,3,7,20,45}}): {exact_ok}")
wf = 0.0
for n in (3, 7, 40, 200):
    ys = np.array([0.0, 0.3, 2.0, 9.0])
    lh = nrcore.log_h(n, ys)
    for i, y in enumerate(ys):
        h = h_all(n - 1, mp.mpf(float(y)))
        wf = max(wf, max(abs(float(mp.log(h[k])) - lh[i, k]) for k in range(n)))
print(f"    recurrence vs nrcore.log_h (float): max |dlog| {wf:.2e}")
ok0 = ok0 and exact_ok and wf < 1e-9
print("    self-check", "PASSED" if ok0 else "FAILED")
mp.mp.dps = 80

# ----------------------------------------------------------------------------------------------- (1) exact
print(f"threshold in use: THR(n) = {THRNAME}" + ("  [X_n = (n-1)(3n^2-13n+16)/4 for n >= 4, X_3 = 1]" if THR == 'new' else ''))
print(f"\n(1) EXACT integer arithmetic at X = e^{{2 y_2}} in {{THR, THR+1, 2 THR}}, THR = {THRNAME}, w = e^D rational")
W_LIST = [Fraction(10 ** 10 + 1, 10 ** 10), Fraction(10 ** 6 + 1, 10 ** 6), Fraction(1001, 1000), Fraction(101, 100),
          Fraction(11, 10), Fraction(3, 2), Fraction(2), Fraction(5), Fraction(1000), Fraction(10 ** 26)]


def exact_signs(n, X, w):
    """returns (number of negative D_j, number of zero D_j, sign of D_1, min over j of float(D_j/(d_{j-1}+2d_j+d_{j+1})))."""
    m = n - 1
    wn, wd = w.numerator, w.denominator
    X = Fraction(X)
    Xn, Xd = X.numerator, X.denominator
    T, q1 = Xn * wn * wn, Xd * wd * wd      # X w^2 = T / q1
    P = [0] * (n + 2)
    Q = [1] * (n + 2)
    # d_0 = (w^m + w^-m)/2
    P[0] = wn ** (2 * m) + wd ** (2 * m)
    Q[0] = 2 * wn ** m * wd ** m
    for k in range(1, m + 1):
        N = m - k
        coef = [math.comb(m, b) * math.comb(m, b + k) for b in range(N + 1)]
        I1 = coef[N]
        qp = 1
        for b in range(N - 1, -1, -1):
            qp *= q1
            I1 = I1 * T + coef[b] * qp       # = sum_b coef_b T^b q1^(N-b)  (numerator of p_k(X w^2) q1^N)
        I2 = coef[N]
        xp = 1
        for b in range(N - 1, -1, -1):
            xp *= Xd
            I2 = I2 * Xn + coef[b] * xp      # = p_k(X) Xd^N
        A = I1 * wd ** N * Xd ** N            # rho_k = w^-N p_k(X w^2)/p_k(X) = A / B
        B = I2 * q1 ** N * wn ** N
        P[k] = (n - k) * (A * A + B * B)
        Q[k] = 2 * n * A * B
    neg = zero = 0
    mn = None
    s1 = 0
    for j in range(1, n + 1):
        num = P[j - 1] * Q[j] * Q[j + 1] - 2 * P[j] * Q[j - 1] * Q[j + 1] + P[j + 1] * Q[j - 1] * Q[j]
        den = P[j - 1] * Q[j] * Q[j + 1] + 2 * P[j] * Q[j - 1] * Q[j + 1] + P[j + 1] * Q[j - 1] * Q[j]
        if num < 0:
            neg += 1
        elif num == 0:
            zero += 1
        if j == 1:
            s1 = (num > 0) - (num < 0)
        v = mp.mpf(num) / mp.mpf(den)
        mn = v if mn is None or v < mn else mn
    return neg, zero, s1, mn


tot = bad = nzero = 0
worst_exact = (mp.inf, None)
n_list = list(range(3, NEXACT + 1)) + [64, 100, 200]
for n in n_list:
    wl = W_LIST if n <= NEXACT else [W_LIST[1], W_LIST[4], W_LIST[6]]
    for X in (thr_frac(n), thr_frac(n) + 1, 2 * thr_frac(n)):
        if n > NEXACT and X != thr_frac(n):
            continue
        for w in wl:
            neg, zero, s1, mn = exact_signs(n, X, w)
            tot += 1
            nzero += zero
            if neg or s1 <= 0:
                bad += 1
                print(f"    VIOLATION n={n} X={X} w={w}: negative D_j: {neg}, zero D_j: {zero}, sign D_1: {s1}")
            if mn < worst_exact[0]:
                worst_exact = (mn, (n, X, w))
print(f"    {tot} exact cases (n = 3..{NEXACT} with 10 values of w in [1+1e-10, 1e26] and 3 values of X; n = 64, 100, 200"
      f" with w in {{1+1e-6, 1.1, 2}} at X = {THRNAME}): violations (some D_j < 0, or D_1 <= 0): {bad}")
print(f"    number of D_j (1 <= j <= n) that vanish exactly: {nzero};  smallest normalised D_j: {mp.nstr(worst_exact[0], 5)}"
      f" at (n, X, w) = {worst_exact[1]}   [elapsed {time.time() - t0:.1f}s]")

# ----------------------------------------------------------------------------------------------- (2) mpmath
print("\n(2) mpmath (80 digits): threshold grid and random search")
viol = []
stats = dict(n=0, minmarg=mp.inf, arg=None, minD1=mp.inf, argD1=None, minV=mp.inf, argV=None, nV=0)


def one(n, y2, D, tag, checkV=False):
    d = seq_d(n, y2, D)
    mn, j, m1, D1 = margins(d, n)
    stats['n'] += 1
    if mn < 0 or D1 <= 0:
        viol.append((tag, n, mp.nstr(mp.exp(2 * y2) / thr_mp(n), 15), mp.nstr(D, 10), j, mp.nstr(mn, 8)))
    # margins normalised by D^2 when D is small (they are O(D^2) there), to make them comparable
    sc = min(mp.mpf(1), D * D)
    if mn / sc < stats['minmarg']:
        stats['minmarg'] = mn / sc
        stats['arg'] = (tag, n, mp.nstr(mp.exp(2 * y2) / thr_mp(n), 6), mp.nstr(D, 4), j)
    if m1 / sc < stats['minD1']:
        stats['minD1'] = m1 / sc
        stats['argD1'] = (tag, n, mp.nstr(mp.exp(2 * y2) / thr_mp(n), 6), mp.nstr(D, 4))
    if checkV:
        m = n - 1
        ths = [mp.pi, 2 * mp.pi * (n // 2) / n, 2 * mp.pi / n, mp.mpf(float(rngV.uniform(0, math.pi))),
               mp.mpf(float(rngV.uniform(0, math.pi)))]
        for th in ths:
            V = d[0] + 2 * mp.fsum(d[k] * mp.cos(k * th) for k in range(1, m + 1))
            g = (V - D1) / D1
            stats['nV'] += 1
            if g < stats['minV']:
                stats['minV'] = g
                stats['argV'] = (n, mp.nstr(D, 4), mp.nstr(th, 6))
            if g < -mp.mpf(10) ** -40:
                viol.append(('V<D1', n, mp.nstr(mp.exp(2 * y2) / thr_mp(n), 15), mp.nstr(D, 10), mp.nstr(th, 10), mp.nstr(g, 8)))


rngV = np.random.default_rng(SEED + 1)
# threshold grid: all n, X = THR(n) exactly (y_2 = log(THR(n))/2 to 80 digits), 25 values of D
Dgrid = [mp.mpf(10) ** (mp.mpf(-10) + i * (mp.log10(60) + 10) / 24) for i in range(25)]
for n in range(3, 201):
    y2 = mp.log(thr_mp(n)) / 2
    for i, D in enumerate(Dgrid):
        one(n, y2, D, 'grid', checkV=(n % 8 == 3 and i % 6 == 0))
print(f"    threshold grid done: {stats['n']} evaluations, violations so far {len(viol)}   [elapsed {time.time() - t0:.1f}s]")
rng = np.random.default_rng(SEED)
for s in range(NSAMP):
    n = int(rng.integers(3, 201))
    u = rng.uniform()
    if u < 0.3:
        E = mp.mpf(0)
    elif u < 0.7:
        E = mp.mpf(10) ** mp.mpf(float(rng.uniform(-8, 0)))
    else:
        E = mp.mpf(float(rng.uniform(0, 30)))
    y2 = (mp.log(thr_mp(n)) + E) / 2
    v = rng.uniform()
    if v < 0.05:
        D = mp.mpf('1e-10')
    elif v < 0.10:
        D = mp.mpf(60)
    else:
        D = mp.mpf(10) ** mp.mpf(float(rng.uniform(-10, math.log10(60))))
    one(n, y2, D, 'rand', checkV=(s % 4 == 0))
    if time.time() - t0 > 150:
        print(f"    (time budget reached after {s + 1} random samples)")
        break
print(f"    total evaluations {stats['n']} (grid 4950 + random); VIOLATIONS: {len(viol)}")
for v in viol[:20]:
    print("     ", v)
print(f"    smallest min_j D_j/(d_(j-1)+2d_j+d_(j+1)) / min(1,D^2): {mp.nstr(stats['minmarg'], 6)} at (tag, n, X/THR(n), D, j) = {stats['arg']}")
print(f"    smallest D_1/(d_0+2d_1+d_2) / min(1,D^2):              {mp.nstr(stats['minD1'], 6)} at {stats['argD1']}")
print(f"    V_0(theta) >= D_1 checked at {stats['nV']} (sample, theta) pairs: min (V_0 - D_1)/D_1 = {mp.nstr(stats['minV'], 6)} at (n, D, theta) = {stats['argV']}")
print(f"\nRESULT (threshold {THRNAME}): {'NO counterexample to thm:convex found' if not viol and bad == 0 and ok0 else 'ANOMALY -- see above'}")
print(f"total time {time.time() - t0:.1f}s")

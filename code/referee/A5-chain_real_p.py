"""A5-chain, part 9: NUMERICAL (40 digits) test of formula (8) of referee/A5-chain.md for REAL exponents p >= n-1, H >= 0.

   P(r,s,th) := r^{2p} + s^{2p} + 2 sum_{k=1}^{n-1} c_k [ r^{2p} f_k(s)/f_k(r) + s^{2p} f_k(r)/f_k(s) ] cos k th
             >= 2 (rs)^p F_n(th) + (f_0(r)-f_0(s)) (r^{2p}/f_0(r) - s^{2p}/f_0(s)),      last product > 0 for r != s,
   f_k(r) = ((-1)^k/2pi) int_0^{2pi} (H+1+r^2-2r cos psi)^p cos(k psi) dpsi.

The last product is positive because f_0 is strictly increasing and f_0/r^{2p} strictly decreasing.  Proof (H >= 0, p >= 1):
   f_0(r) is the mean of (H+|z-1|^2)^p over |z| = r, and, with zeta = sqrt(H+1)/r, a = 1/sqrt(H+1),
   f_0(r)/r^{2p} is the mean of (1-a^2+|z-a|^2)^p over |z| = zeta;  for K >= 0 the Laplacian of (K+|w|^2)^p is
   4p (K+|w|^2)^{p-2} (K+p|w|^2) > 0 for w != 0, so circular means increase strictly with the radius.
Checked here: series for f_k against the integral, both monotonicities, the Laplacian (sympy), the bound, and a CONTROL with p < n-1.
Also: counterexamples for H < -1 and every n = 3..9 (even n: antipodal pairs, odd n: one vertex x_1 of the polygon replaced by -x_1).
"""
import random
import time
import sympy as sp
from mpmath import mp, mpf

mp.dps = 40
T0 = time.time()
random.seed(11)

p_, K_, a_, b_ = sp.symbols('p K a b', positive=True)
g = (K_ + a_ ** 2 + b_ ** 2) ** p_
lap = sp.diff(g, a_, 2) + sp.diff(g, b_, 2)
target = 4 * p_ * (K_ + a_ ** 2 + b_ ** 2) ** (p_ - 2) * (K_ + p_ * (a_ ** 2 + b_ ** 2))
assert sp.simplify((lap - target) / (K_ + a_ ** 2 + b_ ** 2) ** (p_ - 2)) == 0
A_, r_, c_ = sp.symbols('A r c', positive=True)                 # A = H+1, c stands for cos psi
z_ = sp.sqrt(A_) / r_
assert sp.simplify((A_ + r_ ** 2 - 2 * r_ * c_) / r_ ** 2 - (z_ ** 2 + 1 / A_ - 2 * z_ * c_ / sp.sqrt(A_) + 1 - 1 / A_)) == 0
print('Laplacian and the substitution zeta = sqrt(H+1)/r: symbolic, OK')


def h(k, y, p):
    if y == 0:
        return mp.gamma(2 * p + 1) / (mp.gamma(p + k + 1) * mp.gamma(p - k + 1))
    return (-1) ** k * mp.rf(-p, k) / mp.factorial(k) * mp.exp((p - k) * y) * mp.hyp2f1(-p, k - p, k + 1, mp.exp(-2 * y))


def f(k, r, H, p):
    c = (H + 1 + r * r) / (2 * r)
    return r ** p * h(k, mp.acosh(c) if c > 1 else mpf(0), p)


for _ in range(12):
    p, H, r, k = mpf(random.uniform(1, 9)), mpf(random.choice([0, 0.3, 4])), mpf(random.uniform(0.2, 4)), random.randint(0, 5)
    I = mp.quad(lambda t: (H + 1 + r * r - 2 * r * mp.cos(t)) ** p * mp.cos(k * t), mp.linspace(0, 2 * mp.pi, 9)) * (-1) ** k / (2 * mp.pi)
    assert abs(I - f(k, r, H, p)) < mpf(10) ** -15 * (1 + abs(I)), (p, H, r, k)
print('series for f_k against the integral: 12 random cases, OK')

cases = 0
small = None
while time.time() - T0 < 30:
    n = random.choice([2, 3, 4, 5, 6, 8, 11])
    m = n - 1
    p = mpf(m) + mpf(random.choice([0, 1e-6, 0.01, 0.3, 0.5, 1, 1.7, 5, 20]))
    H = mpf(random.choice([0, 0, 1e-3, 0.2, 1, 10]))
    r = mpf(random.choice([1, 1, 0.01, 0.3, 0.9, 1.1, 2, 7, 50, mp.sqrt(H + 1)]))
    s = random.choice([r * mpf('1.0001'), r * mpf('1.3'), (H + 1) / r, mpf(1), mpf(5), mpf('0.02')])
    if abs(r - s) < mpf(10) ** -12:
        continue
    fr = [f(k, r, H, p) for k in range(m + 1)]
    fs = [f(k, s, H, p) for k in range(m + 1)]
    assert min(fr) > 0 and min(fs) > 0
    assert (r - s) * (fr[0] - fs[0]) > 0 and (r - s) * (fr[0] / r ** (2 * p) - fs[0] / s ** (2 * p)) < 0
    brk = (fr[0] - fs[0]) * (r ** (2 * p) / fr[0] - s ** (2 * p) / fs[0])
    assert brk > 0
    scale = r ** (2 * p) + s ** (2 * p)
    for q in range(0, 4 * n + 1):
        th = mp.pi * q / (4 * n)
        cs = [1 - mpf(k) / n for k in range(n)]
        P = scale + 2 * mp.fsum(cs[k] * (r ** (2 * p) * fs[k] / fr[k] + s ** (2 * p) * fr[k] / fs[k]) * mp.cos(k * th) for k in range(1, n))
        Fn = 1 + 2 * mp.fsum(cs[k] * mp.cos(k * th) for k in range(1, n))
        assert P - 2 * (r * s) ** p * Fn - brk > -mpf(10) ** -30 * scale, (n, p, H, r, s, q)
        assert P > 0
    cases += 1
print('bound (8) for real p in [n-1, n+19]: %d radius pairs, 4n+1 angles each, no violation (tolerance 1e-30 relative)' % cases)

# CONTROL: for p < n-1 the function L is not >= 0 up to (n-1)^2 and the bound is expected to fail somewhere
bad = 0
for n, p in ((4, mpf('2.2')), (5, mpf('3.1')), (6, mpf('4.3'))):
    m = n - 1
    for r, s in ((mpf(3), mpf('1.1')), (mpf(8), mpf('1.5')), (mpf(2), mpf(1)), (mpf(20), mpf(2))):
        fr = [f(k, r, mpf(0), p) for k in range(m + 1)]
        fs = [f(k, s, mpf(0), p) for k in range(m + 1)]
        for q in range(0, 8 * n + 1):
            th = mp.pi * q / (8 * n)
            tot = mp.fsum((1 if k == 0 else 2) * (1 - mpf(k) / n) * ((fr[k] / r ** p) / (fs[k] / s ** p) / 2 + (fs[k] / s ** p) / (fr[k] / r ** p) / 2 - 1)
                          * mp.cos(k * th) for k in range(m + 1))
            bad += tot < -mpf(10) ** -20
print('control p < n-1: core inequality violated at %d grid points' % bad)

# counterexamples for H < -1
for n in range(3, 10):
    m = n - 1
    for H in (mpf('-1.3'), mpf(-3)):
        R = mp.sqrt(-1 - H)
        if n % 2 == 0:
            ang = [mpf(random.uniform(0, 2)) for _ in range(n // 2)]
            xs = [R * mp.expjpi(t) for t in ang] + [-R * mp.expjpi(t) for t in ang]
        else:
            xs = [R * mp.expjpi(2 * mpf(j) / n) for j in range(n)]
            xs[0] = -xs[0]
        S = [mp.fsum((H + abs(mp.expjpi(mpf(q) / 25) - x) ** 2) ** m for x in xs) for q in range(50)]
        assert max(S) - min(S) < mpf(10) ** -30
        a = sorted(mp.arg(x) % (2 * mp.pi) for x in xs)
        gaps = [(a[(i + 1) % n] - a[i]) % (2 * mp.pi) for i in range(n)]
        assert max(abs(t - 2 * mp.pi / n) for t in gaps) > mpf('0.01')
print('H < -1: non-polygonal solutions for n = 3..9 confirmed (40 digits)')
print('DONE %.0f s' % (time.time() - T0))

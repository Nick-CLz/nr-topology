"""M2-changes, script 5: the sentence "for n >= 6 we do not know" (end of Section 1.2, Remark rem:degree).

The configuration of 60 points below was found by the referee run L6-sceptic (script L6-sceptic_5_degree_bound_n60.py).
This is an independent check, written from the definition only: there are polynomials g_k with positive coefficients
and degree n-1-k (n = 60, 1 <= k <= 59) such that E_k(x) = sum x_j^k g_k(|x_j|^2) = 0 for all k at a point x that is
not a regular 60-gon.

Exact part.  All radii are rational; the angles are replaced by rational points of the circle (Pythagorean
parametrisation with a rational tangent of the half angle), so that all numbers M_k(e) = sum |x_j|^(e-k) Re x_j^k,
e = k + 2l, are rational and their signs are decided exactly.  For k = m = 59 only g = const is allowed, and the
equation M_59 = 0 is solved by the intermediate value theorem in one radius; the other signs are checked at both ends
of a rational interval for this radius, together with a bound for the derivative on the interval.

Usage: OMP_NUM_THREADS=1 python3 M2-changes_5_degree_bound_n60.py     (one core, no files)
"""
import time
from fractions import Fraction as Fr

import mpmath as mp

t0 = time.time()
mp.mp.dps = 60
n, m = 60, 59
R = ("0.81612582 0.94908117 0.97054033 0.98014509 0.98470661 0.98784758 0.99104739 0.99315604 0.99349431 0.99389653 "
     "0.99470593 0.99511546 0.99560867 0.99616008 0.99652489 0.99719727 0.99881350 0.99983756 1.00000000").split()
PHI = ("0 82.294739 87.139871 92.128253 97.381580 102.860060 108.398483 113.924162 119.521080 125.239738 130.956527 "
       "136.697055 142.469390 148.244798 154.030392 159.866595 165.663834 171.383465 177.123278").split()
MU = [24] + [2] * 18
assert sum(MU) == n and len(R) == len(PHI) == 19
RAD = [Fr(a) for a in R]
J0 = 10

# rational points of the circle near the given angles: t = tan(phi/2) rounded to a fraction with denominator 2^24
S = 2 ** 24
COS = []                       # COS[j][k] = cos(k phi_j), exact rational numbers from the Chebyshev recurrence
for a in PHI:
    t = Fr(int(mp.nint(mp.tan(mp.pi * mp.mpf(a) / 360) * S)), S)
    c = (1 - t * t) / (1 + t * t)
    COS.append(c)


# exact integers: write cos phi_j = p/q and |x_j| = r/10^8 and use rational interval arithmetic with 200-bit dyadic rounding
P = 400
ONE = 1 << P


def dy(x, up):                                 # Fraction -> dyadic integer, rounded down or up
    v = x * ONE
    return -((-v.numerator) // v.denominator) if up else v.numerator // v.denominator


class I:                                       # intervals with end points integer/2^P
    __slots__ = ('a', 'b')

    def __init__(self, a, b):
        self.a, self.b = a, b

    def __add__(self, o):
        return I(self.a + o.a, self.b + o.b)

    def __sub__(self, o):
        return I(self.a - o.b, self.b - o.a)

    def __mul__(self, o):
        q = (self.a * o.a, self.a * o.b, self.b * o.a, self.b * o.b)
        return I(min(q) >> P, -((-max(q)) >> P))

    def times(self, k):
        return I(self.a * k, self.b * k)


def of(x, y=None):
    return I(dy(x, False), dy(x if y is None else y, True))


CK = []
for c in COS:
    c1 = of(c)
    row = [of(Fr(1)), c1]
    for k in range(2, n):
        row.append((c1 * row[-1]).times(2) - row[-2])
    CK.append(row)


def powers(r):                                 # r^0, ..., r^(2m)
    out = [of(Fr(1))]
    for _ in range(2 * m):
        out.append(out[-1] * r)
    return out


def table(radii):
    pw = [powers(r) for r in radii]

    def M(k, e):
        s = I(0, 0)
        for mu, p, c in zip(MU, pw, CK):
            s = s + (p[e] * c[k]).times(mu)
        return s
    return M


# the zero of M_59 in the radius number 10: bisection with rational numbers
def f(p, k=m, e=m):
    s = I(0, 0)
    for j, (mu, r, c) in enumerate(zip(MU, RAD, CK)):
        x = of(p if j == J0 else r)
        y = of(Fr(1))
        for _ in range(e):
            y = y * x
        s = s + (y * c[k]).times(mu)
    return s


lo, hi = RAD[J0] - Fr(1, 10 ** 4), RAD[J0] + Fr(1, 10 ** 4)
sl, sh = f(lo), f(hi)
sg = lambda x: 1 if x.a > 0 else (-1 if x.b < 0 else 0)
assert sg(sl) * sg(sh) == -1, 'no sign change of M_59'
for _ in range(60):
    mid = (lo + hi) / 2
    v = sg(f(mid))
    if v == 0:
        break
    if v == sg(sl):
        lo = mid
    else:
        hi = mid
print('zero of M_59(59) in |x_j| for j = 10: %.12f, interval of length %.1e (exact sign change)' % (float(lo), float(hi - lo)))
radii = [of(r) for r in RAD]
radii[J0] = of(lo, hi)                         # the whole interval that contains the zero
M = table(radii)
worst, choice = None, {}
for k in range(1, m):
    best = {1: None, -1: None}
    for e in range(k, 2 * m - k + 1, 2):       # e = k + 2l, 0 <= l <= m - k = n - 1 - k
        v = M(k, e)
        g = sg(v)
        if g:
            size = float(abs(Fr(v.a + v.b, 2 * ONE)))
            if best[g] is None or size > best[g][0]:
                best[g] = (size, (e - k) // 2)
    assert best[1] and best[-1], 'k = %d: only one sign' % k
    choice[k] = (best[1][1], best[-1][1])
    w = min(best[1][0], best[-1][0])
    worst = w if worst is None or w < worst[0] else worst[0], k if worst is None or w < worst[0] else worst[1]
print('for k = 1, ..., 58 the numbers sum |x_j|^(2l) x_j^k, 0 <= l <= n-1-k, have both signs (interval arithmetic with 400 bits);')
print('   smallest of the two extreme values: %.3e at k = %d' % worst)
print('so there are positive coefficients c_(k,0), ..., c_(k,n-1-k) with E_k(x) = 0 for all k, and deg g_k = n-1-k;')
print('   moduli of x between %s and %s, 24 coordinates coincide: x is not a regular 60-gon' % (min(R), max(R)))

# direct evaluation with explicit coefficients, 60 digits
r = [mp.mpf(a.numerator) / a.denominator for a in RAD]
r[J0] = (mp.mpf(lo.numerator) / lo.denominator + mp.mpf(hi.numerator) / hi.denominator) / 2
ph = [mp.acos(mp.mpf(c.numerator) / c.denominator) for c in COS]
xs = [mp.mpc(r[0])] * 24 + [r[j] * mp.expj(s * ph[j]) for j in range(1, 19) for s in (1, -1)]
assert len(xs) == n
res = 0
for k in range(1, n):
    d = m - k
    V = [mp.re(mp.fsum(x ** k * abs(x) ** (2 * l) for x in xs)) for l in range(d + 1)]
    if d == 0:
        c = [mp.mpf(1)]
    else:
        c = [mp.mpf(1) / 1000] * (d + 1)
        s0 = mp.fsum(a * b for a, b in zip(c, V))
        lp, ln = choice[k]
        if s0 > 0:
            c[ln] += -s0 / V[ln]
        else:
            c[lp] += -s0 / V[lp]
    assert min(c) > 0
    val = mp.fsum(x ** k * mp.polyval(c[::-1], abs(x) ** 2) for x in xs)
    siz = mp.fsum(abs(x) ** k * mp.polyval(c[::-1], abs(x) ** 2) for x in xs)
    res = max(res, abs(val) / siz)
print('direct evaluation: largest |E_k(x)| / sum of the absolute values of the terms = %s' % mp.nstr(res, 3))
assert res < mp.mpf(10) ** -15
print('all tests passed (%.1f s)' % (time.time() - t0))

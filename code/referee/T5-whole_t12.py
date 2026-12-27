# Independent exact check of W(tau,theta) > 0 for all tau > 0 and all theta (proof of Prop. 8.5(i)), n = 3..10.
# c = cos(theta) in [-1,1]; rational intervals [a,b]; T_k has its minima (value -1) at cos(j pi/k), j odd, and no other local minima inside.
# So min T_k on [a,b] is -1 if such a point lies in [a,b], and otherwise the smaller of the end values.  F_n and P_1 are bounded from below by a
# Taylor estimate at the midpoint with |T_k''| <= k^2 (k^2-1)/3.  The polynomial in t = tau^2 is tested with sympy's exact root counting.
from fractions import Fraction as F
from math import factorial
import mpmath as mp, sympy as sp, sys, time
mp.mp.dps = 60
def T(k, c):
    a, b = F(1), c
    if k == 0: return a
    for _ in range(k - 1): a, b = b, 2 * c * b - a
    return b
def dT(k, c):                                   # T_k' = k U_{k-1}
    a, b = F(1), 2 * c
    if k == 0: return F(0)
    for _ in range(k - 1): a, b = b, 2 * c * b - a
    return k * a
t = sp.symbols('t')
def run(n, v2):
    m = n - 1; ck = [F(n - k, n) for k in range(n)]; d2 = [F((m - k) ** 2) for k in range(n)]
    de = [None] + [d2[k] * (2 - d2[k] / v2[k]) if d2[k] else F(0) for k in range(1, n)]
    assert all(v2[k] >= d2[k] and de[k] <= m * m for k in range(1, n))
    mins = {k: [mp.cos(j * mp.pi / k) for j in range(1, k + 1, 2)] for k in range(1, n)}
    todo = [(F(-1), F(1), 0)]; cells = 0; deep = 0; used = {'nonneg': 0, 'roots': 0}; margin = None
    while todo:
        a, b, dep = todo.pop(); mid, h = (a + b) / 2, (b - a) / 2; assert dep < 40
        Tm = [T(k, mid) for k in range(n)]; dTm = [dT(k, mid) for k in range(n)]
        def low(co):                             # lower bound of sum co[k] T_k on [a,b], all co[k] >= 0
            return sum(co[k] * Tm[k] for k in range(n)) - abs(sum(co[k] * dTm[k] for k in range(n))) * h - sum(co[k] * F(k * k * (k * k - 1), 3) for k in range(n)) * h * h / 2
        A = [max(F(0), low([F(1)] + [2 * ck[k] for k in range(1, n)])), low([F(m * m)] + [2 * ck[k] * v2[k] for k in range(1, n)])]
        neg = [F(0)] * n
        for k in range(1, n):
            af, bf = mp.mpf(a.numerator) / a.denominator, mp.mpf(b.numerator) / b.denominator
            inside = any(af - mp.mpf(10) ** -40 <= q <= bf + mp.mpf(10) ** -40 for q in mins[k])
            lo = F(-1) if inside else min(T(k, a), T(k, b)); neg[k] = max(F(0), -lo)
        A += [m ** (2 * i) - 2 * sum(ck[k] * v2[k] * de[k] ** (i - 1) * neg[k] for k in range(1, n)) for i in range(2, 8)]
        ok = False
        if A[1] > 0 and A[7] >= 0:
            i0 = 0 if A[0] > 0 else 1
            if min(A) >= 0: ok = True; used['nonneg'] += 1
            else:
                D = 2 ** 40; co = [F((x * D).__floor__(), D) / factorial(2 * i) for i, x in enumerate(A)][i0:]      # rounded down
                if co[0] > 0:
                    P = sp.Poly([sp.Rational(x.numerator, x.denominator) for x in reversed(co)], t)
                    if P.LC() > 0 and P.count_roots(0, None) == 0: ok = True; used['roots'] += 1
        if ok: cells += 1; deep = max(deep, dep)
        else: todo += [(a, mid, dep + 1), (mid, b, dep + 1)]
    return cells, deep, used
for n in (3, 4, 5, 6, 7, 8, 9, 10):
    v2 = [None] + [F((n - 1 - k) ** 2) for k in range(1, n)]
    if n == 10: v2[2], v2[4], v2[6] = F(62), F(33), F(23)
    s = time.time(); r = run(n, v2); print('n =', n, 'intervals, depth, kind of test:', *r, f'{time.time() - s:.1f} s', flush=True)

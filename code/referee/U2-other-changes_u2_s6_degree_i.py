# Own check of Prop. 8.5(i) for n = 9, 10 (W > 0), independent of code/check_proof.py: exact rational arithmetic,
# enclosure of T_k(x) on [a,b] by the exact Taylor form at the midpoint, positivity in t = tau^2 by exact subdivision/real root counting.
import time
from fractions import Fraction as F
from math import factorial
import sympy as sp
t0 = time.time()
def cheb(m):
    T = [[1], [0, 1]]
    for k in range(2, m + 1):
        a = [0] + [2 * v for v in T[-1]]
        for i, v in enumerate(T[-2]): a[i] -= v
        T.append(a)
    return T
def taylor(p, c):                       # coefficients of p(c+h) in h, exact
    p = [F(v) for v in p]; n = len(p)
    for i in range(n):
        for j in range(n - 2, i - 1, -1): p[j] += c * p[j + 1]
    return p
def lower(p, a, b):                     # exact lower bound of p on [a,b]
    c = (a + b) / 2; h = (b - a) / 2; q = taylor(p, c); lo = q[0]; hp = F(1)
    for i in range(1, len(q)):
        hp *= h
        lo -= abs(q[i]) * hp if i % 2 else (max(-q[i], F(0)) * hp)
    return lo
X = sp.symbols('X')
def positive(co):                       # sum co[i] t^i > 0 for all t > 0 (co rational)
    while co and co[-1] == 0: co = co[:-1]
    if not co: return False
    while co[0] == 0: co = co[1:]
    if co[-1] <= 0 or co[0] <= 0: return False
    if min(co) >= 0: return True
    P = sp.Poly([sp.Rational(v.numerator, v.denominator) for v in reversed(co)], X)
    return P.count_roots(0, None) == 0
def run(n, v2, IM=8):
    m = n - 1; c = [F(n - k, n) for k in range(n)]; d2 = [F((m - k) ** 2) for k in range(n)]
    dl = [None] + [d2[k] * (2 - d2[k] / v2[k]) if d2[k] else F(0) for k in range(1, n)]
    assert all(v2[k] >= d2[k] for k in range(1, n)) and all(x <= m * m for x in dl[1:])
    T = cheb(m); Fn = [F(0)] * n; P1 = [F(0)] * n; Fn[0] = F(1); P1[0] = F(m * m)
    for k in range(1, n):
        for i, w in enumerate(T[k]): Fn[i] += 2 * c[k] * w; P1[i] += 2 * c[k] * v2[k] * w
    todo = [(F(-1), F(1))]; cells = 0; mind = F(2)
    while todo:
        a, b = todo.pop(); assert b - a > F(1, 2 ** 40), (n, float(a))
        neg = [F(0)] + [max(F(0), -lower(T[k], a, b)) for k in range(1, n)]
        A = [max(F(0), lower(Fn, a, b)), lower(P1, a, b)] + [F(m) ** (2 * i) - 2 * sum(c[k] * v2[k] * dl[k] ** (i - 1) * neg[k] for k in range(1, n)) for i in range(2, IM + 1)]
        ok = A[1] > 0 and A[IM] >= 0 and positive([x / factorial(2 * i) for i, x in enumerate(A)])
        if ok: cells += 1; mind = min(mind, b - a)
        else: todo += [(a, (a + b) / 2), ((a + b) / 2, b)]
    return cells, mind
for n, v2 in ((8, None), (9, None), (10, [None] + [F(x) for x in (64, 62, 36, 33, 16, 23, 4, 1, 0)])):
    if v2 is None: v2 = [None] + [F((n - 1 - k) ** 2) for k in range(1, n)]
    cells, mind = run(n, v2)
    print(f'n={n}: W>0 for all tau>0 and all theta: {cells} cells, smallest length {mind}; {time.time()-t0:.1f}s', flush=True)
# n = 10, v_k = m-k, theta = pi, tau^2 = 17/50: W < 0 (exact upper bound by 40 terms and a geometric estimate of the rest)
n = 10; m = 9; c = [F(n - k, n) for k in range(n)]; x = F(17, 50); W = 1 + 2 * sum(c[k] * (-1) ** k for k in range(1, n)) + x / 2 * (m * m + 2 * sum(c[k] * (m - k) ** 2 * (-1) ** k for k in range(1, n)))
for i in range(2, 41): W += x ** i / F(factorial(2 * i)) * (F(m) ** (2 * i) - 2 * sum(c[k] * F(m - k) ** (2 * i) for k in range(1, n, 2)))
W += 2 * x ** 41 * F(m) ** 82 / factorial(82)
print('n=10, v_k=9-k, theta=pi, tau^2=17/50: W <=', float(W))
assert W < 0

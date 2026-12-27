# Checker L7: refined pair test for the systems E_k(x) = sum_j x_j^k g_k(|x_j|^2), deg g_k <= n-1-k, nonnegative coefficients.
# Statement proved with this script: for n <= 9 every zero x != 0 is a regular n-gon.
#
# Notation: m = n-1, c_k = 1-k/n, d_k = m-k, r = e^t, f_k(r) = r^k g_k(r^2) = r^m phi_k(t); phi_k is a combination of e^{jt}, |j| <= d_k,
# with nonnegative coefficients.
# (a) Identity. For all functions u_k and all weights: if sum_j f_k(r_j) e^{ik th_j} = 0 for k = 1..m, all r_j > 0, w(r) = r^m, then
#       sum_{i<j} 2 w_i w_j V*_{ij} = - 2 sum_k c_k |sum_j f_k(r_j) u_k(r_j) e^{ik th_j}|^2 <= 0,
#       V* = cosh(m tau) + sum_k c_k F_k cos(k theta),   F_k = phi/phi' + phi'/phi + phi phi' (u-u')^2   (phi = phi_k(t), phi' = phi_k(s), ...).
# (b) Bounds. With u_k' = sqrt(d_k^2 phi_k^2 - phi_k'^2)/phi_k^2 one has  2 + d_k^2 tau^2 <= F_k <= 2 cosh(d_k tau),  tau = |t-s|.
#     (proof in the report: hyperbolic plane; a curve of constant speed d_k with geodesic curvature between 0 and 1)
# (c) Hence V* >= W(tau,theta) = F_n(theta) + (tau^2/2) P_1(theta) + sum_{i>=2} tau^{2i}/(2i)! P_i(theta),
#       P_1 = m^2 + 2 sum c_k d_k^2 cos(k theta),   P_i = m^{2i} - 2 sum_k c_k d_k^{2i} max(0, -cos(k theta)).
# This script tests (a), (b) numerically and proves W > 0 for tau > 0, 5 <= n <= 9, in exact rational arithmetic.
# It also shows W < 0 at one point for n = 10: there the estimate (b) is not sufficient any more.
import math, random, time
from fractions import Fraction as Fr

t0 = time.time()
rng = random.Random(20261227)

# ---------------------------------------------------------------- (a) identity, for arbitrary data (with the terms E_k that vanish for solutions)
def identity_defect(n):
    m = n - 1
    r = [math.exp(rng.uniform(-.5, .5)) for _ in range(n)]
    th = [rng.uniform(0, 2 * math.pi) for _ in range(n)]
    f = [[math.exp(rng.uniform(-1, 1)) for _ in range(n)] for _ in range(m + 1)]
    u = [[rng.uniform(-2, 2) for _ in range(n)] for _ in range(m + 1)]
    w = [x ** m for x in r]
    c = [1 - k / n for k in range(n)]
    left = 0.0
    for i in range(n):
        for j in range(i + 1, n):
            V = .5 * (w[i] / w[j] + w[j] / w[i])
            for k in range(1, m + 1):
                a, b = f[k][i] / w[i], f[k][j] / w[j]
                V += c[k] * (a / b + b / a + a * b * (u[k][i] - u[k][j]) ** 2) * math.cos(k * (th[i] - th[j]))
            left += 2 * w[i] * w[j] * V
    right = 0.0
    for k in range(1, m + 1):
        e = [complex(math.cos(k * t), math.sin(k * t)) for t in th]
        E = sum(f[k][j] * e[j] for j in range(n))
        U = sum(f[k][j] * u[k][j] * e[j] for j in range(n))
        A = sum(w[j] ** 2 / f[k][j] * e[j] for j in range(n))
        B = sum(f[k][j] * u[k][j] ** 2 * e[j] for j in range(n))
        right += c[k] * (2 * (E * A.conjugate()).real + 2 * (E * B.conjugate()).real - 2 * abs(U) ** 2)
    return abs(left - right) / (1 + abs(left))

print('(a) identity with random data, n = 3..9: largest relative defect %.1e' % max(identity_defect(n) for n in range(3, 10) for _ in range(20)))

# ---------------------------------------------------------------- (b) bounds for F_k, numerically
def F_value(co, ex, d, t, s, N=400):
    def ph(x): return sum(a * math.exp(j * x) for a, j in zip(co, ex))
    def dph(x): return sum(a * j * math.exp(j * x) for a, j in zip(co, ex))
    def up(x):
        p = ph(x); return math.sqrt(max(0.0, d * d * p * p - dph(x) ** 2)) / p ** 2
    h = (t - s) / N
    U = h / 3 * (up(s) + up(t) + 4 * sum(up(s + (2 * i + 1) * h) for i in range(N // 2)) + 2 * sum(up(s + 2 * i * h) for i in range(1, N // 2)))
    a, b = ph(t), ph(s)
    return a / b + b / a + a * b * U * U

lo = hi = 1e9
for _ in range(1500):
    d = rng.randint(1, 8)
    ex = list(range(-d, d + 1, 2))
    co = [rng.random() ** 3 * math.exp(rng.uniform(-3, 3)) if rng.random() < .7 else 0.0 for _ in ex]
    if sum(co) == 0: co[rng.randrange(len(co))] = 1.0
    s = rng.uniform(-1, 1); tau = rng.uniform(.02, 2.5 / d)
    F = F_value(co, ex, d, s + tau, s)
    lo = min(lo, (F - 2 - (d * tau) ** 2) / (d * tau) ** 2)
    hi = min(hi, (2 * math.cosh(d * tau) - F) / (d * tau) ** 2)
print('(b) 1500 random phi: min (F-2-d^2tau^2)/(d tau)^2 = %.1e,  min (2cosh(d tau)-F)/(d tau)^2 = %.1e  (>= 0 up to quadrature errors)' % (lo, hi))

for n in (5, 7, 9):                                                   # V* for actual systems (random phi_k, extreme ones included)
    m, low, gap = n - 1, 9.0, 9.0
    for _ in range(200):
        tau = rng.uniform(.1, 7.0) / m; F = [0.0]
        for k in range(1, n):
            d = m - k; ex = list(range(-d, d + 1, 2)); mode = rng.randrange(4)
            if mode == 0: co = [rng.random() ** 4 for _ in ex]
            elif mode == 1: co = [0.0] * len(ex); co[rng.choice((0, -1))] = 1.0
            elif mode == 2: co = [1.0 if 2 * i in (d - d % 2, d + d % 2) else 0.0 for i in range(len(ex))]
            else: co = [math.exp(2 * rng.gauss(0, 1)) if rng.random() < .5 else 1e-3 for _ in ex]
            F.append(F_value(co, ex, d, tau / 2, -tau / 2, 200))
        for i in range(181):
            C = [math.cos(k * math.pi * i / 180) for k in range(n)]
            V = math.cosh(m * tau) + sum((1 - k / n) * F[k] * C[k] for k in range(1, n))
            W = math.cosh(m * tau) + sum((1 - k / n) * C[k] * (2 + ((m - k) * tau) ** 2 if C[k] >= 0 else 2 * math.cosh((m - k) * tau)) for k in range(1, n))
            low = min(low, V / (math.cosh(m * tau) - 1)); gap = min(gap, (V - W) / math.cosh(m * tau))
    print('    n = %d, 200 random systems: min V*/(cosh m tau - 1) = %.4f, min (V*-W)/cosh m tau = %.1e' % (n, low, gap))

# ---------------------------------------------------------------- (c) proof of W > 0 in exact arithmetic; variable c = cos(theta), x = tau^2
def cheb(m, c):
    T = [Fr(1), c]
    for k in range(2, m + 1): T.append(2 * c * T[-1] - T[-2])
    return T

def poly_positive(A0, A1, A2, A3, A4):
    """A0 >= 0, A3, A4 >= 0. Proves A0 + A1 x/2 + A2 x^2/24 + A3 x^3/720 + A4 x^4/40320 > 0 for all x > 0, or returns False."""
    if A1 <= 0: return False
    if A2 >= 0: return True
    A, B, C, D = A1 / 2, -A2 / 24, A3 / 720, A4 / 40320
    if B * B < 4 * A * C: return True
    if C == 0: return False
    # x <= A/B: A x - B x^2 >= 0 and C x^3 > 0.  x >= B/C: C x^3 - B x^2 >= 0 and A x > 0.  In between: bisection.
    stack = [(A / B, B / C, 0)]
    while stack:
        x0, x1, dep = stack.pop()
        if x0 >= x1: continue
        if A0 + A * x0 - B * x1 * x1 + C * x0 ** 3 + D * x0 ** 4 > 0: continue
        if dep > 14: return False
        xm = (x0 + x1) / 2
        xm = Fr(round(xm * 2 ** 40), 2 ** 40)
        stack += [(x0, xm, dep + 1), (xm, x1, dep + 1)]
    return True

def prove(n):
    m = n - 1
    c = [Fr(n - k, n) for k in range(n)]
    d = [m - k for k in range(n)]
    K2 = [Fr(k * k * (k * k - 1), 3) for k in range(n)]            # max |T_k''| on [-1,1]
    MF = sum(2 * c[k] * K2[k] for k in range(1, n))
    M1 = sum(2 * c[k] * d[k] ** 2 * K2[k] for k in range(1, n))
    cells, deepest = 0, 0
    cache = {}
    def T(x):
        if x not in cache: cache[x] = cheb(m, x)
        return cache[x]
    todo = [(Fr(i, 16), Fr(i + 1, 16), 0) for i in range(-16, 16)]
    while todo:
        a, b, dep = todo.pop()
        Ta, Tb, h = T(a), T(b), (b - a) ** 2 / 8                     # |T_k - linear interpolation| <= K2[k]*h on [a,b]
        F = lambda S: 1 + 2 * sum(c[k] * S[k] for k in range(1, n))
        G = lambda S: m * m + 2 * sum(c[k] * d[k] ** 2 * S[k] for k in range(1, n))
        A0 = max(Fr(0), min(F(Ta), F(Tb)) - MF * h)                  # the Fejer kernel is >= 0
        A1 = min(G(Ta), G(Tb)) - M1 * h
        neg = [Fr(0)] + [max(Fr(0), max(-Ta[k], -Tb[k]) + K2[k] * h) for k in range(1, n)]
        P = [m ** (2 * i) - 2 * sum(c[k] * d[k] ** (2 * i) * neg[k] for k in range(1, n)) for i in range(5)]
        # P_i/m^{2i} is nondecreasing in i, so P_3 >= 0 on the cell gives P_i >= 0 for all i >= 3
        if P[3] >= 0 and P[4] >= 0 and poly_positive(A0, A1, P[2], P[3], P[4]):
            cells += 1; deepest = max(deepest, dep); continue
        if dep > 20: return False, cells, deepest
        mid = (a + b) / 2
        todo += [(a, mid, dep + 1), (mid, b, dep + 1)]
    return True, cells, deepest

for n in range(3, 10):
    t1 = time.time()
    ok, cells, deep = prove(n)
    print('(c) n = %d: W > 0 for all tau > 0 and all theta: %s  (%d cells in cos theta, smallest length 2^-%d, exact arithmetic, %.1f s)' % (n, 'PROVED' if ok else 'NOT PROVED', cells, 4 + deep, time.time() - t1))

# hand proof for n <= 7: P_1 >= 0 (convex coefficients) and P_2 > 0 for all theta
for n in range(3, 10):
    m = n - 1
    q = [0] + [2 * Fr(n - k, n) * Fr(m - k, m) ** 4 for k in range(1, n)]
    b1 = float(q[1] + sum(q[3:]))                                      # cos 2theta >= 0
    b2 = float(q[1]) * math.sqrt(.5) + float(q[2] + sum(q[3:]))        # cos 2theta < 0, |cos theta| < 1/sqrt 2
    print('    n = %d: 1 - P_2/m^4 <= max(%.4f, %.4f)%s' % (n, b1, b2, '  -> P_i > 0 for all i >= 2, proof without computer' if max(b1, b2) < 1 else ''))

# n = 10, theta = pi: upper bound for W at a rational point x = tau^2
n, m = 10, 9
c = [Fr(n - k, n) for k in range(n)]
best = None
for num in range(10, 40):
    x = Fr(num, 100)
    val, fac = Fr(0), 1
    for i in range(0, 30):
        fac = 1 if i == 0 else fac * (2 * i - 1) * (2 * i)
        if i <= 1: P = m ** (2 * i) + 2 * sum(c[k] * (m - k) ** (2 * i) * (-1) ** k for k in range(1, n))
        else: P = m ** (2 * i) - 2 * sum(c[k] * (m - k) ** (2 * i) for k in range(1, n, 2))
        val += P * x ** i / fac
    tail = (m * m * x) ** 30 / math.factorial(60) * 2
    if best is None or val + tail < best[0]: best = (val + tail, x)
print('(d) n = 10, theta = pi, tau^2 = %s: W <= %.4f < 0; the bounds (b) alone are not sufficient for n = 10' % (best[1], float(best[0])))
print('time %.1f s' % (time.time() - t0))

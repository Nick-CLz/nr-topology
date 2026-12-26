"""A5-chain, part 8: NUMERICAL (60 digits) test of the stability inequality that the chain gives for every n (formula (9), Section 1.6 of referee/A5-chain.md).

For x != 0, H >= 0, delta = max S - min S on |z|=1, N = {r_j > 0}, n' = |N|:
   (n-n') sum_N r_i^{2m} + sum_pairs { 2 (r_i r_j)^m F_n(th_i-th_j) + (f_0(r_i)-f_0(r_j)) (r_i^{2m}/f_0(r_i) - r_j^{2m}/f_0(r_j)) }
        <=  delta * sum_{k=1}^m (c_k / C(m,k)) sum_N r_i^k .
delta is replaced by the oscillation on a finite grid, which is <= delta: a pass is therefore conservative.
Also printed: the smallest quotient right/left, and the behaviour at regular polygons (both sides 0) and near them (left = O(eps^2), right = O(eps)).
"""
import random
import time
from math import comb
from mpmath import mp, mpf

mp.dps = 60
T0 = time.time()
random.seed(7)


def f0(r, H, m):
    return mp.fsum(mp.factorial(m) / (mp.factorial(b) ** 2 * mp.factorial(m - 2 * b)) * r ** (2 * b) * (H + 1 + r * r) ** (m - 2 * b)
                   for b in range(m // 2 + 1))


def sides(xs, H):
    n = len(xs)
    m = n - 1
    r = [abs(x) for x in xs]
    th = [mp.arg(x) if x != 0 else mpf(0) for x in xs]
    N = [i for i in range(n) if r[i] > 0]
    S = [mp.fsum((H + abs(mp.expjpi(2 * mpf(p) / (8 * n)) - x) ** 2) ** m for x in xs) for p in range(8 * n)]
    delta = max(S) - min(S)
    F = {i: f0(r[i], H, m) for i in N}
    left = (n - len(N)) * mp.fsum(r[i] ** (2 * m) for i in N)
    for a in range(len(N)):
        for b in range(a):
            i, j = N[a], N[b]
            d = th[i] - th[j]
            Fn = 1 + 2 * mp.fsum((1 - mpf(k) / n) * mp.cos(k * d) for k in range(1, m + 1))
            left += 2 * (r[i] * r[j]) ** m * Fn + (F[i] - F[j]) * (r[i] ** (2 * m) / F[i] - r[j] ** (2 * m) / F[j])
    fac = mp.fsum((1 - mpf(k) / n) / comb(m, k) * mp.fsum(r[i] ** k for i in N) for k in range(1, m + 1))
    return left, delta * fac


worst = None
cnt = 0
while time.time() - T0 < 25:
    n = random.choice([2, 3, 4, 5, 6, 7, 9, 12])
    H = mpf(random.choice([0, 0, 0.1, 1, 10]))
    kind = random.choice(['gauss', 'near', 'origin', 'repeat', 'shells'])
    if kind == 'near':
        rad = mp.exp(random.uniform(-2, 2))
        eps = mpf(10) ** random.uniform(-6, -0.3)
        xs = [rad * mp.expjpi(2 * mpf(j) / n) * (1 + eps * mp.mpc(random.gauss(0, 1), random.gauss(0, 1))) for j in range(n)]
    elif kind == 'shells':
        xs = [mpf(random.choice([1, 1.3])) * mp.expjpi(random.uniform(0, 2)) for _ in range(n)]
    else:
        sc = mp.exp(random.uniform(-2, 2))
        xs = [sc * mp.mpc(random.gauss(0, 1), random.gauss(0, 1)) for _ in range(n)]
        if kind == 'origin':
            xs[0] = mp.mpc(0)
        if kind == 'repeat':
            xs[1] = xs[0]
    L, R = sides(xs, H)
    assert L > 0 and L <= R, (n, H, kind, L, R)
    q = R / L
    if worst is None or q < worst[0]:
        worst = (q, n, float(H), kind)
    cnt += 1
print('stability inequality: %d random configurations, no violation; smallest right/left = %s at n=%d H=%g (%s)' % (cnt, mp.nstr(worst[0], 5), worst[1], worst[2], worst[3]))
for n in (3, 5, 8):
    for eps in ('0', '1e-3', '1e-6'):
        xs = [mpf('1.7') * mp.expjpi(2 * mpf(j) / n + mpf('0.1')) * (1 + (mpf(eps) if j == 0 else 0)) for j in range(n)]
        L, R = sides(xs, mpf(0))
        print('   regular %d-gon, one radius perturbed by %s: left %s, right %s' % (n, eps, mp.nstr(L, 4), mp.nstr(R, 4)))
print('DONE %.0f s' % (time.time() - T0))

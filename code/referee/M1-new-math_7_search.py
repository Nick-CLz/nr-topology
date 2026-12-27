"""Checker M1-new-math, script 7: an attempt to refute Remark rem:degree by a search over the points, with the best possible coefficients.

For given points x_j = r_j e^{i t_j} and given exponents e_1 < e_2 < ... there are coefficients c_i >= 0, not all 0, with
sum_j x_j^k g_k(|x_j|^2) = 0, g_k(u) = sum_i c_i u^{e_i}, if and only if 0 lies in the convex hull of the vectors
v_i = sum_j r_j^{k+2e_i} e^{i k t_j} / sum_j r_j^{k+2e_i}.   Margin M_k = max_{|d|=1} min_i d.v_i: M_k <= 0 if and only if such coefficients exist
(M_k is the distance of 0 from the hull if M_k > 0). F = max_k M_k. A point x that is not a regular n-gon and has F <= 0 is an irregular zero.

Many independent chains minimise F/dist and F/dist^2, where dist is the distance from the regular n-gons (|x|^2 = n).
Test: exponents 0,...,n-1-k (the degree bound of the remark), n = 3, 4, 5: the minimum of F/dist must stay away from 0.
Control: n = 5, exponents 0, 170, 3000 for all k (no degree bound): by Theorem thm:limits(ii) irregular zeros exist. Those of the construction are symmetric
under conjugation; then all v_i are real and F = 0 exactly. So the chains must come to F/dist -> 0 at a positive distance from the pentagons.
Structured starts: angles near those of the construction in part (ii), moduli on three scales (used for half of the chains of the test with n = 5, too).
"""
import os
for v in ("OMP_NUM_THREADS", "VECLIB_MAXIMUM_THREADS", "OPENBLAS_NUM_THREADS"):
    os.environ.setdefault(v, "1")
import time
from itertools import permutations
import numpy as np
from scipy.optimize import nnls

T0 = time.time()
rng = np.random.default_rng(20261227)


def vectors(lr, th, k, e):
    ex = (k + 2.0 * np.asarray(e))[None, :, None] * (lr - lr.max(1, keepdims=True))[:, None, :]
    A = np.exp(ex)
    return (A * np.exp(1j * k * th)[:, None, :]).sum(-1) / A.sum(-1)


def margin(v):
    """max over unit d of min_i Re(conj(d) v_i); the maximum is attained at d = v_i/|v_i| or where two of the values agree"""
    C, I = v.shape
    c = [v / (np.abs(v) + 1e-300)]
    for i in range(I):
        for j in range(i):
            d = v[:, i] - v[:, j]
            d = 1j * d / (np.abs(d) + 1e-300)
            c += [d[:, None], -d[:, None]]
    c = np.concatenate(c, 1)
    return (c.conj()[:, :, None] * v[:, None, :]).real.min(-1).max(-1)


def F(lr, th, expo):
    return np.max([margin(vectors(lr, th, k, expo[k])) for k in expo], axis=0)


def dist(lr, th, P):
    n = lr.shape[1]
    x = np.exp(lr - lr.max(1, keepdims=True) + 1j * th)
    x *= np.sqrt(n) / np.linalg.norm(x, axis=1)[:, None]
    return np.sqrt(np.maximum(n - (np.abs(x @ P.conj().T) ** 2).max(1) / n, 0))


def chains(n, expo, C, number_of_steps, start):
    P = np.exp(2j * np.pi * np.array([(0,) + p for p in permutations(range(1, n))]) / n)
    lr, th = start(C)
    pw = np.where(np.arange(C) % 2 == 0, 1, 2)

    def obj(a, b):
        f, d = F(a, b, expo), dist(a, b, P)
        return np.where(d > 1e-3, f / np.maximum(d, 1e-9) ** pw, np.inf), f, d
    g, f, d = obj(lr, th)
    sg = np.full(C, .2)
    for _ in range(number_of_steps):
        z = rng.normal(size=(2, C, n)) * sg[None, :, None] * (rng.random((2, C, n)) < .5)
        # moduli are changed on a multiplicative scale (they can be nearly equal or very different)
        lr2 = lr + z[0] * np.maximum(np.ptp(lr, axis=1, keepdims=True), 1e-6)
        th2 = th + z[1]
        g2, f2, d2 = obj(lr2, th2)
        ok = g2 < g
        lr[ok], th[ok], g[ok], f[ok], d[ok] = lr2[ok], th2[ok], g2[ok], f2[ok], d2[ok]
        sg = np.clip(np.where(ok, sg * 1.6, sg * .93), 1e-7, 1.0)
    return lr, th, g, f, d, pw


def anystart(n, lo, hi):
    def s(C):
        lr = rng.normal(0, 1, (C, n)) * 10 ** rng.uniform(lo, hi, (C, 1))
        th = rng.uniform(0, 2 * np.pi, (C, n))
        near = rng.random(C) < .5
        th[near] = np.argsort(rng.random((C, n)), 1)[near] * 2 * np.pi / n + rng.normal(0, .3, (near.sum(), n))
        return lr, th
    return s


def structured(la, lb):
    """n = 5: angles near +-t_1, +-t_2, 180 degrees as in the construction of part (ii), moduli on three scales, the outer points first"""
    def s(C):
        t1, t2 = np.pi / 5 + .15 * rng.random(C), 3 * np.pi / 5 - .15 * rng.random(C)
        th = np.stack([t1, -t1, t2, -t2, np.full(C, np.pi)], 1) + rng.normal(0, .02, (C, 5))
        a = 10 ** rng.uniform(*la, C)
        b = a * 10 ** rng.uniform(*lb, C)
        return np.stack([0 * a, 0 * a, -a, -a, -b], 1) * (1 + rng.normal(0, .05, (C, 5))), th
    return s


def both(s1, s2):
    def s(C):
        a, b = s1(C // 2), s2(C - C // 2)
        return np.concatenate([a[0], b[0]]), np.concatenate([a[1], b[1]])
    return s


# exactness of the margin: comparison with a fine grid of directions
v = rng.normal(size=(2000, 4)) + 1j * rng.normal(size=(2000, 4))
v[::2] += 1.0
g = np.exp(1j * np.linspace(0, 2 * np.pi, 7201))
print("margin against 7201 directions: largest difference %.1e" % np.abs(margin(v) - (g.conj()[None, :, None] * v[:, None, :]).real.min(-1).max(-1)).max())

for n, C, steps in ((3, 600, 2000), (4, 600, 2000), (5, 600, 5000)):
    expo = {k: list(range(n - k)) for k in range(1, n)}
    st = anystart(n, -1.5, .3)
    lr, th, gg, f, d, pw = chains(n, expo, C, steps, st if n < 5 else both(st, structured((-1.5, .2), (.2, 1.3))))
    print("n=%d, degrees <= n-1-k: %d chains, %d steps: smallest F/dist %.4f, smallest F/dist^2 %.4f, number with F <= 0: %d"
          % (n, C, steps, (f / d).min(), (f / d ** 2).min(), (f <= 0).sum()), flush=True)

n = 5
E = [0, 170, 3000]
expo = {k: E for k in range(1, 5)}
P5 = np.exp(2j * np.pi * np.array([(0,) + p for p in permutations(range(1, 5))]) / 5)
for name, st, steps in (("random starts", anystart(n, -4, -.5), 2000), ("structured starts", structured((-4, -2.5), (.4, 2)), 8000)):
    lr, th, gg, f, d, pw = chains(n, expo, 300, steps, st)
    far = np.where(d > .05)[0]
    i = far[np.argmin((f / d)[far])]
    print("control n=5, exponents %s for all k, %s: 300 chains, %d steps: smallest F/dist at distance > 0.05 from the pentagons: %.1e (F = %.1e, dist = %.3f)"
          % (E, name, steps, (f / d)[i], f[i], d[i]), flush=True)
# the zeros of the construction are symmetric under conjugation: symmetrise the end points of all chains and test them exactly
hits = []
for i in np.where(d > .05)[0]:
    o = np.argsort(-lr[i])
    a, l = th[i][o], (lr[i] - lr[i].max())[o]
    a = np.angle(np.exp(1j * (a - a[4] - np.pi)))     # the single innermost point at 180 degrees
    if a[0] * a[1] > 0 or a[2] * a[3] > 0:
        continue
    t1, t2 = (abs(a[0]) + abs(a[1])) / 2, (abs(a[2]) + abs(a[3])) / 2
    ths = np.array([[t1, -t1, t2, -t2, np.pi]])
    lrs = np.array([[0, 0, (l[2] + l[3]) / 2, (l[2] + l[3]) / 2, l[4]]])
    V = [vectors(lrs, ths, k, E)[0].real for k in range(1, 5)]
    m = min(min(v.max(), -v.min()) for v in V)        # > 0: both signs for every k, so positive coefficients exist
    if m > 0:
        hits.append((m, np.degrees(t1), np.degrees(t2), lrs[0, 2], lrs[0, 4], dist(lrs, ths, P5)[0], F(lrs, ths, expo)[0]))
hits.sort(reverse=True)
print("   symmetrised end points that are irregular zeros for suitable positive coefficients (both signs for k = 1,...,4): %d of 300" % len(hits))
if hits:
    print("   the best one: angles +-%.2f, +-%.2f, 180; log-moduli 0, %.6f, %.6f (three different moduli, as Remark rem:twomoduli requires);" % hits[0][1:5])
    print("                 smallest one-sided value %.1e, distance from the pentagons %.3f, F = %.1e" % (hits[0][0], hits[0][5], hits[0][6]))
print("total %.1f s" % (time.time() - T0))

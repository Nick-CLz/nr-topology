"""Checker L4, part 7: an exploration, not a check of a claim (the draft says that the question is open).

Is Theorem thm:limits(ii) true with polynomials g_k of degree <= n-1-k (nonnegative coefficients)?  For a given x this is a
question about the numbers S_i(k) = sum_j x_j^k |x_j|^{2i}, 0 <= i <= n-1-k: zero must be a combination with nonnegative
coefficients, not all zero.  Only configurations x which are symmetric under complex conjugation are searched (a conjugate pairs, b real points);
then the S_i(k) are real, S_0(n-1) = 0 is one equation (solved for one radius), and for k <= n-2 both signs must occur.
Reported is the largest value found of  min_k min(max_i S_i, -min_i S_i)/max_i |S_i|  (positive = example).
Second table: the same with one bound P for the degrees of all g_k, for n = 5 and x near the configurations of the draft.
"""
import os
for v in ("OMP_NUM_THREADS", "VECLIB_MAXIMUM_THREADS", "OPENBLAS_NUM_THREADS"):
    os.environ.setdefault(v, "1")
import time
import numpy as np

T0 = time.time()
rng = np.random.default_rng(12)


def ratio(par, a, sg, n):
    N, b = len(par), len(sg)
    L = a + b
    ang = np.hstack([par[:, :a], np.broadcast_to(np.where(np.array(sg) > 0, 0, np.pi), (N, b))])
    m = np.array([2.0] * a + [1.0] * b)
    lr = np.zeros((N, L))
    lr[:, 1:] = par[:, a:]
    c = m * np.cos((n - 1) * ang)
    q = -(c[:, 1:] * np.exp((n - 1) * lr[:, 1:])).sum(1) / np.where(np.abs(c[:, 0]) < 1e-9, 1e-9, c[:, 0])
    bad = q <= 1e-12
    lr[:, 0] = np.log(np.where(bad, 1, q)) / (n - 1)
    lr -= lr.max(1)[:, None]
    out = np.full(N, np.inf)
    for k in range(1, n - 1):
        p = np.arange(n - k)
        w = np.exp(lr[:, :, None] * (k + 2 * p)[None, None, :])
        S = ((m * np.cos(k * ang))[:, :, None] * w).sum(1) / (m[None, :, None] * w).sum(1)
        out = np.minimum(out, np.minimum(S.max(1), -S.min(1)) / np.abs(S).max(1))
    out[bad] = -1
    return out


def climb(fun, par, scale, iters):
    f = fun(par)
    s = np.full(len(par), 0.3)
    for _ in range(iters):
        q = par + s[:, None] * scale * rng.standard_normal(par.shape) * (rng.random(par.shape) < 0.7)
        g = fun(q)
        b = g > f
        par[b], f[b] = q[b], g[b]
        s = np.clip(np.where(b, s * 1.4, s * 0.87), 1e-10, 2)
    i = np.argmax(f)
    return f[i], par[i]


print("degrees <= n-1-k:")
for n in range(4, 10):
    res = []
    for a in range(n // 2, 0, -1):
        b = n - 2 * a
        if b > 3:
            continue
        for q in range(b + 1):
            sg = [1] * q + [-1] * (b - q)
            N = 500
            par = np.hstack([rng.uniform(0, np.pi, (N, a)), rng.standard_normal((N, a + b - 1)) * np.exp(rng.uniform(-3, 0.5, (N, 1)))])
            f, best = climb(lambda x: ratio(x, a, sg, n), par, 1.0, 250)
            res.append((f, a, tuple(sg)))
    res.sort(reverse=True)
    print(f"   n={n}: best value {res[0][0]:+.3f} (pairs, real points {res[0][1:]}), {len(res)} types, [{time.time() - T0:.0f}s]", flush=True)


def uniform(par, P):
    """n = 5: pairs +-t1 (modulus 1), +-t2 (e^-a), point -1 (e^-b), exponents 0..P (a selection of 40)"""
    p = np.unique(np.round(np.concatenate([np.arange(6), np.geomspace(6, P, 34)]))).astype(float)
    lr = -np.stack([0 * par[:, 2], np.exp(par[:, 2]), np.exp(par[:, 3])], 1)
    ang = np.stack([par[:, 0], par[:, 1], np.full(len(par), np.pi)], 1)
    m = np.array([2.0, 2.0, 1.0])
    out = np.full(len(par), np.inf)
    for k in range(1, 5):
        w = np.exp(lr[:, :, None] * (k + 2 * p)[None, None, :])
        S = ((m * np.cos(k * ang))[:, :, None] * w).sum(1)
        out = np.minimum(out, np.minimum(S.max(1), -S.min(1)) / np.abs(S).max(1))
    return out


print("n=5, one bound P for all degrees, x = (e^{+-i t1}, r2 e^{+-i t2}, -r3):")
for P in (50, 100, 200, 400, 600, 800, 1000, 2000):
    N = 1500
    par = np.stack([np.radians(rng.uniform(34, 50, N)), np.radians(rng.uniform(98, 115, N)), np.log(rng.uniform(0.1, 5, N) / P), np.log(10 ** rng.uniform(-3.5, -1, N))], 1)
    f, best = climb(lambda x: uniform(x, P), par, np.array([0.1, 0.1, 0.5, 0.5]), 250)
    print(f"   P={P}: best value {f:+.4f}, angles {np.round(np.degrees(best[:2]), 2)}, 1-r2 = {1 - np.exp(-np.exp(best[2])):.1e}, 1-r3 = {1 - np.exp(-np.exp(best[3])):.1e}")
print(f"total time {time.time() - T0:.1f}s")

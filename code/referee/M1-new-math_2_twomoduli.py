"""Checker M1-new-math, script 2: Remark rem:twomoduli (a zero that is not a regular n-gon has at least three different nonzero moduli).

A  the facts used about M_Z, on random families Z (with repetitions): positive semidefinite, rank <= |Z|, trace n|Z|,
   tr M_Z^2 = n|Z|^2 + sigma >= n^2 |Z|, equality exactly if the vectors (z^a)_a are an orthogonal system
B  the chain of the remark for arbitrary numbers q_k > 1: tr(M_Z N) = n|Z||Z'| - sum q |p|^2 < 0, where N is the matrix that M_{Z'} would have to be;
   the smallest value of n|Z||Z'| - sigma is searched over the angles
C  direct search for a zero with two moduli (free angles, free q_k >= 1 + delta, |Z|+|Z'| <= n): the residual stays away from 0
D  the zero constructed in the proof of (ii) for n = 5, with 60 digits: number of different moduli, residuals
E  one modulus: Z with |Z| <= n and all power sums of orders 1..n-1 zero is a regular n-gon (Newton's identities, exact for n <= 8)
"""
import os
for v in ("OMP_NUM_THREADS", "VECLIB_MAXIMUM_THREADS", "OPENBLAS_NUM_THREADS"):
    os.environ.setdefault(v, "1")
import time
import numpy as np
import mpmath as mp
import sympy as sp
from scipy.optimize import least_squares

T0 = time.time()
rng = np.random.default_rng(4242)


def stamp(s):
    print("%s   [%.1f s]" % (s, time.time() - T0), flush=True)


def MZ(z, n):
    v = z[None, :] ** np.arange(n)[:, None]          # columns (z^a)_a
    return v @ v.conj().T


# ---------------------------------------------------------------- A
bad = 0
smallest = np.inf
for _ in range(20000):
    n = rng.integers(2, 10)
    q = rng.integers(1, n + 1)
    z = np.exp(1j * rng.uniform(0, 2 * np.pi, q))
    if rng.random() < .3:
        z = z[rng.integers(0, q, q)]                  # repetitions
    M = MZ(z, n)
    ev = np.linalg.eigvalsh(M)
    ent = np.array([[np.sum(z ** float(a - b)) for b in range(n)] for a in range(n)]) if _ < 300 else M
    t2 = np.sum(np.abs(M) ** 2)
    sigma = t2 - n * q * q
    bad += not (ev[0] > -1e-9 and np.linalg.matrix_rank(M, tol=1e-7) <= q and abs(np.trace(M) - n * q) < 1e-9
                and t2 >= n * n * q - 1e-7 and sigma >= n * q * (n - q) - 1e-7 and np.allclose(ent, M))
    smallest = min(smallest, (t2 - n * n * q) / (n * n * q))
print("A  20000 random families: violations %d, smallest (tr M^2 - n^2|Z|)/(n^2|Z|) = %.2e" % (bad, smallest))
for n in range(2, 9):                                 # equality for subsets of a regular n-gon
    z = np.exp(2j * np.pi * np.arange(n) / n)
    assert all(abs(np.sum(np.abs(MZ(z[:q], n)) ** 2) - n * n * q) < 1e-8 for q in range(1, n + 1))
print("A  equality tr M_Z^2 = n^2|Z| for subsets of a regular n-gon: confirmed, n = 2..8")

# ---------------------------------------------------------------- B
worst = -np.inf
for _ in range(40000):
    n = rng.integers(2, 10)
    a = rng.integers(1, n)
    b = rng.integers(1, n - a + 1)
    if rng.random() < .5:
        z = np.exp(2j * np.pi * rng.permutation(n)[:a] / n + 1j * rng.normal(0, 10 ** rng.uniform(-6, 0), a))
    else:
        z = np.exp(1j * rng.uniform(0, 2 * np.pi, a))
    p = np.array([np.sum(z ** k) for k in range(n)])
    q = 1 + 10 ** rng.uniform(-3, 1, n)
    d = np.arange(1, n)
    tr = n * a * b - 2 * np.sum((n - d) * q[1:] * np.abs(p[1:]) ** 2)           # tr(M_Z M_Z') if the equations held
    worst = max(worst, tr / (n * a * b))
print("B  40000 random (Z, q > 1, |Z'| <= n-|Z|): largest value of tr(M_Z M_Z')/(n|Z||Z'|) that the equations would force: %.3e (must be < 0)" % worst)
stamp("B done")


# ---------------------------------------------------------------- C
def search(n, a, b, delta, starts):
    best = np.inf
    K = np.arange(1, n)

    def f(v):
        z, y = np.exp(1j * v[:a]), np.exp(1j * v[a:a + b])
        q = 1 + delta + np.exp(np.clip(v[a + b:], -60, 60))
        r = (y[None, :] ** K[:, None]).sum(1) + q * (z[None, :] ** K[:, None]).sum(1)
        r = r / q
        return np.concatenate([r.real, r.imag])
    for _ in range(starts):
        v0 = np.concatenate([rng.uniform(0, 2 * np.pi, a + b), rng.normal(-1, 2, n - 1)])
        if rng.random() < .4:
            v0[:a + b] = 2 * np.pi * rng.permutation(n)[:a + b] / n + rng.normal(0, .1, a + b)
        r = least_squares(f, v0, max_nfev=60)
        best = min(best, np.abs(r.fun).max())
    return best


for n in range(3, 8):
    res = [(search(n, a, b, 0.05, 12), a, b) for a in range(1, n) for b in range(1, n - a + 1)]
    m = min(res)
    print("C  n=%d: %d pairs (|Z|,|Z'|) with sum <= n, q_k >= 1.05: smallest max-residual %.4f at (|Z|,|Z'|) = (%d,%d)" % (n, len(res), m[0], m[1], m[2]))
print("C  control, q_k >= 1 allowed to tend to 1 (delta = 0): n=5, (2,3): %.1e" % search(5, 2, 3, 0.0, 25))
stamp("C done")

# ---------------------------------------------------------------- D
mp.mp.dps = 60
n, M = 5, 2
eps = mp.mpf(1) / 20
t1, t2 = mp.pi / 5, 3 * mp.pi / 5
T1, T2 = t1 + eps * mp.sin(t2), t2 - eps * mp.sin(t1)
S = [[mp.e ** (1j * T1), mp.e ** (-1j * T1)], [mp.e ** (1j * T2), mp.e ** (-1j * T2)], [mp.mpc(-1)]]
N = 3
s = lambda l, k: mp.re(sum(z ** k for z in S[l]))
for a in (4, 8, 16, 32, 64):
    r = [mp.mpf(1)] + [mp.exp(-mp.mpf(a) ** (-2 * (N - l + 1)) / 2) for l in range(2, N + 1)]
    p = [a ** (2 * (N - j) + 1) for j in range(1, N)] + [0]
    Tt = {k: [sum(r[l] ** (k + 2 * pj) * s(l, k) for l in range(N)) for pj in p] for k in range(1, n)}
    if all(max(v) > 0 > min(v) for v in Tt.values()):
        break
print("D  n=5, eps=1/20: the construction works with a =", a, " exponents", p)
c = {}
for k, v in Tt.items():
    pos, neg = sum(x for x in v if x > 0), -sum(x for x in v if x < 0)
    c[k] = [neg if x > 0 else (pos if x < 0 else mp.mpf(1)) for x in v]
g = lambda k, u: sum(cj * u ** pj for cj, pj in zip(c[k], p))
x = [r[l] * z for l in range(N) for z in S[l]]
E = [sum(xj ** k * g(k, abs(xj) ** 2) for xj in x) for k in range(1, n)]
scale = [sum(abs(xj) ** k * g(k, abs(xj) ** 2) for xj in x) for k in range(1, n)]
print("D  all c_j(k) > 0:", all(min(v) > 0 for v in c.values()), " relative residuals:", [mp.nstr(abs(e) / q, 3) for e, q in zip(E, scale)])
mods = sorted({mp.nstr(abs(xj), 40) for xj in x})
print("D  number of different moduli: %d; log of the moduli: %s" % (len(mods), [mp.nstr(mp.log(v), 6) for v in r]))

# ---------------------------------------------------------------- E
z = sp.symbols("z")
for n in range(2, 9):
    e = [sp.Integer(1)]
    c0 = sp.symbols("c")
    P = [0] * n + [c0]                                # p_1 = ... = p_{n-1} = 0, p_n = c
    for k in range(1, n + 1):
        e.append(sp.expand(sum((-1) ** (i - 1) * e[k - i] * P[i] for i in range(1, k + 1)) / k))
    assert all(v == 0 for v in e[1:n]) and e[n] != 0
print("E  Newton: p_1 = ... = p_{n-1} = 0 for n numbers gives prod(X - z_j) = X^n +- e_n for n = 2..8: confirmed")
stamp("done")

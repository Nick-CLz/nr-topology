"""L2-small-n-first, script 6: Theorem thm:limits(i) tested on actual systems.

E_k(x) = sum_j x_j^k g_k(|x_j|^2), k = 1..n-1, with random nondecreasing g_k that are positive on (0,oo):
 polynomials with nonnegative coefficients (also of high degree), steep smooth steps, functions with g_k(0) = 0.
Zeros on the sphere |x| = rho are computed by a damped Gauss-Newton method from many random starting points; every
zero that is found is classified as regular n-gon or not.  Controls (a non-regular zero MUST be found):
 - n = 3 and n = 4 with functions g_k that are positive but not monotone;
 - n = 5 (part (ii)): admissible ordered weights at the directions constructed in the text.
"""
import os
for _v in ('OMP_NUM_THREADS', 'OPENBLAS_NUM_THREADS', 'VECLIB_MAXIMUM_THREADS', 'MKL_NUM_THREADS'):
    os.environ[_v] = '1'                              # one core
from fractions import Fraction
import numpy as np

rng = np.random.default_rng(2718281)


# ------------------------------------------------------------------ random nondecreasing functions with derivative
def make_g(rng, kind):
    if kind == 'poly':
        p = np.array([0, 1, 2, 3])
        c = rng.exponential(size=4) * (rng.random(4) < 0.7)
        if c[0] + c[1:].sum() == 0:
            c[0] = 1
        return p, c, None
    if kind == 'highpoly':
        p = np.array([0, 1, 4, 12, 40])
        c = rng.exponential(size=5) * 10.0 ** rng.uniform(-2, 2, 5) * (rng.random(5) < 0.7)
        if c.sum() == 0:
            c[1] = 1
        return p, c, None
    if kind == 'step':                                   # eps + sum of steep logistic steps
        m = 3
        return None, None, (10.0 ** rng.uniform(-3, 0), rng.exponential(size=m), rng.uniform(0.2, 2.0, m), 10.0 ** rng.uniform(0, 2, m))
    if kind == 'bump':                                   # control: positive, NOT monotone
        return None, None, (10.0 ** rng.uniform(-2, -0.5), -rng.exponential(size=1), rng.uniform(0.6, 1.4, 1), 10.0 ** rng.uniform(0.5, 1.5, 1))


def g_dg(par, t):
    p, c, st = par
    if p is not None:
        val = sum(ci * t ** pi for pi, ci in zip(p, c))
        der = sum(ci * pi * t ** max(pi - 1, 0) for pi, ci in zip(p, c) if pi > 0) + 0 * t
        return val, der
    eps, a, t0, s = st
    val, der = eps + 0 * t, 0 * t
    for ai, ti, si in zip(a, t0, s):
        if ai < 0:                                       # decreasing step, kept positive
            q = 1 / (1 + np.exp(np.clip(si * (t - ti), -60, 60)))
            val = val + (-ai) * q
            der = der - (-ai) * si * q * (1 - q)
        else:
            q = 1 / (1 + np.exp(-np.clip(si * (t - ti), -60, 60)))
            val = val + ai * q
            der = der + ai * si * q * (1 - q)
    return val, der


def F_J(x, gs, rho2):
    """x: (B, n) complex.  residual (B, 2(n-1)+1) and Jacobian; every equation is scaled by sum |x_j|^k |g_k|"""
    B, n = x.shape
    t = abs(x) ** 2
    F = np.zeros((B, 2 * (n - 1) + 1))
    J = np.zeros((B, 2 * (n - 1) + 1, 2 * n))
    for k in range(1, n):
        g, dg = g_dg(gs[k - 1], t)
        sc = 1 / np.maximum(np.sum(abs(x) ** k * abs(g), axis=1), 1e-6)
        E = np.sum(x ** k * g, axis=1) * sc
        F[:, 2 * k - 2], F[:, 2 * k - 1] = E.real, E.imag
        A = k * x ** (k - 1) * g                         # dE = A dx + C * 2 Re(conj(x) dx)
        C = x ** k * dg
        dre = (A + 2 * C * x.real) * sc[:, None]         # derivative with respect to Re x_j
        dim = (1j * A + 2 * C * x.imag) * sc[:, None]
        J[:, 2 * k - 2, :n], J[:, 2 * k - 2, n:] = dre.real, dim.real
        J[:, 2 * k - 1, :n], J[:, 2 * k - 1, n:] = dre.imag, dim.imag
    F[:, -1] = t.sum(axis=1) / rho2 - 1
    J[:, -1, :n], J[:, -1, n:] = 2 * x.real / rho2, 2 * x.imag / rho2
    return F, J


def zeros(gs, n, rho2, starts, its=60):
    x = rng.normal(size=(starts, n)) + 1j * rng.normal(size=(starts, n))
    x *= np.sqrt(rho2 / np.sum(abs(x) ** 2, axis=1))[:, None]
    for _ in range(its):
        F, J = F_J(x, gs, rho2)
        H = J @ J.transpose(0, 2, 1) + 1e-14 * np.eye(J.shape[1])
        y = np.linalg.solve(H, F[:, :, None])
        d = -(J.transpose(0, 2, 1) @ y)[:, :, 0]
        step = np.linalg.norm(d, axis=1)
        fac = np.minimum(1, 0.25 * np.sqrt(rho2) / np.maximum(step, 1e-300))
        x = x + fac[:, None] * (d[:, :n] + 1j * d[:, n:])
        x = np.where(np.isfinite(x), x, 1.0)
    F, _ = F_J(x, gs, rho2)
    ok = np.linalg.norm(F, axis=1) < 1e-10
    return x[ok]


def irregularity(x):
    """0 for a regular n-gon: spread of the moduli plus defect of the sorted angles from equal spacing"""
    n = x.shape[1]
    r = abs(x)
    a = np.sort(np.angle(x), axis=1)
    gaps = np.diff(np.concatenate([a, a[:, :1] + 2 * np.pi], axis=1), axis=1)
    return (r.max(axis=1) - r.min(axis=1)) / r.max(axis=1) + np.max(abs(gaps - 2 * np.pi / n), axis=1)


def run(n, kinds, systems, starts, label):
    tot = irr = 0
    worst = 0.0
    for s in range(systems):
        gs = [make_g(rng, kinds[rng.integers(len(kinds))]) for _ in range(n - 1)]
        x = zeros(gs, n, rho2=n * 10 ** rng.uniform(-0.3, 0.3), starts=starts)
        if len(x) == 0:
            continue
        d = irregularity(x)
        tot += len(x)
        irr += np.sum(d > 1e-5)
        worst = max(worst, d.max())
    print(f'n={n}, {label}: {systems} systems, {tot} zeros found, not regular: {irr}, largest irregularity {worst:.1e}')


mono = ['poly', 'highpoly', 'step']
run(2, mono, 40, 100, 'nondecreasing g_k')
run(3, mono, 150, 200, 'nondecreasing g_k')
run(4, mono, 200, 200, 'nondecreasing g_k')
run(3, ['bump'], 40, 200, 'CONTROL, positive but decreasing g_k (irregular zeros expected)')
run(4, ['bump'], 40, 200, 'CONTROL, positive but decreasing g_k (irregular zeros expected)')


# ------------------------------------------------------------------ the systems E_k(x;H) of the paper, n = 3, 4
def paper_system(n, s):
    """g_k for E_k(.;H), s = H+1, up to constant factors: coefficient of w^k in (s + t + w + t/w)^(n-1), as coefficients in t"""
    import sympy as sp
    t, w = sp.symbols('t w')
    e = sp.expand((sp.Rational(s) + t + w + t / w) ** (n - 1))
    out = []
    for k in range(1, n):
        c = sp.Poly(sp.expand(e).coeff(w, k), t).all_coeffs()[::-1]
        out.append(c)
    return out


def run_paper(n, svals, starts, label):
    tot = irr = 0
    worst = 0.0
    neg = False
    for s in svals:
        cs = paper_system(n, s)
        neg |= any(ci < 0 for c in cs for ci in c)
        sf = float(Fraction(s))
        gs = [(np.arange(len(c)), np.array([float(x) for x in c]), None) for c in cs]
        for rho2 in ((0.3 * n, 1.0 * n, 3.0 * n) if sf >= 0 else (-0.7 * n * sf, -1.0 * n * sf, -1.5 * n * sf)):
            x = zeros(gs, n, rho2, starts)
            if len(x):
                d = irregularity(x)
                tot += len(x)
                irr += np.sum(d > 1e-5)
                worst = max(worst, d.max())
    print(f'n={n}, E_k(.;H), {label}: {tot} zeros found, not regular: {irr}, largest irregularity {worst:.1e}; '
          f'negative coefficients in some g_k: {bool(neg)}')


for n in (3, 4):
    run_paper(n, ['0', '1/10', '1', '7'], 200, 'H = -1, -9/10, 0, 6')
    run_paper(n, ['-1/2', '-1'], 200, 'CONTROL H = -3/2, -2 (irregular zeros expected, Theorem thm:negshift)')


# ------------------------------------------------------------------ n = 5, control for the cone method
def admissible(z, k):
    """z ordered from the largest weight to the smallest; is there 0 < w_n <= ... <= w_1 with sum w z^k = 0?"""
    T = np.cumsum(np.asarray(z) ** k)
    n = len(T)
    cr = lambda u, v: u.real * v.imag - u.imag * v.real
    for i in range(n - 1):
        for j in range(i + 1, n - 1):
            ci, cj, cn = cr(T[j], T[-1]), cr(T[-1], T[i]), cr(T[i], T[j])
            if min(ci, cj) >= -1e-15 and cn > 0 or max(ci, cj) <= 1e-15 and cn < 0:
                return True
    return False


th1, th2, eps = np.pi / 5, 3 * np.pi / 5, 0.02
t1, t2 = th1 + eps * np.sin(th2), th2 - eps * np.sin(th1)
z5 = np.array([np.exp(1j * t1), np.exp(-1j * t1), np.exp(1j * t2), np.exp(-1j * t2), -1])
print('n=5, CONTROL, directions of the text (odd n, epsilon = 0.02): ordered positive weights exist for k =',
      [k for k in range(1, 5) if admissible(z5, k)], '(all of 1..4 expected; the pentagon is not regular)')
# the same code for n = 4: random symmetric and non-symmetric directions near the square never admit all k
cnt = 0
for _ in range(60000):
    a = np.array([0, 1, 2, 3]) * np.pi / 2 + 10 ** rng.uniform(-4, 0) * rng.normal(size=4)
    z4 = np.exp(1j * a[rng.permutation(4)])
    cnt += all(admissible(z4, k) for k in (1, 2, 3))
print(f'n=4, same code, 60000 random non-square quadruples: ordered positive weights for k = 1, 2, 3 in {cnt} cases (0 expected)')

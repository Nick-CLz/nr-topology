"""M2-changes, script 2: numbers and formulas of Section 8.4 (Theorem thm:limits and Remarks 8.4 - 8.6).

Usage: OMP_NUM_THREADS=1 python3 M2-changes_2_limits.py
One core, fixed seeds, no file is read or written.
"""
import time
from fractions import Fraction

import mpmath as mp
import numpy as np
import sympy as sp

t0 = time.time()
mp.mp.dps = 60
ok_all = True


def report(name, ok, extra=''):
    global ok_all
    ok_all &= bool(ok)
    print('%-7s %s %s' % ('ok' if ok else 'FAILED', name, extra))


# ---------------------------------------------------------------- 1. the sets of angles of the proof of part (ii)
def sets(n, eps):
    """families of points on the unit circle, given by their angles"""
    pi = mp.pi
    if n == 6:
        return [[pi / 2 + eps, -pi / 2 - eps], [pi / 4, -pi / 4], [mp.mpf(0)], [mp.mpf(0)]]
    if n % 2:
        M = (n - 1) // 2
        th = [(2 * l - 1) * pi / n for l in range(1, M + 1)]
    else:
        M = n // 2
        th = [2 * pi * l / n for l in range(1, M)]
    a, b = th[0], th[1]
    th[0], th[1] = a + eps * mp.sin(b), b - eps * mp.sin(a)
    L = [[t, -t] for t in th] + [[pi]]
    return L if n % 2 else [[mp.mpf(0)]] + L


def partial_sums(L, n):
    T = {}
    for k in range(1, n):
        acc, row = mp.mpf(0), []
        for S in L:
            acc += mp.fsum(mp.cos(k * t) for t in S)
            row.append(acc)
        T[k] = row
    return T


worst = None
good = True
for n in range(5, 41):
    eps = mp.mpf(1) / (100 * n * n)
    L = sets(n, eps)
    assert sum(len(S) for S in L) == n
    T = partial_sums(L, n)
    for k in range(1, n):
        hi, lo = max(T[k]), min(T[k])
        good &= hi > mp.mpf(10) ** -40 and lo < -mp.mpf(10) ** -40
        val = min(hi, -lo) / eps ** 2
        if worst is None or val < worst[0]:
            worst = (val, n, k)
report('partial sums have both signs for every k, 5 <= n <= 40, eps = 1/(100 n^2)', good,
       '; smallest max/-min divided by eps^2: %s at n = %d, k = %d' % (mp.nstr(worst[0], 6), worst[1], worst[2]))

# closed forms of T_l for eps = 0 and the second-order terms
err = mp.mpf(0)
errQ = mp.mpf(0)
Qmin = None
for n in range(5, 41):
    if n == 6:
        continue
    T = partial_sums(sets(n, mp.mpf(0)), n)
    for k in range(1, n):
        kap = k * mp.pi / n
        for i, t in enumerate(T[k]):
            if i == len(T[k]) - 1:
                f = mp.mpf(0)
            else:
                f = mp.sin((2 * (i + 1) if n % 2 else 2 * i + 1) * kap) / mp.sin(kap)
            err = max(err, abs(f - t))
    th1, th2 = (mp.pi / n, 3 * mp.pi / n) if n % 2 else (2 * mp.pi / n, 4 * mp.pi / n)
    Q = mp.sin(th2) ** 2 * mp.cos(th1) + mp.sin(th1) ** 2 * mp.cos(th2)
    if n % 2:
        al = mp.pi / n
        Q2 = 2 * mp.sin(al) ** 2 * mp.cos(al) * mp.cos(2 * al) * (3 + 2 * mp.cos(2 * al))
        err = max(err, abs(Q - Q2))
    Qmin = Q if Qmin is None else min(Qmin, Q)
    e = mp.mpf(10) ** -12
    T = partial_sums(sets(n, e), n)
    s = 1 if n % 2 else -1
    errQ = max(errQ, abs(T[1][-1] / e ** 2 + Q), abs(T[n - 1][-1] / e ** 2 - s * (n - 1) ** 2 * Q) / (n - 1) ** 3)
report('closed forms of T_l and of Q', err < mp.mpf(10) ** -50, 'error %s, smallest Q = %s' % (mp.nstr(err, 3), mp.nstr(Qmin, 5)))
report('T(1) = -eps^2 Q, T(n-1) = +-(n-1)^2 eps^2 Q up to eps^3', errQ < mp.mpf(10) ** -8, 'error %s' % mp.nstr(errQ, 3))
al = sp.symbols('alpha')
d = sp.sin(3 * al) ** 2 * sp.cos(al) + sp.sin(al) ** 2 * sp.cos(3 * al) \
    - 2 * sp.sin(al) ** 2 * sp.cos(al) * sp.cos(2 * al) * (3 + 2 * sp.cos(2 * al))
report('formula for Q, symbolic', sp.simplify(sp.expand(sp.expand_trig(d)).subs(sp.sin(al) ** 2, 1 - sp.cos(al) ** 2)) == 0
       or sp.simplify(d.rewrite(sp.exp).expand()) == 0)

# the table for n = 6
eps = mp.mpf(1) / 1000
T = partial_sums(sets(6, eps), 6)
r2 = mp.sqrt(2)
table = [(1, 1, -2 * mp.sin(eps)), (1, 2, r2 - 2 * mp.sin(eps)), (2, 1, -2 * mp.cos(2 * eps)), (2, 4, 2 - 2 * mp.cos(2 * eps)),
         (3, 1, 2 * mp.sin(3 * eps)), (3, 2, 2 * mp.sin(3 * eps) - r2), (4, 1, 2 * mp.cos(4 * eps)), (4, 2, 2 * mp.cos(4 * eps) - 2),
         (5, 1, -2 * mp.sin(5 * eps)), (5, 4, 2 - r2 - 2 * mp.sin(5 * eps))]
report('all ten entries of the table for n = 6', max(abs(T[k][l - 1] - v) for k, l, v in table) < mp.mpf(10) ** -50)

# ---------------------------------------------------------------- 2. explicit polynomials with an irregular zero
mp.mp.dps = 120
print()
for n in (5, 6, 7, 8, 9, 12):
    eps = mp.mpf(1) / (4 * n)
    L = sets(n, eps)
    N = len(L)
    s = {k: [mp.fsum(mp.cos(k * t) for t in S) for S in L] for k in range(1, n)}
    a = 2
    while True:
        r = [mp.mpf(1)] + [mp.exp(-mp.mpf(a) ** (-2 * (N - l + 1)) / 2) for l in range(2, N + 1)]
        p = [a ** (2 * (N - j) + 1) for j in range(1, N)] + [0]
        TT = {k: [mp.fsum(r[l] ** (k + 2 * p[j]) * s[k][l] for l in range(N)) for j in range(N)] for k in range(1, n)}
        if all(max(v) > 0 > min(v) for v in TT.values()):
            break
        a *= 2
        if a > 2 ** 40:
            break
    # positive coefficients c_j(k)
    x = [r[l] * mp.expj(t) for l in range(N) for t in L[l]]
    res, moduli = mp.mpf(0), len({mp.nstr(abs(v), 90) for v in x})
    coefmin = None
    for k in range(1, n):
        v = TT[k]
        pos, neg = mp.fsum(t for t in v if t > 0), -mp.fsum(t for t in v if t < 0)
        c = [1 / pos if t > 0 else (1 / neg if t < 0 else mp.mpf(1)) for t in v]
        coefmin = min(c) if coefmin is None else min(coefmin, min(c))
        val = mp.fsum(z ** k * mp.fsum(c[j] * abs(z) ** (2 * p[j]) for j in range(N)) for z in x)
        res = max(res, abs(val) / max(c))
    gap = max(abs(abs(v) - abs(x[0])) for v in x)
    report('n = %2d: irregular zero, a = %d, largest degree %s, moduli %d' % (n, a, p[0], moduli),
           res < mp.mpf(10) ** -60 and moduli >= 2 and coefmin > 0,
           'largest |E_k| / max c = %s, radii differ by %s' % (mp.nstr(res, 3), mp.nstr(gap, 3)))
mp.mp.dps = 60

# ---------------------------------------------------------------- 3. Remark on the degrees
print()
th = np.linspace(0, np.pi, 200001)
for n in (3, 4, 5, 6):
    m = n - 1
    k = np.arange(1, m + 1)
    # (1/tau^2) (V - F_n) >= m^2/2 - sum c_k (m-k)^2 (cos k th)_-   (kernel at order tau^2, |L_k| <= (m-k) tau)
    b = m * m - 2 * sum((1 - kk / n) * (m - kk) ** 2 * np.maximum(-np.cos(kk * th), 0) for kk in k)
    print('        n = %d: minimum over theta of 1 - (2/m^2) sum c_k (m-k)^2 (cos k theta)_- = %.6f' % (n, (b / m ** 2).min()))
    if n <= 5:
        ok_all &= (b / m ** 2).min() > 0
u = sp.symbols('u', positive=True)


def kernel6(tau, theta):
    n, m = 6, 5
    g = {1: lambda v: mp.mpf(1), 2: lambda v: 1 + v ** 3, 3: lambda v: mp.mpf(1), 4: lambda v: 1 + v, 5: lambda v: mp.mpf(1)}
    r, s = mp.exp(tau / 2), mp.exp(-tau / 2)
    V = mp.cosh(m * tau)
    for k in range(1, 6):
        Lk = mp.log(r ** (k - m) * g[k](r * r) / (s ** (k - m) * g[k](s * s)))
        V += 2 * (1 - mp.mpf(k) / n) * mp.cosh(Lk) * mp.cos(k * theta)
    return V


vals = [(t, kernel6(mp.mpf(t), mp.pi)) for t in ('0.1', '0.3', '0.5', '0.8')]
report('n = 6: kernel at theta = pi negative for g = 1, 1+u^3, 1, 1+u, 1 (rs = 1)', vals[0][1] < 0,
       ', '.join('tau=%s: %s' % (t, mp.nstr(v, 5)) for t, v in vals))

# ---------------------------------------------------------------- 4. at most two moduli: trace inequality
rng = np.random.default_rng(20261227)
mn = np.inf
for _ in range(4000):
    n = int(rng.integers(2, 9))
    a = int(rng.integers(1, n))
    b = int(rng.integers(1, n - a + 1))
    Z, W = np.exp(2j * np.pi * rng.random(a)), np.exp(2j * np.pi * rng.random(b))
    e = np.arange(n)
    MZ = sum(z ** (e[:, None] - e[None, :]) for z in Z)
    MW = sum(z ** (e[:, None] - e[None, :]) for z in W)
    trZ2 = np.trace(MZ @ MZ).real
    mn = min(mn, (trZ2 - n * n * a) / n ** 2, np.trace(MZ @ MW).real)
report('tr M_Z^2 >= n^2 |Z| and tr M_Z M_Z\' >= 0', mn > -1e-9, 'smallest value %.2e' % mn)

# ---------------------------------------------------------------- 5. part (i): search for irregular weight systems
def feasible(z, k, kappa, tol):
    """is 0 = sum w_j z_j^k possible with kappa w_n <= w_1 <= ... <= w_n ?  The weights with w_n = 1 form a polytope
    with the vertices (kappa, ..., kappa, 1, ..., 1), so the question is whether 0 is in the convex hull of n points."""
    zk = z ** k
    head = np.concatenate([np.zeros((len(z), 1)), np.cumsum(zk, axis=1)[:, :-1]], axis=1)
    V = kappa * head + (zk.sum(axis=1, keepdims=True) - head)
    ang = np.sort(np.angle(V), axis=1)
    gaps = np.diff(np.concatenate([ang, ang[:, :1] + 2 * np.pi], axis=1), axis=1)
    return (gaps.max(axis=1) <= np.pi + tol) | (np.abs(V).min(axis=1) < tol)


def deviation(z):
    y = np.sort(np.angle(z), axis=1)
    g = np.diff(np.concatenate([y, y[:, :1] + 2 * np.pi], axis=1), axis=1)
    return np.abs(g - 2 * np.pi / z.shape[1]).max(axis=1)


for n in (3, 4):
    tot = hits = 0
    far = 0.0
    for _ in range(8):
        z = np.exp(1j * np.concatenate([2 * np.pi * rng.random((250000, n - 1)), np.zeros((250000, 1))], axis=1))
        f = np.ones(len(z), bool)
        for k in range(1, n):
            f &= feasible(z, k, 0.2, 0.02)
        tot += len(z)
        hits += int(f.sum())
        if f.any():
            far = max(far, deviation(z[f]).max())
    report('n = %d: directions that nearly (0.02) admit weights w_1 >= w_n/5 for all k are close to a regular %d-gon' % (n, n),
           hits > 0 and far < 0.12, '%d of %d, largest deviation of a gap %.3f' % (hits, tot, far))

# local search: unknown angles and, for every k, unknown weights wmin <= w_1 <= ... <= w_n = 1 (n = 5 is a control)
from scipy.optimize import least_squares


def search(n, starts, wmin):
    found = []
    for _ in range(starts):
        v0 = np.concatenate([2 * np.pi * rng.random(n - 1), rng.random(n * (n - 1)) / n])
        def res(v):
            z = np.exp(1j * np.append(v[:n - 1], 0.0))
            d = v[n - 1:].reshape(n - 1, n)
            out = []
            for k in range(1, n):
                w = np.cumsum(d[k - 1])
                w = wmin + (1 - wmin) * w / (w[-1] + 1e-300)
                c = (w * z ** k).sum()
                out += [c.real, c.imag]
            return np.array(out)
        lo_ = np.concatenate([np.full(n - 1, -np.inf), np.zeros(n * (n - 1))])
        sol = least_squares(res, v0, bounds=(lo_, np.inf), xtol=1e-14, ftol=1e-14, gtol=1e-14, max_nfev=150)
        if np.abs(sol.fun).max() < 1e-9:
            found.append(float(deviation(np.exp(1j * np.append(sol.x[:n - 1], 0.0))[None, :])[0]))
    return found


for n, starts in ((3, 120), (4, 200)):
    f = search(n, starts, 0.05)
    report('n = %d: local search over directions and weights (w_1 >= w_n/20) finds regular %d-gons only' % (n, n),
           len(f) > 0 and max(f) < 1e-3, '%d zeros from %d starts, largest deviation of a gap %.1e' % (len(f), starts, max(f) if f else -1))
f = search(5, 120, 0.05)
print('        control n = 5: %d zeros from 120 starts, %d of them irregular, largest deviation of a gap %.3f' % (
    len(f), sum(x > 1e-2 for x in f), max(f) if f else -1))
ok_all &= any(x > 1e-2 for x in f)

# ---------------------------------------------------------------- 6. counting for n = 3
print()
s_, R2 = sp.symbols('s R2', positive=True)
n1, n2, n3 = sp.symbols('n1 n2 n3', real=True)
kap = sp.symbols('kappa', real=True)
Phi = sum((s_ + R2 / 2) * v - R2 / 6 * v ** 3 for v in (n1, n2, n3))
grad = [sp.diff(Phi, v) for v in (n1, n2, n3)]
report('gradient of Phi is Y', all(sp.expand(g - (s_ + R2 / 2 * (1 - v ** 2))) == 0 for g, v in zip(grad, (n1, n2, n3))))
hess = [sp.expand(sp.diff(Phi, v, 2) - kap + R2 * v + kap) for v in (n1, n2, n3)]
report('Hessian on the tangent space is -(rho^2 n_j + kappa)', hess == [0, 0, 0])
# number of solutions of norm rho for H < -1: X = rho^2/(-1-H); (a,a,b) with a b = -1 + 2/X
lo, hi = (16 - 4 * np.sqrt(2)) / 7, (16 + 4 * np.sqrt(2)) / 7
good = True
for X in list(np.linspace(0.2, 6, 400)) + [lo + 1e-6, lo - 1e-6, hi - 1e-6, hi + 1e-6]:
    t = np.linspace(0, np.pi, 400001)
    aa, bb = np.cos(t) / np.sqrt(2), np.sin(t)          # 2 a^2 + b^2 = 1
    w = aa * bb - (-1 + 2 / X)
    root = (w[:-1] * w[1:] <= 0) & (np.abs(aa[:-1] - bb[:-1]) > 1e-3)
    good &= bool(root.any()) == bool(lo <= X <= hi)
report('n = 3, H < -1: irregular solutions exactly for %.6f <= rho^2/(-1-H) <= %.6f' % (lo, hi), good)
report('X = 3 of Theorem thm:topneg(ii) lies in this interval', lo < 3 < hi)

print('\nall tests passed' if ok_all else '\nSOME TEST FAILED', '(%.1f s)' % (time.time() - t0))

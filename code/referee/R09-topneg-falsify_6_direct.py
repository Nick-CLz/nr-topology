"""R09-topneg-falsify, part 6: the estimate of Theorem thm:topology (ii) for
H >= -1 (Theorem thm:topneg (i)) tested directly in the variables (x,H).

usage:  python3 R09-topneg-falsify_6_direct.py n [seed] [nsamp] [nopt]

  R(x,H) = dist(x,R_n) / ( |x| ( sum_k |E_k(x;H)|^2 / (|x|^{2k} (1+H+|x|^2)^{2(m-k)}) )^{1/2} )

must be bounded.  For 1+H in {0, 1e-12, 1e-8, 1e-6, 1e-4, 1e-3, 1e-2, 0.1, 1}
and |x| = 10^-4, 10^-3, ..., 10^4:
 (1) the maximum of R over nsamp random x of norm |x| (uniform on the sphere,
     points at 0, repeated points, two radii, neighbourhoods of regular
     n-gons, ...), E_k evaluated directly from the polynomial formula with
     1+H given exactly (no use of the chart (beta,s));
 (2) L-BFGS-B from the best distinct samples and from random points, on the
     sphere of that norm, with analytic gradient;
 (3) the limit of R at regular n-gons, 1/sigma_min of the normalised
     derivative.
 The printed number is the largest of the three.  The best point of the whole
 table is evaluated again with mpmath from the DEFINITION of E_k (Fourier
 coefficients, 120 digits), dist(x,R_n) being computed as the minimum over all
 labellings of the distance to the complex line C w_sigma.

 NOTE.  With c = |x|^2/(1+H+|x|^2)^2 the k-th normalised E_k is (1+c)^{l_k}
 Psi_k.  For c >> 1 (|x| << 1, H near -1) the objective is badly conditioned
 and L-BFGS-B is of little use: the entries of the table with |x| <= 0.1 are
 lower bounds that come from symmetric sample points (for n >= 4 the regular
 (n-1)-gon plus a point at 0, for which E_1 = ... = E_{n-2} = 0 for every H).
 This region is treated properly in R09-topneg-falsify_10_small_norm.py.
"""
import os
for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS", "MKL_NUM_THREADS"):
    os.environ.setdefault(_v, "1")
import importlib.util
import itertools
import sys
import time

import numpy as np
import mpmath as mp
from scipy.optimize import minimize

HERE = os.path.dirname(os.path.abspath(__file__))
spec = importlib.util.spec_from_file_location("r09lib", os.path.join(HERE, "R09-topneg-falsify_lib.py"))
L = importlib.util.module_from_spec(spec)
spec.loader.exec_module(L)

n = int(sys.argv[1]) if len(sys.argv) > 1 else 3
seed = int(sys.argv[2]) if len(sys.argv) > 2 else 6000 + n
nsamp = int(sys.argv[3]) if len(sys.argv) > 3 else 20000
nopt = int(sys.argv[4]) if len(sys.argv) > 4 else 10
m = n - 1
rng = np.random.default_rng(seed)
t00 = time.time()
kk = np.arange(1, n)
om = np.exp(2j * np.pi * np.arange(n) / n)
astar = om / np.sqrt(n)
EB = np.array([om ** (l + 1) / np.sqrt(n) for l in range(1, m + 1)])
Wperm = L.perm_table(n)


def E_h1(x, h1, jac=False):
    """E_k(x;H) with 1+H = h1 passed exactly."""
    W = {(k, l): 1.0 for (k, l, e, g, lk) in L.gamma_table(n)}
    return L.eval_general(x, h1, 1.0, W, n, jac=jac)


def ratio(x, h1):
    nx = np.linalg.norm(x, axis=1)
    D = h1 + nx ** 2
    E = E_h1(x, h1)
    F = E / (nx[:, None] ** kk * D[:, None] ** (m - kk))
    N = np.sqrt((np.abs(F) ** 2).sum(axis=1))
    d_cone, d_sph = L.dist_regular(x)
    return d_cone / (nx * N), d_cone / nx


def objective(u, h1, rho):
    """-log R and its gradient at x = rho u/|u|."""
    nu = np.linalg.norm(u)
    v = u / nu
    a = (v[:n] + 1j * v[n:])[None, :]
    x = rho * a
    D = h1 + rho ** 2
    E, A, B = E_h1(x, h1, jac=True)
    sc = 1.0 / (rho ** kk * D ** (m - kk))
    F = E[0] * sc
    A = A[0] * sc[:, None] * rho
    B = B[0] * sc[:, None] * rho
    S = A + B
    T = A - B
    N2 = (np.abs(F) ** 2).sum()
    # gradient of N2/2 w.r.t. (Re a, Im a)
    g = np.concatenate([(F.real[:, None] * S.real + F.imag[:, None] * S.imag).sum(axis=0),
                        (-F.real[:, None] * T.imag + F.imag[:, None] * T.real).sum(axis=0)])
    ip = a[0] @ Wperm
    q = np.abs(ip).argmax()
    w = np.conj(Wperm[:, q])
    lam = (a[0] * np.conj(w)).sum() / n
    diff = a[0] - lam * w                         # orthogonal to C w: dist to the cone
    d2 = (np.abs(diff) ** 2).sum()
    if d2 < 1e-22 or N2 < 1e-280:
        return 0.0, np.zeros_like(u)
    val = 0.5 * np.log(d2) - 0.5 * np.log(N2)
    gv = np.concatenate([diff.real, diff.imag]) / d2 - g / N2
    gu = (gv - v * (v @ gv)) / nu
    return -val, -gu


def local_constant(h1, rho):
    """1/sigma_min of v -> d(E_k/(|x|^k D^(m-k)))(x*)[rho v] on (C a*)^perp.  Block
    formula (proof of Lemma lem:nondeg); sigma_min of a 2 x 2 block is taken as
    |det|/sigma_max, which is accurate although the entries differ by factors
    up to 10^16 (a numerical SVD is not)."""
    D = h1 + rho ** 2
    tau = rho ** 2 / n
    G = np.zeros(m + 1); Gp = np.zeros(m + 1)
    for (k, l, e, g, lk) in L.gamma_table(n):
        base = h1 + tau
        G[k] += g * tau ** l * base ** e
        if l > 0:
            Gp[k] += g * l * tau ** (l - 1) * base ** e
        if e > 0:
            Gp[k] += g * e * tau ** l * base ** (e - 1)
    k_ = np.arange(m + 1)
    mu = n ** (1 - k_ / 2.0) / D ** (m - k_.astype(float))
    kG = mu * k_ * G
    b = mu * tau * Gp
    a = kG + b
    smin = np.inf
    for k in range(1, m + 1):
        q = n - k
        if k < q:
            fro2 = a[k] ** 2 + b[k] ** 2 + a[q] ** 2 + b[q] ** 2
            det = kG[k] * b[q] + kG[q] * b[k] + kG[k] * kG[q]          # a a' - b b'
            smax = np.sqrt((fro2 + np.sqrt(max(fro2 ** 2 - 4 * det ** 2, 0.0))) / 2)
            smin = min(smin, det / smax)
        elif k == q:
            smin = min(smin, kG[k])
    return 1.0 / smin


def sample_points(N):
    parts = [L.random_sphere(rng, N // 4, n)]
    for lab, x in L.gen_starts_x(rng, n, 0.5, N // 36 + 1):
        x = x[np.linalg.norm(x, axis=1) > 1e-9]
        parts.append(x / np.linalg.norm(x, axis=1, keepdims=True))
    K = N - sum(p.shape[0] for p in parts)
    a = astar[None, :] + 10 ** (-rng.uniform(0, 4, (K, 1))) * L.random_sphere(rng, K, n)
    parts.append(a / np.linalg.norm(a, axis=1, keepdims=True))
    return np.concatenate(parts, axis=0)


# gradient check
u = rng.standard_normal(2 * n)
f0, g0 = objective(u, 0.01, 0.3)
num = np.array([(objective(u + 1e-6 * e, 0.01, 0.3)[0] - objective(u - 1e-6 * e, 0.01, 0.3)[0]) / 2e-6 for e in np.eye(2 * n)])
print("n = %d (seed %d): gradient check %.1e" % (n, seed, np.abs(num - g0).max()))

h1s = [0.0, 1e-12, 1e-8, 1e-6, 1e-4, 1e-3, 1e-2, 0.1, 1.0]
rhos = [10.0 ** e for e in range(-4, 5)]
print("  largest R(x,H) found; rows: 1+H, columns: |x| = 1e-4 ... 1e4;  '*' = attained in the limit x -> regular n-gon")
best = (0.0, None, None, None)
bestfar = (0.0, None, None, None)
nruns = 0
pool = []                                        # maximisers of the previous cells (continuation)
for h1 in h1s:
    line = "  1+H = %-7.0e" % h1
    for rho in rhos:
        a = sample_points(nsamp)
        r, d = ratio(rho * a, h1)
        r[~np.isfinite(r)] = 0.0
        r[d < 1e-6] = 0.0
        order = np.argsort(-r)
        sel, vals = [], []
        for i in order[:4000]:
            if d[i] > 1e-3 and all(abs(r[i] - v) > 1e-5 * v for v in vals):
                sel.append(i); vals.append(r[i])
                if len(sel) == nopt // 2:
                    break
        sel += list(rng.integers(0, a.shape[0], nopt - len(sel)))
        top = r.max()
        cell = (0.0, None)
        starts = [np.concatenate([a[i].real, a[i].imag]) + 1e-3 * rng.standard_normal(2 * n) / np.sqrt(2 * n) for i in sel]
        starts += [np.concatenate([b.real, b.imag]) + 1e-6 * rng.standard_normal(2 * n) for b in pool[-6:]]
        for u0 in starts:
            res = minimize(objective, u0, args=(h1, rho), jac=True, method="L-BFGS-B",
                           options=dict(maxiter=500, ftol=1e-15, gtol=1e-10))
            nruns += 1
            af = res.x[:n] + 1j * res.x[n:]
            af = af / np.linalg.norm(af)
            rr, dd = ratio(rho * af[None, :], h1)
            if dd[0] > 1e-6 and np.isfinite(rr[0]):
                top = max(top, rr[0])
                if rr[0] > cell[0]:
                    cell = (rr[0], af)
                if rr[0] > bestfar[0]:
                    bestfar = (rr[0], h1, rho, af)
        if cell[1] is not None:
            pool.append(cell[1])
        loc = local_constant(h1, rho)
        line += " %8.4f%s" % (max(top, loc), "*" if loc >= top * (1 - 1e-9) else " ")
        if max(top, loc) > best[0]:
            best = (max(top, loc), h1, rho, None)
    print(line)
print("  largest value of the table: %.6f at 1+H = %g, |x| = %g   (%d optimiser runs)" % (best[0], best[1], best[2], nruns))

# re-evaluation from the definition
mp.mp.dps = 120
val, h1, rho, af = bestfar
H = mp.mpf(h1) - 1
x = [mp.mpf(rho) * mp.mpc(z.real, z.imag) for z in af]
M = 2 * m + 1
z = [mp.expjpi(mp.mpf(2 * q) / M) for q in range(M)]
f = [mp.fsum((H + abs(zq - xj) ** 2) ** m for xj in x) for zq in z]
nx2 = mp.fsum(abs(v) ** 2 for v in x)
D = 1 + H + nx2
N2 = mp.mpf(0)
for k in range(1, n):
    Ek = mp.fsum(f[q] * z[(q * k) % M] for q in range(M)) / M
    N2 += abs(Ek) ** 2 / (nx2 ** k * D ** (2 * (m - k)))
bd = mp.inf
w0 = [mp.expjpi(mp.mpf(2 * q) / n) for q in range(n)]
for p in itertools.permutations(range(1, n)):
    w = [w0[i] for i in (0,) + p]
    lam = mp.fsum(xx * mp.conj(ww) for xx, ww in zip(x, w)) / n
    bd = min(bd, mp.fsum(abs(xx - lam * ww) ** 2 for xx, ww in zip(x, w)))
print("  best point with dist > 0: R = %.10f at 1+H = %g, |x| = %g, dist/|x| = %s;  from the definition (120 digits): %s"
      % (val, h1, rho, mp.nstr(mp.sqrt(bd / nx2), 6), mp.nstr(mp.sqrt(bd) / (mp.sqrt(nx2) * mp.sqrt(N2)), 14)))
print("  time %.1f s" % (time.time() - t00))

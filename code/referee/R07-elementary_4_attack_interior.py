#!/usr/bin/env python3
"""
R07-elementary, part 4.  Attack on the STATEMENT of Lemma lem:elementary with sigma_j in the
INTERIOR of [s_*(x), 1] (the left-hand side is not linear in the sigma_j).   NUMERICAL.

For m in {29,30,35,50,100,1000} and J in {2,3,4,10,50}:

 (A) all multisets {sigma_1..sigma_J} with sigma_j = s_* + u_j (1 - s_*), u_j on a uniform grid
     of [0,1] (81 levels for J=2, 31 for J=3, 17 for J=4, 6 for J=10, 4 for J=50), on about 800
     values of x (uniform, refined in [0.3,0.6] and geometrically towards x=1 on the scale
     t ~ vartheta_m); it is also checked that for EVERY x of the grid the corner
     sigma_1 = ... = sigma_J = s_* gives the smallest value among all these multisets;
 (A') for J = 10 and 50: all two-level configurations (k of the u_j equal to u, J-k equal to v),
     k = 0..J, (u,v) on a 21 x 21 grid, on the same values of x;
 (B) 60000 random points (x,u) from several distributions, followed by a bounded quasi-Newton
     minimisation (L-BFGS-B, own finite-difference gradient) of each of the two smooth functions
          F_A/sigma = [a sigma + x sigma U - 2xDq]/sigma,   F_B/sigma = [a sigma + x mu* U - 2xDq]/sigma
     (the left-hand side of the lemma is min(F_A,F_B), because x > 0) over the whole box, from
     the 8 best random points, from 12 random points and from 3 fixed starting points.

The result is compared with the value at the corner "all sigma_j = s_*" (part 3).

Run:  python3 code/referee/R07-elementary_4_attack_interior.py
"""
import os
import sys
import itertools
for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "VECLIB_MAXIMUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ.setdefault(_v, "1")          # one thread only: the machine is shared
import numpy as np
from scipy.optimize import minimize

rng = np.random.default_rng(20261227)


def consts(m):
    return m / (m + 1.0), (8.0 * m + 4.0) / (3.0 * m * m)


def xgrid(m):
    a, th = consts(m)
    parts = [np.linspace(0.0025, 0.9975, 400), np.linspace(0.3, 0.6, 201),
             np.sqrt(np.clip(1 - th * np.logspace(-3, 1, 200), 1e-12, None))]
    xs = np.unique(np.concatenate(parts))
    return xs[(xs > 0) & (xs < 1)]


def phi_levels(m, xs, lev, Nmat, ref):
    """Phi for configurations given by multiplicities Nmat (Nc x nlev) of the levels lev (in u).
    Returns (min, index of the configuration, index of x, min over all configurations and all x of
    [Phi(config, x) - ref(x)] / max(1, |ref(x)|)), where ref(x) is the value at the corner
    sigma_1 = ... = sigma_J = s_* (Phi is of size 10^4 and more next to x = 1, hence the scaling)."""
    a, th = consts(m)
    t = 1 - xs * xs
    s0 = np.maximum(0.5, th / (th + t))
    S = s0[None, :] + lev[:, None] * (1 - s0[None, :])
    G = S * (1 + t - S) / (1 - xs * xs * S)
    Qm = S * (2 - S)
    D = (1 - a * xs) / t
    best = (np.inf, None, None)
    gap = np.inf
    for c0 in range(0, Nmat.shape[0], 1500):
        N = Nmat[c0:c0 + 1500]
        sigma = N @ S
        mu = N @ G
        q = N @ Qm
        U = 2 * a * xs - 1 + 2 * xs * xs * D * sigma
        val = (a * sigma + xs * np.minimum(sigma * U, mu * U) - 2 * xs * D * q) / sigma
        gap = min(gap, float(np.min((val - ref[None, :]) / np.maximum(1.0, np.abs(ref))[None, :])))
        i = np.unravel_index(np.argmin(val), val.shape)
        if val[i] < best[0]:
            best = (float(val[i]), c0 + i[0], i[1])
    return best + (gap,)


def corner_row(m, xs, J):
    """Phi at the corner sigma_1 = ... = sigma_J = s_*(x), for every x of the grid."""
    a, th = consts(m)
    t = 1 - xs * xs
    s0 = np.maximum(0.5, th / (th + t))
    sigma = J * s0
    mu = J * s0 * (1 + t - s0) / (1 - xs * xs * s0)
    q = J * s0 * (2 - s0)
    D = (1 - a * xs) / t
    U = 2 * a * xs - 1 + 2 * xs * xs * D * sigma
    return (a * sigma + xs * np.minimum(sigma * U, mu * U) - 2 * xs * D * q) / sigma


def multiplicities(J, nlev):
    rows = []
    for comb in itertools.combinations_with_replacement(range(nlev), J):
        rows.append(np.bincount(comb, minlength=nlev))
    return np.array(rows, dtype=float)


def branches(m, x, u):
    """F_A/sigma and F_B/sigma for points (x, u); x shape (N,), u shape (N,J)."""
    a, th = consts(m)
    t = 1 - x * x
    s0 = np.maximum(0.5, th / (th + t))
    S = s0[:, None] + u * (1 - s0[:, None])
    sigma = S.sum(axis=1)
    mu = (S * (1 + t[:, None] - S) / (1 - (x * x)[:, None] * S)).sum(axis=1)
    q = (S * (2 - S)).sum(axis=1)
    D = (1 - a * x) / t
    U = 2 * a * x - 1 + 2 * x * x * D * sigma
    FA = (a * sigma + x * sigma * U - 2 * x * D * q) / sigma
    FB = (a * sigma + x * mu * U - 2 * x * D * q) / sigma
    return FA, FB


def corner_min(m, J):
    """min over a fine x grid of Phi at the corner all sigma_j = s_* (float)."""
    a, th = consts(m)
    xs = np.unique(np.concatenate([np.linspace(1e-6, 1 - 1e-6, 400001), 1 - np.logspace(-12, -1, 4001)]))
    FA, FB = branches(m, xs, np.zeros((len(xs), 1)).repeat(J, axis=1)) if J <= 4 else (None, None)
    if FA is None:
        t = 1 - xs * xs
        s0 = np.maximum(0.5, th / (th + t))
        sigma = J * s0
        mu = J * s0 * (1 + t - s0) / (1 - xs * xs * s0)
        q = J * s0 * (2 - s0)
        D = (1 - a * xs) / t
        U = 2 * a * xs - 1 + 2 * xs * xs * D * sigma
        FA = (a * sigma + xs * sigma * U - 2 * xs * D * q) / sigma
        FB = (a * sigma + xs * mu * U - 2 * xs * D * q) / sigma
    v = np.minimum(FA, FB)
    i = int(np.argmin(v))
    return float(v[i]), float(xs[i])


def random_points(m, J, n):
    a, th = consts(m)
    n3 = n // 4
    x = np.concatenate([rng.uniform(1e-6, 1 - 1e-6, n3), rng.uniform(0.3, 0.6, n3),
                        np.sqrt(np.clip(1 - th * 10 ** rng.uniform(-3, 1, n3), 1e-12, None)),
                        rng.uniform(0.0, 0.3, n - 3 * n3) + 1e-6])
    x = np.clip(x, 1e-9, 1 - 1e-12)
    kinds = rng.integers(0, 4, size=n)
    u = rng.uniform(0, 1, (n, J))
    u_beta = rng.beta(0.3, 0.3, (n, J))
    u_sparse = np.where(rng.uniform(0, 1, (n, J)) < 0.85, 0.0, rng.uniform(0, 1, (n, J)))
    u_small = rng.uniform(0, 1, (n, J)) ** 4
    u = np.where((kinds == 1)[:, None], u_beta, u)
    u = np.where((kinds == 2)[:, None], u_sparse, u)
    u = np.where((kinds == 3)[:, None], u_small, u)
    return x, u


def polish(m, J, z0, which):
    lo = np.array([1e-9] + [0.0] * J)
    hi = np.array([1 - 1e-12] + [1.0] * J)
    h = 1e-7

    def fg(z):
        z = np.clip(z, lo, hi)
        step = np.where(z + h <= hi, h, -h)              # step inwards at the upper bounds
        Z = np.vstack([z[None, :], z[None, :] + np.diag(step)])
        FA, FB = branches(m, Z[:, 0], Z[:, 1:])
        v = FA if which == 0 else FB
        return float(v[0]), (v[1:] - v[0]) / step

    z0 = np.clip(np.asarray(z0, dtype=float), lo, hi)
    res = minimize(fg, z0, jac=True, method='L-BFGS-B', bounds=list(zip(lo, hi)),
                   options={'maxiter': 300, 'ftol': 1e-15, 'gtol': 1e-10})
    zf = np.clip(res.x, lo, hi)
    FA, FB = branches(m, zf[:1], zf[None, 1:])
    return float(FA[0] if which == 0 else FB[0]), zf


ms = [29, 30, 35, 50, 100, 1000]
Js = [2, 3, 4, 10, 50]
nlev = {2: 81, 3: 31, 4: 17, 10: 6, 50: 4}
Nmats = {J: multiplicities(J, nlev[J]) for J in Js}
print("number of multisets on the u-grid:", {J: int(Nmats[J].shape[0]) for J in Js})
ok = True
worst_gap = np.inf
uv = np.linspace(0, 1, 21)
print("%5s %3s | %-11s %-8s | %-11s %-22s | %-11s | %-11s %-11s %-9s | %s" % (
    "m", "J", "corner min", "x", "(A) grid", "attained at", "(A') 2-lev", "(B) F_A/sig", "(B) F_B/sig", "max u_j", "found-corner"))
for m in ms:
    xs = xgrid(m)
    for J in Js:
        cmin, cx = corner_min(m, J)
        lev = np.linspace(0, 1, nlev[J])
        ref = corner_row(m, xs, J)
        gmin, ci, xi, gap = phi_levels(m, xs, lev, Nmats[J], ref)
        worst_gap = min(worst_gap, gap)
        cfg = Nmats[J][ci]
        where = "all at s_*" if cfg[0] == J else "mult. %s" % ("/".join(str(int(c)) for c in cfg[:6]))
        # (A') two-level configurations
        g2 = np.inf
        if J >= 10:
            N2 = np.array([[k, J - k] for k in range(J + 1)], dtype=float)
            for iu in range(len(uv)):
                for iv in range(iu, len(uv)):
                    r2 = phi_levels(m, xs, np.array([uv[iu], uv[iv]]), N2, ref)
                    g2 = min(g2, r2[0])
                    worst_gap = min(worst_gap, r2[3])
        # (B) random + polishing
        x, u = random_points(m, J, 60000)
        FA, FB = branches(m, x, u)
        vr = np.minimum(FA, FB)
        order = list(np.argsort(vr)[:8]) + list(rng.integers(0, len(x), 12))
        starts = [np.concatenate([[x[i]], u[i]]) for i in order]
        starts.append(np.concatenate([[0.45], np.zeros(J)]))
        starts.append(np.concatenate([[0.3], np.full(J, 0.5)]))
        starts.append(np.concatenate([[0.6], np.full(J, 0.1)]))
        resA = min((polish(m, J, z0, 0) for z0 in starts), key=lambda r: r[0])
        resB = min((polish(m, J, z0, 1) for z0 in starts), key=lambda r: r[0])
        bestA = min(resA[0], float(vr.min()))
        bestB = min(resB[0], float(vr.min()))
        zbest = resA[1] if resA[0] <= resB[0] else resB[1]
        found = min(gmin, g2, bestA, bestB)
        if found <= 0 or found < cmin - 1e-7:
            ok = False
        print("%5d %3d | %-11.8f %-8.5f | %-11.8f %-22s | %-11s | %-11.8f %-11.8f %-9.1e | %+.1e" % (
            m, J, cmin, cx, gmin, where + " x=%.4f" % xs[xi], ("%.8f" % g2) if J >= 10 else "-",
            bestA, bestB, float(np.max(zbest[1:])), found - cmin))

print()
print("(A), (A'), for every single x of the grid: min over all configurations of [Phi(configuration, x) - Phi(corner, x)] / max(1, |Phi(corner, x)|) = %.3e" % worst_gap)
print("    (a value of the size of the rounding errors means: at every x of the grid the corner sigma_1 = ... = sigma_J = s_* is the minimiser)")
if worst_gap < -1e-12:
    ok = False
print("(the differences in the last column are of the size of the resolution 2.5e-6 of the x-grid used for the corner value)")
print("NO POINT BELOW THE CORNER VALUE (all sigma_j = s_*) WAS FOUND, AND ALL VALUES ARE POSITIVE" if ok
      else "A VALUE BELOW THE CORNER VALUE, OR A NON-POSITIVE VALUE, WAS FOUND")
sys.exit(0 if ok else 1)

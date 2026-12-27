"""R09-topneg-falsify, part 3: attempt to make the stability estimate fail.

usage:  python3 R09-topneg-falsify_3_stability.py n [seed] [nsamp] [nopt]

The proof of Theorem thm:topneg(i) rests on
      dist(a, R_n cap S) <= C'_n |Psi(a;beta,s)|     (a in S, (beta,s) in [0,1]^2).
We try to maximise  rho(a;beta,s) = dist(a, R_n cap S) / |Psi(a;beta,s)|.

(a) The limit of rho at a regular n-gon a* is 1/|dPsi(a*)[v]| for unit
    v in (C a*)^perp; so  sup rho >= 1/sigma_min(beta,s), the inverse of the
    smallest singular value of dPsi(a*;beta,s) on (C a*)^perp.  We compute
    sigma_min on a grid of the square (and refine), by an SVD of the numerical
    Jacobian in an orthonormal basis, and compare with the block formula
    that follows from the proof of Lemma lem:nondeg.
(b) Global search: nsamp random points (a,beta,s) from a mixture (uniform,
    special configurations, neighbourhoods of regular n-gons at distances
    10^-4..1; (beta,s) uniform / near edges / near corners / on them), then
    L-BFGS-B (analytic gradient, box [0,1]^2 for (beta,s), a = u/|u|) from
    nopt points of each of 9 regions of the square (4 corners, 4 edges,
    interior; "corner"/"edge" = within 0.02).
(c) The same with (beta,s) fixed at the points of a 5 x 5 grid of the square
    (maximisation over a only): a map of the best constant.
"""
import os
for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS", "MKL_NUM_THREADS"):
    os.environ.setdefault(_v, "1")
import importlib.util
import sys
import time

import numpy as np
from scipy.optimize import minimize

HERE = os.path.dirname(os.path.abspath(__file__))
spec = importlib.util.spec_from_file_location("r09lib", os.path.join(HERE, "R09-topneg-falsify_lib.py"))
L = importlib.util.module_from_spec(spec)
spec.loader.exec_module(L)

n = int(sys.argv[1]) if len(sys.argv) > 1 else 3
seed = int(sys.argv[2]) if len(sys.argv) > 2 else 3000 + n
nsamp = int(sys.argv[3]) if len(sys.argv) > 3 else 200000
nopt = int(sys.argv[4]) if len(sys.argv) > 4 else 30
m = n - 1
rng = np.random.default_rng(seed)
t00 = time.time()
om = np.exp(2j * np.pi * np.arange(n) / n)
astar = om / np.sqrt(n)
Wperm = L.perm_table(n)

# orthonormal basis (over R) of (C a*)^perp, compatible with the complex
# structure: e_l = (omega^{j(l+1)})_j / sqrt(n), l = 1..m, and i e_l.
EB = np.array([om ** (l + 1) / np.sqrt(n) for l in range(1, m + 1)])     # (m,n) complex, orthonormal


def restricted_jacobian(beta, s):
    """real (2m x 2m) matrix of dPsi(a*;beta,s) on (C a*)^perp in the basis
    (e_1, i e_1, ..., e_m, i e_m) and (Re,Im) of Psi_1..Psi_m."""
    P, Q, W = L.weights_psi(n, np.array([[beta]]), np.array([[s]]))
    F, A, B = L.eval_general(astar[None, :], P, Q, W, n)
    A = A[0]; B = B[0]
    M = np.zeros((2 * m, 2 * m))
    for l in range(m):
        for c, v in enumerate((EB[l], 1j * EB[l])):
            d = A @ v + B @ np.conj(v)
            M[0::2, 2 * l + c] = d.real
            M[1::2, 2 * l + c] = d.imag
    return M


def block_formula(beta, s):
    """singular values and determinant from the proof of Lemma lem:nondeg:
    with xi-hat coordinates, out_k = mu_k (a_k xihat_{n-k} + b_k conj(xihat_k)),
    mu_k = n R^k, R = n^(-1/2), a_k = k G_k + t G_k', b_k = t G_k', t = 1/n."""
    t = 1.0 / n
    G = np.zeros(m + 1); Gp = np.zeros(m + 1)
    for (k, l, e, g, lk) in L.gamma_table(n):
        w = g * s ** l * (1 - s) ** (lk - l)
        base = beta + (1 - beta) * t
        G[k] += w * t ** l * base ** e
        d = 0.0
        if l > 0:
            d += l * t ** (l - 1) * base ** e
        if e > 0:
            d += e * (1 - beta) * t ** l * base ** (e - 1)
        Gp[k] += w * d
    a = np.array([0.0] + [k * G[k] + t * Gp[k] for k in range(1, m + 1)])
    b = np.array([0.0] + [t * Gp[k] for k in range(1, m + 1)])
    mu = np.array([0.0] + [n ** (1 - k / 2.0) for k in range(1, m + 1)])
    sv = []
    det = 1.0
    for k in range(1, m + 1):
        kk = n - k
        if k < kk:
            blk = np.array([[mu[k] * b[k], mu[k] * a[k]], [mu[kk] * a[kk], mu[kk] * b[kk]]])
            s2 = np.linalg.svd(blk, compute_uv=False)
            sv += list(s2) * 2
            det *= (mu[k] * mu[kk] * (a[k] * a[kk] - b[k] * b[kk])) ** 2
        elif k == kk:
            sv += [mu[k] * (a[k] + b[k]), mu[k] * (a[k] - b[k])]
            det *= mu[k] ** 2 * (a[k] ** 2 - b[k] ** 2)
    return np.sort(np.array(sv)), det


# ------------------------------------------------------------------ (a)
print("n = %d  (seed %d)" % (n, seed))
g = np.linspace(0, 1, 81)
smin = np.zeros((81, 81))
worst_formula = 0.0
detmin = np.inf
for i, b_ in enumerate(g):
    for j, s_ in enumerate(g):
        M = restricted_jacobian(b_, s_)
        sv = np.linalg.svd(M, compute_uv=False)
        smin[i, j] = sv[-1]
        svf, detf = block_formula(b_, s_)
        worst_formula = max(worst_formula, np.abs(np.sort(sv) - svf).max() / sv[0])
        dnum = np.linalg.det(M)
        worst_formula = max(worst_formula, abs(dnum - detf) / abs(detf))
        detmin = min(detmin, dnum / np.prod(sv))
i0, j0 = np.unravel_index(smin.argmin(), smin.shape)
res = minimize(lambda z: np.linalg.svd(restricted_jacobian(z[0], z[1]), compute_uv=False)[-1],
               [g[i0], g[j0]], method="L-BFGS-B", bounds=[(0, 1), (0, 1)])
bl, sl = res.x
sig = res.fun
print("(a) sigma_min of dPsi(a*) on (C a*)^perp over the square (81 x 81 grid, refined):")
print("    min sigma_min = %.6e at (beta,s) = (%.4f, %.4f);  max over the grid %.4e at (%.2f,%.2f)"
      % (sig, bl, sl, smin.max(), *[g[q] for q in np.unravel_index(smin.argmax(), smin.shape)]))
print("    corners: (0,0) %.4e  (0,1) %.4e  (1,0) %.4e  (1,1) %.4e"
      % (smin[0, 0], smin[0, -1], smin[-1, 0], smin[-1, -1]))
print("    => local constant  C_loc = 1/min sigma_min = %.6f" % (1 / sig))
print("    block formula of Lemma lem:nondeg vs numerical SVD and determinant: max rel. deviation %.1e;"
      " sign of det on the grid: %s" % (worst_formula, "+ everywhere" if detmin > 0 else "NOT + everywhere"))
Cloc = 1 / sig


# ------------------------------------------------------------------ (b)
def ratio_batch(a, beta, s):
    F = L.psi(a, beta, s)
    nrm = np.sqrt((np.abs(F) ** 2).sum(axis=1))
    d = L.dist_regular(a)[1]
    with np.errstate(divide="ignore", invalid="ignore"):
        return d / nrm, d, nrm


def sample_params(N):
    b = rng.uniform(0, 1, N)
    s = rng.uniform(0, 1, N)
    for arr in (b, s):
        kind = rng.integers(0, 8, N)
        near = 10 ** (-rng.uniform(1, 8, N))
        arr[kind == 0] = 0.0
        arr[kind == 1] = 1.0
        arr[kind == 2] = near[kind == 2]
        arr[kind == 3] = 1.0 - near[kind == 3]
    return b, s


def sample_points(N):
    parts = []
    # uniform on S
    parts.append(L.random_sphere(rng, N // 4, n))
    # special configurations
    per = N // 36 + 1
    for lab, x in L.gen_starts_x(rng, n, 0.5, per):
        keep = np.linalg.norm(x, axis=1) > 1e-9
        x = x[keep]
        parts.append(x / np.linalg.norm(x, axis=1, keepdims=True))
    # neighbourhoods of regular n-gons
    K = N - sum(p.shape[0] for p in parts)
    v = L.random_sphere(rng, K, n)
    delta = 10 ** (-rng.uniform(0, 4, (K, 1)))
    a = astar[None, :] + delta * v
    parts.append(a / np.linalg.norm(a, axis=1, keepdims=True))
    return np.concatenate(parts, axis=0)


def neg_log_ratio(z):
    """objective for L-BFGS-B: z = (u (2n), beta, s);  -log(dist/|Psi|) and gradient."""
    u = z[:2 * n]
    nu = np.linalg.norm(u)
    ar = u / nu
    a = (ar[:n] + 1j * ar[n:])[None, :]
    beta = np.array([[z[2 * n]]]); s = np.array([[z[2 * n + 1]]])
    P, Q, W = L.weights_psi(n, beta, s)
    F, A, B = L.eval_general(a, P, Q, W, n)
    R, J = L.real_system(a, F, A, B)
    R = R[0]; J = J[0]
    psi2 = R @ R
    ip = a[0] @ Wperm
    q = np.abs(ip).argmax()
    w = np.conj(Wperm[:, q])
    c = (a[0] * np.conj(w)).sum()
    bnear = (c / abs(c)) * w / np.sqrt(n)
    diff = a[0] - bnear
    d2 = (np.abs(diff) ** 2).sum()
    if d2 < 1e-24 or psi2 < 1e-300:
        return 0.0, np.zeros_like(z)
    val = 0.5 * np.log(d2) - 0.5 * np.log(psi2)
    ga = np.concatenate([diff.real, diff.imag]) / d2 - (J.T @ R) / psi2
    gu = (ga - ar * (ar @ ga)) / nu
    dB, dS = L.psi_param_derivs(a, beta, s)
    gb = -(F[0].real @ dB[0].real + F[0].imag @ dB[0].imag) / psi2
    gs = -(F[0].real @ dS[0].real + F[0].imag @ dS[0].imag) / psi2
    return -val, -np.concatenate([gu, [gb, gs]])


# gradient check
z = np.concatenate([rng.standard_normal(2 * n), [0.37, 0.61]])
f0, g0 = neg_log_ratio(z)
num = np.zeros_like(z)
for i in range(z.size):
    zp = z.copy(); zp[i] += 1e-6
    zm = z.copy(); zm[i] -= 1e-6
    num[i] = (neg_log_ratio(zp)[0] - neg_log_ratio(zm)[0]) / 2e-6
print("(b) gradient check of the objective: max deviation %.1e" % np.abs(num - g0).max())

a = sample_points(nsamp)
N = a.shape[0]
beta, s = sample_params(N)
rat, d, nrm = ratio_batch(a, beta[:, None], s[:, None])
rat[~np.isfinite(rat)] = 0.0
print("    %d random points: max ratio %.6f at (beta,s) = (%.3g,%.3g), dist %.3e   [C_loc = %.6f]"
      % (N, rat.max(), beta[rat.argmax()], s[rat.argmax()], d[rat.argmax()], Cloc))
bands = [(0, 1e-3), (1e-3, 1e-2), (1e-2, 0.1), (0.1, 0.3), (0.3, 0.6), (0.6, 1.0), (1.0, 1.5)]
line = "    max ratio by distance band: "
for lo, hi in bands:
    sel = (d >= lo) & (d < hi)
    if sel.any():
        line += "[%g,%g): %.4f (%d pts);  " % (lo, hi, rat[sel].max(), sel.sum())
print(line)

# regions of the square
def region(b_, s_):
    rb = 0 if b_ < 0.02 else (2 if b_ > 0.98 else 1)
    rs_ = 0 if s_ < 0.02 else (2 if s_ > 0.98 else 1)
    return 3 * rb + rs_


reg = np.array([region(b_, s_) for b_, s_ in zip(beta, s)])
names = {0: "corner (0,0)", 1: "edge beta=0", 2: "corner (0,1)", 3: "edge s=0", 4: "interior", 5: "edge s=1",
         6: "corner (1,0)", 7: "edge beta=1", 8: "corner (1,1)"}
best_all = []
ncoll_all = 0
print("    L-BFGS-B from %d points of each region (a third: best ratios; a third: best ratios with dist > 0.05;" % nopt)
print("    a third: random), each perturbed by 1e-3;")
print("    runs that end within 1e-6 of a regular n-gon are counted as 'collapsed' (there the ratio tends to a")
print("    limit <= 1/sigma_min <= C_loc and its numerical value is meaningless):")
for r in range(9):
    idx = np.nonzero(reg == r)[0]
    if idx.size == 0:
        continue
    order = idx[np.argsort(-rat[idx])]
    far = order[d[order] > 0.05]

    def distinct(cands, k):
        # the samples contain many copies of a few symmetric configurations:
        # keep points with different values of the ratio
        sel, vals = [], []
        for i in cands:
            if all(abs(rat[i] - v) > 1e-6 * v for v in vals):
                sel.append(i); vals.append(rat[i])
                if len(sel) == k:
                    break
        return sel

    chosen = distinct(order, nopt // 3) + distinct(far, nopt // 3)
    chosen += list(rng.choice(idx, min(idx.size, nopt - len(chosen)), replace=False))
    out = []
    ncoll = 0
    for i in chosen:
        z0 = np.concatenate([a[i].real, a[i].imag, [beta[i], s[i]]])
        z0[:2 * n] += 1e-3 * rng.standard_normal(2 * n) / np.sqrt(2 * n)    # break exact symmetries
        res = minimize(neg_log_ratio, z0, jac=True, method="L-BFGS-B",
                       bounds=[(None, None)] * (2 * n) + [(0, 1), (0, 1)],
                       options=dict(maxiter=600, ftol=1e-15, gtol=1e-10))
        zf = res.x
        af = (zf[:n] + 1j * zf[n:2 * n]) / np.linalg.norm(zf[:2 * n])
        rr, dd, nn = ratio_batch(af[None, :], np.array([[zf[2 * n]]]), np.array([[zf[2 * n + 1]]]))
        if dd[0] < 1e-6 or not np.isfinite(rr[0]):
            ncoll += 1
            continue
        out.append((rr[0], zf[2 * n], zf[2 * n + 1], dd[0], rat[i], d[i], af))
    ncoll_all += ncoll
    if out:
        out.sort(key=lambda t: -t[0])
        top = out[0]
        print("      %-13s best ratio %.6f at (beta,s) = (%.4g,%.4g), dist %.3e; start: ratio %.4f, dist %.2e;"
              "  %d runs (+%d collapsed), median final ratio %.4f"
              % (names[r], top[0], top[1], top[2], top[3], top[4], top[5], len(out), ncoll, np.median([o[0] for o in out])))
        best_all += out
    else:
        print("      %-13s all %d runs collapsed into regular n-gons" % (names[r], ncoll))
best_all.sort(key=lambda t: -t[0])
top = best_all[0]
print("    GLOBAL: largest ratio found %.6f at (beta,s) = (%.6g,%.6g), dist to R_n %.3e;   C_loc = %.6f"
      % (top[0], top[1], top[2], top[3], Cloc))
af = top[6]
order = np.argsort(np.angle(af * np.exp(-1j * np.angle(af[np.abs(af).argmax()]))))
print("            the point: |a_j| = %s" % np.array2string(np.abs(af[order]), precision=4))
print("                   arg a_j/2pi = %s" % np.array2string(
    np.mod(np.angle(af[order] * np.exp(-1j * np.angle(af[np.abs(af).argmax()]))) / (2 * np.pi), 1.0), precision=4))
nclose = sum(1 for o in best_all if o[0] > top[0] * (1 - 1e-4))
print("            %d of the %d optimised runs reach this value within 1e-4" % (nclose, len(best_all)))
print("    sup of the ratio: max(C_loc, largest value found) = %.6f;  it looks finite, and it is approached %s"
      % (max(Cloc, top[0]), "at the regular n-gons (C_loc)" if Cloc >= top[0] else
         "away from the regular n-gons, at the point above"))

# ------------------------------------------------------------------ (c)
# sup over a of the ratio for FIXED (beta,s) on a 5 x 5 grid of the square
print("(c) sup_a dist/|Psi| for fixed (beta,s)  [and 1/sigma_min(beta,s)];  L-BFGS-B over a only,")
print("    from the best distinct sample points and random points (60 runs at the corners, 16 elsewhere):")
gg = [0.0, 0.25, 0.5, 0.75, 1.0]
apool = sample_points(20000)
table = np.zeros((5, 5))
for ib, b_ in enumerate(gg):
    line = "    beta=%.2f: " % b_
    for js, s_ in enumerate(gg):
        r_, d_, n_ = ratio_batch(apool, np.full((apool.shape[0], 1), b_), np.full((apool.shape[0], 1), s_))
        r_[~np.isfinite(r_)] = 0.0
        r_[d_ < 1e-3] = 0.0
        order = np.argsort(-r_)
        nrun = 60 if (b_ in (0.0, 1.0) and s_ in (0.0, 1.0)) else 16
        sel, vals = [], []
        for i in order:
            if all(abs(r_[i] - v) > 1e-6 * v for v in vals):
                sel.append(i); vals.append(r_[i])
                if len(sel) == nrun // 2:
                    break
        sel += list(rng.integers(0, apool.shape[0], nrun - len(sel)))
        best = 0.0
        for i in sel:
            z0 = np.concatenate([apool[i].real, apool[i].imag, [b_, s_]])
            z0[:2 * n] += 1e-3 * rng.standard_normal(2 * n) / np.sqrt(2 * n)
            res = minimize(neg_log_ratio, z0, jac=True, method="L-BFGS-B",
                           bounds=[(None, None)] * (2 * n) + [(b_, b_), (s_, s_)],
                           options=dict(maxiter=600, ftol=1e-15, gtol=1e-10))
            zf = res.x
            af = (zf[:n] + 1j * zf[n:2 * n]) / np.linalg.norm(zf[:2 * n])
            rr, dd, nn = ratio_batch(af[None, :], np.array([[b_]]), np.array([[s_]]))
            if dd[0] > 1e-6 and np.isfinite(rr[0]):
                best = max(best, rr[0])
        loc = 1 / np.linalg.svd(restricted_jacobian(b_, s_), compute_uv=False)[-1]
        table[ib, js] = max(best, loc)
        line += "s=%.2f: %9.4f [%8.4f]  " % (s_, best, loc)
    print(line)
ib, js = np.unravel_index(table.argmax(), table.shape)
print("    largest entry %.6f at (beta,s) = (%.2f,%.2f);  on the new boundary pieces: max over s=1: %.4f, max over beta=1: %.4f"
      % (table.max(), gg[ib], gg[js], table[:, -1].max(), table[-1, :].max()))
print("time %.1f s" % (time.time() - t00))

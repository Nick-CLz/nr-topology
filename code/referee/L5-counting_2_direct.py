"""L5-counting, script 2: direct numerical solution of the ORIGINAL problem for n = 3.

Find all x in C^3 of norm rho for which S(z) = sum_j (H+|z-x_j|^2)^2 is constant on |z|=1.
The solver uses only the values of S at five points of the circle (S is a trigonometric
polynomial of degree 2, so five equidistant points decide) and the norm.  It does not use E_1, E_2,
the sphere S^2 or the vector n of the draft.  Solutions are identified modulo rotation by the
Hermitian matrix x x^*.  Afterwards the results are compared with the claims of the remark:
  * number of solutions: 2 for H >= -1;
  * for H < -1: other solutions exist iff (16-4 sqrt2)/7 <= rho^2/(-1-H) <= (16+4 sqrt2)/7;
  * n = i x cross conj(x)/rho^2 is (a,a,b) up to order, with ab = -1-2(1+H)/rho^2;
  * index of every zero of the section, and the sum of the indices (Euler number 2); for the
    other solutions the index must be the sign of det Hess = sign(b^2-2a^2).
Random starts, fixed seed, one core.
"""
import os
for var in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "VECLIB_MAXIMUM_THREADS"):
    os.environ.setdefault(var, "1")
import math
import time
import numpy as np

rng = np.random.default_rng(20261227)
ZK = np.exp(2j * np.pi * np.arange(5) / 5)
LO = (16 - 4 * math.sqrt(2)) / 7
HI = (16 + 4 * math.sqrt(2)) / 7


def residual(x, H, rho2):
    """x: (N,3) complex.  Returns (N,6) residuals and (N,6,6) Jacobian with respect to (Re x, Im x)."""
    d = ZK[None, :, None] - x[:, None, :]                       # (N,5,3)
    q = H + (d * d.conj()).real
    S = (q * q).sum(axis=2)                                     # (N,5)
    # d|z-x|^2 = -2 Re(conj(z-x) dx)
    g = -4.0 * q * d                                            # derivative: Re g -> d/dRe x, Im g -> d/dIm x
    J = np.concatenate([g.real, g.imag], axis=2)                # (N,5,6)
    S = S - S.mean(axis=1, keepdims=True)
    J = J - J.mean(axis=1, keepdims=True)
    nr = (x * x.conj()).real.sum(axis=1) - rho2
    Jn = 2 * np.concatenate([x.real, x.imag], axis=1)
    return np.concatenate([S, nr[:, None]], axis=1), np.concatenate([J, Jn[:, None, :]], axis=1)


def solve(H, rho2, N=1500, iters=120):
    """Levenberg-Marquardt from N random points of the sphere |x| = rho."""
    x = rng.normal(size=(N, 3)) + 1j * rng.normal(size=(N, 3))
    x *= (math.sqrt(rho2) / np.linalg.norm(x, axis=1))[:, None]
    mu = np.full(N, 1e-2)
    r, J = residual(x, H, rho2)
    f = (r * r).sum(axis=1)
    I = np.eye(6)
    for _ in range(iters):
        A = np.einsum("nki,nkj->nij", J, J)
        gr = np.einsum("nki,nk->ni", J, r)
        scale = np.einsum("nii->n", A) / 6 + 1e-300
        M = A + (mu * scale)[:, None, None] * I + 1e-15 * scale[:, None, None] * I
        st = -np.linalg.solve(M, gr[:, :, None])[:, :, 0]
        xn = x + st[:, :3] + 1j * st[:, 3:]
        rn, Jn = residual(xn, H, rho2)
        fn = (rn * rn).sum(axis=1)
        better = fn < f
        x[better], r[better], J[better], f[better] = xn[better], rn[better], Jn[better], fn[better]
        mu = np.where(better, mu * 0.15, np.minimum(mu * 5, 1e8))
        mu = np.maximum(mu, 1e-14)
    return x, np.sqrt(f)


def clusters(x, tol):
    """representatives modulo rotation, by the matrix x x^* / |x|^2"""
    P = x[:, :, None] * x[:, None, :].conj()
    P = P / np.einsum("nii->n", P).real[:, None, None]
    F = np.concatenate([P.real.reshape(len(x), 9), P.imag.reshape(len(x), 9)], axis=1)
    reps, counts = [], []
    left = np.arange(len(x))
    while len(left):
        i = left[0]
        near = np.linalg.norm(F[left] - F[i], axis=1) < tol
        reps.append(x[i])
        counts.append(int(near.sum()))
        left = left[~near]
    return reps, counts


def section(x, H):
    """(E_1,E_2) taken from the Fourier coefficients of S, no closed formula used"""
    M = 8
    z = np.exp(2j * np.pi * np.arange(M) / M)
    S = sum((H + np.abs(z - xj) ** 2) ** 2 for xj in x)
    c = [(S * z**k).mean() for k in (1, 2)]                    # coefficient of e^{-ikt}
    return np.array([-c[0], c[1]])


def index(x, H):
    """sign of det of the real derivative of (E_1,E_2) on the orthogonal complement of C x (complex orientation)"""
    u, _, _ = np.linalg.svd(x.reshape(3, 1), full_matrices=True)
    e, fvec = u[:, 1], u[:, 2]
    h = 1e-5 * np.linalg.norm(x)
    cols = []
    for t in (e, 1j * e, fvec, 1j * fvec):
        d = (section(x + h * t, H) - section(x - h * t, H)) / (2 * h)
        cols.append([d[0].real, d[0].imag, d[1].real, d[1].imag])
    A = np.array(cols).T
    sc = np.abs(A).max(axis=1)
    A = A / sc[:, None]
    return np.linalg.det(A)


def is_regular(x):
    s = [abs(x[0] - x[1]), abs(x[0] - x[2]), abs(x[1] - x[2])]
    return max(s) - min(s) < 1e-3 * max(s) and abs(x.sum()) < 1e-3 * max(s)


def report(H, rho2, predicted, clus_tol=1e-3, good=1e-9, N=1500, iters=120, show=False):
    x, res = solve(H, rho2, N=N, iters=iters)
    scale = max(1.0, rho2) ** 2 + H * H
    conv = res < good * scale
    # starts that did not converge must be stuck at clearly positive local minima, not near a missed zero
    gap = f"{res[conv].max():.0e}/" + (f"{res[~conv].min():.0e}" if (~conv).any() else "-")
    reps, counts = clusters(x[conv], clus_tol)
    reg = [is_regular(r) for r in reps]
    dets = [index(r, H) for r in reps]
    s = H + 1
    worst = 0.0
    bad_form = 0
    bad_index = 0
    for r, isr, det in zip(reps, reg, dets):
        n = (1j * np.cross(r, r.conj()) / rho2).real
        if isr:
            worst = max(worst, np.abs(np.abs(n) - 1 / math.sqrt(3)).max())
            continue
        # two equal components a, one component b
        best = min((abs(n[i] - n[j]), i, j, 3 - i - j) for i, j in ((0, 1), (0, 2), (1, 2)))
        a, b = (n[best[1]] + n[best[2]]) / 2, n[best[3]]
        err = max(best[0], abs(a * b + 1 + 2 * s / rho2), abs(2 * a * a + b * b - 1))
        worst = max(worst, err)
        if abs(a - b) < 1e-3:
            bad_form += 1
        # Hessian -(rho^2(a-b)/2)(t1^2+t2^2-t3^2) on n^perp: sign of its determinant is that of b^2-2a^2
        if abs(b * b - 2 * a * a) > 1e-2 and np.sign(det) != np.sign(b * b - 2 * a * a):
            bad_index += 1
    nreg, nother = sum(reg), len(reps) - sum(reg)
    ind = [0 if abs(d) < 1e-4 else int(np.sign(d)) for d in dets]
    okk = (nreg == 2 and nother == predicted and bad_form == 0 and bad_index == 0 and worst < 5e-3)
    print(f"H={H:8.4f} rho^2={rho2:9.5f}" + (f" ratio={rho2/(-s):8.5f}" if s < 0 else " " * 15)
          + f"  converged {conv.sum():5d}/{len(res)}  regular {nreg}  other {nother:2d} (claim {predicted:2d})"
          + f"  indices + {ind.count(1)} - {ind.count(-1)} 0 {ind.count(0)}  sum {sum(ind):+d}"
          + f"  max error of the description {worst:.1e}  smallest cluster {min(counts)}"
          + f"  residual: largest converged/smallest not converged {gap}"
          + ("  ok" if okk else "  *** CHECK ***"))
    if show:
        for r, c, d in zip(reps, counts, dets):
            r = r * np.exp(-1j * np.angle(r[np.argmax(np.abs(r))]))
            print("       ", np.round(r, 6), "hits", c, "det", f"{d:+.3e}")
    return okk, sum(ind)


t0 = time.time()
allok = True
print("--- H >= -1: the claim is exactly two solutions modulo rotation, both of index +1")
for H in (-1.0, -0.999, -0.75, -0.3, 0.0, 1.0, 25.0):
    for rho2 in (0.01, 0.5, 3.0, 40.0):
        okk, si = report(H, rho2, 0, N=600)
        allok &= okk and si == 2
print(f"    time {time.time()-t0:.1f}s")
print("--- H < -1: further solutions iff the ratio rho^2/(-1-H) lies in", (LO, HI))
for H in (-1.01, -2.0, -7.5):
    sig = -1 - H
    for ratio, pred in ((0.2, 0), (1.2, 0), (LO - 1e-3, 0), (LO + 1e-3, 12), (1.49, 12), (1.5, 6), (1.51, 12), (1.75, 12),
                        (2.0, 12), (2.5, 12), (3.0, 12), (HI - 1e-3, 12), (HI + 1e-3, 0), (3.5, 0), (12.0, 0)):
        okk, si = report(H, ratio * sig, pred, clus_tol=2e-3, N=700)
        allok &= okk
        # at ratio 3/2 the regular triangles are degenerate zeros (determinant 0, index -2 each), so skip the sum there
        if ratio != 1.5:
            allok &= si == 2
print(f"    time {time.time()-t0:.1f}s")
print("--- the end points themselves: 6 further solutions, all degenerate (n = +-(1/2,1/2,+-1/sqrt2) up to order)")
for ratio in (LO, HI):
    okk, _ = report(-2.0, ratio, 6, clus_tol=2e-2, good=1e-10, N=500, iters=400)
    allok &= okk
print(f"    time {time.time()-t0:.1f}s")
print("--- the solutions for H=-2, rho^2=3 (the case of Theorem thm:topneg(ii))")
report(-2.0, 3.0, 12, show=True)
print("all comparisons agree:", allok, f"  time {time.time()-t0:.1f}s")

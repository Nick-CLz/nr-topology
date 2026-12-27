"""Checker L4, part 4: Remark rem:three (n = 3).

A. reduction: Fourier coefficients of sum_j (H+|e^{it}-x_j|^2)^2, the parametrisation of the zeros of E_2 by the sphere S^2,
   E_1(x) = 0 iff Y is parallel to nu, gradient of Phi, Hessian form;
B. H >= -1: Newton from random starts on the original equations finds equilateral triangles only; critical points of Phi on
   S^2 from random starts: only +-(1,1,1)/sqrt 3; the Hessian form is definite there;
C. H < -1: zeros which are not equilateral exist if and only if q = rho^2/(-1-H) is in [(16-4 sqrt 2)/7, (16+4 sqrt 2)/7]:
   Newton and the exact description, on a grid, near and at the end points; indices and the theorem of Poincare and Hopf.
"""
import os
for v in ("OMP_NUM_THREADS", "VECLIB_MAXIMUM_THREADS", "OPENBLAS_NUM_THREADS"):
    os.environ.setdefault(v, "1")
import time
import numpy as np
import sympy as sp

T0 = time.time()
rng = np.random.default_rng(3)
R2 = np.sqrt(2)
q1, q2 = (16 - 4 * R2) / 7, (16 + 4 * R2) / 7


def E(x, s):
    """E_1/2 and E_2 of the paper for n = 3, s = H + 1"""
    return (x * (s + np.abs(x) ** 2)).sum(-1), (x ** 2).sum(-1)


print("A. reduction")
err = np.zeros(6)
for _ in range(300):
    x = rng.standard_normal(3) + 1j * rng.standard_normal(3)
    H = rng.uniform(-6, 4)
    t = 2 * np.pi * np.arange(16) / 16
    f = ((H + np.abs(np.exp(1j * t)[:, None] - x) ** 2) ** 2).sum(1)
    c = np.fft.fft(f) / 16                                    # c[1], c[2] = coefficients of e^{it}, e^{2it}
    e1, e2 = E(x, H + 1)
    err[0] = max(err[0], abs(np.conj(c[1]) + 2 * e1), abs(np.conj(c[2]) - e2))    # (-1)^k E_k, conjugated
    rho = rng.uniform(0.2, 4)
    Q = np.linalg.qr(rng.standard_normal((3, 3)))[0]
    u, v = Q[:, 0], Q[:, 1]
    nu = np.cross(u, v)
    y = rho / R2 * (u + 1j * v)
    s = H + 1
    e1, e2 = E(y, s)
    Y = s + rho ** 2 / 2 * (1 - nu ** 2)
    err[1] = max(err[1], abs(e2), abs(np.linalg.norm(y) - rho), np.abs(np.abs(y) ** 2 - rho ** 2 / 2 * (1 - nu ** 2)).max())
    err[2] = max(err[2], abs(abs(e1) - rho / R2 * np.linalg.norm(Y - (Y @ nu) * nu)))
    Phi = lambda m: ((s + rho ** 2 / 2) * m - rho ** 2 / 6 * m ** 3).sum()
    h = 1e-5
    err[3] = max(err[3], max(abs((Phi(nu + h * e) - Phi(nu - h * e)) / (2 * h) - Y[i]) for i, e in enumerate(np.eye(3))))
print(f"   coefficients (-1)^k E_k with E_1 = 2 sum x_j(s+|x_j|^2), E_2 = sum x_j^2: error {err[0]:.1e};  frames: {err[1]:.1e};"
      f"  |E_1/2| = rho/sqrt2 |Y - (Y.nu)nu|: {err[2]:.1e};  grad Phi = Y: {err[3]:.1e}")


def critical_points(s, rho2, N=400):
    """critical points of Phi on S^2 (Y = kappa nu) by Newton's method in (nu, kappa) from random starts"""
    nu = rng.standard_normal((N, 3))
    nu /= np.linalg.norm(nu, axis=1)[:, None]
    z = np.hstack([nu, ((s + rho2 / 2 * (1 - nu ** 2)) * nu).sum(1)[:, None]])
    with np.errstate(all="ignore"):
        for _ in range(60):
            n, k = z[:, :3], z[:, 3]
            F = np.hstack([s + rho2 / 2 * (1 - n ** 2) - k[:, None] * n, ((n ** 2).sum(1) - 1)[:, None]])
            J = np.zeros((N, 4, 4))
            for i in range(3):
                J[:, i, i] = -rho2 * n[:, i] - k
                J[:, i, 3] = -n[:, i]
                J[:, 3, i] = 2 * n[:, i]
            J += 1e-15 * np.eye(4)
            z = np.nan_to_num(z - np.clip(np.linalg.solve(J, F[..., None])[..., 0], -5, 5))
    n, k = z[:, :3], z[:, 3]
    F = np.hstack([s + rho2 / 2 * (1 - n ** 2) - k[:, None] * n, ((n ** 2).sum(1) - 1)[:, None]])
    ok = np.abs(F).max(1) < 1e-9 * (1 + abs(s) + rho2)
    pts = {}
    for a, b in zip(n[ok], k[ok]):
        pts.setdefault(tuple(np.round(a, 5) + 0.0), (a, b))
    out = []
    for a, b in pts.values():
        U = np.linalg.svd(a[None, :])[2][1:]
        ev = np.linalg.eigvalsh(-(U * (rho2 * a + b)) @ U.T)      # Hessian form of the remark on the plane nu^perp
        # the same by finite differences along the sphere
        P = lambda m: ((s + rho2 / 2) * (m / np.linalg.norm(m)) - rho2 / 6 * (m / np.linalg.norm(m)) ** 3).sum()
        h = 1e-4
        D = np.array([[(P(a + h * (U[i] + U[j])) - P(a + h * (U[i] - U[j])) - P(a - h * (U[i] - U[j])) + P(a - h * (U[i] + U[j]))) / (4 * h * h) for j in range(2)] for i in range(2)])
        err[4] = max(err[4], np.abs(np.sort(np.linalg.eigvalsh(D)) - ev).max() / (1 + abs(s) + rho2))
        out.append((a, b, ev))
    return out


def newton_x(s, rho2, N=400, iters=80):
    """zeros of (E_1, E_2) on |x|^2 = rho2, original unknowns; returns the zeros found"""
    X = rng.standard_normal((N, 3)) + 1j * rng.standard_normal((N, 3))
    nor = lambda X: X * np.sqrt(rho2 / (np.abs(X) ** 2).sum(1))[:, None]
    X = nor(X)
    mer = lambda X: (abs(E(X, s)[0]) / (abs(s) + rho2)) ** 2 + (abs(E(X, s)[1]) / np.sqrt(rho2)) ** 2
    f = mer(X)
    for _ in range(iters):
        e1, e2 = E(X, s)
        w = abs(s) + rho2
        a = np.stack([(s + 2 * np.abs(X) ** 2) / w, 2 * X / np.sqrt(rho2)], 1)
        b = np.stack([X ** 2 / w, 0 * X], 1)
        cu, cv = a + b, 1j * (a - b)
        A = np.zeros((N, 5, 6))
        A[:, :2, :3], A[:, :2, 3:], A[:, 2:4, :3], A[:, 2:4, 3:] = cu.real, cv.real, cu.imag, cv.imag
        A[:, 4, :3], A[:, 4, 3:] = X.real, X.imag
        r = np.stack([e1.real / w, e2.real / np.sqrt(rho2), e1.imag / w, e2.imag / np.sqrt(rho2), 0 * e1.real], 1)
        G = A @ A.transpose(0, 2, 1) + 1e-14 * np.eye(5)
        d = -(A.transpose(0, 2, 1) @ np.linalg.solve(G, r[..., None]))[..., 0]
        d = d[:, :3] + 1j * d[:, 3:]
        for t in (1, 0.5, 0.2, 0.05, 0.01):
            Z = nor(X + t * d)
            g = mer(Z)
            m = g < f
            X[m], f[m] = Z[m], g[m]
    return X[f < 1e-24]


def equilateral(X):
    r = np.abs(X)
    a = np.sort(np.angle(X), axis=1)
    gap = np.diff(np.hstack([a, a[:, :1] + 2 * np.pi]), axis=1)
    return (np.ptp(r, axis=1) < 1e-5 * r.max(1)) & (np.abs(gap - 2 * np.pi / 3).max(1) < 1e-5)


print("B. H >= -1")
tot = bad = cp = 0
definite = True
for H in (-1.0, -0.999, -0.9, -0.5, 0.0, 1.0, 10.0):
    for rho2 in (0.01, 0.3, 1.0, 3.0, 10.0, 300.0):
        X = newton_x(H + 1, rho2, 150)
        tot += len(X)
        bad += int(np.sum(~equilateral(X)))
        C = critical_points(H + 1, rho2, 150)
        cp = max(cp, len(C))
        definite &= all(np.allclose(np.abs(a), 1 / np.sqrt(3)) and ev[0] * ev[1] > 0 for a, b, ev in C) and len(C) == 2
print(f"   42 pairs (H, rho): {tot} zeros found, {bad} not equilateral; critical points of Phi: always {cp}, namely +-(1,1,1)/sqrt3 with definite Hessian: {definite};"
      f" Hessian form against finite differences: {err[4]:.1e}")

print(f"C. H < -1; interval of the remark for q = rho^2/(-1-H): [{q1:.6f}, {q2:.6f}]")
t = sp.symbols("t", real=True)
prod = sp.cos(t) / sp.sqrt(2) * sp.sin(t)
print("   exact: ab = cos t sin t/sqrt2 has the range", sp.calculus.util.function_range(prod, t, sp.Interval(0, sp.pi)),
      "; end points", [sp.radsimp(sp.solve(sp.Eq(-1 + 2 / sp.Symbol("q"), c), sp.Symbol("q"))[0]) for c in (sp.sqrt(2) / 4, -sp.sqrt(2) / 4)])
bad = []
rows = []
grid = np.concatenate([np.linspace(0.05, 6, 60), [q1 - 1e-3, q1 + 1e-3, q2 - 1e-3, q2 + 1e-3, 1.5, 2.0, 3.0]])
for q in grid:
    H = -1 - rng.uniform(0.2, 5)
    rho2 = q * (-1 - H)
    X = newton_x(H + 1, rho2, 250)
    nonreg = int(np.sum(~equilateral(X)))
    inside = q1 <= q <= q2
    if (nonreg > 0) != inside:
        bad.append(float(q))
    if len(X[~equilateral(X)]):
        x = X[~equilateral(X)][0]
        z = np.exp(1j * np.linspace(0, 2 * np.pi, 50))
        f = ((H + np.abs(z[:, None] - x) ** 2) ** 2).sum(1)
        err[5] = max(err[5], np.ptp(f) / np.abs(f).max())
    C = critical_points(H + 1, rho2, 500)
    ind = [int(np.sign(ev[0] * ev[1])) for a, b, ev in C]
    rows.append((round(float(q), 4), len(C), sum(ind)))
print(f"   Newton on the original equations, {len(grid)} values of q in [0.05, 6]: disagreements with the interval: {bad};"
      f"  sum_j(H+|z-x_j|^2)^2 on |z|=1 for the zeros which are not equilateral: relative variation {err[5]:.1e}")
print("   critical points of Phi (q, number, sum of the indices):", [r for r in rows if q1 - 0.2 < r[0] < q2 + 0.3][::4])
print("   values of q (not within 0.01 of an end point) for which the sum of the indices is not chi(S^2) = 2:",
      [r for r in rows if min(abs(r[0] - q1), abs(r[0] - q2)) > 0.01 and r[2] != 2],
      "(at q = 3/2 the equilateral triangles themselves are degenerate: s + 2|x_j|^2 = 0)")
print("   numbers of critical points: outside", sorted({r[1] for r in rows if not q1 <= r[0] <= q2}), " inside", sorted({r[1] for r in rows if q1 + 1e-2 <= r[0] <= q2 - 1e-2}))
for q, name in ((q1, "left"), (q2, "right")):
    a = 0.5
    b = (-1 + 2 / q) / a
    nu = np.array([a, a, b])
    s, rho2 = -1.0, q
    kap = -(a + b) * rho2 / 2
    Y = s + rho2 / 2 * (1 - nu ** 2)
    Q = np.linalg.svd(nu[None, :])[2]
    u = Q[1]
    v = np.cross(nu, u)
    x = np.sqrt(rho2 / 2) * (u + 1j * v)
    e = E(x, s)
    print(f"   {name} end point q={q:.6f}: nu = (1/2, 1/2, {b:+.6f}), |nu|^2 = {nu @ nu:.12f}, |Y - kappa nu| = {np.abs(Y - kap * nu).max():.1e},"
          f" |E_1|, |E_2| = {abs(e[0]):.1e}, {abs(e[1]):.1e}, moduli {np.round(np.abs(x), 4)}, equilateral: {bool(equilateral(x[None])[0])}")
print(f"total time {time.time() - T0:.1f}s")

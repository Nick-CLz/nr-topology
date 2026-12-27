#!/usr/bin/env python3
"""R10-new-claims, part 4: least-squares search for counterexamples to Theorem thm:main / thm:negshift,
exponent p = n-1, shifts H in {-1, -0.9, -0.3, 0, 0.5, 4}; positive control with H in {-1.5, -1.05}.

usage:  python3 R10-new-claims_4_search_integer.py n [B] [seed]       (n = 3, 4, 5, 6; default B = 3000, 3000, 2000, 1500)

For every H the batched Levenberg-Marquardt iteration (analytic Jacobian) is started from B random
configurations x in C^n of very different shapes and scales and minimises |Psi(x)|^2, where Psi is the
normalised system (eq:Psi)/(eq:EPsi), i.e. E_k divided by ||x||^k D^(m-k) (1+c)^(l_k).  The scale of x is free.
The norm ||x|| starts in s0*[10^-1.5, 10^1.5] (s0 = sqrt|1+H|, or 1 if H = -1) and is kept in s0*[10^-4, 10^4].
End points are classified with delta = dist(x/||x||, R_n cap S) (exact minimum over labellings and rotations):
    zero, regular      : |Psi| < 1e-9 and delta < 1e-6
    zero, NOT regular  : |Psi| < 1e-9 and delta >= 1e-6      <- a counterexample if H >= -1
    not a zero         : |Psi| >= 1e-9: a local minimum of |Psi| with positive value.  Those that ran to the
                         bounds of the scale window belong to the limit systems (||x|| -> 0 or infinity) and
                         are listed separately; the smallest ones are polished with scipy least_squares.
NUMERICAL, double precision.
"""
import importlib.util
import os
import sys
import time

import numpy as np
from scipy.optimize import least_squares

here = os.path.dirname(os.path.abspath(__file__))
spec = importlib.util.spec_from_file_location("r10lib", os.path.join(here, "R10-new-claims_lib.py"))
lib = importlib.util.module_from_spec(spec)
spec.loader.exec_module(lib)

n = int(sys.argv[1]) if len(sys.argv) > 1 else 3
B = int(sys.argv[2]) if len(sys.argv) > 2 else {3: 3000, 4: 3000, 5: 2000, 6: 1500}.get(n, 1000)
seed = int(sys.argv[3]) if len(sys.argv) > 3 else 1000 + n
m = n - 1
rng = np.random.default_rng(seed)
t0 = time.time()
ok_all = True
print(f"n = {n}, m = {m}, B = {B} starts per H, seed = {seed}")


def selftest():
    """E_k against the FFT of the function itself, the analytic Jacobian against differences, regular polygons."""
    global ok_all
    X = lib.random_starts(rng, 40, n, 0.5)
    worst_E, worst_J = 0.0, 0.0
    for H in [-1.5, -1.0, -0.3, 0.0, 4.0]:
        E = lib.E_and_jac(X, n, H, want_jac=False)
        M = 64
        th = 2 * np.pi * np.arange(M) / M
        x = X[:, :n] + 1j * X[:, n:]
        F = np.sum((H + np.abs(np.exp(1j * th)[None, None, :] - x[:, :, None]) ** 2) ** m, axis=1)   # (B, M)
        # coefficient of e^{-ik theta}:  (1/M) sum F e^{+ik theta}
        for k in range(1, m + 1):
            ck = np.mean(F * np.exp(1j * k * th)[None, :], axis=1)
            scale = np.mean(np.abs(F), axis=1)
            worst_E = max(worst_E, np.max(np.abs(ck - (-1) ** k * E[:, k - 1]) / scale))
        # all higher coefficients vanish (trigonometric polynomial of degree <= m)
        for k in range(m + 1, m + 4):
            ck = np.mean(F * np.exp(1j * k * th)[None, :], axis=1)
            worst_E = max(worst_E, np.max(np.abs(ck) / np.mean(np.abs(F), axis=1)))
        r, J = lib.residual_and_jac(X, n, H)
        Jfd = lib.fd_jac(lambda Z: lib.residual(Z, n, H), X, h=1e-6)
        worst_J = max(worst_J, np.max(np.abs(J - Jfd)) / (np.max(np.abs(J)) + 1e-300))
    okE, okJ = worst_E < 1e-11, worst_J < 1e-6
    print(f"[{'PASS' if okE else 'FAIL'}] self-test: (-1)^k E_k = Fourier coefficient of e^(-ik theta) (FFT), "
          f"coefficients of orders m+1..m+3 vanish: max rel. error {worst_E:.2e}")
    print(f"[{'PASS' if okJ else 'FAIL'}] self-test: analytic Jacobian against central differences: {worst_J:.2e}")
    # regular polygons are zeros for every real H, and delta = 0
    w = np.exp(2j * np.pi * np.arange(n) / n)
    worst = 0.0
    for H in [-2.0, -1.0, -0.3, 0.0, 4.0]:
        for rad in [0.01, 0.7, 1.0, 3.0, 50.0]:
            z = rad * np.exp(0.37j) * w[rng.permutation(n)]
            Z = np.concatenate([z.real, z.imag])[None, :]
            worst = max(worst, np.max(np.abs(lib.residual(Z, n, H))), lib.dist_regular(Z, n)[0] ** 2)
    okR = worst < 1e-12
    print(f"[{'PASS' if okR else 'FAIL'}] self-test: labelled regular n-gons give Psi = 0 and delta = 0: {worst:.2e}")
    ok_all = ok_all and okE and okJ and okR


def local_constant(H):
    """smallest nonzero singular value of d Psi / d a at regular polygons, minimised over the radius:
    an upper bound for 1/C_n' in the stability estimate (local information only)."""
    w = np.exp(2j * np.pi * np.arange(n) / n)
    best = np.inf
    for rad in 10 ** np.linspace(-3, 3, 121):
        z = rad * w
        Z = np.concatenate([z.real, z.imag])[None, :]
        r, J = lib.residual_and_jac(Z, n, H)
        s = np.linalg.svd(J[0] * np.sqrt(n) * rad, compute_uv=False)     # derivative with respect to a = x/||x||
        best = min(best, np.sort(s)[2] if len(s) > 2 else np.sort(s)[0])
        # the two smallest singular values belong to rotation and scaling
    return best


def scale0(H):
    return np.sqrt(abs(1.0 + H)) if abs(1.0 + H) > 1e-9 else 1.0


def make_proj(H):
    lo, hi = scale0(H) * 1e-4, scale0(H) * 1e4

    def proj(Z):
        nrm = np.sqrt(np.sum(Z ** 2, axis=1))
        fac = np.clip(nrm, lo, hi) / nrm
        return Z * fac[:, None]
    return proj


def polish(Xrow, H):
    f = lambda z: lib.residual(z[None, :], n, H)[0]
    jac = lambda z: lib.residual_and_jac(z[None, :], n, H)[1][0]
    sol = least_squares(f, Xrow, jac=jac, method='trf', x_scale='jac', xtol=1e-15, ftol=1e-15, gtol=1e-15, max_nfev=300)
    return sol.x, np.linalg.norm(sol.fun)


def run(H, control=False):
    global ok_all
    X0 = lib.random_starts(rng, B, n, H)
    X, r = lib.lm_batch(lambda Z: lib.residual_and_jac(Z, n, H), X0, iters=200, proj=make_proj(H))
    res = np.linalg.norm(r, axis=1)
    delta = lib.dist_regular(X, n)
    scale = np.sqrt(np.sum(X ** 2, axis=1)) / scale0(H)
    inside = (scale > 1e-3) & (scale < 1e3)
    # polish the non-zeros with the smallest residuals inside the scale window
    idx = np.where((res >= 1e-9) & inside)[0]
    idx = idx[np.argsort(res[idx])][:10]
    for i in idx:
        xs, rs = polish(X[i], H)
        X[i], res[i] = xs, rs
        delta[i] = lib.dist_regular(xs[None, :], n)[0]
        scale[i] = np.linalg.norm(xs) / scale0(H)
    inside = (scale > 1e-3) & (scale < 1e3)
    zero = res < 1e-9
    reg = zero & (delta < 1e-6)
    nonreg = zero & (delta >= 1e-6)
    st_in = (~zero) & inside
    st_out = (~zero) & (~inside)
    line = (f"H = {H:7.3f}: zeros: regular {int(reg.sum()):5d}, NON-regular {int(nonreg.sum()):5d} | "
            f"not zeros: {int(st_in.sum()):5d} inside the scale window, {int(st_out.sum()):5d} at its bounds")
    print(line)
    for name, sel in (("inside", st_in), ("bounds", st_out)):
        if sel.any():
            j = np.where(sel)[0]
            jb = j[np.argmin(res[j])]
            ratio = res[j] / np.maximum(delta[j], 1e-300)
            print(f"      {name}: smallest |Psi| = {res[jb]:.4e} (delta = {delta[jb]:.3f}, ||x||/s0 = {scale[jb]:.2e}); "
                  f"smallest |Psi|/delta = {ratio.min():.3e}")
    if nonreg.any():
        j = np.where(nonreg)[0]
        print(f"      non-regular zeros: delta between {delta[j].min():.3e} and {delta[j].max():.3e}, "
              f"||x|| between {(scale[j] * scale0(H)).min():.4f} and {(scale[j] * scale0(H)).max():.4f}")
        jj = j[np.argmax(delta[j])]
        x = X[jj, :n] + 1j * X[jj, n:]
        print("      example (|x_j|, arg x_j / pi): " + ", ".join(f"({abs(z):.5f}, {np.angle(z) / np.pi:+.4f})" for z in x))
        if not control:
            ok_all = False
            print("      *** COUNTEREXAMPLE CANDIDATE for a shift H >= -1 ***")
    if control and not nonreg.any():
        print("      (control: no non-regular zero found - the search would have missed the known ones)")
        ok_all = False
    return res, delta


selftest()
print("--- shifts covered by the theorems (H >= -1): no non-regular zero may appear")
for H in [-1.0, -0.9, -0.3, 0.0, 0.5, 4.0]:
    run(H)
    print(f"      local constant: min over radii of the smallest nonzero singular value of dPsi/da at regular n-gons = "
          f"{local_constant(H):.4e}")
print("--- positive control (H < -1, Proposition prop:negative (i)): non-regular zeros must be found")
for H in [-1.001, -1.05, -1.5]:
    res, delta = run(H, control=True)
    print(f"      (the zeros of Proposition prop:negative (i) have ||x|| = sqrt(n(-1-H)) = {np.sqrt(n * (-1 - H)):.4f})")
print(f"elapsed {time.time() - t0:.1f} s")
print("ALL PASS" if ok_all else "SOME CHECK FAILED / CANDIDATE FOUND")
sys.exit(0 if ok_all else 1)

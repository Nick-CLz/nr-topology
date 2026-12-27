#!/usr/bin/env python3
"""R10-new-claims, part 4b: smallest residual for p = n-1 AWAY FROM the regular n-gons.

usage:  python3 R10-new-claims_4b_excluded.py n [B]          n = 3, 4, 5, 6

Normalised residual of Theorem thm:topology (ii):
    rho(x;H) = ( sum_{k=1}^{m} |E_k(x;H)|^2 / (||x||^(2k) (1+H+||x||^2)^(2(m-k))) )^(1/2),    m = n-1,
delta = dist(x/||x||, R_n cap S)  (exact minimum over the labelled regular n-gons and rotations).
For each H in {-1, -0.9, -0.3, 0, 0.5, 4}:
   (A) minimise rho subject to delta >= 0.1 (penalty method), from B random starts;
   (B) minimise the quotient rho/delta over all x (no exclusion): its infimum is, up to the difference between
       dist to R_n and dist to R_n cap S, the reciprocal of the best constant C_n for this H.
A counterexample to Theorem thm:main / thm:negshift would give the value 0 in (A) and in (B).
Positive control: H = -1.05 < -1, where (A) must find 0 (Proposition prop:negative (i)).
The scale of x is free: ||x|| in s0*[10^-4, 10^4], s0 = sqrt(1+H) (s0 = 1 for H = -1).
NUMERICAL, double precision.
"""
import importlib.util
import os
import sys
import time

import numpy as np

here = os.path.dirname(os.path.abspath(__file__))


def load(name, fn):
    spec = importlib.util.spec_from_file_location(name, os.path.join(here, fn))
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


lib = load("r10lib", "R10-new-claims_lib.py")
lib2 = load("r10lib2", "R10-new-claims_lib2.py")
n = int(sys.argv[1]) if len(sys.argv) > 1 else 3
B = int(sys.argv[2]) if len(sys.argv) > 2 else {3: 1500, 4: 1500, 5: 1200, 6: 700}.get(n, 400)
m = n - 1
T = lib.regular_templates(n)
rng = np.random.default_rng(4500 + n)
t0 = time.time()
ok_all = True


def rho_and_jac(X, H):
    """E_k/(||x||^k D^(m-k)) as a real vector and its Jacobian (D = 1+H+||x||^2; for H < -1: |1+H|+||x||^2)."""
    E, dEu, dEv = lib.E_and_jac(X, n, H)
    R2 = np.sum(X ** 2, axis=1)
    D = abs(1.0 + H) + R2
    ks = np.arange(1, m + 1)
    N = np.exp(0.5 * ks[None, :] * np.log(R2)[:, None] + (m - ks)[None, :] * np.log(D)[:, None])
    dlog = 0.5 * ks[None, :] / R2[:, None] + (m - ks)[None, :] / D[:, None]
    P = E / N
    dP = np.concatenate([dEu, dEv], axis=2) / N[:, :, None] - (P * dlog)[:, :, None] * 2.0 * X[:, None, :]
    return np.concatenate([P.real, P.imag], axis=1), np.concatenate([dP.real, dP.imag], axis=1)


def fun_penalty(H, d0, weight=10.0):
    def fj(X, idx):
        r, J = rho_and_jac(X, H)
        d, gd = lib2.dist_and_grad(X, n, T)
        pen = weight * np.maximum(0.0, 1.0 - d / d0)
        gp = np.where((d < d0)[:, None], -weight / d0 * gd, 0.0)
        return np.concatenate([r, pen[:, None]], axis=1), np.concatenate([J, gp[:, None, :]], axis=1)
    return fj


def fun_ratio(H):
    def fj(X, idx):
        r, J = rho_and_jac(X, H)
        d, gd = lib2.dist_and_grad(X, n, T)
        d = np.maximum(d, 1e-9)
        return r / d[:, None], J / d[:, None, None] - (r / d[:, None] ** 2)[:, :, None] * gd[:, None, :]
    return fj


def scale0(H):
    return np.sqrt(abs(1.0 + H)) if abs(1.0 + H) > 1e-9 else 1.0


def proj(H):
    s = scale0(H)

    def pr(X, idx):
        nrm = np.sqrt(np.sum(X ** 2, axis=1))
        return X * (np.clip(nrm, 1e-4 * s, 1e4 * s) / nrm)[:, None]
    return pr


def test_jac():
    global ok_all
    worst = 0.0
    for H in (-1.0, -0.3, 0.5):
        X = lib.random_starts(rng, 12, n, H)
        a = X[:, :n] + 1j * X[:, n:]
        ip = np.sort(np.abs(a @ np.conj(T).T), axis=1) / np.linalg.norm(X, axis=1)[:, None]
        good = ip[:, -1] - ip[:, -2] > 1e-3                  # the distance is differentiable there
        for f in (fun_penalty(H, 2.0), fun_ratio(H)):
            r, J = f(X, None)
            Jfd = lib.fd_jac(lambda Z: f(Z, None)[0], X, h=1e-6)
            e = np.max(np.abs(J - Jfd), axis=(1, 2)) / np.max(np.abs(J), axis=(1, 2))
            if good.any():
                worst = max(worst, np.max(e[good]))
    ok = worst < 1e-5
    ok_all = ok_all and ok
    print(f"[{'PASS' if ok else 'FAIL'}] self-test: analytic Jacobians of both objective functions against differences: {worst:.1e}")


print(f"n = {n}, B = {B} starts per H and problem")
test_jac()


def show(X):
    x = X[:n] + 1j * X[n:]
    x = x / np.linalg.norm(x)
    x = x * np.exp(-1j * np.angle(x[np.argmax(np.abs(x))]))
    x = x[np.argsort(np.angle(x))]
    return " ".join(f"{abs(z):.4f}<{np.angle(z) / np.pi:+.4f}" for z in x)


glob = (np.inf, None)
for H in [-1.0, -0.9, -0.3, 0.0, 0.5, 4.0, -1.05]:
    X0 = lib.random_starts(rng, B, n, H)
    X, r = lib2.lm_active(fun_penalty(H, 0.1), X0, iters=400, proj=proj(H))
    val = np.linalg.norm(r[:, :2 * m], axis=1)
    d, _ = lib2.dist_and_grad(X, n, T)
    sel = np.where(d >= 0.098)[0]
    j = sel[np.argmin(val[sel])]
    sc = np.linalg.norm(X, axis=1) / scale0(H)
    line = (f"H = {H:6.2f}: (A) min rho with delta >= 0.1: {val[j]:.6e} at delta = {d[j]:.3f}, ||x||/s0 = {sc[j]:.1e} "
            f"({len(sel)} runs)")
    # restricted to the runs that stayed inside 10^-2 < ||x||/s0 < 10^2
    s2 = sel[(sc[sel] > 1e-2) & (sc[sel] < 1e2)]
    if s2.size:
        jj = s2[np.argmin(val[s2])]
        line += f"; inside 0.01 < ||x||/s0 < 100: {val[jj]:.6e} (delta {d[jj]:.3f}, ||x||/s0 {sc[jj]:.2g})"
    if H == -1.05:
        good = val[j] < 1e-9
        ok_all = ok_all and good
        print(line + ("   <- positive control: a non-regular solution, as it should be" if good else "   CONTROL FAILED"))
        print("      its points |a_j|<arg/pi: " + show(X[j]))
        continue
    if val[j] < 1e-9:
        ok_all = False
        line += "   *** COUNTEREXAMPLE CANDIDATE ***"
    if val[j] < glob[0]:
        glob = (val[j], H)
    Xq, rq = lib2.lm_active(fun_ratio(H), lib.random_starts(rng, B, n, H), iters=400, proj=proj(H))
    q = np.linalg.norm(rq, axis=1)
    dq, _ = lib2.dist_and_grad(Xq, n, T)
    i = np.argmin(q)
    ok_all = ok_all and q[i] > 1e-9
    print(line + f" | (B) min rho/delta = {q[i]:.6e} at delta = {dq[i]:.3g}, ||x||/s0 = {np.linalg.norm(Xq[i]) / scale0(H):.1e}")
    if H in (-1.0, 0.0):
        print("      minimiser of (A): |a_j|<arg/pi: " + show(X[j]))
print(f"smallest residual over all H >= -1 tested, delta >= 0.1: {glob[0]:.6e} (H = {glob[1]})")
print(f"elapsed {time.time() - t0:.1f} s")
print("ALL PASS" if ok_all else "SOME CHECK FAILED / CANDIDATE FOUND")
sys.exit(0 if ok_all else 1)

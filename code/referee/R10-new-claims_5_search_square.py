#!/usr/bin/env python3
"""R10-new-claims, part 5: the compact family Psi(a; beta, s), (beta, s) in [0,1]^2, of Section 9.6
(Lemma lem:square2, Theorem thm:topneg (i), Theorem thm:topology (i)-(iii), Proposition prop:square).

usage:  python3 R10-new-claims_5_search_square.py n [B]          (n = 3, 4, 5, 6)

  (0) (eq:EPsi): Psi(a; beta, s) computed from (eq:Psi) agrees with E_k / (||x||^k D^(m-k) (1+c)^(l_k));
  (1) fixed H and fixed norm rho (the section sigma_{H,rho} on the sphere), H in {-1,-0.9,-0.3,0,0.5,4},
      rho/s0 in {0.03, 0.1, 0.3, 1, 3, 10, 30}: search for zeros on the sphere; all zeros must be regular
      n-gons, and the classes found are counted (there are (n-1)! of them);
  (2) random (beta, s) in [0,1]^2, one third of them on the boundary of the square (the limit systems),
      and the four corners: zeros of Psi(.; beta, s) on the sphere; smallest positive local minimum of |Psi|;
  (3) index +1: the determinant of the intrinsic derivative at a regular n-gon (real 2m x 2m matrix in the
      complex orientations of source and target) is positive on a grid of [0,1]^2 (boundary included).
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
B = int(sys.argv[2]) if len(sys.argv) > 2 else {3: 1500, 4: 1500, 5: 1200, 6: 900}.get(n, 600)
m = n - 1
rng = np.random.default_rng(2000 + n)
t0 = time.time()
ok_all = True
G = lib.gammas(n)
print(f"n = {n}, m = {m}, (n-1)! = {len(lib.regular_templates(n))}, B = {B}")


def psi_and_jac(Z, beta, s):
    """Psi(a; beta, s), a = Z/|Z|, as a real vector (B, 2m), and its Jacobian with respect to Z (B, 2m, 2n).
    beta, s: arrays (B,)."""
    Bn = Z.shape[0]
    nrm = np.sqrt(np.sum(Z ** 2, axis=1))
    A = Z / nrm[:, None]
    a = A[:, :n] + 1j * A[:, n:]
    t = a.real ** 2 + a.imag ** 2
    b = beta[:, None] + (1 - beta)[:, None] * t
    P = np.empty((Bn, m), dtype=complex)
    dPu = np.empty((Bn, m, n), dtype=complex)
    dPv = np.empty((Bn, m, n), dtype=complex)
    for k in range(1, m + 1):
        lk = (m - k) // 2
        Gk = np.zeros_like(t)
        dG = np.zeros_like(t)
        for l in range(0, lk + 1):
            e = m - 2 * l - k
            c = (G[(k, l)] * s ** l * (1 - s) ** (lk - l))[:, None]
            tl = t ** l if l > 0 else 1.0
            be = b ** e if e > 0 else 1.0
            Gk = Gk + c * tl * be
            if l > 0:
                dG = dG + c * l * (t ** (l - 1) if l > 1 else 1.0) * be
            if e > 0:
                dG = dG + c * e * (1 - beta)[:, None] * tl * (b ** (e - 1) if e > 1 else 1.0)
        ak1 = a ** (k - 1) if k > 1 else np.ones_like(a)
        ak = ak1 * a
        P[:, k - 1] = np.sum(ak * Gk, axis=1)
        Ex = k * ak1 * Gk + ak * np.conj(a) * dG
        Exb = ak * a * dG
        dPu[:, k - 1, :] = Ex + Exb
        dPv[:, k - 1, :] = 1j * (Ex - Exb)
    dP = np.concatenate([dPu, dPv], axis=2)
    r = np.concatenate([P.real, P.imag], axis=1)
    Ja = np.concatenate([dP.real, dP.imag], axis=1)                 # derivative with respect to a (B, 2m, 2n)
    # chain rule for a = Z/|Z|
    JaA = np.einsum('bqd,bd->bq', Ja, A)
    J = (Ja - JaA[:, :, None] * A[:, None, :]) / nrm[:, None, None]
    return r, J, Ja


def chart(H, rho):
    D = 1.0 + H + rho ** 2
    beta = (1.0 + H) / D
    c = rho ** 2 / D ** 2
    return beta, c / (1 + c)


# ------------------------------------------------------------------ (0)
worst = 0.0
for H in [-1.0, -0.9, -0.3, 0.0, 0.5, 4.0]:
    X = lib.random_starts(rng, 50, n, H)
    rho = np.sqrt(np.sum(X ** 2, axis=1))
    beta, s = chart(H, rho)
    r1 = lib.residual(X, n, H)
    r2, _, _ = psi_and_jac(X, beta, s)
    worst = max(worst, np.max(np.abs(r1 - r2) / (1e-300 + np.max(np.abs(r1), axis=1)[:, None])))
ok0 = worst < 1e-9
print(f"[{'PASS' if ok0 else 'FAIL'}] (0) (eq:EPsi): Psi(a; beta, s) = E_k/(||x||^k D^(m-k) (1+c)^(l_k)), 300 random x: {worst:.2e}")
ok_all = ok_all and ok0
# Jacobian test
Z = rng.normal(size=(20, 2 * n))
bb, ss = rng.uniform(size=20), rng.uniform(size=20)
r, J, _ = psi_and_jac(Z, bb, ss)
Jfd = lib.fd_jac(lambda W: psi_and_jac(W, bb, ss)[0], Z, h=1e-6)
okJ = np.max(np.abs(J - Jfd)) < 1e-6 * np.max(np.abs(J))
print(f"[{'PASS' if okJ else 'FAIL'}] (0) Jacobian of Psi against central differences: {np.max(np.abs(J - Jfd)) / np.max(np.abs(J)):.2e}")
ok_all = ok_all and okJ


def sphere_starts(Bn):
    X = lib.random_starts(rng, Bn, n, 0.0)
    return X / np.sqrt(np.sum(X ** 2, axis=1))[:, None]


def classify(Z, r):
    res = np.linalg.norm(r, axis=1)
    delta = lib.dist_regular(Z, n)
    zero = res < 1e-9
    return res, delta, zero & (delta < 1e-6), zero & (delta >= 1e-6), ~zero


def template_index(Z):
    x = Z[:, :n] + 1j * Z[:, n:]
    a = x / np.sqrt(np.sum(np.abs(x) ** 2, axis=1))[:, None]
    T = lib.regular_templates(n)
    return np.argmax(np.abs(a @ np.conj(T).T), axis=1)


def polish(z, beta, s):
    f = lambda w: psi_and_jac(w[None, :], np.array([beta]), np.array([s]))[0][0]
    jac = lambda w: psi_and_jac(w[None, :], np.array([beta]), np.array([s]))[1][0]
    sol = least_squares(f, z, jac=jac, method='trf', x_scale='jac', xtol=1e-15, ftol=1e-15, gtol=1e-15, max_nfev=500)
    return sol.x, np.linalg.norm(sol.fun), np.linalg.norm(sol.grad)


# ------------------------------------------------------------------ (1)
print("(1) fixed H and fixed norm rho: zeros of the section sigma_{H,rho} on the sphere")
nfact = len(lib.regular_templates(n))
tot_reg = tot_non = tot_stall = 0
min_stall = np.inf
min_stall_info = None
classes_ok = True
for H in [-1.0, -0.9, -0.3, 0.0, 0.5, 4.0]:
    s0 = np.sqrt(abs(1 + H)) if abs(1 + H) > 1e-9 else 1.0
    line = []
    for q in [0.03, 0.1, 0.3, 1.0, 3.0, 10.0, 30.0]:
        Bq = max(B // 7, 60)
        Z0 = sphere_starts(Bq)
        beta, s = chart(H, q * s0)
        bb, ss = np.full(Bq, beta), np.full(Bq, s)
        Z, r = lib.lm_batch(lambda W: psi_and_jac(W, bb, ss)[:2], Z0, iters=150)
        res, delta, reg, non, stall = classify(Z, r)
        tot_reg += int(reg.sum())
        tot_non += int(non.sum())
        tot_stall += int(stall.sum())
        ncls = len(np.unique(template_index(Z[reg])))
        line.append(f"{int(reg.sum())}/{int(non.sum())}/{int(stall.sum())}({ncls})")
        if stall.any():
            j = np.where(stall)[0][np.argmin(res[stall])]
            if res[j] < min_stall:
                min_stall, min_stall_info = res[j], (H, q, delta[j])
        if non.any():
            print(f"   *** non-regular zero at H = {H}, rho/s0 = {q}")
    print(f"   H = {H:5.2f}: regular/NON-regular/not-a-zero(classes found) for rho/s0 = .03,.1,.3,1,3,10,30: " + "  ".join(line))
# all (n-1)! classes at one sphere, with more starts
Bq = {3: 200, 4: 300, 5: 800, 6: 2500}.get(n, 2500)
beta, s = chart(0.0, 1.0)
Z, r = lib.lm_batch(lambda W: psi_and_jac(W, np.full(Bq, beta), np.full(Bq, s))[:2], sphere_starts(Bq), iters=150)
res, delta, reg, non, stall = classify(Z, r)
ncls = len(np.unique(template_index(Z[reg])))
print(f"   H = 0, rho = 1, {Bq} starts: {int(reg.sum())} regular zeros in {ncls} classes of labelled regular n-gons "
      f"(there are (n-1)! = {nfact}), {int(non.sum())} non-regular zeros, {int(stall.sum())} other end points")
tot_non += int(non.sum())
classes_ok = (ncls == nfact)
ok1 = tot_non == 0 and classes_ok
print(f"[{'PASS' if ok1 else 'FAIL'}] (1) {tot_reg} regular zeros, {tot_non} non-regular zeros, {tot_stall} runs ended at "
      f"positive local minima" + (f"; smallest of these |Psi| = {min_stall:.4e} at (H, rho/s0, delta) = {min_stall_info}" if tot_stall else ""))
ok_all = ok_all and ok1

# ------------------------------------------------------------------ (2)
print("(2) random (beta, s) in [0,1]^2 (interior, edges, corners)")


def run_square(beta, s, label):
    global ok_all
    Bn = len(beta)
    Z0 = sphere_starts(Bn)
    Z, r = lib.lm_batch(lambda W: psi_and_jac(W, beta, s)[:2], Z0, iters=300)
    res, delta, reg, non, stall = classify(Z, r)
    # polish the runs that are not zeros and have the smallest residuals, then classify again
    idx = np.where(stall)[0]
    idx = idx[np.argsort(res[idx])][:8]
    grad = {}
    for j in idx:
        z, rr, gg = polish(Z[j], beta[j], s[j])
        Z[j], res[j], grad[j] = z, rr, gg
        delta[j] = lib.dist_regular(z[None, :], n)[0]
    zero = res < 1e-9
    reg, non, stall = zero & (delta < 1e-6), zero & (delta >= 1e-6), ~zero
    msg = (f"   {label:28s}: regular zeros {int(reg.sum()):5d}, NON-regular zeros {int(non.sum()):3d}, "
           f"positive local minima {int(stall.sum()):5d}")
    if stall.any():
        j = np.where(stall)[0][np.argmin(res[stall])]
        msg += (f"; smallest |Psi| = {res[j]:.6e} at (beta, s) = ({beta[j]:.3f}, {s[j]:.3f}), delta = {delta[j]:.3f}"
                + (f", gradient {grad[j]:.1e}" if j in grad else ""))
        msg += f"; min |Psi|/delta = {np.min(res[stall] / np.maximum(delta[stall], 1e-300)):.3e}"
    print(msg)
    if non.any():
        ok_all = False
        j = np.where(non)[0][0]
        print(f"   *** NON-REGULAR ZERO at (beta, s) = ({beta[j]}, {s[j]}), delta = {delta[j]}")
    return res, delta


run_square(rng.uniform(size=B), rng.uniform(size=B), "interior")
u = rng.uniform(size=B // 2)
run_square(np.zeros(B // 2), u, "edge beta = 0 (H = -1)")
run_square(np.ones(B // 2), u, "edge beta = 1")
run_square(u, np.zeros(B // 2), "edge s = 0")
run_square(u, np.ones(B // 2), "edge s = 1")
for (b0, s0_) in [(0, 0), (0, 1), (1, 0), (1, 1)]:
    run_square(np.full(B // 3, float(b0)), np.full(B // 3, float(s0_)), f"corner (beta, s) = ({b0}, {s0_})")

# ------------------------------------------------------------------ (3)
print("(3) determinant of the intrinsic derivative at regular n-gons")
T = lib.regular_templates(n)
grid = np.linspace(0.0, 1.0, 41)
sign_ok = True
svmin = np.inf
svmin_at = None
logdet_rng = [np.inf, -np.inf]
cl_ok = True
perm = [i // 2 + (m if i % 2 else 0) for i in range(2 * m)]     # rows in the order Re Psi_1, Im Psi_1, Re Psi_2, ...
Jc = np.kron(np.eye(m), np.array([[0.0, -1.0], [1.0, 0.0]]))    # multiplication by i in these coordinates
for ti in [0, len(T) // 2, len(T) - 1]:
    a = T[ti] * np.exp(0.3j)
    # unitary basis e_1..e_m of the orthogonal complement of a; real basis e_1, i e_1, e_2, i e_2, ...
    Q, _ = np.linalg.qr(np.concatenate([a[:, None], rng.normal(size=(n, m)) + 1j * rng.normal(size=(n, m))], axis=1))
    Eb = Q[:, 1:]
    cols = []
    for i in range(m):
        for f in (1.0, 1j):
            v = f * Eb[:, i]
            cols.append(np.concatenate([v.real, v.imag]))
    V = np.array(cols).T                                           # (2n, 2m)
    Zs = np.concatenate([a.real, a.imag])[None, :]
    for bta in grid:
        bb = np.full(len(grid), bta)
        _, _, Ja = psi_and_jac(np.repeat(Zs, len(grid), axis=0), bb, grid)
        Mx = (Ja @ V)[:, perm, :]
        sgn, logdet = np.linalg.slogdet(Mx)
        sign_ok = sign_ok and np.all(sgn > 0)
        logdet_rng = [min(logdet_rng[0], logdet.min()), max(logdet_rng[1], logdet.max())]
        sv = np.linalg.svd(Mx, compute_uv=False)[:, -1]
        if sv.min() < svmin:
            svmin, svmin_at = sv.min(), (bta, grid[np.argmin(sv)])
        if bta == 1.0:
            # at (beta, s) = (1, 0) the system is Psi_k = binom(m,k) sum a_j^k: complex linear derivative
            M10 = Mx[0]
            cl_ok = cl_ok and np.max(np.abs(M10 @ Jc - Jc @ M10)) < 1e-10 * np.max(np.abs(M10))
ok3 = sign_ok and cl_ok and svmin > 1e-6
print(f"[{'PASS' if ok3 else 'FAIL'}] (3) det > 0 on a 41 x 41 grid of [0,1]^2 (boundary included) for three labelled regular "
      f"n-gons; log det in [{logdet_rng[0]:.2f}, {logdet_rng[1]:.2f}]; smallest singular value {svmin:.4f} at (beta, s) = "
      f"({svmin_at[0]:.3f}, {svmin_at[1]:.3f}); complex linear at (beta, s) = (1, 0): {cl_ok}")
ok_all = ok_all and ok3

print(f"elapsed {time.time() - t0:.1f} s")
print("ALL PASS" if ok_all else "SOME CHECK FAILED / CANDIDATE FOUND")
sys.exit(0 if ok_all else 1)

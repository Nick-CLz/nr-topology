#!/usr/bin/env python3
"""R10-new-claims, part 5b: the limit system at ||x|| -> infinity (corner beta = 0, s = 0 of the square;
Proposition prop:square, case beta = 0):
        Psi_k(a) = binom(m,k) sum_j a_j^k |a_j|^(2(m-k)),   1 <= k <= m,   a on the unit sphere.
By Proposition prop:square its only zeros are the regular n-gons.  The search below confirms this, but for
n >= 5 it finds strict local minima of |Psi| with very small positive values at configurations far from all
regular n-gons.  They give LOWER bounds for the constant C_n of Theorem thm:topology (ii):
        C_n >= dist(a, R_n) / |Psi(a)|     (dist to the cone R_n; x = t a with t -> infinity, any fixed H >= 0).

usage:  python3 R10-new-claims_5b_limit_infinity.py [nmax]      (default 8)
NUMERICAL, double precision.
"""
import importlib.util
import os
import sys
import time
from math import comb

import numpy as np
from scipy.optimize import least_squares

here = os.path.dirname(os.path.abspath(__file__))
spec = importlib.util.spec_from_file_location("r10lib", os.path.join(here, "R10-new-claims_lib.py"))
lib = importlib.util.module_from_spec(spec)
spec.loader.exec_module(lib)

nmax = int(sys.argv[1]) if len(sys.argv) > 1 else 8
t0 = time.time()
ok_all = True


def make_fj(n):
    m = n - 1

    def fj(Z):
        nrm = np.sqrt((Z ** 2).sum(1))
        A = Z / nrm[:, None]
        a = A[:, :n] + 1j * A[:, n:]
        t = np.abs(a) ** 2
        P = np.empty((Z.shape[0], m), complex)
        dPu = np.empty((Z.shape[0], m, n), complex)
        dPv = np.empty_like(dPu)
        for k in range(1, m + 1):
            e = m - k
            Gk = comb(m, k) * (t ** e if e > 0 else np.ones_like(t))
            dG = comb(m, k) * (e * t ** (e - 1) if e > 1 else (np.ones_like(t) if e == 1 else np.zeros_like(t)))
            ak1 = a ** (k - 1) if k > 1 else np.ones_like(a)
            ak = ak1 * a
            P[:, k - 1] = (ak * Gk).sum(1)
            Ex = k * ak1 * Gk + ak * np.conj(a) * dG
            Exb = ak * a * dG
            dPu[:, k - 1, :] = Ex + Exb
            dPv[:, k - 1, :] = 1j * (Ex - Exb)
        dP = np.concatenate([dPu, dPv], axis=2)
        r = np.concatenate([P.real, P.imag], axis=1)
        Ja = np.concatenate([dP.real, dP.imag], axis=1)
        JaA = np.einsum('bqd,bd->bq', Ja, A)
        J = (Ja - JaA[:, :, None] * A[:, None, :]) / nrm[:, None, None]
        return r, J
    return fj


print(" n | starts | regular zeros | NON-regular zeros | other end points | smallest positive local minimum of |Psi| "
      "(delta to R_n cap S, dist to the cone R_n) | lower bound for C_n")
for n in range(3, nmax + 1):
    m = n - 1
    fj = make_fj(n)
    B = {3: 1500, 4: 1500, 5: 1500, 6: 1500, 7: 1500, 8: 1200}.get(n, 800)
    rng = np.random.default_rng(3000 + n)
    Z0 = lib.random_starts(rng, B, n, 0.0)
    Z0 /= np.sqrt((Z0 ** 2).sum(1))[:, None]
    Z, r = lib.lm_batch(fj, Z0, iters=400)
    res = np.linalg.norm(r, axis=1)
    delta = lib.dist_regular(Z, n)
    zero = res < 1e-9
    reg = zero & (delta < 1e-6)
    non = zero & (delta >= 1e-6)
    other = ~zero
    if non.any():
        ok_all = False
    # polish the end points that are not zeros (smallest residuals first); some of them are slow runs towards zeros
    best = None
    for j in np.where(other)[0][np.argsort(res[other])][:12]:
        sol = least_squares(lambda z: fj(z[None, :])[0][0], Z[j], jac=lambda z: fj(z[None, :])[1][0], method='trf',
                            xtol=1e-15, ftol=1e-15, gtol=1e-15, max_nfev=3000)
        val = np.linalg.norm(sol.fun)
        if val < 1e-9:                                    # it was a zero after all
            d = lib.dist_regular(sol.x[None, :], n)[0]
            other[j] = False
            if d < 1e-6:
                reg[j] = True
            else:
                non[j] = True
                ok_all = False
            continue
        if best is None or val < best[0]:
            best = (val, sol)
    line = f"{n:2d} | {B:6d} | {int(reg.sum()):13d} | {int(non.sum()):17d} | {int(other.sum()):16d} | "
    if best is not None:
        val, sol = best
        z = sol.x / np.linalg.norm(sol.x)
        d = lib.dist_regular(z[None, :], n)[0]
        cc = 1 - d * d / 2                                # max |<a, b>| over labelled regular n-gons b in S
        dcone = np.sqrt(max(1 - cc * cc, 0.0))

        # strict local minimum modulo the two symmetries (scaling of Z, rotation of a):
        # Hessian of |Psi|^2/2 by central differences of the exact gradient, restricted to the complement
        def grad(zz):
            rr, JJ = fj(zz[None, :])
            return JJ[0].T @ rr[0]
        h = 1e-4
        Hm = np.zeros((2 * n, 2 * n))
        for i in range(2 * n):
            e = np.zeros(2 * n)
            e[i] = h
            Hm[:, i] = (grad(z + e) - grad(z - e)) / (2 * h)
        Hm = 0.5 * (Hm + Hm.T)
        rot = np.concatenate([-z[n:], z[:n]])
        Qb, _ = np.linalg.qr(np.concatenate([np.stack([z, rot], axis=1), np.random.default_rng(0).normal(size=(2 * n, 2 * n - 2))], axis=1))
        Qc = Qb[:, 2:]
        ev = np.sort(np.linalg.eigvalsh(Qc.T @ Hm @ Qc))
        strict = ev[0] > 0
        line += (f"{val:.6e} (delta = {d:.4f}, cone distance {dcone:.4f}; gradient {np.linalg.norm(sol.grad):.1e}; "
                 f"Hessian modulo symmetries: smallest eigenvalue {ev[0]:.2e}, positive definite: {strict}; "
                 f"{int(np.sum(np.abs(res[other] - val) < 1e-3 * val))} runs end there) | C_n >= {dcone / val:.1f}")
        a = z[:n] + 1j * z[n:]
        a = a * np.exp(-1j * np.angle(a[np.argmax(np.abs(a))]))
        order = np.argsort(np.angle(a))
        line += "\n      minimiser: |a_j| = " + " ".join(f"{abs(v):.4f}" for v in a[order]) + \
                ";  arg a_j/pi = " + " ".join(f"{np.angle(v) / np.pi:+.4f}" for v in a[order])
    else:
        line += "none: every run converged to a regular n-gon |"
    print(line)

print(f"elapsed {time.time() - t0:.1f} s")
print("ALL PASS (no non-regular zero)" if ok_all else "NON-REGULAR ZERO FOUND")
sys.exit(0 if ok_all else 1)

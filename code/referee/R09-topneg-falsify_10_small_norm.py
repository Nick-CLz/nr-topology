"""R09-topneg-falsify, part 3 (continued): the stability estimate in the variables
(x,H) for |x| <= 1, H near -1, with an optimiser that can cope with the bad
conditioning of this region.

usage:  python3 R09-topneg-falsify_10_small_norm.py n [nruns] [seed] [first] [last]
        (first, last: range of indices into the list of the nine values of 1+H)

Let a = x/|x|, D = 1+H+|x|^2, beta = (1+H)/D, c = |x|^2/D^2.  The estimate
bounds   R(x,H) = d(a)/|F(a)|,   d(a) = dist(a, cone R_n),
      F_k = E_k(x;H)/(|x|^k D^(m-k))
          = sum_j a_j^k sum_l gamma_{k,l} c^l |a_j|^(2l) (beta+(1-beta)|a_j|^2)^(m-2l-k)
          = (1+c)^{l_k} Psi_k(a;beta,s).
For c >> 1 the components with l_k > 0 are stiff and a direct maximisation of
R is badly conditioned.  We lift them to extra variables:
      maximise  d(a) / ( sum_{l_k>0} |y_k|^2 + sum_{l_k=0} |F_k(a)|^2 )^(1/2)
      subject to  Psi_k(a;beta,s) = (1+c)^{-l_k} y_k  (l_k > 0),  |a| = 1.
This is the same problem, and it is well conditioned for every c.  It is
solved with SLSQP (analytic derivatives) from nruns starts per cell (random,
perturbed regular n-gons, perturbed regular n'-gons with n' < n plus points at
0) and from the best points of the previous cells.  Printed:
  table 1: the largest R found (or 1/sigma_min, the limit at the regular
           n-gons, if this is larger: marked *);
  table 2: the largest value of d(a)/|Psi(a;beta,s)| for the same (beta,s),
           found with L-BFGS-B (here nothing is stiff).  Since
           |F_k| >= |Psi_k|, table 1 must not exceed the supremum in table 2.
A run counts only if the constraints hold up to 1e-10.  Then an exact solution
of the constraints lies within about 1e-10 of the point.  This is checked for
the best point of the cells with 1+H = 0 and 1+H = 1e-12, |x| = 1e-4 and for
the best point of the table with |x| <= 0.1: Newton's method with 80 digits
gives the exact solution, and R is evaluated there from the definition of E_k.
"""
import os
for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS", "MKL_NUM_THREADS"):
    os.environ.setdefault(_v, "1")
import itertools
import sys
import time
from math import factorial

import mpmath as mp
import numpy as np
from scipy.optimize import minimize

n = int(sys.argv[1]) if len(sys.argv) > 1 else 5
nruns = int(sys.argv[2]) if len(sys.argv) > 2 else 24
seed = int(sys.argv[3]) if len(sys.argv) > 3 else 10000 + n
m = n - 1
rng = np.random.default_rng(seed)
t0 = time.time()
GAM = [(k, l, m - 2 * l - k, factorial(m) // (factorial(l) * factorial(l + k) * factorial(m - 2 * l - k)))
       for k in range(1, m + 1) for l in range((m - k) // 2 + 1)]
LK = np.array([(m - k) // 2 for k in range(1, m + 1)])
PERM = [(0,) + p for p in itertools.permutations(range(1, n))]
WP = np.exp(2j * np.pi * np.array(PERM) / n) / np.sqrt(n)


def F_and_jac(a, beta, c, scale):
    """F_k scale_k and the complex derivatives A = dF/da, B = dF/dconj(a)"""
    t = np.abs(a) ** 2
    b = beta + (1 - beta) * t
    G = np.zeros((m, n))
    Gp = np.zeros((m, n))
    for (k, l, e, g) in GAM:
        w = g * c ** l
        G[k - 1] += w * t ** l * b ** e
        if l:
            Gp[k - 1] += w * l * t ** (l - 1) * b ** e
        if e:
            Gp[k - 1] += w * e * (1 - beta) * t ** l * b ** (e - 1)
    kk = np.arange(1, n)[:, None]
    P = a[None, :] ** kk
    A = (kk * a[None, :] ** (kk - 1) * G + P * Gp * np.conj(a)) * scale[:, None]
    B = P * Gp * a * scale[:, None]
    return (P * G).sum(axis=1) * scale, A, B


def dist_grad(a):
    """d(a) for |a| = 1 and the gradient of log d with respect to (Re a, Im a) (tangential part is enough)"""
    ip = WP.conj() @ a
    q = np.abs(ip).argmax()
    diff = a - ip[q] * WP[q]
    d2 = max((np.abs(diff) ** 2).sum(), 1e-24)
    return np.sqrt(d2), np.concatenate([diff.real, diff.imag]) / d2


def real_jac(A, B):
    """rows (Re F_k), (Im F_k); columns (Re a, Im a)"""
    S = A + B
    T = 1j * (A - B)
    return np.block([[S.real, T.real], [S.imag, T.imag]])


def neg_log_psi_ratio(u, beta, c, scale):
    """-log(d/|Psi|) at a = u/|u| and its gradient"""
    nu = np.linalg.norm(u)
    v = u / nu
    a = v[:n] + 1j * v[n:]
    d, gd = dist_grad(a)
    F, A, B = F_and_jac(a, beta, c, scale)
    r = np.concatenate([F.real, F.imag])
    N2 = r @ r
    if d < 1e-10 or N2 < 1e-280:
        return 0.0, np.zeros_like(u)
    g = gd - real_jac(A, B).T @ r / N2
    g = (g - v * (v @ g)) / nu
    return -(np.log(d) - 0.5 * np.log(N2)), -g


STIFF = np.nonzero(LK > 0)[0]
SOFT = np.nonzero(LK == 0)[0]
qs = len(STIFF)


def lifted(z, beta, c, scale):
    """objective, its gradient, constraints and their Jacobian at z = (Re a, Im a, Re y, Im y)"""
    a = z[:n] + 1j * z[n:2 * n]
    y = z[2 * n:]
    na2 = z[:2 * n] @ z[:2 * n]
    ip = WP.conj() @ a
    q = np.abs(ip).argmax()
    diff = a - ip[q] * WP[q]
    d2 = max((np.abs(diff) ** 2).sum(), 1e-24)
    F, A, B = F_and_jac(a, beta, c, scale)
    J = real_jac(A, B)
    idx = np.concatenate([SOFT, SOFT + m])
    r = np.concatenate([F.real, F.imag])
    rs = r[idx]
    N2 = max(rs @ rs + y @ y, 1e-280)
    f = -0.5 * np.log(d2) + 0.5 * np.log(N2)
    g = np.concatenate([-np.concatenate([diff.real, diff.imag]) / d2 + J[idx].T @ rs / N2, y / N2])
    ci = np.concatenate([STIFF, STIFF + m])
    lam = np.concatenate([scale[STIFF], scale[STIFF]])
    con = np.concatenate([r[ci] - lam * y, [(na2 - 1) / 2]])
    Jc = np.zeros((2 * qs + 1, 2 * n + 2 * qs))
    Jc[:2 * qs, :2 * n] = J[ci]
    Jc[:2 * qs, 2 * n:] = -np.diag(lam)
    Jc[2 * qs, :2 * n] = z[:2 * n]
    return f, g, con, Jc


def value(a, beta, c, scale):
    F = F_and_jac(a, beta, c, scale)[0]
    q = np.abs(WP.conj() @ a).max()
    d = np.sqrt(max(1 - q * q, 0.0))
    return d / np.linalg.norm(F), d


def local_constant(beta, c, scale):
    """1/sigma_min of dF on the complement of C a* at the regular n-gon (block formula)"""
    tau = 1.0 / n
    b = beta + (1 - beta) * tau
    G = np.zeros(n)
    Gp = np.zeros(n)
    for (k, l, e, g) in GAM:
        w = g * c ** l * scale[k - 1]
        G[k] += w * tau ** l * b ** e
        if l:
            Gp[k] += w * l * tau ** (l - 1) * b ** e
        if e:
            Gp[k] += w * e * (1 - beta) * tau ** l * b ** (e - 1)
    mu = n ** (1 - np.arange(n) / 2.0)
    kG = mu * np.arange(n) * G
    bb = mu * tau * Gp
    aa = kG + bb
    smin = np.inf
    for k in range(1, n):
        p = n - k
        if k < p:
            fro2 = aa[k] ** 2 + bb[k] ** 2 + aa[p] ** 2 + bb[p] ** 2
            det = kG[k] * bb[p] + kG[p] * bb[k] + kG[k] * kG[p]
            smin = min(smin, det / np.sqrt((fro2 + np.sqrt(max(fro2 ** 2 - 4 * det ** 2, 0.0))) / 2))
        elif k == p:
            smin = min(smin, kG[k])
    return 1.0 / smin


def starts():
    out = []
    for i in range(nruns):
        kind = i % 4
        noise = rng.standard_normal(n) + 1j * rng.standard_normal(n)
        if kind == 0:
            a = noise
        elif kind == 1:
            a = np.exp(2j * np.pi * rng.permutation(n) / n) + 10 ** rng.uniform(-1.5, 0) * noise
        elif kind == 2:
            q = int(rng.integers(max(2, n - 2), n))
            a = np.concatenate([np.exp(2j * np.pi * rng.permutation(q) / q), np.zeros(n - q)])
            a = rng.permutation(a) + 10 ** rng.uniform(-3, -0.5) * noise
        else:
            a = np.exp(rng.uniform(-0.5, 0.5, n) + 2j * np.pi * rng.uniform(0, 1, n))
        out.append(a / np.linalg.norm(a))
    return out


def maximise_psi(beta, c, scale, extra):
    best = (0.0, None)
    for a in starts() + extra:
        u = np.concatenate([a.real, a.imag]) + 1e-7 * rng.standard_normal(2 * n)
        res = minimize(neg_log_psi_ratio, u, args=(beta, c, scale), jac=True, method="L-BFGS-B",
                       options=dict(maxiter=400, ftol=1e-15, gtol=1e-10))
        v = res.x / np.linalg.norm(res.x)
        a1 = v[:n] + 1j * v[n:]
        val, d = value(a1, beta, c, scale)
        if d > 1e-5 and np.isfinite(val) and val > best[0]:
            best = (val, a1)
    return best


def maximise_R(beta, c, scale, extra):
    """extra: list of (a, y)"""
    best = (0.0, None, None)
    ar = (beta, c, scale)
    for a, y in [(a, np.zeros(2 * qs)) for a in starts()] + extra:
        z = np.concatenate([a.real, a.imag, y]) + 1e-7 * rng.standard_normal(2 * n + 2 * qs)
        try:
            res = minimize(lambda z: lifted(z, *ar)[:2], z, jac=True, method="SLSQP",
                           constraints=[dict(type="eq", fun=lambda z: lifted(z, *ar)[2], jac=lambda z: lifted(z, *ar)[3])],
                           options=dict(maxiter=200, ftol=1e-14))
        except (ValueError, np.linalg.LinAlgError):
            continue
        f, g, con, Jc = lifted(res.x, *ar)
        a1 = res.x[:n] + 1j * res.x[n:2 * n]
        d = dist_grad(a1)[0]
        if np.isfinite(f) and np.abs(con).max() < 1e-10 and d > 1e-5 and np.exp(-f) > best[0]:
            best = (np.exp(-f), a1, res.x[2 * n:].copy())
    return best


def F_mp(a, h1, rho):
    D = h1 + rho ** 2
    c = rho ** 2 / D ** 2
    b = [(h1 + rho ** 2 * abs(v) ** 2) / D for v in a]
    return [mp.fsum(v ** k * mp.fsum(g * c ** l * abs(v) ** (2 * l) * bj ** e for (k2, l, e, g) in GAM if k2 == k)
                    for v, bj in zip(a, b)) for k in range(1, m + 1)]


def dist_mp(a):
    na = mp.sqrt(mp.fsum(abs(v) ** 2 for v in a))
    q = max(abs(mp.fsum(v * mp.expjpi(-mp.mpf(2) * i / n) for v, i in zip(a, p))) for p in PERM) / mp.sqrt(n) / na
    return mp.sqrt(1 - q ** 2)


def exact_value(a, y, h1, rho):
    """Newton's method (minimum norm, 80 digits) for F_k(a;h1,rho) = y_k, l_k > 0, |a| = 1, starting at a;
    then R from the definition of E_k (Fourier coefficients)"""
    mp.mp.dps = 80
    h1, rho = mp.mpf(h1), mp.mpf(rho)
    b = [mp.mpc(float(v.real), float(v.imag)) for v in a]
    a0 = list(b)
    hh = mp.mpf(10) ** -30
    ne = 2 * qs + 1
    for it in range(20):
        F = F_mp(b, h1, rho)
        J = mp.matrix(ne, 2 * n)
        rhs = mp.matrix(ne, 1)
        for j in range(n):
            for part in (0, 1):
                bb = list(b)
                bb[j] += hh * (mp.mpc(0, 1) if part else 1)
                Fh = F_mp(bb, h1, rho)
                for i, k in enumerate(STIFF):
                    J[2 * i, j + part * n] = (Fh[k] - F[k]).real / hh
                    J[2 * i + 1, j + part * n] = (Fh[k] - F[k]).imag / hh
                J[2 * qs, j + part * n] = b[j].imag if part else b[j].real
        for i, k in enumerate(STIFF):
            rhs[2 * i], rhs[2 * i + 1] = mp.mpf(float(y[i])) - F[k].real, mp.mpf(float(y[i + qs])) - F[k].imag
        rhs[2 * qs] = (1 - mp.fsum(abs(v) ** 2 for v in b)) / 2
        for i in range(ne):
            sc = mp.sqrt(mp.fsum(J[i, q] ** 2 for q in range(2 * n)))
            rhs[i] /= sc
            for q in range(2 * n):
                J[i, q] /= sc
        st = J.T * mp.lu_solve(J * J.T, rhs)
        b = [v + mp.mpc(st[j], st[j + n]) for j, v in enumerate(b)]
        if mp.norm(st) < mp.mpf(10) ** -40:
            break
    x = [rho * v for v in b]
    H = h1 - 1
    M = 2 * m + 1
    z = [mp.expjpi(mp.mpf(2 * q) / M) for q in range(M)]
    f = [mp.fsum((H + abs(zq - xj) ** 2) ** m for xj in x) for zq in z]
    nx2 = mp.fsum(abs(v) ** 2 for v in x)
    DD = 1 + H + nx2
    N2 = mp.fsum(abs(mp.fsum(f[q] * z[(q * k) % M] for q in range(M)) / M) ** 2 / (nx2 ** k * DD ** (2 * (m - k))) for k in range(1, n))
    return dist_mp(b) / mp.sqrt(N2), mp.sqrt(mp.fsum(abs(u - v) ** 2 for u, v in zip(a0, b)))


# check of the derivatives
u = rng.standard_normal(2 * n)
sc_ = (1 + 2.0) ** (-LK.astype(float))
f0, g0 = neg_log_psi_ratio(u, 0.3, 2.0, sc_)
num = np.array([(neg_log_psi_ratio(u + 1e-6 * e, 0.3, 2.0, sc_)[0] - neg_log_psi_ratio(u - 1e-6 * e, 0.3, 2.0, sc_)[0]) / 2e-6 for e in np.eye(2 * n)])
z = np.concatenate([u, rng.standard_normal(2 * qs)]) * 0.4
f1, g1, c1, J1 = lifted(z, 0.3, 2.0, sc_)
E = np.eye(z.size)
ng = np.array([(lifted(z + 1e-6 * e, 0.3, 2.0, sc_)[0] - lifted(z - 1e-6 * e, 0.3, 2.0, sc_)[0]) / 2e-6 for e in E])
nJ = np.array([(lifted(z + 1e-6 * e, 0.3, 2.0, sc_)[2] - lifted(z - 1e-6 * e, 0.3, 2.0, sc_)[2]) / 2e-6 for e in E]).T
print("n = %d, %d starts per cell, seed %d; check of the derivatives %.1e, %.1e, %.1e"
      % (n, nruns, seed, np.abs(num - g0).max(), np.abs(ng - g1).max(), np.abs(nJ - J1).max()))

h1s = [0.0, 1e-12, 1e-8, 1e-6, 1e-4, 1e-3, 1e-2, 0.1, 1.0]
rhos = [1.0, 0.1, 1e-2, 1e-3, 1e-4]
if len(sys.argv) > 5:
    h1s = h1s[int(sys.argv[4]):int(sys.argv[5]) + 1]
sc1 = np.ones(m)
T1, T2, P1 = {}, {}, {}
poolP, poolF = [], []
viol = []
for h1 in h1s:
    for rho in rhos:
        D = h1 + rho ** 2
        beta, c = h1 / D, rho ** 2 / D ** 2
        scP = (1 + c) ** (-LK.astype(float))
        vP, aP = maximise_psi(beta, c, scP, poolP[-3:])
        if aP is not None:
            poolP.append(aP)
        T2[h1, rho] = max(vP, local_constant(beta, c, scP))
        vF, aF, yF = maximise_R(beta, c, scP, poolF[-3:])
        loc = local_constant(beta, c, sc1)
        T1[h1, rho] = (max(vF, loc), " " if vF >= loc else "*")
        P1[h1, rho] = (vF, aF, yF)
        if aF is not None:
            poolF.append((aF, yF))
        if T1[h1, rho][0] > T2[h1, rho] * (1 + 1e-5):
            viol.append((h1, rho, T1[h1, rho][0], T2[h1, rho]))
print("  table 1: largest R(x,H) found          columns |x| = 1, 0.1, 1e-2, 1e-3, 1e-4")
for h1 in h1s:
    print("    1+H = %-7.0e" % h1 + "".join(" %9.4f%s" % T1[h1, rho] for rho in rhos))
print("  table 2: largest dist/|Psi(.;beta,s)| found for the same (beta,s)")
for h1 in h1s:
    print("    1+H = %-7.0e" % h1 + "".join(" %9.4f " % T2[h1, rho] for rho in rhos))
small = [(h, r) for h in h1s for r in rhos if r <= 0.1]
print("  largest entry with |x| <= 0.1: table 1 %.6f, table 2 %.6f;  entries of table 1 above those of table 2: %d %s"
      % (max(T1[q][0] for q in small), max(T2[q] for q in small), len(viol), viol[:3]))
todo = [max(small, key=lambda q: P1[q][0]), (0.0, 1e-4), (1e-12, 1e-4)]
for (h1, rho) in todo:
    if (h1, rho) not in P1:
        continue
    v, a, y = P1[h1, rho]
    if a is None:
        continue
    R, shift = exact_value(a, y, h1, rho)
    print("  1+H = %g, |x| = %g: R = %.8f; at the exact solution of the constraints (distance %s), from the definition, 80 digits: %s;"
          " dist %.4f, |a_j| = %s" % (h1, rho, v, mp.nstr(shift, 2), mp.nstr(R, 10), dist_grad(a)[0], np.array2string(np.sort(np.abs(a)), precision=4)))
print("  time %.1f s" % (time.time() - t0))

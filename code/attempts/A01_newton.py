#!/usr/bin/env python3
"""A01_newton.py -- random-start search for solutions of S_inf (float64; NUMERICAL EVIDENCE only).

System (general exponent M; S_inf is M = 2m):   E_k(a) = sum_j a_j^k |a_j|^(M-2k) = 0,  k = 1..m,  m = n-1.
Unknowns: a in C^n = R^(2n) (Cartesian, so points at 0 and coincident points are reachable).
Square system used for the search (2n equations, 2n unknowns):
     Re E_k / n = 0, Im E_k / n = 0 (k = 1..m),   (sum_j |a_j|^2)/n - 1 = 0  (scale),   Im a_1 = 0  (rotation gauge).
Every nonzero solution of S_inf has a representative with these two normalisations (complex scaling a -> c a).

 (0) rank of the real Jacobian of (E_1..E_m) at regular polygons, n = 2..12 (ARCHIVE claim: corank exactly 2).
 (1) scipy.optimize.least_squares (method 'lm', analytic Jacobian), n = 2..NMAX, STARTS_SCIPY random starts each.
 (2) batched Levenberg-Marquardt + Newton polish (own numpy implementation), n = NMIN..NMAX, STARTS_BATCH starts each,
     five start distributions (Gaussian; log-uniform radii; perturbed polygon; nested polygons / polygon + centre;
     clustered with near-coincident and near-zero points).
 (3) POSITIVE CONTROL: the same batched solver on the exponent family with n = 3, M = 3/2, which has the explicit
     NON-polygon solution  r = (1, 1, ((sqrt5-1)/2)^2),  angles (72, -72, 180) degrees.  The solver must find it.
Classification of an end point: relres = max_k |E_k| / sum_j |a_j|^(M-k)  (scale invariant, in [0,1]).
   relres < 1e-11: solution; then 'polygon' iff radii agree to 1e-7 (relative) and the n values (a_j/|a_j|)^n agree
   to 1e-7 and the points are pairwise separated; anything else is reported as OTHER and printed.
"""
import os, sys, time
for _v in ('OMP_NUM_THREADS', 'OPENBLAS_NUM_THREADS', 'VECLIB_MAXIMUM_THREADS', 'MKL_NUM_THREADS'):
    os.environ[_v] = '1'          # single thread: the batched solves are tiny, threads only cause contention
import numpy as np
from scipy.optimize import least_squares

t0 = time.time()
# usage: A01_newton.py [NMIN NMAX [STARTS_BATCH [SEED]]]   (defaults: 4 9 6000 20261225; run time about 1 min)
NMIN = int(sys.argv[1]) if len(sys.argv) > 1 else 4
NMAX = int(sys.argv[2]) if len(sys.argv) > 2 else 9
STARTS_BATCH = int(sys.argv[3]) if len(sys.argv) > 3 else 6000
SEED = int(sys.argv[4]) if len(sys.argv) > 4 else 20261225
STARTS_SCIPY = 200
rng = np.random.default_rng(SEED)
print(f"parameters: n = {NMIN}..{NMAX}, STARTS_BATCH = {STARTS_BATCH}, STARTS_SCIPY = {STARTS_SCIPY}, seed = {SEED}")


def parts(U, n, M):
    """U: (B, 2n).  Returns E (B, m) complex and dE/dx, dE/dy (B, m, n) complex."""
    m = n - 1
    x = U[:, :n]; y = U[:, n:]
    a = x + 1j * y
    s = x * x + y * y
    K = np.arange(1, m + 1)
    e = (M - 2.0 * K) / 2.0
    aK1 = a[:, None, :] ** (K - 1)[None, :, None]                 # a^(k-1)
    aK = aK1 * a[:, None, :]
    se = np.power(s[:, None, :], e[None, :, None])                # s^e   (0^0 = 1)
    nz = (e != 0)
    sem1 = np.zeros_like(se)
    np.power(s[:, None, :], (e - 1)[None, :, None], out=sem1, where=np.broadcast_to(nz[None, :, None], se.shape))
    sem1 *= e[None, :, None]                                      # e s^(e-1), exactly 0 where e = 0
    E = (aK * se).sum(-1)
    base = K[None, :, None] * aK1 * se
    dEx = base + aK * sem1 * (2 * x)[:, None, :]
    dEy = 1j * base + aK * sem1 * (2 * y)[:, None, :]
    return E, dEx, dEy, s


def resid_jac(U, n, M, want_jac=True):
    m = n - 1
    E, dEx, dEy, s = parts(U, n, M)
    B = U.shape[0]
    R = np.empty((B, 2 * n))
    R[:, :m] = E.real / n; R[:, m:2 * m] = E.imag / n
    R[:, 2 * m] = s.sum(1) / n - 1.0
    R[:, 2 * m + 1] = U[:, n]
    if not want_jac:
        return R, None
    J = np.zeros((B, 2 * n, 2 * n))
    J[:, :m, :n] = dEx.real / n; J[:, :m, n:] = dEy.real / n
    J[:, m:2 * m, :n] = dEx.imag / n; J[:, m:2 * m, n:] = dEy.imag / n
    J[:, 2 * m, :n] = 2 * U[:, :n] / n; J[:, 2 * m, n:] = 2 * U[:, n:] / n
    J[:, 2 * m + 1, n] = 1.0
    return R, J


def relres(U, n, M):
    m = n - 1
    E, _, _, s = parts(U, n, M)
    K = np.arange(1, m + 1)
    r = np.sqrt(s)
    with np.errstate(divide='ignore', invalid='ignore'):
        den = (r[:, None, :] ** (M - K)[None, :, None]).sum(-1)
    return (np.abs(E) / den).max(1)


def lm_batch(U0, n, M, iters=1500, polish=8, ftol=1e-28):
    """Levenberg-Marquardt on the square system, vectorised over the batch; converged elements leave the active set."""
    U = U0.copy(); B = U.shape[0]
    lam = np.full(B, 1e-2)
    I = np.eye(2 * n)[None]
    R, J = resid_jac(U, n, M)
    f = (R ** 2).sum(1)
    act = np.arange(B)
    for it in range(iters):
        act = act[np.isfinite(f[act]) & (f[act] > ftol)]
        if len(act) == 0:
            break
        Ra, Ja = resid_jac(U[act], n, M)
        JT = Ja.transpose(0, 2, 1)
        A = JT @ Ja
        g = (JT @ Ra[..., None])[..., 0]
        dA = np.einsum('bii->bi', A)
        A2 = A + (lam[act][:, None] * (dA + 1e-12))[:, :, None] * I
        try:
            d = np.linalg.solve(A2, -g[..., None])[..., 0]
        except np.linalg.LinAlgError:
            d = np.stack([np.linalg.lstsq(A2[b], -g[b], rcond=None)[0] for b in range(len(act))])
        Un = U[act] + d
        Rn, _ = resid_jac(Un, n, M, want_jac=False)
        fn = (Rn ** 2).sum(1)
        ok = np.isfinite(fn) & (fn < f[act])
        U[act[ok]] = Un[ok]; f[act[ok]] = fn[ok]
        lam[act] = np.clip(np.where(ok, lam[act] / 3.0, lam[act] * 4.0), 1e-14, 1e12)
    # Newton polish on the square system for the nearly converged ones (vectorised)
    for it in range(polish):
        R, J = resid_jac(U, n, M)
        f = (R ** 2).sum(1)
        sel = np.where(np.isfinite(f) & (f < 1e-6))[0]
        if len(sel) == 0:
            break
        try:
            d = np.linalg.solve(J[sel], -R[sel][..., None])[..., 0]
        except np.linalg.LinAlgError:
            d = np.stack([np.linalg.lstsq(J[b], -R[b], rcond=None)[0] for b in sel])
        Un = U[sel] + d
        Rn, _ = resid_jac(Un, n, M, want_jac=False)
        fn = (Rn ** 2).sum(1)
        ok = np.isfinite(fn) & (fn < f[sel])
        U[sel[ok]] = Un[ok]
    return U


def classify(U, n, M, tol=1e-11):
    """returns arrays: relres, kind (0 = not converged, 1 = polygon, 2 = OTHER solution, 3 = zero/degenerate)"""
    rr = relres(U, n, M)
    a = U[:, :n] + 1j * U[:, n:]
    r = np.abs(a)
    kind = np.zeros(len(U), int)
    for b in range(len(U)):
        if not np.isfinite(rr[b]) or rr[b] >= tol:
            continue
        rb = r[b]
        if rb.max() < 1e-9:
            kind[b] = 3; continue
        spread = (rb.max() - rb.min()) / rb.max()
        if spread < 1e-7:
            w = (a[b] / rb) ** n
            dist = np.abs(a[b][:, None] - a[b][None, :]) + 10 * np.eye(n)
            if np.abs(w - w.mean()).max() < 1e-7 and dist.min() > 1e-3 * rb.max():
                kind[b] = 1; continue
        kind[b] = 2
    return rr, kind


def starts(n, B, kind_id):
    if kind_id == 0:        # complex Gaussian
        a = rng.normal(size=(B, n)) + 1j * rng.normal(size=(B, n))
    elif kind_id == 1:      # log-uniform radii in [0.2, 5], uniform angles
        a = np.exp(rng.uniform(np.log(0.2), np.log(5), (B, n)) + 1j * rng.uniform(0, 2 * np.pi, (B, n)))
    elif kind_id == 2:      # strongly perturbed regular polygon
        a = np.exp(2j * np.pi * np.arange(n) / n)[None, :] * np.exp(0.35 * rng.normal(size=(B, n)) + 0.35j * rng.normal(size=(B, n)))
    elif kind_id == 3:      # nested polygons n = n1 + n2 (n2 >= 1; n2 = 1 means polygon + centre-ish point)
        a = np.empty((B, n), complex)
        for b in range(B):
            n1 = rng.integers(max(2, n // 2), n)
            n2 = n - n1
            rad2 = rng.uniform(0.05, 0.9)
            p1 = np.exp(2j * np.pi * np.arange(n1) / n1)
            p2 = rad2 * np.exp(2j * np.pi * (np.arange(n2) + rng.uniform()) / max(n2, 1))
            a[b] = np.concatenate([p1, p2]) * np.exp(0.05 * rng.normal(size=n) + 0.05j * rng.normal(size=n))
    else:                   # clustered: one near-coincident pair and one point near zero
        a = np.exp(rng.uniform(-0.5, 0.5, (B, n)) + 1j * rng.uniform(0, 2 * np.pi, (B, n)))
        a[:, 1] = a[:, 0] * (1 + 1e-2 * (rng.normal(size=B) + 1j * rng.normal(size=B)))
        if n >= 4:
            a[:, 2] = 1e-2 * (rng.normal(size=B) + 1j * rng.normal(size=B))
    # normalise: rotate so that a_1 is real positive, scale so that sum |a|^2 = n
    a = a * np.exp(-1j * np.angle(a[:, :1]))
    a = a * np.sqrt(n / (np.abs(a) ** 2).sum(1))[:, None]
    return np.concatenate([a.real, a.imag], axis=1)


# ---- (0) Jacobian rank at polygons ---------------------------------------------------------------------------
print("== (0) real Jacobian of (E_1..E_m) at regular polygons (2n-2 equations, 2n unknowns): numerical rank ==")
line = []
for n in range(2, 13):
    M = 2.0 * (n - 1)
    a = 1.3 * np.exp(1j * 0.37) * np.exp(2j * np.pi * np.arange(n) / n)
    U = np.concatenate([a.real, a.imag])[None]
    _, J = resid_jac(U, n, M)
    Jc = J[0][:2 * (n - 1)]
    sv = np.linalg.svd(Jc, compute_uv=False)
    line.append(f"n={n}: rank {int((sv > 1e-9 * sv[0]).sum())}/{2 * n - 2} (s_min/s_max={sv[-1] / sv[0]:.1e})")
print("   " + "; ".join(line))

# ---- (1) scipy least_squares ---------------------------------------------------------------------------------
print(f"== (1) scipy least_squares(method='lm'), {STARTS_SCIPY} random starts per n (Gaussian / log-uniform alternating) ==")
tot_other_scipy = 0
for n in range(2, NMAX + 1):
    M = 2.0 * (n - 1)
    fun = lambda u: resid_jac(u[None], n, M, want_jac=False)[0][0]
    jac = lambda u: resid_jac(u[None], n, M)[1][0]
    U0 = np.concatenate([starts(n, STARTS_SCIPY // 2, 0), starts(n, STARTS_SCIPY - STARTS_SCIPY // 2, 1)])
    ends = np.empty_like(U0)
    for b in range(len(U0)):
        sol = least_squares(fun, U0[b], jac=jac, method='lm', xtol=1e-15, ftol=1e-15, gtol=1e-15, max_nfev=4000)
        ends[b] = sol.x
    rr, kind = classify(ends, n, M)
    nonconv = rr[kind == 0]
    tot_other_scipy += int((kind == 2).sum())
    print(f"   n={n}: polygons {int((kind == 1).sum())}, OTHER solutions {int((kind == 2).sum())}, zero {int((kind == 3).sum())}, "
          f"not converged {int((kind == 0).sum())}"
          + (f" (their relres: min {np.nanmin(nonconv):.2e}, median {np.nanmedian(nonconv):.2e})" if len(nonconv) else "")
          + f"   [{time.time() - t0:.0f} s]")

# ---- (2) batched LM ------------------------------------------------------------------------------------------
print(f"== (2) batched Levenberg-Marquardt, {STARTS_BATCH} starts per n in 5 start families ==")
names = ['gauss', 'loguniform', 'pert.polygon', 'nested', 'clustered']
tot_other = 0
for n in range(NMIN, NMAX + 1):
    M = 2.0 * (n - 1)
    per = STARTS_BATCH // 5
    summary = []
    allnon = []
    for kid in range(5):
        U0 = starts(n, per, kid)
        with np.errstate(all='ignore'):
            ends = lm_batch(U0, n, M)
            rr, kind = classify(ends, n, M)
        tot_other += int((kind == 2).sum())
        summary.append(f"{names[kid]}: poly {int((kind == 1).sum())} / other {int((kind == 2).sum())} / zero {int((kind == 3).sum())} / nc {int((kind == 0).sum())}")
        allnon.append(rr[kind == 0])
        if (kind == 2).any():
            b = np.where(kind == 2)[0][0]
            print("      OTHER SOLUTION FOUND:", ends[b, :n] + 1j * ends[b, n:], "relres", rr[b])
    allnon = np.concatenate(allnon)
    allnon = allnon[np.isfinite(allnon)]
    print(f"   n={n}: " + "; ".join(summary))
    if len(allnon):
        qs = np.quantile(allnon, [0, 0.01, 0.5])
        print(f"        non-converged end points: {len(allnon)}; relres min {qs[0]:.2e}, 1% quantile {qs[1]:.2e}, median {qs[2]:.2e}   [{time.time() - t0:.0f} s]")
    else:
        print(f"        non-converged end points: 0   [{time.time() - t0:.0f} s]")
print(f"   TOTAL non-polygon solutions found: scipy {tot_other_scipy}, batched {tot_other}")

# ---- (3) positive control --------------------------------------------------------------------------------------
print("== (3) positive control: n = 3, M = 3/2 (E_k = sum_j a_j^k |a_j|^(3/2-2k)); explicit non-polygon solution ==")
n = 3; M = 1.5
g = (np.sqrt(5) - 1) / 2
a_exact = np.array([np.exp(2j * np.pi / 5), np.exp(-2j * np.pi / 5), -g * g])          # radii (1,1,g^2), angles 72,-72,180 deg
Ue = np.concatenate([a_exact.real, a_exact.imag])[None]
print(f"   explicit golden solution: relres = {relres(Ue, n, M)[0]:.2e}; radii = {np.abs(a_exact)}")
B = 2000
U0 = starts(n, B, 1)
with np.errstate(all='ignore'):
    ends = lm_batch(U0, n, M)
    rr, kind = classify(ends, n, M)
others = ends[kind == 2]
ao = others[:, :n] + 1j * others[:, n:]
ratios = np.sort(np.abs(ao), axis=1)
ratios = ratios[:, 0] / ratios[:, 2]
print(f"   {B} starts: polygons {int((kind == 1).sum())}, OTHER (non-polygon) solutions {int((kind == 2).sum())}, not converged {int((kind == 0).sum())}")
if len(others):
    print(f"   non-polygon solutions found: min/max radius ratio takes values {np.unique(np.round(ratios, 6))}  (golden solution: g^2 = {g * g:.6f})")
print(f"done in {time.time() - t0:.1f} s")

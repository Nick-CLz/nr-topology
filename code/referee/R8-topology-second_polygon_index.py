"""R8-topology-second_polygon_index.py

FLOAT (float64) check of Theorem thm:index (ii) and of the hypotheses of lem:local / thm:compact at the polygons,
over the whole closed parameter rectangle Q = [0,1] x [0,infinity] (both charts, all sides and corners):

 (a) the differential of a -> F(a; eps*delta, delta) [resp. G(a; eps, eta)] at a unit regular n-gon a* annihilates
     a* and i a*, and has real rank 2n-2 (kernel = C a*);
 (b) the formula of lem:nondeg:  dE_k[x* xi] = n R^k e^{ik phi} (a_k xihat_{-k} + b_k conj(xihat_k));
 (c) the intrinsic derivative (restriction to (C a*)^perp, complex-oriented bases) has POSITIVE determinant, and
     the determinant equals the closed form
         prod_k n^(2-k) * prod_{k < n-k} (a_k a_{n-k} - b_k b_{n-k})^2 * [n even: a_{n/2}^2 - b_{n/2}^2]
     with a_k = k g_k(t) + t g_k'(t), b_k = t g_k'(t), t = 1/n   (derived by the referee from lem:nondeg);
 (d) this is done for all (n-1)! labellings (n <= 6) or 40 random labellings (n = 7, 8, 9);
 (e) uniformity: smallest singular value of the intrinsic derivative of the globally continuous family
         sigma^_mu = ((1+delta)^-(m-k) F_k(a; eps*delta, delta))_k   (-> G(a; eps, 0) as delta -> infinity);
     all singular values / determinants below are computed for this normalised family (the unnormalised rows
     differ by the positive factors (1+delta)^(m-k), which only produce floating-point overflow).
"""
import os, sys, itertools, importlib.util
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
spec = importlib.util.spec_from_file_location('r8common', os.path.join(HERE, 'R8-topology-second_common.py'))
C = importlib.util.module_from_spec(spec); spec.loader.exec_module(C)

rng = np.random.default_rng(2026)
EPS = [0.0, 1e-9, 1e-3, 0.25, 0.7, 1.0]
DEL = [0.0, 1e-9, 1e-4, 1e-2, 0.3, 1.0, 7.0, 1e2, 1e4, 1e7]       # F-chart (delta < infinity)
ETA = [0.0, 1e-9, 1e-4, 1e-2, 0.3, 1.0, 7.0]                        # G-chart (delta = 1/eta > 0)


def closed_form(n, prof, rowscale):
    """closed-form determinant for the section (rowscale_k * sigma_k)_k, and the unscaled a_k, b_k."""
    m = n - 1
    t = np.array([1.0 / n])
    g, dg = prof(t)
    k = np.arange(1, m + 1)
    a0 = k * g[:, 0] + t[0] * dg[:, 0]
    b0 = t[0] * dg[:, 0]
    a = rowscale * a0
    b = rowscale * b0
    val = np.prod(float(n) ** (2.0 - k))
    for kk in range(1, m + 1):
        k2 = n - kk
        if kk < k2:
            val *= (a[kk - 1] * a[k2 - 1] - b[kk - 1] * b[k2 - 1]) ** 2
        elif kk == k2:
            val *= a[kk - 1] ** 2 - b[kk - 1] ** 2
    return val, a0, b0


ok = True
for n in range(2, 10):
    m = n - 1
    if n <= 6:
        perms = [np.array((0,) + p) for p in itertools.permutations(range(1, n))]
    else:
        perms = [np.concatenate([[0], 1 + rng.permutation(n - 1)]) for _ in range(40)]
    # row scalings of the globally continuous normalised family sigma^_mu (they are positive constants on the
    # summands L_k, so they change neither zeros nor signs): F-chart (1+delta)^-(m-k), G-chart (1+eta)^-(m-k)
    kk_ = np.arange(1, m + 1.0)
    profs = [('F', e, d, C.profile_F(m, e * d, d), (1 + d) ** (-(m - kk_))) for e in EPS for d in DEL] + \
            [('G', e, h, C.profile_G(m, e, h), (1 + h) ** (-(m - kk_))) for e in EPS for h in ETA]
    worst_ker = 0.0; min_gap = np.inf; min_det_ratio = np.inf; worst_cf = 0.0; worst_formula = 0.0
    min_sv_all = np.inf
    nneg = 0; ncases = 0
    for (chart, e, p2, prof, rowscale) in profs:
        cf_hat, ak, bk = closed_form(n, prof, rowscale)
        S2 = np.repeat(rowscale, 2)
        assert np.isfinite(cf_hat) and cf_hat > 0
        for perm in perms:
            phase = rng.uniform(0, 2 * np.pi)
            a = C.polygon(n, perm, phase)
            # (a) kernel and rank
            A, B = C.wirtinger(a, prof)
            J = S2[:, None] * C.real_jacobian(A, B)
            sv = np.linalg.svd(J, compute_uv=False)
            va = np.empty(2 * n); va[0::2] = a.real; va[1::2] = a.imag
            vi = np.empty(2 * n); vi[0::2] = (1j * a).real; vi[1::2] = (1j * a).imag
            worst_ker = max(worst_ker, np.abs(J @ va).max() / sv[0], np.abs(J @ vi).max() / sv[0])
            min_gap = min(min_gap, sv[2 * m - 1] / sv[0])
            # (b) formula of lem:nondeg for a random tangent vector
            xi = rng.normal(size=n) + 1j * rng.normal(size=n)
            xdot = a * xi
            lhs = A @ xdot + B @ np.conj(xdot)
            om = np.exp(2j * np.pi / n)
            xh = lambda l: (xi * om ** (-(perm * l))).sum() / n
            R = 1 / np.sqrt(n)
            rhs = np.array([n * R ** k * np.exp(1j * k * phase) * (ak[k - 1] * xh(-k) + bk[k - 1] * np.conj(xh(k)))
                            for k in range(1, m + 1)])
            worst_formula = max(worst_formula, np.abs(lhs - rhs).max() / max(np.abs(lhs).max(), 1e-300))
            # (c) intrinsic derivative: sign of the determinant, and closed form
            M = S2[:, None] * C.intrinsic_matrix(a, prof)
            det = np.linalg.det(M)
            ncases += 1
            if not det > 0:
                nneg += 1
            assert np.isfinite(det)
            worst_cf = max(worst_cf, abs(det - cf_hat) / cf_hat)
            min_det_ratio = min(min_det_ratio, det / cf_hat)
            min_sv_all = min(min_sv_all, np.linalg.svd(M, compute_uv=False)[-1])
    min_sv_hat = min_sv_all
    good = (nneg == 0) and worst_ker < 1e-9 and min_gap > 1e-7 and worst_cf < 1e-6 and worst_formula < 1e-9
    ok &= good
    print(f"n={n}: {ncases} (labelling, mu) cases; det<=0 in {nneg}; max |J a*|,|J i a*| / s_max = {worst_ker:.1e}; "
          f"min s_(2n-2)/s_max (normalised rows) = {min_gap:.2e}; max rel.err lem:nondeg formula = {worst_formula:.1e}; "
          f"max rel.err det vs closed form = {worst_cf:.1e}; min sv of normalised intrinsic derivative over Q = {min_sv_hat:.3e}"
          f"  -> {'OK' if good else 'FAIL'}")

print("ALL OK: every polygon class is a nondegenerate zero with positive determinant (index +1) at every sampled mu in Q"
      if ok else "SOME CHECK FAILED")

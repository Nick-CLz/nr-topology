"""S4-index-structure_repeated.py -- "every solution with a repeated point is critical" (text before thm:structure,
Remark rem:collisions): rank_R d_xE(x;H) <= 2n-3 when E(x;H) = 0, x != 0 and x_1 = x_2.

The proof in the paper: W = {(v,-v,0,...,0)} (real dimension 2) lies in ker d_xE at EVERY configuration with x_1 = x_2,
and ix lies in the kernel at every SOLUTION; W + R ix has dimension 3 when x != 0.

 (1) [mpmath 30 digits] random configurations with x_1 = x_2 (not solutions), n = 3..7, H in {0, 1/3, 2, 30}, including
     x_1 = x_2 = 0 and a triple point:  d_xE[(v,-v,0..)] = 0,  d_xE[ix] = (i k E_k)_k,  dim span(W, ix) = 3.
     Also: at such a configuration which is NOT a solution the rank is generically the full 2n-2 (kernel exactly W),
     so the solution property is really needed for "critical".
 (2) [float] the same kernel statement checked with a Jacobian obtained by central differences from code/nrcore.py.
 (3) GENUINE solutions with a repeated point.  None is known for H >= 0 (none exists for n <= 7 by prop:small), so the
     claim is tested on the same polynomial system at H < -1 (OUTSIDE the paper's range; pure linear-algebra test):
       n=4: x = (p, p, 0, -2^(1/3) p), p^2 = 2^(-1/3) beta,          beta = -(1+H) > 0   [found numerically, then verified]
       n: (n-d) points at 0 and a regular d-gon of radius sqrt(beta), for (n,d) = (4,2), (5,3), (6,4), (6,2), (7,5)
     For each: E = 0 [mpmath], f_x constant on the unit circle [nrcore.f_on_circle, float], rank d_xE <= 2n-3 [mpmath],
     and the expected kernel dimension 1 + 2 sum (multiplicity - 1) is a lower bound.  At the same solutions the rank
     formula of Lemma lem:rank is tested: rank d(E,|x|^2) = 2n-1-dim ker D sigma_mu([a]) with dim ker >= 2 [mpmath]
     (here n >= 4, so Phi really depends on eps).
 (4) [float] random search for solutions with x_1 = x_2 and H as a free real unknown, n = 4, 5: list of the H found.
     Any solution with H >= 0 and x != 0 would contradict prop:small(a); none is expected.
"""
import importlib.util
import os
import sys
import time

import mpmath as mp
import numpy as np
from scipy.optimize import least_squares

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, '..'))
import nrcore  # noqa: E402

_s = importlib.util.spec_from_file_location('s4lib', os.path.join(HERE, 'S4-index-structure_lib.py'))
L = importlib.util.module_from_spec(_s)
_s.loader.exec_module(L)

mp.mp.dps = 30
t0 = time.time()
rng = np.random.default_rng(77)
ok_all = True
TOL = mp.mpf(10) ** (-22)


def check(name, cond, quiet=False):
    global ok_all
    ok_all &= bool(cond)
    if not (quiet and cond):
        print(('PASS ' if cond else 'FAIL ') + name)


def mp_rank(J, tol=TOL):
    # rows are scaled in complex pairs; numerically zero pairs are left untouched (see the library)
    return L.mp_rank(J, mp, tol)


def rnd_c(scale=1.0):
    return mp.mpc(float(rng.normal()), float(rng.normal())) * scale


print('--- (1) kernel vectors at random configurations with a repeated point (mpmath) ---')
generic_full = 0
total_cfg = 0
for n in range(3, 8):
    m = n - 1
    for H in (0, mp.mpf(1) / 3, 2, 30):
        for kind in ('generic', 'at origin', 'triple'):
            x = [rnd_c() for _ in range(n)]
            if kind == 'generic':
                x[1] = x[0]
            elif kind == 'at origin':
                x[0] = mp.mpc(0)
                x[1] = mp.mpc(0)
            else:
                x[1] = x[0]
                x[2] = x[0]
            par = L.params_E(mp.mpf(H))
            E = L.sysval(x, par)
            scale = max(abs(e) for e in E)
            # W in the kernel
            for v in (mp.mpc(1), mp.mpc(0, 1), rnd_c()):
                d = L.dsys(x, [v, -v] + [mp.mpc(0)] * (n - 2), par)
                check('W in kernel (n=%d, H=%s, %s)' % (n, H, kind), max(abs(q) for q in d) <= TOL * scale, quiet=True)
            # d_xE[ix] = i k E_k
            d = L.dsys(x, [mp.mpc(0, 1) * z for z in x], par)
            check('d_xE[ix] = i k E_k', max(abs(d[k - 1] - mp.mpc(0, 1) * k * E[k - 1]) for k in range(1, n)) <= TOL * scale,
                  quiet=True)
            # dim span(W, ix) = 3
            M = mp.matrix(3, 2 * n)
            vecs = [[mp.mpc(1), mp.mpc(-1)] + [mp.mpc(0)] * (n - 2), [mp.mpc(0, 1), mp.mpc(0, -1)] + [mp.mpc(0)] * (n - 2),
                    [mp.mpc(0, 1) * z for z in x]]
            for i, vec in enumerate(vecs):
                rv = L.realvec(vec)
                for j in range(2 * n):
                    M[i, j] = rv[j]
            S3 = mp.svd_r(M, compute_uv=False)
            r3 = sum(1 for i in range(len(S3)) if S3[i] > TOL * max(S3))
            check('dim span(W, ix) = 3', r3 == 3, quiet=True)
            rk, S = mp_rank(L.real_jacobian(x, par, mp=mp))
            total_cfg += 1
            if kind == 'generic':
                generic_full += (rk == 2 * m)
                check('generic repeated-point NON-solution has full rank 2n-2 (n=%d, H=%s)' % (n, H), rk == 2 * m, quiet=True)
            elif kind == 'triple':
                check('triple point: rank <= 2n-4', rk <= 2 * n - 4, quiet=True)
print('  %d configurations checked; W lies in the kernel and d_xE[ix] = (ikE_k) in all of them;' % total_cfg)
print('  the %d generic repeated-point NON-solutions all have full rank 2n-2 (so E(x) = 0 is needed for "critical")' % generic_full)
check('(1) all kernel checks', ok_all)

print('--- (2) cross-check with central differences of nrcore-based E (float) ---')


def E_nrcore(xr, n, H):
    x = xr[0::2] + 1j * xr[1::2]
    lf = nrcore.log_f_direct(n, H, np.abs(x))
    k = np.arange(1, n)
    val = (np.exp(lf[:, 1:]) * np.exp(1j * np.outer(np.angle(x), k))).sum(axis=0)
    out = np.empty(2 * (n - 1))
    out[0::2] = val.real
    out[1::2] = val.imag
    return out


worst = 0.0
for n in range(3, 8):
    for H in (0.0, 0.5, 4.0):
        x = rng.normal(size=n) + 1j * rng.normal(size=n)
        x[1] = x[0]
        xr = np.array(L.realvec(list(x)))
        Jfd = np.zeros((2 * n - 2, 2 * n))
        for j in range(2 * n):
            e = np.zeros(2 * n)
            e[j] = 1e-6
            Jfd[:, j] = (E_nrcore(xr + e, n, H) - E_nrcore(xr - e, n, H)) / 2e-6
        Ja = L.real_jacobian(list(x), L.params_E(H))
        worst = max(worst, np.abs(Ja - Jfd).max() / np.abs(Ja).max())
        for v in (1.0, 1j):
            w = np.zeros(n, complex)
            w[0], w[1] = v, -v
            wr = np.array(L.realvec(list(w)))
            worst = max(worst, np.abs(Jfd @ wr).max() / np.abs(Jfd).max())
check('(2) nrcore finite-difference Jacobian agrees with the analytic one and kills W (max rel. dev. %.1e)' % worst, worst < 1e-6)

print('--- (3) genuine solutions with a repeated point, H < -1 (outside the range of the paper) ---')


def test_solution(name, x, Hm, mult_extra):
    n = len(x)
    par = L.params_E(Hm)
    E = L.sysval(x, par)
    sizes = max(abs(z) for z in x) ** n + 1
    check('%s: E(x;H) = 0 (max |E_k| = %s)' % (name, mp.nstr(max(abs(e) for e in E), 3)), max(abs(e) for e in E) < TOL * sizes)
    fc = nrcore.f_on_circle(np.array([complex(z) for z in x]), float(Hm))
    check('%s: f_x constant on |z| = 1 (nrcore.f_on_circle, max rel. dev. %.1e)' % (name, np.abs(fc - 1).max()),
          np.abs(fc - 1).max() < 1e-10)
    rk, S = mp_rank(L.real_jacobian(x, par, mp=mp))
    expected_ker = 1 + 2 * mult_extra
    check('%s: rank d_xE = %d <= 2n-3 = %d   (kernel dim %d >= 1 + 2*sum(mult-1) = %d)'
          % (name, rk, 2 * n - 3, 2 * n - rk, expected_ker), rk <= 2 * n - 3 and 2 * n - rk >= expected_ker)
    # Lemma lem:rank at this (critical) solution: rank d(E,|x|^2) = 2n - 1 - dim ker D sigma_mu([a]),
    # with a = x/|x|, eps = 1/(1+H), s = (1+H)/(1+H+|x|^2)  (pure algebra, valid for all real H with 1+H+|x|^2 != 0)
    rho2 = sum(abs(z) ** 2 for z in x)
    rho = mp.sqrt(rho2)
    eps = 1 / (1 + Hm)
    s_ = (1 + Hm) / (1 + Hm + rho2)
    a = [z / rho for z in x]
    parP = L.params_Phi(eps, s_)
    valP = L.sysval(a, parP)
    rka, _ = mp_rank(L.mp_aug_jacobian(x, par, mp))
    D = L.intrinsic_matrix_mp(a, parP, mp)
    SD = mp.svd_r(D, compute_uv=False)
    SD = sorted([SD[i] for i in range(len(SD))], reverse=True)
    kd = sum(1 for q in SD if q <= mp.mpf(10) ** (-18) * SD[0])
    check('%s: Phi(a;eps,s) = 0 and rank d(E,|x|^2) = %d = 2n-1-dim ker Dsigma = %d-%d  (lem:rank)'
          % (name, rka, 2 * n - 1, kd), max(abs(v) for v in valP) < TOL and rka == 2 * n - 1 - kd and kd >= 1)
    return rk


for Hm in (mp.mpf(-3) / 2, mp.mpf(-2), mp.mpf(-5)):
    beta = -(1 + Hm)
    p = mp.sqrt(beta / mp.cbrt(2))
    x = [mp.mpc(p), mp.mpc(p), mp.mpc(0), mp.mpc(-mp.cbrt(2) * p)]
    test_solution('n=4, H=%s, x=(p,p,0,-2^(1/3)p)' % mp.nstr(Hm, 3), x, Hm, 1)
    for (n, d) in ((4, 2), (5, 3), (6, 4), (6, 2), (7, 5)):
        r = mp.sqrt(beta)
        x = [mp.mpc(0)] * (n - d) + [r * mp.expjpi(mp.mpf(2 * j) / d) for j in range(d)]
        test_solution('n=%d, H=%s, %d points at 0 + %d-gon of radius sqrt(beta)' % (n, mp.nstr(Hm, 3), n - d, d), x, Hm, n - d - 1)

print('--- (4) search for solutions with x_1 = x_2, H a free real unknown (float) ---')


def term_scale(x, Hh):
    """size of the terms of E_k without cancellation: sum_j |x_j|^k sum_b gamma |x_j|^(2b) (|H+1| + |x_j|^2)^(m-2b-k)"""
    nn = len(x)
    mm = nn - 1
    out = []
    for k in range(1, mm + 1):
        sc = 0.0
        for z in x:
            t = abs(z) ** 2
            sc += abs(z) ** k * sum(L.gam(mm, k, b) * t ** b * (abs(Hh + 1) + t) ** (mm - 2 * b - k)
                                    for b in range((mm - k) // 2 + 1))
        out.append(sc)
    return np.array(out)


for n in (4, 5):
    found = []
    for trial in range(300):
        y0 = (rng.normal(size=n - 1) + 1j * rng.normal(size=n - 1)) * rng.uniform(0.3, 2.5)
        y0 = y0 * np.exp(-1j * np.angle(y0[0]))
        H0 = rng.uniform(-6, 6)

        def F(u):
            y = u[0:2 * (n - 1):2] + 1j * u[1:2 * (n - 1):2]
            x = np.concatenate([[y[0]], y])
            out = L.realvec(L.sysval(list(x), L.params_E(u[-1])))
            out.append(y[0].imag)
            return np.array(out, float)

        r = least_squares(F, np.concatenate([np.array(L.realvec(list(y0))), [H0]]), xtol=1e-15, ftol=1e-15, gtol=1e-15)
        y = r.x[0:2 * (n - 1):2] + 1j * r.x[1:2 * (n - 1):2]
        Hh = r.x[-1]
        x = np.concatenate([[y[0]], y])
        if np.linalg.norm(y) < 1e-2 or abs(Hh + 1) < 1e-2:
            continue                      # x -> 0, H -> -1: every small configuration has a tiny residual there
        relres = (np.abs(np.array(L.sysval(list(x), L.params_E(Hh)))) / term_scale(x, Hh)).max()
        if relres < 1e-10:
            rk, sv = L.rank_report(L.real_jacobian(list(x), L.params_E(Hh)), tol=1e-6)
            found.append((Hh, rk, tuple(np.round(np.sort(np.abs(x)), 4))))
    Hs = np.array([h for h, _, _ in found])
    rks = [rk for _, rk, _ in found]
    if len(found):
        print('  n=%d: %d accepted solutions (relative residual < 1e-10); H in [%.4f, %.4f]; ranks found %s (2n-3 = %d)'
              % (n, len(found), Hs.min(), Hs.max(), sorted(set(rks)), 2 * n - 3))
        for Hh, rk, radii in sorted(found, reverse=True)[:6]:
            print('      H = %+.5f  rank %d  sorted radii %s' % (Hh, rk, radii))
        check('  n=%d: every solution found with a repeated point has rank d_xE <= 2n-3' % n, max(rks) <= 2 * n - 3)
        check('  n=%d: no solution with a repeated point and H >= 0 was found (all have H < -1)' % n, Hs.max() < -1)
    else:
        print('  n=%d: no solution found' % n)

print('ALL PASS' if ok_all else 'SOME FAILED', '(%.1f s)' % (time.time() - t0))
sys.exit(0 if ok_all else 1)

"""S7-falsify_selftest.py -- self-test and CONTROL of the hunter's own code (S7-falsify_lib.py).

1. E_k of the library against the definition of the problem: the Fourier coefficients of
   z -> sum_j (H + |z - x_j|^2)^(n-1) on the unit circle (Lemma lem:fourier: coefficient of e^{-ik phi} = (-1)^k E_k).
2. f_k(r) = r^k G_k(r^2) against code/nrcore.py (log_f_direct) and against r^m h_k(Y_H(r)) (Lemma lem:reduction).
3. Exact Jacobian of the scale-free residual against central finite differences.
4. Regular n-gons are zeros of every system used (shifted, S_inf, S_alpha, Phi on the closed square).
5. Identity eq:PhiF  Phi_k(a; eps, delta/(1+delta)) = (1+delta)^-(m-k) F_k(a; eps delta, delta).
6. The solver finds polygons from perturbed polygons; mpmath routines agree with float.
7. CONTROL: on a system that HAS non-polygonal solutions the pipeline finds them and classifies them as
   non-polygons:  S_alpha with alpha = -1 (outside the paper's hypothesis alpha > 0).  There every configuration
   on the unit circle with sum_j x_j^m = 0 is a solution (all factors (alpha+|x_j|^2)^(m-k), k < m, vanish).
All float64 / mpmath 40 digits: NUMERICAL.
"""
import importlib.util
import math
import os
import sys
import time

for _v in ('OMP_NUM_THREADS', 'OPENBLAS_NUM_THREADS', 'VECLIB_MAXIMUM_THREADS', 'MKL_NUM_THREADS'):
    os.environ.setdefault(_v, '1')

import numpy as np
import mpmath as mp

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, '..'))
import nrcore as nc  # noqa: E402

spec = importlib.util.spec_from_file_location('s7lib', os.path.join(HERE, 'S7-falsify_lib.py'))
L = importlib.util.module_from_spec(spec)
spec.loader.exec_module(L)

t0 = time.time()
rng = np.random.default_rng(20261226)
ok_all = True


def check(name, cond, detail=''):
    global ok_all
    ok_all &= bool(cond)
    print(f"  [{'ok' if cond else 'FAIL'}] {name} {detail}")


print('== 1. E_k against the Fourier coefficients of f_x on the unit circle (mpmath, 30 digits) ==')
mp.mp.dps = 30
worst = mp.mpf(0)
for n in (3, 4, 5, 6, 7, 9):
    m = n - 1
    for H in (0.0, 0.3, 2.5, 40.0):
        C = L.coef_family(n, 1.0, H + 1.0)
        x = (rng.normal(size=n) + 1j * rng.normal(size=n)) * 10 ** rng.uniform(-0.5, 0.5)
        E, F = L.eval_sys(C, x[None, :], jac=False)                    # float library values
        xm = [mp.mpc(complex(v)) for v in x]
        Em, Fm = L.mp_E(n, 1, mp.mpf(H) + 1, xm)                        # mp library values
        N = 2 * n + 1
        vals = []
        for p in range(N):
            z = mp.expjpi(mp.mpf(2 * p) / N)
            vals.append(sum((mp.mpf(H) + abs(z - xj) ** 2) ** m for xj in xm))
        for k in range(1, m + 1):
            # coefficient of e^{-ik phi}: (1/N) sum_p f(phi_p) e^{+ik phi_p}
            ck = sum(vals[p] * mp.expjpi(mp.mpf(2 * p * k) / N) for p in range(N)) / N
            worst = max(worst, abs(ck - (-1) ** k * Em[k - 1]) / Fm[k - 1])
            worst = max(worst, abs(mp.mpc(complex(E[0, k - 1])) - Em[k - 1]) / Fm[k - 1] * mp.mpf('1e-3'))
check('coefficient of e^{-ik phi} equals (-1)^k E_k (mp), and float E_k = mp E_k to 1e-13 relative',
      worst < mp.mpf('1e-16'), f'(max {mp.nstr(worst, 3)})')

print('== 2. f_k against nrcore.log_f_direct and against r^m h_k(Y_H(r)) ==')
worst1 = worst2 = 0.0
for n in (3, 5, 8, 13):
    m = n - 1
    for H in (0.0, 0.7, 30.0):
        C = L.coef_family(n, 1.0, H + 1.0)
        rs = np.exp(rng.uniform(-2, 2, 7))
        lf = nc.log_f_direct(n, H, rs)
        lh = nc.log_h(n, nc.Ymap(H, rs)) + m * np.log(rs)[:, None]
        for i, r in enumerate(rs):
            for k in range(1, m + 1):
                mine = r ** k * np.polyval(C[k - 1, ::-1], r * r)
                worst1 = max(worst1, abs(math.log(mine) - lf[i, k]))
                worst2 = max(worst2, abs(math.log(mine) - lh[i, k]))
check('log f_k agrees with nrcore.log_f_direct', worst1 < 1e-10, f'({worst1:.1e})')
check('f_k(r) = r^m h_k(Y_H(r))', worst2 < 1e-9, f'({worst2:.1e})')

print('== 3. Jacobian of the scale-free residual against central differences ==')
worst = 0.0
for n in (3, 4, 6, 7):
    for (C, cn) in ((L.coef_family(n, 1.0, 1.0), 1.0), (L.coef_family(n, 1.0, 4.3), 4.3),
                    (L.coef_family(n, 0.0, 0.0), 0.0), (L.coef_family(n, 0.0, 1.0), 1.0),
                    (L.coef_phi(n, 0.6, 0.35), 1.0)):
        X = (rng.normal(size=(3, n)) + 1j * rng.normal(size=(3, n)))
        r, rel, J = L.resid_jac(C, X, cn)
        h = 1e-6
        for c in range(2 * n):
            dX = np.zeros((3, n), complex)
            if c < n:
                dX[:, c] = h
            else:
                dX[:, c - n] = 1j * h
            rp, _ = L.resid_jac(C, X + dX, cn, jac=False)
            rm_, _ = L.resid_jac(C, X - dX, cn, jac=False)
            fd = (rp - rm_) / (2 * h)
            worst = max(worst, np.abs(fd - J[:, :, c]).max() / (1e-30 + np.abs(J).max()))
check('analytic Jacobian = finite differences (free mode)', worst < 1e-7, f'(max rel. diff {worst:.1e})')
worst = 0.0
for n in (3, 4, 6, 7):
    for (C, cn) in ((L.coef_family(n, 1.0, 1.0), 1.0), (L.coef_family(n, 1.0, 4.3), 4.3), (L.coef_family(n, 0.0, 0.0), 0.0)):
        for defl in (False, True):
            X = (rng.normal(size=(3, n)) + 1j * rng.normal(size=(3, n)))
            rho0 = np.array([0.7, 1.9, 3.3])
            r, rel, J = L.resid_jac(C, X, cn, rho0=rho0, deflate=defl)
            assert r.shape == (3, 2 * n - 1) and J.shape == (3, 2 * n - 1, 2 * n)
            h = 1e-6
            for c in range(2 * n):
                dX = np.zeros((3, n), complex)
                if c < n:
                    dX[:, c] = h
                else:
                    dX[:, c - n] = 1j * h
                rp, _ = L.resid_jac(C, X + dX, cn, jac=False, rho0=rho0, deflate=defl)
                rm_, _ = L.resid_jac(C, X - dX, cn, jac=False, rho0=rho0, deflate=defl)
                fd = (rp - rm_) / (2 * h)
                worst = max(worst, np.abs(fd - J[:, :, c]).max() / (1e-30 + np.abs(J).max()))
check('analytic Jacobian = finite differences (slice and deflated modes)', worst < 1e-6, f'(max rel. diff {worst:.1e})')
# the deflation function eta vanishes at polygons and not elsewhere
for n in (3, 5, 7):
    C = L.coef_family(n, 1.0, 1.0)
    xp = 1.3 * np.exp(2j * np.pi * (rng.permutation(n) + 0.2) / n)
    r_plain, _ = L.resid_jac(C, xp[None, :] * (1 + 1e-5 * rng.normal(size=n)), 1.0, jac=False)
    r_defl, _ = L.resid_jac(C, xp[None, :] * (1 + 1e-5 * rng.normal(size=n)), 1.0, jac=False, deflate=True)
    check(f'n={n}: deflation removes the zero at a polygon', np.abs(r_plain).max() < 1e-3 and np.abs(r_defl).max() > 1e3,
          f'(|r| plain {np.abs(r_plain).max():.1e}, deflated {np.abs(r_defl).max():.1e} at distance 1e-5)')

print('== 4. regular n-gons are zeros of all systems ==')
worst = 0.0
for n in (2, 3, 4, 5, 6, 7, 8, 11):
    w = np.exp(2j * np.pi * (rng.permutation(n) + 0.37) / n)
    systems = [L.coef_family(n, 1.0, H + 1.0) for H in (0.0, 0.5, 5.0, 500.0)]
    systems += [L.coef_family(n, 0.0, 0.0), L.coef_family(n, 0.0, 1.0), L.coef_family(n, 0.0, 7.0)]
    systems += [L.coef_phi(n, e, s) for e in (0.0, 0.4, 1.0) for s in (0.0, 0.3, 1.0)]
    for C in systems:
        for R in (0.05, 1.0, 20.0):
            E, F = L.eval_sys(C, (R * w)[None, :], jac=False)
            with np.errstate(invalid='ignore', divide='ignore'):
                worst = max(worst, float(np.nanmax(np.where(F > 0, np.abs(E) / F, 0.0))))
check('max_k |E_k|/F_k at polygons', worst < 1e-12, f'({worst:.1e})')

print('== 5. identity eq:PhiF ==')
worst = 0.0
for n in (3, 4, 5, 6, 7):
    m = n - 1
    for eps in (0.0, 0.2, 1.0):
        for delta in (0.0, 0.01, 0.8, 30.0):
            s = delta / (1 + delta)
            a = rng.normal(size=n) + 1j * rng.normal(size=n)
            E1, F1 = L.eval_sys(L.coef_phi(n, eps, s), a[None, :], jac=False)
            E2, F2 = L.eval_sys(L.coef_family(n, eps * delta, delta), a[None, :], jac=False)
            for k in range(1, m + 1):
                worst = max(worst, abs(E1[0, k - 1] - (1 + delta) ** (-(m - k)) * E2[0, k - 1]) / F1[0, k - 1])
check('Phi_k = (1+delta)^-(m-k) F_k(a; eps delta, delta)', worst < 1e-12, f'({worst:.1e})')

print('== 6. solver: perturbed polygons -> polygons; mpmath agrees with float ==')
for n in (3, 4, 5, 6, 7):
    H = 0.4
    C = L.coef_family(n, 1.0, H + 1.0)
    X0 = L.make_starts(rng, n, 400, math.sqrt(1 + H), 'polypert')
    X, rel, mer, nit = L.lm_solve(C, X0, H + 1.0)
    conv = rel < 1e-12
    pm = L.polygon_measure(X)
    geo = L.polygon_geometric(X, tol=1e-6)
    x = X[np.nonzero(conv)[0][0]]
    mp.mp.dps = 40
    relmp = L.mp_rel(n, 1, H + 1, [mp.mpc(complex(v)) for v in x])
    osc = L.mp_circle_osc(n, H, [mp.mpc(complex(v)) for v in x])
    check(f'n={n}: converged {int(conv.sum())}/400, all converged are polygons',
          conv.sum() > 100 and bool((pm[conv] < 1e-7).all()) and bool(geo[conv].all()),
          f'(float rel {rel[conv].max():.1e}; mp rel of one {mp.nstr(relmp, 3)}, osc of f on circle {mp.nstr(osc, 3)}; iterations {nit})')

print('== 7. CONTROL: S_alpha with alpha = -1 has non-polygonal solutions; the pipeline must find them ==')
for n in (3, 4, 5, 6):
    m = n - 1
    C = L.coef_family(n, 0.0, -1.0)
    # explicit non-polygonal solution: points on the unit circle with sum x_j^m = 0
    while True:
        th = rng.uniform(0, 2 * np.pi, n)
        S = np.exp(1j * m * th[2:]).sum()
        if 0.05 < abs(S) < 1.95:
            break
    gam_ = math.acos(abs(S) / 2)
    base = np.angle(-S)
    th[0] = (base + gam_) / m
    th[1] = (base - gam_) / m
    xs = np.exp(1j * th)
    E, F = L.eval_sys(C, xs[None, :], jac=False)
    raw = np.abs(E[0]).max()
    res = L.hunt(C, 1.0, n, 1.0, 600, seed=7 + n, kinds=('gauss', 'logmod', 'polypert'))
    t = res['total']
    nsusp = len(res['suspicious'])
    conf = 0
    ranks = []
    for (rel, pm, kind, x) in res['suspicious'][:6]:
        sv = np.linalg.svd(L.raw_jacobian(C, x), compute_uv=False)
        ranks.append(int((sv > 1e-7 * sv[0]).sum()))
        xr, rr = L.mp_refine(n, 0, -1, x, dps=40, steps=60)
        pmr = L.polygon_measure(np.array([complex(v) for v in xr]))[0]
        if rr < mp.mpf(10) ** -20 and pmr > 1e-6:
            conf += 1
    check(f'n={n}: explicit solution |E|max={raw:.1e}, pm={L.polygon_measure(xs)[0]:.2f}; hunt: starts {t["starts"]}, '
          f'converged {t["converged"]}, polygons {t["polygons"]}, OTHERS {t["others"]}; mp-confirmed {conf}/6; '
          f'Jacobian ranks at the others {ranks} (full rank = {2 * n - 2})',
          t['others'] > 0 and conf >= 1 and raw < 1e-9)
    for mode in ('slice', 'deflate'):
        res = L.hunt(C, 1.0, n, 1.0, 300, seed=70 + n, mode=mode, kinds=('gauss', 'logmod', 'symmetric'), decades=0.5)
        t = res['total']
        okc = t['others'] > 0 and (mode == 'slice' or t['polygons'] == 0)
        check(f'n={n} [{mode}]: starts {t["starts"]}, converged {t["converged"]}, polygons {t["polygons"]}, '
              f'OTHERS {t["others"]}', okc)

print('== 8. the same three modes on a true system (H = 1): polygons only, and none at all in deflated mode ==')
for n in (4, 5, 6):
    H = 1.0
    C = L.coef_family(n, 1.0, H + 1.0)
    for mode in ('free', 'slice', 'deflate'):
        res = L.hunt(C, H + 1.0, n, math.sqrt(1 + H), 200, seed=5 + n, mode=mode, kinds=('gauss', 'logmod', 'symmetric'))
        t = res['total']
        okc = t['others'] == 0 and ((mode == 'deflate' and t['polygons'] == 0) or (mode != 'deflate' and t['polygons'] > 50))
        check(f'n={n} [{mode}]: starts {t["starts"]}, converged {t["converged"]}, polygons {t["polygons"]}, others '
              f'{t["others"]}, min rel of non-polygon end states {t["minrel_np"]:.2e} (pm>=0.05: {t["minrel_far"]:.2e})', okc)

print(f'\nSELFTEST {"PASSED" if ok_all else "FAILED"}   ({time.time() - t0:.1f} s)')

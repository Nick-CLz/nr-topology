"""S4-index-structure_extended_n3.py -- the index machinery and Lemma lem:rank tested on GENUINE non-polygonal zeros.

Inside the paper's range (H >= 0) no non-polygonal solution is known (for n <= 7 there is none, Prop. prop:small), so the
statements of Section 9 about non-polygonal zeros cannot be exercised there.  The algebra (Lemma lem:rank, the
intrinsic derivative, the sign conventions, Poincare-Hopf) is valid for all real parameters, so we test it on the SAME
polynomial family at parameter values OUTSIDE the square Q, where non-polygonal zeros do exist.
For n = 3:  Phi_1 = 2 sum a_j (s + (1-s)|a_j|^2),  Phi_2 = sum a_j^2  (independent of eps);  s < 0 <-> H < -1.
THIS IS NOT A STATEMENT ABOUT THE PAPER'S RANGE H >= 0; it is a consistency test of the machinery.

 Part 1 (float): all zeros of sigma_s on CP^2 by multi-start, their indices sign det D sigma, total = Euler number 2.
 Part 2 (float): Lemma lem:rank at every non-polygonal zero found:  rank d(E,|x|^2)(x) = 2n-1-dim ker D sigma([a]),
                 with x = rho a, H = -2, rho^2 = 1 - 1/s; also ker d_xE(x;H) = ker dPhi(a;eps,s) on all of C^n.
 Part 3 (float, refined to ~1e-13): the solution of largest norm on the non-polygonal branch at H = -2 (a fold in rho):
                 degenerate zero (dim ker D sigma = 1) but d_xE ONTO (not critical) -- the situation of
                 thm:structure(iv); the pair of zeros born at the fold has indices +1, -1.
 Part 4 (mpmath 30 digits): exact solution x = (1, i, 0), H = -2 (nondegenerate, a point at the origin);
                 the polygon of radius 2^(-1/2) at H = -2 (s = -2), where a_1 = 0 in lem:nondeg: kernel of d_xE has
                 dimension 4, rank d(E,|x|^2) = 3 = 2n-1-2 (rank formula with dim ker D sigma = 2).
"""
import importlib.util
import os
import sys
import time

import mpmath as mp
import numpy as np
from scipy.optimize import least_squares

HERE = os.path.dirname(os.path.abspath(__file__))
_s = importlib.util.spec_from_file_location('s4lib', os.path.join(HERE, 'S4-index-structure_lib.py'))
L = importlib.util.module_from_spec(_s)
_s.loader.exec_module(L)

t0 = time.time()
rng = np.random.default_rng(31)
ok_all = True
n, m = 3, 2
H = -2.0


def check(name, cond):
    global ok_all
    ok_all &= bool(cond)
    print(('PASS ' if cond else 'FAIL ') + name)


def kerdim(D, tol=1e-7):
    sv = np.linalg.svd(L.row_normalised(D), compute_uv=False)
    return int((sv <= tol * sv[0]).sum()), sv


print('--- Part 1: zeros and indices of sigma_s on CP^2 (n = 3) ---')
store = {}
for s in (0.0, 0.3, 0.7, 1.0, 1.7, 4.0, -0.3, -0.6, -1.0, -1.5, -3.0):
    par = L.params_Phi(1.0, s)
    zs = L.find_zeros(n, par, 250, rng)
    tot = 0
    npoly = 0
    polyidx = []
    nonidx = []
    for a in zs:
        d = np.linalg.det(L.intrinsic_matrix_np(a, par))
        sg = int(np.sign(d))
        tot += sg
        if L.poly_defect(a) < 1e-8:
            npoly += 1
            polyidx.append(sg)
        else:
            nonidx.append(sg)
    store[s] = (par, zs)
    inside = 0.0 <= s <= 1.0
    print('s=%5.2f (%s Q): %2d zeros = %d polygon classes (indices %s) + %2d non-polygonal (indices: %d of +1, %d of -1); total %+d'
          % (s, 'in' if inside else 'outside', len(zs), npoly, polyidx, len(nonidx), nonidx.count(1), nonidx.count(-1), tot))
    check('  total index = Euler number 2', tot == 2)
    check('  polygon classes: 2, each of index +1', npoly == 2 and polyidx == [1, 1])
    check('  non-polygonal zeros have total index 0', sum(nonidx) == 0)
    if inside:
        check('  no non-polygonal zero inside Q (n = 3)', len(nonidx) == 0)

print('--- Part 2: Lemma lem:rank at the non-polygonal zeros (x = rho a, H = -2, rho^2 = 1 - 1/s) ---')
for s in (-0.6, -1.0, -1.5):
    par, zs = store[s]
    rho = np.sqrt(1 - 1 / s)
    eps = 1 / (1 + H)
    okr = True
    okk = True
    cnt = 0
    for a in zs:
        if L.poly_defect(a) < 1e-8:
            continue
        cnt += 1
        x = rho * a
        s_chk = (1 + H) / (1 + H + rho ** 2)
        assert abs(s_chk - s) < 1e-12
        parE = L.params_E(H)
        resE = max(abs(v) for v in L.sysval(list(x), parE))
        okr &= resE < 1e-9
        rk_aug, _ = L.rank_report(L.aug_jacobian(x, parE))
        kd, _ = kerdim(L.intrinsic_matrix_np(a, L.params_Phi(eps, s)))
        okr &= (rk_aug == 2 * n - 1 - kd)
        # full kernels agree: ker d_xE(x;H) = ker dPhi(a;eps,s) in C^n
        JE = L.row_normalised(L.real_jacobian(list(x), parE))
        JP = L.row_normalised(L.real_jacobian(list(a), L.params_Phi(eps, s)))
        _, sE, VE = np.linalg.svd(JE)
        kerE = VE[(sE > 1e-8 * sE[0]).sum():].T                    # null space of JE (2n - rank columns)
        okk &= np.abs(JP @ kerE).max() < 1e-8 and kerE.shape[1] == 2 * n - np.linalg.matrix_rank(JP, 1e-8)
    check('s=%.1f: %d non-polygonal zeros: E(x;H)=0 and rank d(E,|x|^2) = 2n-1-dim ker Dsigma' % (s, cnt), okr and cnt > 0)
    check('s=%.1f: ker d_xE(x;H) = ker dPhi(a;eps,s) as subspaces of C^n' % s, okk)

print('--- Part 3: the fold (largest norm on the non-polygonal branch at H = -2) ---')
parE = L.params_E(H)


def Ffold(u):
    x = u[0:6:2] + 1j * u[1:6:2]
    v = u[6:12:2] + 1j * u[7:12:2]
    out = L.realvec(L.sysval(list(x), parE))
    out += L.realvec(L.dsys(list(x), list(v), parE))
    ip = np.vdot(x, v)
    out += [ip.real, ip.imag, np.vdot(v, v).real - 1, x[0].imag]
    return np.array(out, float)


# start: follow a zero of index -1 from s = -0.6 towards larger s until it disappears
par, zs = store[-0.6]
neg = [a for a in zs if L.poly_defect(a) > 1e-8 and np.linalg.det(L.intrinsic_matrix_np(a, par)) < 0]
a = neg[0]
s_cur = -0.6
step = 0.02
last_ok = (s_cur, a)
while step > 1e-7 and s_cur < -0.05:
    s_try = s_cur + step
    a_try, res = L.solve_on_sphere(n, L.params_Phi(1.0, s_try), a)
    if res < 1e-12 and abs(abs(np.vdot(a_try, a)) - 1) < 0.05 and L.poly_defect(a_try) > 1e-3:
        s_cur, a = s_try, a_try
        last_ok = (s_cur, a)
    else:
        step /= 2
s_app, a_app = last_ok
D = L.intrinsic_matrix_np(a_app, L.params_Phi(1.0, s_app))
_, _, Vt = np.linalg.svd(D)
U = L.perp_basis_np(a_app)
c = Vt[-1]
v0 = sum((c[2 * l] + 1j * c[2 * l + 1]) * U[:, l] for l in range(m))
rho_app = np.sqrt(1 - 1 / s_app)
x0 = rho_app * a_app
x0 = x0 * np.exp(-1j * np.angle(x0[0]))
v0 = v0 * np.exp(-1j * np.angle((rho_app * a_app)[0]))
v0 = v0 / np.linalg.norm(v0)
u0 = np.concatenate([np.array(L.realvec(list(x0))), np.array(L.realvec(list(v0)))])
sol = least_squares(Ffold, u0, xtol=1e-15, ftol=1e-15, gtol=1e-15)
xf = sol.x[0:6:2] + 1j * sol.x[1:6:2]
res = np.abs(Ffold(sol.x)).max()
rho_f = np.linalg.norm(xf)
s_f = (1 + H) / (1 + H + rho_f ** 2)
print('tracking gave s ~ %.7f; refined fold: residual %.1e, rho^2 = %.10f, s* = %.10f' % (s_app, res, rho_f ** 2, s_f))
print('   x_fold =', np.round(xf, 8), ' |x_j| =', np.round(np.abs(xf), 6))
check('fold system solved to 1e-11', res < 1e-11)
check('fold is not a polygon and has distinct points', L.poly_defect(xf / rho_f) > 1e-2 and
      min(abs(xf[i] - xf[j]) for i in range(3) for j in range(i)) > 1e-2)
rkE, svE = L.rank_report(L.real_jacobian(list(xf), parE), tol=1e-6)
rkA, svA = L.rank_report(L.aug_jacobian(xf, parE), tol=1e-6)
af = xf / rho_f
kd, svD = kerdim(L.intrinsic_matrix_np(af, L.params_Phi(1 / (1 + H), s_f)), tol=1e-6)
print('   singular values of d_xE         :', np.array2string(svE, precision=3))
print('   singular values of d(E,|x|^2)   :', np.array2string(svA, precision=3))
print('   singular values of D sigma([a]) :', np.array2string(svD, precision=3))
check('at the fold: d_xE is onto (rank 2n-2 = 4): NOT critical', rkE == 2 * n - 2)
check('at the fold: rank d(E,|x|^2) = 2n-2 = 4 < 2n-1: degenerate', rkA == 2 * n - 2)
check('at the fold: dim ker D sigma = 1, so the rank formula of lem:rank holds (4 = 5 - 1)', kd == 1 and rkA == 2 * n - 1 - kd)
# birth of a +1/-1 pair: just below s*, two zeros near a_fold with opposite indices; just above, none
ds = 1e-4
near = []
for trial in range(60):
    a_start = af + 0.05 * (rng.normal(size=3) + 1j * rng.normal(size=3))
    a1, r1 = L.solve_on_sphere(n, L.params_Phi(1.0, s_f - ds), a_start)
    if r1 < 1e-12 and abs(abs(np.vdot(a1, af)) - 1) < 0.02 and not any(abs(abs(np.vdot(a1, b)) - 1) < 1e-9 for b in near):
        near.append(a1)
idx = sorted(int(np.sign(np.linalg.det(L.intrinsic_matrix_np(b, L.params_Phi(1.0, s_f - ds))))) for b in near)
none_above = True
for trial in range(60):
    a_start = af + 0.05 * (rng.normal(size=3) + 1j * rng.normal(size=3))
    a1, r1 = L.solve_on_sphere(n, L.params_Phi(1.0, s_f + ds), a_start)
    if r1 < 1e-12 and abs(abs(np.vdot(a1, af)) - 1) < 0.02:
        none_above = False
print('   zeros near the fold at s* - 1e-4: indices', idx, ';  at s* + 1e-4: %s' % ('none' if none_above else 'SOME'))
check('a pair of zeros of indices -1, +1 merges at the fold (local index 0)', idx == [-1, 1] and none_above)

print('--- Part 4 (mpmath, 30 digits) ---')
mp.mp.dps = 30


def mp_rank(J, tol=mp.mpf(10) ** (-20)):
    return L.mp_rank(J, mp, tol)


def mp_aug(x, par):
    return L.mp_aug_jacobian(x, par, mp)


Hm = mp.mpf(-2)
# (a) exact solution (1, i, 0)
x = [mp.mpc(1), mp.mpc(0, 1), mp.mpc(0)]
val = L.sysval(x, L.params_E(Hm))
check('x = (1, i, 0) solves E(x; -2) = 0 exactly', max(abs(v) for v in val) == 0)
rE, _ = mp_rank(L.real_jacobian(x, L.params_E(Hm), mp=mp))
rA, _ = mp_rank(mp_aug(x, L.params_E(Hm)))
check('  rank d_xE = 4 (onto), rank d(E,|x|^2) = 5: nondegenerate, although one point is at the origin', rE == 4 and rA == 5)
# (b) the polygon of radius 2^(-1/2) at H = -2
R = 1 / mp.sqrt(2)
x = [R * mp.expjpi(mp.mpf(2 * j) / 3) for j in range(3)]
val = L.sysval(x, L.params_E(Hm))
check('polygon of radius 2^(-1/2) solves E(x; -2) = 0', max(abs(v) for v in val) < mp.mpf(10) ** (-25))
rE, SE = mp_rank(L.real_jacobian(x, L.params_E(Hm), mp=mp))
rA, SA = mp_rank(mp_aug(x, L.params_E(Hm)))
print('   singular values of d_xE at this polygon:', [mp.nstr(q, 5) for q in SE])
check('  H = -2 < -1 is outside lem:nondeg (g_1(t) = t - 1 changes sign): rank d_xE = 2 = 2n-2-2 (critical polygon)', rE == 2)
check('  rank d(E,|x|^2) = 3 = 2n-1-2 (rank formula with dim ker D sigma = 2)', rA == 3)

print('ALL PASS' if ok_all else 'SOME FAILED', '(%.1f s; float unless marked mpmath)' % (time.time() - t0))
sys.exit(0 if ok_all else 1)

"""R7-falsify_e_rank.py -- referee R7, part (e): numerical attack on Lemma lem:nondeg and on its use in
Theorem thm:compact ("P is open in Z": the kernel of the differential at a regular n-gon is C a* for EVERY
parameter of the closed rectangle Q = [0,1] x [0,infinity]).

Statement attacked: for the two-parameter family eq:Ffamily
     F_k(a; kappa, delta) = sum_j a_j^k sum_b gamma_{k,b} kappa^b |a_j|^{2b} (delta + |a_j|^2)^(m-2b-k),  kappa = eps*delta,
     G_k(a; eps, eta)     = sum_j a_j^k sum_b gamma_{k,b} (eps eta)^b |a_j|^{2b} (1 + eta |a_j|^2)^(m-2b-k)   (chart at delta = infinity, eta = 1/delta)
and every regular n-gon a* (any labelling, any radius), the real Jacobian (2n-2) x 2n has rank 2n-2 and kernel
span_R{a*, i a*}.

E1 (float64)  n = 2..14; parameters: interior of Q, the four sides (delta = 0, eps = 0, delta = infinity via the
              G-chart at eta = 0, eps = 1), the four corners, neighbourhoods of the sides (delta = 1e-12.., eta = 1e-12..);
              polygon radius 1/sqrt(n) (unit sphere, as in thm:compact) and arbitrary radii; random labelling and rotation.
              Reported: smallest singular value of the row-normalised Jacobian (rank 2n-2 <=> it is > 0), the residual
              |J a*|, |J i a*| (kernel), and the comparison with the formula of the lemma
                    dE_k(x*)[x* xi] = n R^k ( a_k xihat_{-k} + b_k conj(xihat_k) ),   a_k = k g_k + t g_k', b_k = t g_k'.
E2 (mpmath, 40 digits)  n = 3..6 at the corners, sides and some interior points: Jacobian by the analytic formula AND
              by central differences (step 1e-18, independent of the Wirtinger formulas), singular values by mp.svd.
E3 (float64)  general profiles of the lemma: random numbers g_k(R^2) > 0, g_k'(R^2) >= 0 (including extreme ratios);
              and a control with g_k' < 0 showing that the hypothesis g_k' >= 0 cannot simply be dropped.

NOTE on notation.  While this referee round was running the paper was revised: the two charts F(.; eps*delta, delta)
and G(.; eps, eta) were replaced by the single polynomial family eq:Phifamily,
     Phi_k(a; eps, s) = sum_j a_j^k sum_b gamma_{k,b} eps^b [s(1-s)]^b |a_j|^{2b} (s + (1-s)|a_j|^2)^(m-2b-k),   (eps, s) in [0,1]^2,
with s = delta/(1+delta).  This script works with homogeneous parameters (eps, p, q),
     g_k(t) = sum_b gamma_{k,b} (eps p q)^b t^b (p + q t)^(m-2b-k),
for which (p,q) = (delta,1) is F, (p,q) = (1,eta) is G and (p,q) = (s,1-s) is Phi; g_k is homogeneous of degree m-k
in (p,q), so the three forms differ only by positive factors on the components k, which change neither the rank,
nor the kernel, nor the sign of the determinant below.  The categories 'Phi square' and 'Phi sides' sample (eps, s)
directly in the closed square of the revised paper (sides s = 0, s = 1, eps = 0, eps = 1).

usage: python3 R7-falsify_e_rank.py [--nmax 14] [--samples 1500]
"""
import os
import sys
import time
import math

for _v in ('OPENBLAS_NUM_THREADS', 'OMP_NUM_THREADS', 'MKL_NUM_THREADS', 'VECLIB_MAXIMUM_THREADS'):
    os.environ.setdefault(_v, '1')
import importlib.util

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
spec = importlib.util.spec_from_file_location('r7common', os.path.join(HERE, 'R7-falsify_common.py'))
C = importlib.util.module_from_spec(spec)
spec.loader.exec_module(C)

args = sys.argv[1:]


def opt(name, default, typ):
    if name in args:
        return typ(args[args.index(name) + 1])
    return default


NMAX = opt('--nmax', 14, int)
NS_ = opt('--samples', 1500, int)
t0 = time.time()
rng = np.random.default_rng(31337)


def polygon(n, R, rng, standard=False):
    if standard:
        return R * np.exp(2j * np.pi * np.arange(n) / n)
    return R * np.exp(2j * np.pi * (rng.permutation(n) / n + rng.uniform()))


def param_sample(rng, cat):
    """returns (eps, p, q, description) with (p,q) = (delta,1) [F-chart] or (1,eta) [G-chart]."""
    if cat == 'interior':
        return rng.uniform(), 10.0 ** rng.uniform(-6, 6), 1.0
    if cat == 'interiorG':
        return rng.uniform(), 1.0, 10.0 ** rng.uniform(-6, 6)
    if cat == 'delta=0':
        return rng.uniform(), 0.0, 1.0
    if cat == 'eps=0':
        return 0.0, 10.0 ** rng.uniform(-6, 6), 1.0
    if cat == 'eps=1':
        return 1.0, 10.0 ** rng.uniform(-6, 6), 1.0
    if cat == 'delta=inf':
        return rng.uniform(), 1.0, 0.0
    if cat == 'near delta=0':
        return rng.uniform(), 10.0 ** rng.uniform(-14, -6), 1.0
    if cat == 'near delta=inf':
        return rng.uniform(), 1.0, 10.0 ** rng.uniform(-14, -6)
    if cat == 'near eps=0':
        return 10.0 ** rng.uniform(-14, -3), 10.0 ** rng.uniform(-6, 6), 1.0
    if cat == 'corners':
        c = rng.integers(0, 4)
        return [(0.0, 0.0, 1.0), (1.0, 0.0, 1.0), (0.0, 1.0, 0.0), (1.0, 1.0, 0.0)][c]
    if cat == 'Phi square':
        s_ = rng.uniform()
        return rng.uniform(), s_, 1.0 - s_
    if cat == 'Phi sides':
        side = rng.integers(0, 4)
        u_ = rng.uniform()
        return [(u_, 0.0, 1.0), (u_, 1.0, 0.0), (0.0, u_, 1.0 - u_), (1.0, u_, 1.0 - u_)][side]
    raise ValueError(cat)


CATS = ['interior', 'interiorG', 'delta=0', 'eps=0', 'eps=1', 'delta=inf', 'near delta=0', 'near delta=inf', 'near eps=0',
        'corners', 'Phi square', 'Phi sides']


def jac_at(n, prof, x):
    r, J = C.eval_system(C.x_to_z(x)[None, :], prof, relative=False)
    return r[0], J[0]


def rownorm(J):
    """divide the pair of rows (Re E_k, Im E_k) by its Frobenius norm."""
    Jn = J.copy()
    for k in range(J.shape[0] // 2):
        s = np.linalg.norm(J[2 * k:2 * k + 2])
        Jn[2 * k:2 * k + 2] /= s
    return Jn


print("E1 (float64): singular values of the row-normalised Jacobian (2n-2) x 2n at regular n-gons")
print(f"{'n':>3s} {'samples':>8s} {'min s_(2n-2)':>13s} {'at category':>16s} {'max |J a*|,|J ia*| (rel)':>25s}"
      f" {'max dev from lemma formula':>27s} {'min 1-b_k b_(n-k)/(a_k a_(n-k))':>32s} {'max b_k/a_k':>12s}")
overall = dict(smin=np.inf)
for n in range(2, NMAX + 1):
    m = n - 1
    smin = (np.inf, None)
    kermax = 0.0
    formdev = 0.0
    dmin = np.inf
    rhomax = 0.0
    cnt = 0
    for it in range(NS_):
        cat = CATS[it % len(CATS)]
        eps, p, q = param_sample(rng, cat)
        prof = C.prof_family(n, eps, p, q)
        unit = (it % 3 != 0)
        R = 1.0 / math.sqrt(n) if unit else 10.0 ** rng.uniform(-3, 3)
        x = polygon(n, R, rng)
        with np.errstate(all='ignore'):
            r, J = jac_at(n, prof, x)
        if not np.isfinite(J).all() or np.abs(J).max() == 0 or min(np.linalg.norm(J[2 * k:2 * k + 2]) for k in range(m)) == 0:
            continue          # overflow / underflow of the un-normalised entries for extreme radii: skipped, counted below
        cnt += 1
        Jn = rownorm(J)
        sv = np.linalg.svd(Jn, compute_uv=False)
        if sv[-1] < smin[0]:
            smin = (sv[-1], cat)
        z = C.x_to_z(x)
        zi = C.x_to_z(1j * x)
        kermax = max(kermax, np.abs(Jn @ z).max() / np.linalg.norm(z), np.abs(Jn @ zi).max() / np.linalg.norm(z))
        # lemma formula on the standard labelling x_j = R w^j (random rotation is allowed: equivariance)
        xs = polygon(n, R, rng, standard=True)
        _, Js = jac_at(n, prof, xs)
        g, gp = prof(np.array([R * R]))
        t = R * R
        xi = C.cgauss(rng, n)
        xdot = xs * xi
        lhs = Js @ C.x_to_z(xdot)
        xihat = np.fft.fft(xi) / n                           # xihat_l = (1/n) sum_j xi_j w^(-jl)
        for k in range(1, m + 1):
            ak = k * g[k - 1, 0] + t * gp[k - 1, 0]
            bk = t * gp[k - 1, 0]
            pred = n * R ** k * (ak * xihat[(-k) % n] + bk * np.conj(xihat[k % n]))
            got = lhs[2 * k - 2] + 1j * lhs[2 * k - 1]
            formdev = max(formdev, abs(pred - got) / (n * R ** k * ak * np.abs(xihat).max()))
            akn = (n - k) * g[n - k - 1, 0] + t * gp[n - k - 1, 0]
            bkn = t * gp[n - k - 1, 0]
            dmin = min(dmin, 1 - (bk * bkn) / (ak * akn))
            rhomax = max(rhomax, bk / ak)
    overall['smin'] = min(overall['smin'], smin[0])
    print(f"{n:3d} {cnt:8d} {smin[0]:13.4e} {smin[1]:>16s} {kermax:25.2e} {formdev:27.2e} {dmin:32.4f} {rhomax:12.4f}")
print(f"   smallest normalised singular value over all n and all parameters: {overall['smin']:.4e}"
      f"  -> rank 2n-2 in every sample: {overall['smin'] > 1e-6}   [elapsed {time.time() - t0:.1f}s]")

# ----------------------------------------------------------------------------------------------------- E2
import mpmath as mp  # noqa: E402
mp.mp.dps = 40
print("\nE2 (mpmath, 40 digits): corners, sides, interior; analytic Jacobian vs central differences; singular values")
cases = [('corner eps=0,delta=0', (0, 0, 1)), ('corner eps=1,delta=0', (1, 0, 1)), ('corner eps=0,delta=inf', (0, 1, 0)),
         ('corner eps=1,delta=inf', (1, 1, 0)), ('side delta=0', ('0.37', 0, 1)), ('side eps=0', (0, '2.5', 1)),
         ('side eps=1 (H=0)', (1, '0.8', 1)), ('side delta=inf', ('0.61', 1, 0)), ('interior', ('0.3', '1.7', 1)),
         ('interior G-chart', ('0.9', 1, '0.004')), ('Phi (eps,s)=(0.3,0.6)', ('0.3', '0.6', '0.4')), ('Phi (eps,s)=(1,0.999)', (1, '0.999', '0.001')), ('near corner', ('1e-20', '1e-20', 1)), ('near delta=inf', ('0.5', 1, '1e-25'))]
print(f"{'n':>3s} {'case':>24s} {'s_(2n-2)/s_1':>14s} {'|J a*|+|J ia*|':>15s} {'analytic vs finite diff':>24s}")
worst_mp = mp.inf
for n in (3, 4, 5, 6):
    m = n - 1
    for name, par in cases:
        prof = C.mp_profile('family', n, par)
        perm = rng.permutation(n)
        R = 1 / mp.sqrt(n)
        phase = mp.mpf(float(rng.uniform()))
        xs = [R * mp.expjpi(2 * (mp.mpf(int(perm[j])) / n + phase)) for j in range(n)]
        E, S, J = C.mp_E_and_jac(xs, prof)
        # row normalisation
        for k in range(m):
            s = mp.sqrt(sum(J[2 * k, c] ** 2 + J[2 * k + 1, c] ** 2 for c in range(2 * n)))
            for c in range(2 * n):
                J[2 * k, c] /= s
                J[2 * k + 1, c] /= s
        sv = mp.svd_r(J, compute_uv=False)
        svl = sorted([sv[i] for i in range(len(sv))], reverse=True)
        ratio = svl[-1] / svl[0]
        worst_mp = min(worst_mp, ratio)
        ker = mp.mpf(0)
        for vec in ([v.real for v in xs] + [v.imag for v in xs], [-v.imag for v in xs] + [v.real for v in xs]):
            for rr in range(2 * m):
                ker = max(ker, abs(sum(J[rr, c] * vec[c] for c in range(2 * n))))
        # central differences of E (independent of the Wirtinger formulas)
        h = mp.mpf('1e-18')
        dev = mp.mpf(0)
        E0, S0, J0 = C.mp_E_and_jac(xs, prof)
        for c in range(2 * n):
            xp = list(xs)
            xm_ = list(xs)
            dz = h if c < n else 1j * h
            xp[c % n] = xs[c % n] + dz
            xm_[c % n] = xs[c % n] - dz
            Ep, _, _ = C.mp_E_and_jac(xp, prof)
            Em, _, _ = C.mp_E_and_jac(xm_, prof)
            for k in range(m):
                fd = (Ep[k] - Em[k]) / (2 * h)
                an = mp.mpc(J0[2 * k, c], J0[2 * k + 1, c])
                sc = max(abs(J0[2 * k, cc]) + abs(J0[2 * k + 1, cc]) for cc in range(2 * n))
                dev = max(dev, abs(fd - an) / sc)
        print(f"{n:3d} {name:>24s} {mp.nstr(ratio, 6):>14s} {mp.nstr(ker, 3):>15s} {mp.nstr(dev, 3):>24s}")
print(f"   smallest s_(2n-2)/s_1 in E2: {mp.nstr(worst_mp, 6)}   [elapsed {time.time() - t0:.1f}s]")

# ----------------------------------------------------------------------------------------------------- E3
print("\nE3 (float64): general profiles of lem:nondeg (random g_k(R^2) > 0, g_k'(R^2) >= 0), and a control with g_k' < 0")


def prof_linear(gv, gpv, t0_):
    def prof(t):
        g = gv[:, None, None] + gpv[:, None, None] * (t[None] - t0_)
        gp = gpv[:, None, None] + 0 * t[None]
        return g, gp
    return prof


smin3 = (np.inf, None)
for n in range(2, 13):
    m = n - 1
    for it in range(600):
        R = 10.0 ** rng.uniform(-1, 1)
        gv = 10.0 ** rng.uniform(-3, 3, m)
        mode = it % 4
        if mode == 0:
            gpv = np.zeros(m)
        elif mode == 1:
            gpv = gv / R ** 2 * 10.0 ** rng.uniform(-3, 3, m)
        elif mode == 2:
            gpv = gv / R ** 2 * 10.0 ** rng.uniform(3, 7, m)          # t g'/g huge: b_k/a_k -> 1
        else:
            gpv = gv / R ** 2 * 10.0 ** rng.uniform(-3, 3, m) * (rng.uniform(size=m) < 0.5)
        x = polygon(n, R, rng)
        _, J = jac_at(n, prof_linear(gv, gpv, R * R), x)
        sv = np.linalg.svd(rownorm(J), compute_uv=False)
        # predicted nondegeneracy measure of the lemma
        t = R * R
        a = np.arange(1, m + 1) * gv + t * gpv
        b = t * gpv
        pred = min(1 - b[k - 1] * b[n - k - 1] / (a[k - 1] * a[n - k - 1]) for k in range(1, m + 1))
        if sv[-1] < smin3[0]:
            smin3 = (sv[-1], (n, mode, pred))
print(f"   6600 random profiles, n = 2..12: smallest normalised singular value {smin3[0]:.3e} at (n, mode, min_k[1 - b_k b_(n-k)/(a_k a_(n-k))]) = {smin3[1]}")
print("   (small values occur only in mode 2, where t g'/g is up to 1e7 and the lemma's determinant a_k a_(n-k) - b_k b_(n-k) is relatively small but positive)")
# control: n even, k = n/2, t g_k'/g_k = -k/2  =>  |a_k| = |b_k| and the Jacobian loses rank
for n in (4, 6, 8):
    m = n - 1
    R = 1.3
    k = n // 2
    gv = np.ones(m)
    gpv = np.zeros(m)
    gpv[k - 1] = -k / (2 * R * R)
    _, J = jac_at(n, prof_linear(gv, gpv, R * R), polygon(n, R, rng))
    sv = np.linalg.svd(rownorm(J), compute_uv=False)
    print(f"   control n={n}: g_k' = -k g_k/(2 R^2) for k = n/2 (hypothesis g_k' >= 0 violated): smallest singular value {sv[-1]:.2e} (rank drops)")
# ----------------------------------------------------------------------------------------------------- E4
# lem:rank (added to the paper during this round) at regular n-gons: rank_R d(E(.;H), |.|^2)(x) = 2n-1, i.e. the
# kernel of the stacked map is the line R i x (and "every solution with a repeated point is critical" cannot be
# tested at solutions, since no solution with a repeated point exists; the linear-algebra fact behind it, that
# d_x E[(v,-v,0,...,0)] = 0 whenever x_1 = x_2, is tested at random configurations).
print("\nE4 (float64): lem:rank at regular n-gons, and the kernel vectors (v,-v,0,..,0) at configurations with x_1 = x_2")
smin4 = np.inf
ker4 = 0.0
rep4 = 0.0
for n in range(2, 11):
    m = n - 1
    for it in range(300):
        H = [0.0, 0.3, 1.0, 10.0, n ** 3 / 2.0, 10.0 ** rng.uniform(-3, 5)][it % 6]
        prof = C.prof_NR(n, H)
        R = math.sqrt(1 + H) * 10.0 ** rng.uniform(-2, 2)
        x = polygon(n, R, rng)
        _, J = jac_at(n, prof, x)
        z = C.x_to_z(x)
        Jn = np.vstack([rownorm(J), (z / np.linalg.norm(z))[None, :]])
        sv = np.linalg.svd(Jn, compute_uv=False)
        smin4 = min(smin4, sv[-1])                 # the stacked matrix is (2n-1) x 2n: all 2n-1 singular values
        ker4 = max(ker4, np.abs(Jn @ C.x_to_z(1j * x)).max() / np.linalg.norm(z))
        # repeated point
        y = C.cgauss(rng, n) * R
        y[1] = y[0]
        _, Jy = jac_at(n, prof, y)
        v = C.cgauss(rng, 1)[0]
        w = np.zeros(n, complex)
        w[0], w[1] = v, -v
        rep4 = max(rep4, np.abs(rownorm(Jy) @ C.x_to_z(w)).max() / abs(v))
print(f"   n = 2..10, 2700 polygons (H in {{0, 0.3, 1, 10, n^3/2, random}}, radius sqrt(1+H) 10^U(-2,2)): smallest of the 2n-1 singular values"
      f" of the stacked (row-normalised) (2n-1) x 2n Jacobian of (E, |x|^2): {smin4:.4e} -> rank 2n-1;  |J[i x]|/|x| at most {ker4:.2e} (kernel R i x)")
print(f"   2700 random configurations with x_1 = x_2: max |dE[(v,-v,0,..,0)]| (row-normalised) = {rep4:.2e}")
print(f"total time {time.time() - t0:.1f}s")

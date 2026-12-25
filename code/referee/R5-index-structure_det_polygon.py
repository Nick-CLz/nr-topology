"""R5-index-structure_det_polygon.py  --  referee check for Section 9 (label sec:degree), Theorem thm:index (ii).

What is tested (mpmath, 50 significant digits; NOT interval arithmetic, but all quantities are far from 0):

 (0) The implementation of F_k(a;kappa,delta) (eq:Ffamily) and G_k(a;eps,eta) agrees with the DEFINITION of the
     problem: for random x and H the Fourier coefficients of phi -> sum_j (H+|e^{i phi}-x_j|^2)^m are (-1)^k E_k,
     E_k = F_k(x;1,H+1) = ||x||^{2m-k} F_k(a; eps*delta, delta)   (eq:normalise);  G_k = eta^{m-k} F_k(a;eps/eta,1/eta);
     equivariance F_k(e^{it}a) = e^{ikt}F_k(a), conjugation and permutation symmetry.
 (1) For n = 2..8, every labelling class of the regular n-gon on the unit sphere (all (n-1)! for n <= 5, a sample
     for n >= 6) and a grid of (eps, delta) in Q = [0,1] x [0,infinity] (delta = 0, 1e-30 .. 1e30, and infinity):
       - the real differential of a -> F(a;eps*delta,delta) (resp. G(a;eps,eta)) at the polygon a*, computed
         (A) from the Wirtinger derivatives and (B) by 50-digit central differences of the function itself;
       - its kernel is C a*  (real rank 2n-2);
       - the determinant of its restriction to the complex orthogonal complement (C a*)^perp, in a unitary basis
         u_1, i u_1, ..., u_m, i u_m of the source and the basis 1, i of each factor of C^m (complex orientations);
       - comparison with the closed form
             det = prod_{k=1}^m (n R^k)^2 * prod_{1<=k<n/2} (a_k a_{n-k} - b_k b_{n-k})^2 * [a_{n/2}^2 - b_{n/2}^2]_{n even},
         a_k = k g_k(t) + t g_k'(t), b_k = t g_k'(t), t = R^2 = 1/n   (notation of Lemma lem:nondeg);
       - sign(det sigma_mu) = sign(det sigma~_mu) and det sigma_mu / det sigma~_mu = delta^{m(m-1)}.
 (2) The same determinant computed in an honest holomorphic chart of CP^{n-1} (z_i = a_i/a_n) and the holomorphic
     frame a -> a_n^k of L_k = O(k): local representative phi_k(z) = ||(z,1)||^k sigma_k((z,1)/||(z,1)||).
     This does not use the identification T_[a] CP^{n-1} = (C a)^perp and so tests the orientation convention.

Run:  python3 R5-index-structure_det_polygon.py        (about 1-2 minutes)
"""
import itertools
import os
import random
import sys
import time

import mpmath as mp

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..'))  # code/ (nrcore lives there)

mp.mp.dps = 50
mpf, mpc = mp.mpf, mp.mpc
rnd = random.Random(20261225)
T0 = time.time()


def gam(m, k, b):
    return mp.factorial(m) / (mp.factorial(b) * mp.factorial(b + k) * mp.factorial(m - 2 * b - k))


# ---------------------------------------------------------------------------------------------------------------
# radial profiles g_k(t) and their derivatives, for the two normalisations
#   'F':  g_k(t) = sum_b gam kappa^b t^b (delta + t)^(m-2b-k),      kappa = eps*delta      (section sigma_mu)
#   'G':  g_k(t) = sum_b gam (eps*eta)^b t^b (1 + eta t)^(m-2b-k)                          (section sigma~_mu)
# ---------------------------------------------------------------------------------------------------------------
def profile(kind, m, k, p1, p2, t):
    """returns (g_k(t), g_k'(t)).  kind 'F': (p1,p2) = (kappa, delta);  kind 'G': (p1,p2) = (eps, eta)."""
    g = mpf(0)
    dg = mpf(0)
    for b in range((m - k) // 2 + 1):
        e = m - 2 * b - k
        c = gam(m, k, b)
        if kind == 'F':
            kappa, delta = p1, p2
            base = delta + t
            cb = c * kappa ** b
            dbase = mpf(1)
        else:
            eps, eta = p1, p2
            base = 1 + eta * t
            cb = c * (eps * eta) ** b
            dbase = eta
        tb = t ** b
        g += cb * tb * base ** e
        d = mpf(0)
        if b > 0:
            d += b * t ** (b - 1) * base ** e
        if e > 0:
            d += tb * e * base ** (e - 1) * dbase
        dg += cb * d
    return g, dg


def section(kind, a, p1, p2):
    """the map a -> (F_k(a; p1, p2))_{k=1..m}  (kind 'F') or (G_k(a; p1, p2))_k (kind 'G')."""
    n = len(a)
    m = n - 1
    out = []
    for k in range(1, m + 1):
        s = mpc(0)
        for aj in a:
            t = abs(aj) ** 2
            g, _ = profile(kind, m, k, p1, p2, t)
            s += aj ** k * g
        out.append(s)
    return out


def wirtinger(kind, a, p1, p2):
    """A[k][j] = dF_k/da_j, B[k][j] = dF_k/d conj(a_j)   (k = 1..m)."""
    n = len(a)
    m = n - 1
    A = mp.matrix(m, n)
    B = mp.matrix(m, n)
    for k in range(1, m + 1):
        for j, aj in enumerate(a):
            t = abs(aj) ** 2
            g, dg = profile(kind, m, k, p1, p2, t)
            A[k - 1, j] = k * aj ** (k - 1) * g + aj ** k * mp.conj(aj) * dg
            B[k - 1, j] = aj ** (k + 1) * dg
    return A, B


def real_jac_from_wirtinger(A, B, vecs):
    """real matrix of v -> A v + B conj(v) on the real span of vecs (list of complex vectors), target basis (Re,Im) per k."""
    m = A.rows
    M = mp.matrix(2 * m, len(vecs))
    for c, v in enumerate(vecs):
        vv = mp.matrix(v)
        w = A * vv + B * vv.apply(mp.conj)
        for k in range(m):
            M[2 * k, c] = mp.re(w[k])
            M[2 * k + 1, c] = mp.im(w[k])
    return M


def real_jac_fd(fun, a, vecs, h=mpf(10) ** (-17)):
    """central differences of fun at a along the complex vectors vecs (error O(h^2) ~ 1e-34 relative)."""
    m = len(fun(a))
    M = mp.matrix(2 * m, len(vecs))
    for c, v in enumerate(vecs):
        ap = [a[j] + h * v[j] for j in range(len(a))]
        am = [a[j] - h * v[j] for j in range(len(a))]
        fp, fm = fun(ap), fun(am)
        for k in range(m):
            d = (fp[k] - fm[k]) / (2 * h)
            M[2 * k, c] = mp.re(d)
            M[2 * k + 1, c] = mp.im(d)
    return M


def unitary_complement(a):
    """unitary basis u_1..u_m of (C a)^perp by Gram-Schmidt on the standard basis (a has unit norm)."""
    n = len(a)
    basis = [list(a)]
    out = []
    for i in range(n):
        v = [mpc(1) if j == i else mpc(0) for j in range(n)]
        for u in basis:
            ip = sum(v[j] * mp.conj(u[j]) for j in range(n))
            v = [v[j] - ip * u[j] for j in range(n)]
        nv = mp.sqrt(sum(abs(x) ** 2 for x in v))
        if nv > mpf(10) ** (-20):
            v = [x / nv for x in v]
            basis.append(v)
            out.append(v)
        if len(out) == n - 1:
            break
    return out


def oriented(vecs):
    """u_1, i u_1, u_2, i u_2, ... : positively oriented real basis for the complex orientation."""
    res = []
    for u in vecs:
        res.append(u)
        res.append([1j * x for x in u])
    return res


def closed_form(kind, n, p1, p2):
    m = n - 1
    t = mpf(1) / n
    R = mp.sqrt(t)
    ab = {}
    for k in range(1, n):
        g, dg = profile(kind, m, k, p1, p2, t)
        ab[k] = (k * g + t * dg, t * dg)
    det = mpf(1)
    for k in range(1, n):
        det *= (n * R ** k) ** 2
    marg = []
    for k in range(1, n):
        if 2 * k < n:
            q = ab[k][0] * ab[n - k][0] - ab[k][1] * ab[n - k][1]
            det *= q ** 2
            marg.append(q)
        elif 2 * k == n:
            q = ab[k][0] ** 2 - ab[k][1] ** 2
            det *= q
            marg.append(q)
    return det, marg


def polygon(n, perm, phase=mpf(0)):
    R = 1 / mp.sqrt(n)
    return [R * mp.expjpi(2 * mpf(perm[j]) / n + phase / mp.pi) for j in range(n)]


def safe_det(M):
    """determinant with row equilibration.  mp.det declares a matrix singular when a pivot is below
    eps*||M||_1; the rows of our Jacobians scale like delta^(m-k), so we normalise each row first
    (an exact rescaling up to rounding) and multiply the scales back."""
    n = M.rows
    Mc = M.copy()
    scale = mpf(1)
    for i in range(n):
        s = max(abs(Mc[i, j]) for j in range(Mc.cols))
        if s == 0:
            return mpf(0)
        for j in range(Mc.cols):
            Mc[i, j] = Mc[i, j] / s
        scale *= s
    return scale * mp.det(Mc)


def relerr(x, y):
    return abs(x - y) / max(abs(x), abs(y), mpf(10) ** (-300))


# ---------------------------------------------------------------------------------------------------------------
print("== (0) implementation of F, G against the definition of the problem (mpmath 50 digits) ==")
worst_def = mpf(0)
worst_norm = mpf(0)
worst_G = mpf(0)
worst_eq = mpf(0)
for trial in range(40):
    n = rnd.choice([2, 3, 4, 5, 6, 7, 9])
    m = n - 1
    H = mpf(rnd.choice([0, 0.3, 2.5, 40])) if trial % 3 else mpf(0)
    x = [mpc(rnd.gauss(0, 1), rnd.gauss(0, 1)) * mpf(10) ** rnd.uniform(-1, 1) for _ in range(n)]
    if trial % 7 == 0:
        x[0] = mpc(0)                                   # a point at the origin
    if trial % 11 == 0:
        x[1] = x[2 % n]                                 # a repeated point
    E = section('F', x, mpf(1), H + 1)
    # Fourier coefficients of phi -> f_x(e^{i phi}) by the trapezoidal rule with N > 2m nodes (exact for degree <= m)
    N = 2 * m + 3
    vals = []
    for p in range(N):
        z = mp.expjpi(2 * mpf(p) / N)
        vals.append(sum((H + abs(z - xj) ** 2) ** m for xj in x))
    scale = max(abs(v) for v in vals)
    for k in range(1, m + 1):
        ck = sum(vals[p] * mp.expjpi(2 * mpf(p) * k / N) for p in range(N)) / N     # coefficient of e^{-ik phi}
        worst_def = max(worst_def, abs(ck - (-1) ** k * E[k - 1]) / scale)
    nx = mp.sqrt(sum(abs(xj) ** 2 for xj in x))
    a = [xj / nx for xj in x]
    eps = 1 / (1 + H)
    delta = (1 + H) / nx ** 2
    Fa = section('F', a, eps * delta, delta)
    Ga = section('G', a, eps, 1 / delta)
    th = mpf(rnd.uniform(0, 6.28))
    Frot = section('F', [mp.expj(th) * aj for aj in a], eps * delta, delta)
    Fconj = section('F', [mp.conj(aj) for aj in a], eps * delta, delta)
    perm = list(range(n))
    rnd.shuffle(perm)
    Fperm = section('F', [a[perm[j]] for j in range(n)], eps * delta, delta)
    for k in range(1, m + 1):
        sc = max(abs(E[k - 1]), mpf(10) ** (-30))
        worst_norm = max(worst_norm, abs(E[k - 1] - nx ** (2 * m - k) * Fa[k - 1]) / sc)
        scF = max(abs(Fa[k - 1]), mpf(10) ** (-30))
        worst_G = max(worst_G, abs(Fa[k - 1] - delta ** (m - k) * Ga[k - 1]) / scF)
        worst_eq = max(worst_eq, abs(Frot[k - 1] - mp.expj(k * th) * Fa[k - 1]) / scF,
                       abs(Fconj[k - 1] - mp.conj(Fa[k - 1])) / scF, abs(Fperm[k - 1] - Fa[k - 1]) / scF)
print("   max |c_{-k}(f_x) - (-1)^k E_k| / max f_x                 :", mp.nstr(worst_def, 3))
print("   max rel |E_k(x;H) - ||x||^{2m-k} F_k(a;eps*delta,delta)|  :", mp.nstr(worst_norm, 3))
print("   max rel |F_k(a;eps*delta,delta) - delta^{m-k} G_k(a;eps,1/delta)| :", mp.nstr(worst_G, 3))
print("   max rel defect of rotation / conjugation / permutation equivariance :", mp.nstr(worst_eq, 3))

# ---------------------------------------------------------------------------------------------------------------
print("== (1) determinant of the intrinsic derivative at polygon classes (complex orientations) ==")
EPS = [mpf(0), mpf(10) ** (-9), mpf('0.001'), mpf('0.1'), mpf('0.5'), mpf(1)]
DELTA = [mpf(0)] + [mpf(10) ** e for e in (-30, -12, -6, -3, -1, 0, 1, 3, 6, 12, 30)]
ETA = [mpf(0)] + [mpf(10) ** e for e in (-30, -12, -6, -3, -1, 0, 1, 3, 6, 12)]          # eta = 1/delta, eta = 0 is delta = infinity

summary = []
allpos = True
for n in range(2, 9):
    m = n - 1
    if n <= 5:
        perms = [(0,) + p for p in itertools.permutations(range(1, n))]          # (n-1)! classes
    else:
        perms = [tuple(range(n))]
        for _ in range(3):
            p = list(range(1, n))
            rnd.shuffle(p)
            perms.append((0,) + tuple(p))
    worst_cf = mpf(0)       # numerical det vs closed form
    worst_fd = mpf(0)       # Wirtinger vs finite differences
    worst_ratio = mpf(0)    # det sigma / det sigma~ vs delta^{m(m-1)}
    worst_ker = mpf(0)      # |dF[a*]|, |dF[i a*]| relative
    min_sv_rel = mp.inf
    min_logdet, max_logdet = mp.inf, -mp.inf
    min_marg = mp.inf
    cnt = 0
    for ip, perm in enumerate(perms):
        phase = mpf(rnd.uniform(0, 6.28)) if ip % 2 else mpf(0)
        a = polygon(n, perm, phase)
        U = unitary_complement(a)
        vecs = oriented(U)
        full = oriented([list(a)] + U)                 # a*, i a*, then the complement: basis of C^n = R^{2n}
        jobs = [('F', e * d, d, e, d) for e in EPS for d in DELTA] + [('G', e, h, e, h) for e in EPS for h in ETA]
        # finite differences are slower: use them on a subsample
        for ij, (kind, p1, p2, e, par) in enumerate(jobs):
            A, B = wirtinger(kind, a, p1, p2)
            M = real_jac_from_wirtinger(A, B, vecs)
            det = safe_det(M)
            cf, marg = closed_form(kind, n, p1, p2)
            cnt += 1
            if not det > 0:
                allpos = False
                print("   !!! non-positive determinant:", n, perm, kind, e, par, mp.nstr(det, 10))
            worst_cf = max(worst_cf, relerr(det, cf))
            min_marg = min(min_marg, min(marg) if marg else mp.inf)
            ld = mp.log10(det)
            min_logdet, max_logdet = min(min_logdet, ld), max(max_logdet, ld)
            # kernel: dF[a*] = dF[i a*] = 0 and real rank 2n-2
            Mfull = real_jac_from_wirtinger(A, B, full)
            colscale = max(abs(Mfull[i, j]) for i in range(2 * m) for j in range(2, 2 * n))
            worst_ker = max(worst_ker, max(abs(Mfull[i, j]) for i in range(2 * m) for j in range(2)) / colscale)
            if ip == 0 or (ij % 17 == 0):
                Mfd = real_jac_fd(lambda aa: section(kind, aa, p1, p2), a, vecs)
                worst_fd = max(worst_fd, max(abs(Mfd[i, j] - M[i, j]) for i in range(2 * m) for j in range(2 * m))
                               / max(abs(M[i, j]) for i in range(2 * m) for j in range(2 * m)))
            # ratio sigma / sigma~ on the overlap 0 < delta < infinity
            if kind == 'F' and par > 0:
                A2, B2 = wirtinger('G', a, e, 1 / par)
                det2 = safe_det(real_jac_from_wirtinger(A2, B2, vecs))
                if not det2 > 0:
                    allpos = False
                worst_ratio = max(worst_ratio, relerr(det / det2, par ** (m * (m - 1))))
    summary.append((n, len(perms), cnt, worst_cf, worst_fd, worst_ratio, worst_ker, min_logdet, max_logdet, min_marg))
    print(f"   n={n}: classes tested {len(perms)} (of {int(mp.factorial(n-1))}), parameter points x classes = {cnt};"
          f" all det > 0: {allpos};\n"
          f"        log10(det) in [{mp.nstr(min_logdet, 6)}, {mp.nstr(max_logdet, 6)}];"
          f" max rel |det - closed form| = {mp.nstr(worst_cf, 3)};"
          f" max rel |Jac(Wirtinger) - Jac(finite diff)| = {mp.nstr(worst_fd, 3)};\n"
          f"        max rel |det(sigma)/det(sigma~) - delta^(m(m-1))| = {mp.nstr(worst_ratio, 3)};"
          f" max rel |dF[a*]|,|dF[ia*]| = {mp.nstr(worst_ker, 3)};"
          f" min over grid of the margins (a_k a_(n-k) - b_k b_(n-k)) = {mp.nstr(min_marg, 5)}   [t={time.time()-T0:.0f}s]")
print("   ALL DETERMINANTS POSITIVE:", allpos)

# ---------------------------------------------------------------------------------------------------------------
print("== (1b) normalised nondegeneracy on the closed rectangle: min singular value of the intrinsic derivative ==")
print("        (sigma_mu for delta <= 1, sigma~_mu for delta >= 1; float conversion of 50-digit matrices)")
for n in (3, 4, 5, 6):
    m = n - 1
    a = polygon(n, tuple(range(n)))
    vecs = oriented(unitary_complement(a))
    smin = mp.inf
    where = None
    grid = [mpf(0)] + [mpf(10) ** (mpf(e) / 2) for e in range(-24, 1)]
    for e in [mpf(i) / 10 for i in range(11)]:
        for d in grid:
            for kind, p1, p2 in (('F', e * d, d), ('G', e, d)):          # d plays the role of delta (F) or eta = 1/delta (G)
                A, B = wirtinger(kind, a, p1, p2)
                M = real_jac_from_wirtinger(A, B, vecs)
                sv = mp.svd_r(M, compute_uv=False)
                s = min(sv)
                if s < smin:
                    smin, where = s, (kind, mp.nstr(e, 3), mp.nstr(d, 3))
    print(f"   n={n}: min singular value over 11 x 26 x 2 grid points = {mp.nstr(smin, 6)} at (chart, eps, delta or 1/delta) = {where}")

# ---------------------------------------------------------------------------------------------------------------
print("== (2) the same determinant in a holomorphic chart of CP^{n-1} and holomorphic frame of O(k) ==")


def chart_rep(kind, z, p1, p2):
    """phi_k(z) = ||(z,1)||^k sigma_k((z,1)/||(z,1)||), k = 1..m  (z in C^m)."""
    v = list(z) + [mpc(1)]
    N = mp.sqrt(sum(abs(x) ** 2 for x in v))
    s = section(kind, [x / N for x in v], p1, p2)
    return [N ** (k + 1) * s[k] for k in range(len(s))]


ok_chart = True
worst_chart = mpf(0)
for n in (2, 3, 4, 5):
    m = n - 1
    perms = [(0,) + p for p in itertools.permutations(range(1, n))][:6]
    for perm in perms:
        a = polygon(n, perm, mpf(rnd.uniform(0, 6.28)))
        z = [a[j] / a[n - 1] for j in range(m)]
        N = mp.sqrt(sum(abs(x) ** 2 for x in z) + 1)
        ebasis = []
        for j in range(m):
            e = [mpc(0)] * m
            e[j] = mpc(1)
            ebasis.append(e)
        zvecs = oriented(ebasis)
        U = unitary_complement(a)
        vecs = oriented(U)
        for kind, p1, p2 in [('F', mpf(0), mpf(0)), ('F', mpf('0.3') * mpf('1e-6'), mpf('1e-6')), ('F', mpf('0.7'), mpf(1)),
                             ('F', mpf(2), mpf(2)), ('F', mpf('1e5'), mpf('1e6')), ('G', mpf('0.4'), mpf('1e-8')),
                             ('G', mpf(1), mpf(0)), ('G', mpf('0.9'), mpf(3))]:
            Mz = real_jac_fd(lambda zz: chart_rep(kind, zz, p1, p2), z, zvecs)
            detz = safe_det(Mz)
            A, B = wirtinger(kind, a, p1, p2)
            det = safe_det(real_jac_from_wirtinger(A, B, vecs))
            # predicted relation: d phi_k[zeta] = N^k dF_k(a*)[(zeta,0)/N]  (C a* is in the kernel), so
            # det_z = prod_k N^(2(k-1)) * |det_C(T)|^2 * det,  T = matrix of zeta -> P(zeta,0) in the unitary basis U
            Tm = mp.matrix(m, m)
            for j in range(m):
                v = [mpc(1) if i == j else mpc(0) for i in range(m)] + [mpc(0)]
                for r in range(m):
                    Tm[r, j] = sum(v[i] * mp.conj(U[r][i]) for i in range(n))
            pred = det * abs(mp.det(Tm)) ** 2
            for k in range(1, m + 1):
                pred *= N ** (2 * (k - 1))
            if not detz > 0:
                ok_chart = False
                print("   !!! chart determinant not positive", n, perm, kind, mp.nstr(detz, 8))
            worst_chart = max(worst_chart, relerr(detz, pred))
print("   chart determinants all positive:", ok_chart, "; max rel |det_chart - predicted positive multiple of det| =",
      mp.nstr(worst_chart, 3))
print(f"total time {time.time()-T0:.0f}s")

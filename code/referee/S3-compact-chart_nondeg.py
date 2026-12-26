#!/usr/bin/env python3
"""
S3-compact-chart_nondeg.py -- referee S3-compact-chart: Lemma lem:nondeg applied to the chart Phi(.;eps,s)
at EVERY point of the closed square Q = [0,1]^2 (sides and corners included), and Lemma lem:local.

 (D1) EXACT (rank over the cyclotomic field Q(zeta_n), sympy DomainMatrix): the complexified Jacobian
        [ dPhi/da   dPhi/dA ]
        [ conj(dPhi/dA)  conj(dPhi/da) ]          (2m x 2n; its complex rank is the real rank of d_x Phi)
      at the polygon a*_j = R zeta^j has rank exactly 2m = 2n-2, and (a*,0), (0,conj a*) lie in its kernel,
      for n = 2..7, for all (eps,s) in a 7 x 7 rational grid of Q that contains the four sides and corners,
      and for R^2 in {1/n (the unit sphere), 1/100, 1, 7}.  The derivatives are obtained by symbolic
      differentiation of eq:Phifamily, NOT from the formula in the proof of lem:nondeg.
 (D2) 50-digit mpmath: the displayed formula of the proof,
        dE_k(x*)[xdot] = n R^k ( a_k xihat_{-k} + b_k conj(xihat_k) ),
      against a central finite difference of Phi (h = 1e-20, 60 digits), random xi, random (eps,s) in Q and on
      its boundary, random R; polygon in the proof's normal form x*_j = R w^j.
 (D3) float: SVD of the real Jacobian of Phi(.;eps,s) at a polygon on the unit sphere with random rotation and
      random labelling, on a 41 x 41 grid of Q (boundary included), n = 2..9: exactly two zero singular values,
      kernel = span(a*, i a*); the smallest transversal singular value over Q (rows normalised by C(m,k)), and
      the scale-free ratio sigma_min/sigma_max of the Jacobian with rows normalised to length 1.
 (D4) float: lem:nondeg for non-polynomial profiles (g > 0, g' >= 0), and two examples showing that the
      hypotheses matter: n = 2, g_1(t) = t^(-1/2) (g' < 0) has a 3-dimensional kernel; Phi with s OUTSIDE [0,1]
      can be degenerate at a polygon (so the kernel hypothesis of lem:local is used only at parameters in Q,
      while its neighbourhood W lives in C^n x R^2 -- which is what the proof of thm:compact does).
 (D5) float: lem:local in action -- Newton / least squares from random starts near (a*, mu*), mu* on the sides
      and at the corners of Q, with the parameter also moved slightly OUTSIDE Q: every zero found near a* lies
      on the complex line C a*.
"""
import os
import sys
import time
import math
from fractions import Fraction
import numpy as np
import mpmath as mp
import sympy as sp
from sympy import QQ
from sympy.polys.matrices import DomainMatrix
from scipy.optimize import least_squares

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, '..'))

FAILS = []


def gam(m, k, b):
    return math.factorial(m) // (math.factorial(b) * math.factorial(b + k) * math.factorial(m - 2 * b - k))


# ----------------------------------------------------------------------------------------------------------
# (D1) exact rank over Q(zeta_n)
# ----------------------------------------------------------------------------------------------------------
def d1_exact():
    a, A, e, s = sp.symbols('a A e s')
    xs = sp.Symbol('x')
    grid = [Fraction(0), Fraction(1, 7), Fraction(1, 3), Fraction(1, 2), Fraction(2, 3), Fraction(6, 7), Fraction(1)]
    total = 0
    t0 = time.time()
    for n in range(2, 8):
        m = n - 1
        if n == 2:
            K = QQ
            zeta = QQ(-1)
            conv = lambda q: QQ(q.numerator, q.denominator)
        else:
            K = QQ.alg_field_from_poly(sp.Poly(sp.cyclotomic_poly(n, xs), xs, domain=QQ))
            zeta = K([1, 0])
            conv = lambda q, K=K: K.from_sympy(sp.Rational(q.numerator, q.denominator))
        zp = [K.one]
        for _ in range(n - 1):
            zp.append(zp[-1] * zeta)                       # zeta^0 .. zeta^{n-1}
        assert zp[-1] * zeta == K.one and (n == 1 or zeta != K.one)
        # one-point derivative polynomials, symbolic in (eps, s)
        dP, dQ = {}, {}
        for k in range(1, m + 1):
            ph = a**k * sum(gam(m, k, b) * e**b * (s * (1 - s))**b * (a * A)**b * (s + (1 - s) * a * A)**(m - 2 * b - k)
                            for b in range((m - k) // 2 + 1))
            dP[k] = sp.Poly(sp.expand(sp.diff(ph, a)), a, A, e, s).terms()
            dQ[k] = sp.Poly(sp.expand(sp.diff(ph, A)), a, A, e, s).terms()
        bad = 0
        cnt = 0
        for tval in (Fraction(1, n), Fraction(1, 100), Fraction(1), Fraction(7)):
            for e0 in grid:
                for s0 in grid:
                    rows1, rows2 = [], []
                    for k in range(1, m + 1):
                        # entries after dividing row k by R^{k-1} (R^2 = tval):
                        #   monomial a^p A^q at (R z^j, R z^-j)  ->  R^{p+q} z^{j(p-q)}
                        r1 = [K.zero] * (2 * n)
                        r2 = [K.zero] * (2 * n)
                        for which, terms in ((0, dP[k]), (1, dQ[k])):
                            for (p, q, i, jj), c in terms:
                                cc = Fraction(int(c.p), int(c.q)) * e0**i * s0**jj
                                if cc == 0:
                                    continue
                                ex = p + q - (k - 1)
                                assert ex >= 0 and ex % 2 == 0
                                cc *= tval**(ex // 2)
                                cK = conv(cc)
                                for j in range(n):
                                    r1[which * n + j] = r1[which * n + j] + cK * zp[(j * (p - q)) % n]
                                    # conjugate row: zeta -> zeta^{-1}, and the roles of da, dA exchanged
                                    r2[(1 - which) * n + j] = r2[(1 - which) * n + j] + cK * zp[(-j * (p - q)) % n]
                        rows1.append(r1)
                        rows2.append(r2)
                    M = DomainMatrix(rows1 + rows2, (2 * m, 2 * n), K)
                    rk = M.rank()
                    # kernel vectors (a*,0) and (0,conj a*)  (common factor R dropped)
                    v1 = DomainMatrix([[zp[j % n]] for j in range(n)] + [[K.zero]] * n, (2 * n, 1), K)
                    v2 = DomainMatrix([[K.zero]] * n + [[zp[(-j) % n]] for j in range(n)], (2 * n, 1), K)
                    z1 = all(el == K.zero for row in (M * v1).to_list() for el in row)
                    z2 = all(el == K.zero for row in (M * v2).to_list() for el in row)
                    cnt += 1
                    if rk != 2 * m or not (z1 and z2):
                        bad += 1
                        print(f'   !! n={n} R^2={tval} eps={e0} s={s0}: rank {rk} (expected {2 * m}), kernel ok {z1 and z2}')
        total += cnt
        print(f'(D1) exact, n={n}: {cnt} parameter points (7x7 grid of Q incl. sides+corners, 4 radii): '
              f'rank = 2n-2 = {2 * m} and C a* in the kernel at all of them: {bad == 0}   [{time.time() - t0:.1f}s]')
        if bad:
            FAILS.append(f'D1 n={n}')
    return total


# ----------------------------------------------------------------------------------------------------------
# helpers for the numerical parts
# ----------------------------------------------------------------------------------------------------------
def g_and_dg(m, k, t, e, s):
    """g_k(t) and g_k'(t) for the profile of Phi(.;eps,s); works for floats / numpy arrays / mpf"""
    g = 0 * t
    dg = 0 * t
    for b in range((m - k) // 2 + 1):
        c = gam(m, k, b) * e**b * (s * (1 - s))**b
        q = m - 2 * b - k
        base = s + (1 - s) * t
        g = g + c * t**b * base**q
        if b > 0:
            dg = dg + c * b * t**(b - 1) * base**q
        if q > 0:
            dg = dg + c * t**b * q * (1 - s) * base**(q - 1)
    return g, dg


def Phi_np(a, e, s):
    n = len(a)
    m = n - 1
    t = np.abs(a)**2
    return np.array([np.sum(a**k * g_and_dg(m, k, t, e, s)[0]) for k in range(1, m + 1)])


def jac_real_np(a, e, s, rownorm=True):
    """real (2m) x (2n) Jacobian of Phi(.;e,s) at a, coordinates (Re a_1..Re a_n, Im a_1..Im a_n); analytic
    (Wirtinger derivatives dPhi_k/da_j = a_j^{k-1}(k g + t g'), dPhi_k/dA_j = a_j^{k+1} g'; checked exactly
    in S3-compact-chart_symbolic.py [wirt])"""
    n = len(a)
    m = n - 1
    t = np.abs(a)**2
    J1 = np.zeros((m, n), complex)
    J2 = np.zeros((m, n), complex)
    for k in range(1, m + 1):
        g, dg = g_and_dg(m, k, t, e, s)
        sc = 1.0 / math.comb(m, k) if rownorm else 1.0
        J1[k - 1] = sc * a**(k - 1) * (k * g + t * dg)
        J2[k - 1] = sc * a**(k + 1) * dg
    # d Phi = J1 da + J2 conj(da),  da = u + i v
    Ju = J1 + J2
    Jv = 1j * (J1 - J2)
    return np.block([[Ju.real, Jv.real], [Ju.imag, Jv.imag]])


def polygon(n, rng, R=None, normal_form=False):
    R = 1 / math.sqrt(n) if R is None else R
    if normal_form:
        return R * np.exp(2j * np.pi * np.arange(n) / n)
    perm = rng.permutation(n)
    return R * np.exp(1j * (rng.uniform(0, 2 * np.pi) + 2 * np.pi * perm / n))


# ----------------------------------------------------------------------------------------------------------
# (D2) the displayed formula of the proof, 50 digits
# ----------------------------------------------------------------------------------------------------------
def d2_formula():
    mp.mp.dps = 60
    rng = np.random.default_rng(5)
    worst = mp.mpf(0)
    cnt = 0
    pts = [(0, 0), (1, 0), (0, 1), (1, 1), (0, 0.5), (1, 0.5), (0.5, 0), (0.5, 1)]
    for n in range(2, 9):
        m = n - 1
        params = pts + [(float(rng.uniform()), float(rng.uniform())) for _ in range(4)]
        for (e0, s0) in params:
            e, s = mp.mpf(e0), mp.mpf(s0)
            R = mp.mpf(10)**mp.mpf(float(rng.uniform(-1, 1)))
            w = [mp.expjpi(mp.mpf(2 * j) / n) for j in range(n)]
            xs = [R * wj for wj in w]
            xi = [mp.mpc(float(u), float(v)) for u, v in zip(rng.normal(size=n), rng.normal(size=n))]
            xdot = [xs[j] * xi[j] for j in range(n)]

            def Phi_mp(vec):
                out = []
                for k in range(1, m + 1):
                    tot = mp.mpc(0)
                    for c in vec:
                        tt = mp.re(c)**2 + mp.im(c)**2
                        tot += c**k * g_and_dg(m, k, tt, e, s)[0]
                    out.append(tot)
                return out
            h = mp.mpf('1e-20')
            fp = Phi_mp([xs[j] + h * xdot[j] for j in range(n)])
            fm = Phi_mp([xs[j] - h * xdot[j] for j in range(n)])
            t = R**2
            for k in range(1, m + 1):
                fd = (fp[k - 1] - fm[k - 1]) / (2 * h)
                g, dg = g_and_dg(m, k, t, e, s)
                ak, bk = k * g + t * dg, t * dg
                xh = lambda l: sum(xi[j] * w[(-j * l) % n] for j in range(n)) / n
                pred = n * R**k * (ak * xh(-k) + bk * mp.conj(xh(k)))
                scale = n * R**k * (ak + bk) * max(abs(c) for c in xi)
                worst = max(worst, abs(fd - pred) / scale)
                # hypotheses a_k > b_k >= 0
                if not (ak > bk >= 0):
                    FAILS.append('D2 a_k > b_k >= 0')
            cnt += 1
    print(f'(D2) mpmath 60 digits, {cnt} cases (corners, sides, interior of Q; random R, xi): '
          f'|finite difference - n R^k (a_k xihat_(-k) + b_k conj xihat_k)| / scale, max = {mp.nstr(worst, 3)}')
    if worst > mp.mpf('1e-30'):
        FAILS.append('D2')


# ----------------------------------------------------------------------------------------------------------
# (D3) float SVD on a fine grid of Q
# ----------------------------------------------------------------------------------------------------------
def d3_svd():
    rng = np.random.default_rng(11)
    grid = np.linspace(0.0, 1.0, 41)
    print('(D3) float SVD of the real Jacobian of Phi(.;eps,s) (rows divided by C(m,k)) at a polygon on S^(2n-1),')
    print('     random rotation and labelling, 41 x 41 grid of Q including the boundary:')
    for n in range(2, 10):
        m = n - 1
        max_small = 0.0
        min_trans = np.inf
        min_ratio = np.inf          # scale-free: sigma_min/sigma_max of the Jacobian with rows normalised to length 1
        arg = None
        arg_ratio = None
        max_kernel_defect = 0.0
        for e in grid:
            for s in grid:
                a = polygon(n, rng)
                J = jac_real_np(a, e, s)
                U, S, Vt = np.linalg.svd(J)
                sv = np.sort(S)[::-1]                      # 2m singular values (J is 2m x 2n), all should be > 0
                # the kernel of J (dimension 2n - rank) must be span(a, i a):
                v1 = np.concatenate([a.real, a.imag])
                v2 = np.concatenate([(1j * a).real, (1j * a).imag])
                max_small = max(max_small, np.linalg.norm(J @ v1) / np.linalg.norm(v1),
                                np.linalg.norm(J @ v2) / np.linalg.norm(v2))
                if sv[-1] < min_trans:
                    min_trans = sv[-1]
                    arg = (e, s)
                Jn = J / np.linalg.norm(J, axis=1, keepdims=True)
                Sn = np.linalg.svd(Jn, compute_uv=False)
                if Sn[-1] / Sn[0] < min_ratio:
                    min_ratio = Sn[-1] / Sn[0]
                    arg_ratio = (e, s)
                # null space from the SVD = last two right singular vectors; compare with span(v1, v2)
                Nsp = Vt[2 * m:].T
                Bv = np.linalg.qr(np.stack([v1, v2], axis=1))[0]
                defect = np.linalg.norm(Bv - Nsp @ (Nsp.T @ Bv))
                max_kernel_defect = max(max_kernel_defect, defect)
        ok = (max_small < 1e-10) and (min_trans > 1e-6) and (max_kernel_defect < 1e-8) and (min_ratio > 1e-3)
        print(f'     n={n}: |J a*|,|J i a*| <= {max_small:.1e};  min over Q of the smallest singular value on the '
              f'complement = {min_trans:.3e} at (eps,s)=({arg[0]:.3f},{arg[1]:.3f});  kernel defect {max_kernel_defect:.1e}'
              f'  {"ok" if ok else "FAIL"}')
        print(f'           scale-free (rows normalised to length 1): min over Q of sigma_min/sigma_max = '
              f'{min_ratio:.3f} at (eps,s)=({arg_ratio[0]:.3f},{arg_ratio[1]:.3f})')
        if not ok:
            FAILS.append(f'D3 n={n}')


# ----------------------------------------------------------------------------------------------------------
# (D4) general profiles; necessity of the hypotheses
# ----------------------------------------------------------------------------------------------------------
def jac_general(x, gs, dgs):
    n = len(x)
    m = n - 1
    t = np.abs(x)**2
    J1 = np.zeros((m, n), complex)
    J2 = np.zeros((m, n), complex)
    for k in range(1, m + 1):
        g, dg = gs[k - 1](t), dgs[k - 1](t)
        J1[k - 1] = x**(k - 1) * (k * g + t * dg)
        J2[k - 1] = x**(k + 1) * dg
    Ju = J1 + J2
    Jv = 1j * (J1 - J2)
    return np.block([[Ju.real, Jv.real], [Ju.imag, Jv.imag]])


def d4_general():
    rng = np.random.default_rng(3)
    worst_ratio = np.inf
    cnt = 0
    for n in range(2, 10):
        m = n - 1
        for _ in range(60):
            gs, dgs = [], []
            for k in range(1, m + 1):
                typ = rng.integers(0, 5)
                c, d, p = rng.uniform(0.1, 3), rng.uniform(0.0, 3), rng.uniform(0.2, 4)
                if typ == 0:
                    gs.append(lambda t, c=c, d=d, p=p: c + d * t**p); dgs.append(lambda t, d=d, p=p: d * p * t**(p - 1))
                elif typ == 1:
                    gs.append(lambda t, c=c: np.exp(c * t)); dgs.append(lambda t, c=c: c * np.exp(c * t))
                elif typ == 2:
                    gs.append(lambda t, c=c: c + np.log1p(t)); dgs.append(lambda t: 1 / (1 + t))
                elif typ == 3:
                    gs.append(lambda t, c=c: c + np.arctan(t)); dgs.append(lambda t: 1 / (1 + t * t))
                else:
                    gs.append(lambda t, c=c: c + 0 * t); dgs.append(lambda t: 0 * t)      # constant profile, g' = 0
            x = polygon(n, rng, R=10.0**rng.uniform(-0.7, 0.7))
            J = jac_general(x, gs, dgs)
            J = J / np.linalg.norm(J, axis=1, keepdims=True)
            S = np.linalg.svd(J, compute_uv=False)
            v1 = np.concatenate([x.real, x.imag]); v2 = np.concatenate([(1j * x).real, (1j * x).imag])
            k_ok = max(np.linalg.norm(J @ v1), np.linalg.norm(J @ v2)) / np.linalg.norm(v1) < 1e-9
            worst_ratio = min(worst_ratio, S[-1] / S[0])
            cnt += 1
            if not k_ok or S[-1] / S[0] < 1e-9:
                FAILS.append('D4 general profile')
    print(f'(D4) float, {cnt} random non-polynomial profile systems (g > 0, g\' >= 0; n = 2..9; random radius, '
          f'rotation, labelling): real rank 2n-2 always; smallest/largest singular value >= {worst_ratio:.2e}')
    # necessity 1: n = 2, g_1(t) = t^(-1/2)
    x = np.array([1.3, -1.3], complex)
    J = jac_general(x, [lambda t: t**-0.5], [lambda t: -0.5 * t**-1.5])
    S = np.linalg.svd(J, compute_uv=False)
    print(f'     hypothesis g\' >= 0 is needed: n = 2, g_1(t) = t^(-1/2): singular values of dE at the 2-gon = '
          f'{np.array2string(S, precision=3)}  (rank {int(np.sum(S > 1e-12))} < 2, kernel of dimension '
          f'{4 - int(np.sum(S > 1e-12))} > 2)')
    # necessity 2: Phi with s outside [0,1]: scan D_k(eps,s) = a_k a_{n-k} - b_k b_{n-k} at t = 1/n for sign changes
    found = None
    for n in (3, 4, 5, 6):
        m = n - 1
        t = 1.0 / n
        for e in (0.0, 0.5, 1.0):
            for s in np.linspace(-3, 4, 7001):
                if 0 <= s <= 1:
                    continue
                D = []
                for k in range(1, m + 1):
                    g, dg = g_and_dg(m, k, t, e, s)
                    g2, dg2 = g_and_dg(m, n - k, t, e, s)
                    D.append((k * g + t * dg) * ((n - k) * g2 + t * dg2) - t * dg * t * dg2)
                if min(D) < 0 and found is None:
                    found = (n, e, s, min(D))
    if found:
        n, e, s, Dm = found
        # locate a nearby zero of min_k D_k by bisection towards the square and confirm a rank drop there
        m = n - 1
        t = 1.0 / n

        def minD(sv):
            D = []
            for k in range(1, m + 1):
                g, dg = g_and_dg(m, k, t, e, sv)
                g2, dg2 = g_and_dg(m, n - k, t, e, sv)
                D.append((k * g + t * dg) * ((n - k) * g2 + t * dg2) - t * dg * t * dg2)
            return min(D)
        lo, hi = (s, 0.0) if s < 0 else (1.0, s)
        f_lo, f_hi = minD(lo), minD(hi)
        for _ in range(200):
            mid = 0.5 * (lo + hi)
            fm = minD(mid)
            if (fm < 0) == (f_lo < 0):
                lo, f_lo = mid, fm
            else:
                hi, f_hi = mid, fm
        s_star = 0.5 * (lo + hi)
        a = polygon(n, np.random.default_rng(1), normal_form=True)
        S = np.linalg.svd(jac_real_np(a, e, s_star), compute_uv=False)
        print(f'     outside Q the polygons can degenerate: n={n}, eps={e}, s*={s_star:.12f} (not in [0,1]): '
              f'min_k D_k = {minD(s_star):.1e}, smallest singular values of d_x Phi(a*) = '
              f'{np.array2string(np.sort(S)[:3], precision=3)}')
        print('     (harmless for thm:compact: the kernel hypothesis of lem:local is used only at parameters in Q)')
    else:
        print('     no degeneracy of the polygons found for s outside [0,1] in the scanned range')


# ----------------------------------------------------------------------------------------------------------
# (D5) lem:local in action
# ----------------------------------------------------------------------------------------------------------
def d5_local():
    rng = np.random.default_rng(17)
    mu_stars = [(0, 0), (1, 0), (0, 1), (1, 1), (0, 0.3), (0, 0.9), (0.4, 0), (0.4, 1), (1, 0.5), (0.5, 0.5)]
    worst = 0.0
    nfound = 0
    for n in (3, 4, 5, 6):
        m = n - 1
        for (e0, s0) in mu_stars:
            for trial in range(12):
                astar = polygon(n, rng)
                # parameter near mu*, possibly slightly outside Q
                e = e0 + rng.uniform(-0.02, 0.02)
                s = s0 + rng.uniform(-0.02, 0.02)
                start = astar + 0.03 * (rng.normal(size=n) + 1j * rng.normal(size=n)) / math.sqrt(n)

                def res(v):
                    a = v[:n] + 1j * v[n:]
                    ph = Phi_np(a, e, s) / np.array([math.comb(m, k) for k in range(1, m + 1)])
                    return np.concatenate([ph.real, ph.imag])
                sol = least_squares(res, np.concatenate([start.real, start.imag]), xtol=1e-15, ftol=1e-15,
                                    gtol=1e-15, max_nfev=400)
                a = sol.x[:n] + 1j * sol.x[n:]
                if np.linalg.norm(res(sol.x)) < 1e-12 and np.linalg.norm(a - astar) < 0.2:
                    lam = np.vdot(astar, a) / np.vdot(astar, astar)
                    dist = np.linalg.norm(a - lam * astar) / np.linalg.norm(a)
                    worst = max(worst, dist)
                    nfound += 1
    print(f'(D5) float: {nfound} zeros of Phi found by least squares from random starts near (a*, mu*), mu* on the '
          f'sides/corners/interior of Q and mu perturbed by up to 0.02 (also outside Q), n = 3..6:')
    print(f'     max relative distance of the zero from the complex line C a* = {worst:.2e}')
    if worst > 1e-7 or nfound < 100:
        FAILS.append('D5')


def main():
    t0 = time.time()
    tot = d1_exact()
    print(f'     total: {tot} exact rank computations')
    d2_formula()
    d3_svd()
    d4_general()
    d5_local()
    print(f'total time {time.time() - t0:.1f}s')
    if FAILS:
        print('FAILED:', FAILS)
        sys.exit(1)
    print('ALL NONDEGENERACY CHECKS PASSED')


if __name__ == '__main__':
    main()

#!/usr/bin/env python3
"""R1-prelim-pair_pair.py -- referee checks for Section 3 (sec:pair) of paper/main.tex.

  (P1) eq:Vcosh: the definition eq:V of V_phi equals cosh(Lam_m) + 2 sum c_k cosh(Lam_k - Lam_m) cos k theta   [MP]
  (P2) eq:directed and eq:pairidentity re-derived as identities WITH RESIDUALS for arbitrary configurations
       (points at the origin, repeated points, equal radii) and arbitrary positive radial data:
          sum_{j in N, j != i} K(r_j, r_i, th_j - th_i) = -(n - n') + res_i ,
          sum_{pairs in N} 2 phi_m(r_i) phi_m(r_j) V(r_i, r_j, th_i - th_j) = sum_{i in N} phi_m(r_i)^2 (-(n-n') + res_i),
          res_i = sum_k (2 c_k / phi_k(r_i)) Re(e^{-ik th_i} E_k)                                                [MP]
  (P3) genuine non-polygonal solutions of ad hoc radial systems (weights found by linear programming), with
       points at the origin and with repeated points: eq:directed and eq:pairidentity hold as printed, the
       right-hand side is -(n-n') sum phi_m^2, and some pair term is negative (as the Proposition requires)    [float]
  (P4) Remark rem:forced: general multipliers gamma_k and weights lambda_i:
          sum_{pairs} [lam_i K^g(r_j,r_i,.) + lam_j K^g(r_i,r_j,.)] = sum_i lam_i (n' - T_g(0) + res^g_i)        [MP]
  (P5) eq:VH: V_f from the definitions (f_k from eq:fk) equals cosh(m log r/s) + 2 sum c_k cosh(L_k) cos k theta
       with L_k = log(h_k(Y_H(r))/h_k(Y_H(s)))                                                                  [MP]
  (P6) paragraph after def:PC: V_0(r,s,th) - V_0(e^|log r|, e^|log s|, th) = cosh(m log r/s) - cosh(m(|log r|-|log s|)) >= 0,
       = 0 iff same sign; the case s = 1/r where the right-hand side is F_n(th) (zero at the Fejer zeros)       [MP]
  (P7) final step of prop:criterion: n angles with all pairwise differences in (2pi/n)Z \\ 2piZ form a full
       regular n-gon (brute force over residues, n <= 7)                                                        [EXACT]
  (P8) the NR system itself: regular n-gons give E_k = 0 and vanishing pair terms; symmetry V(r,s)=V(s,r)       [MP]
No absolute paths; nothing is read or written.  Runtime: under a minute.
"""
import itertools
import os
import random
import sys

import mpmath as mp
import numpy as np
from scipy.optimize import linprog

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, '..'))

FAILS = []


def report(name, ok, extra=''):
    print(('PASS  ' if ok else 'FAIL  ') + name + (('   ' + extra) if extra else ''))
    if not ok:
        FAILS.append(name)


mp.mp.dps = 50
rng = random.Random(424242)
TOL = mp.mpf(10) ** -38


def c(n, k):
    return 1 - mp.mpf(k) / n


def fejer(n, t):
    return 1 + 2 * mp.fsum(c(n, k) * mp.cos(k * t) for k in range(1, n))


# -------- generic radial data: phi[k][g] > 0 for k = 1..m and "radius label" g ------------------------------
def K_gen(n, phi, g_r, g_R, t, gam=None):
    """directed kernel eq:K with phi_k(r) = phi[k][g_r]; g_r = None means r = 0 (phi_k(0) = 0)."""
    m = n - 1
    if g_r is None:
        return mp.mpf(1)
    return 1 + 2 * mp.fsum((gam[k] if gam else c(n, k)) * phi[k][g_r] / phi[k][g_R] * mp.cos(k * t) for k in range(1, m + 1))


def V_def(n, phi, g_r, g_s, t):
    """pair kernel, literally eq:V"""
    m = n - 1
    return (phi[m][g_s] ** 2 * K_gen(n, phi, g_r, g_s, t) + phi[m][g_r] ** 2 * K_gen(n, phi, g_s, g_r, t)) / (2 * phi[m][g_r] * phi[m][g_s])


def V_cosh(n, phi, g_r, g_s, t):
    """eq:Vcosh"""
    m = n - 1
    Lam = {k: mp.log(phi[k][g_r] / phi[k][g_s]) for k in range(1, m + 1)}
    return mp.cosh(Lam[m]) + 2 * mp.fsum(c(n, k) * mp.cosh(Lam[k] - Lam[m]) * mp.cos(k * t) for k in range(1, m + 1))


def random_phi(n, G):
    m = n - 1
    return {k: [mp.exp(mp.mpf(rng.uniform(-3, 3))) for _ in range(G)] for k in range(1, m + 1)}


# ---------------------------------------------------------------------------------------------------------------
# (P1) eq:Vcosh
# ---------------------------------------------------------------------------------------------------------------
worst = mp.mpf(0)
for n in (2, 3, 4, 5, 9, 20):
    for _ in range(40):
        phi = random_phi(n, 2)
        t = mp.mpf(rng.uniform(-7, 7))
        a, b = V_def(n, phi, 0, 1, t), V_cosh(n, phi, 0, 1, t)
        worst = max(worst, abs(a - b) / (1 + abs(a)))
        # symmetry in (r, s) and the diagonal value
        worst = max(worst, abs(V_def(n, phi, 0, 1, t) - V_def(n, phi, 1, 0, t)) / (1 + abs(a)))
        worst = max(worst, abs(V_def(n, phi, 0, 0, t) - fejer(n, t)))
        worst = max(worst, abs(K_gen(n, phi, 0, 0, t) - fejer(n, t)))
report('(P1) eq:Vcosh = definition eq:V; V(r,s)=V(s,r); V(r,r,.)=K(R,R,.)=F_n; random positive data, n in {2,3,4,5,9,20} [MP]',
       worst < TOL, 'max err = ' + mp.nstr(worst, 3))


# ---------------------------------------------------------------------------------------------------------------
# (P2) identities with residuals, arbitrary configurations
# ---------------------------------------------------------------------------------------------------------------
def identities(n, phi, groups, thetas, gam=None, lam=None):
    """groups[j] = radius label of point j, or None for a point at the origin.  Returns the list of
    (directed lhs_i, directed rhs_i) and (pair lhs, pair rhs) for the residual form of the identities."""
    m = n - 1
    Nset = [j for j in range(n) if groups[j] is not None]
    npr = len(Nset)
    E = {k: mp.fsum(phi[k][groups[j]] * mp.expj(k * thetas[j]) for j in Nset) for k in range(1, m + 1)}
    T0 = 1 + 2 * mp.fsum((gam[k] if gam else c(n, k)) for k in range(1, m + 1))
    directed = []
    res = {}
    for i in Nset:
        res[i] = mp.fsum(2 * (gam[k] if gam else c(n, k)) / phi[k][groups[i]] * mp.re(mp.expj(-k * thetas[i]) * E[k])
                         for k in range(1, m + 1))
        lhs = mp.fsum(K_gen(n, phi, groups[j], groups[i], thetas[j] - thetas[i], gam) for j in Nset if j != i)
        # full sum over all j (including j = i and the points at the origin) must be n + res_i:
        full = mp.fsum(K_gen(n, phi, groups[j], groups[i], (thetas[j] - thetas[i]) if groups[j] is not None else 0, gam)
                       for j in range(n))
        directed.append((lhs, npr - T0 + res[i], full, n + res[i] + (T0 - T0)))
    if lam is None:
        lam = {i: phi[m][groups[i]] ** 2 for i in Nset}
    pair_lhs = mp.mpf(0)
    pair_terms = []
    for a_ in range(len(Nset)):
        for b_ in range(a_ + 1, len(Nset)):
            i, j = Nset[a_], Nset[b_]
            t = thetas[i] - thetas[j]
            term = lam[i] * K_gen(n, phi, groups[j], groups[i], t, gam) + lam[j] * K_gen(n, phi, groups[i], groups[j], t, gam)
            pair_terms.append((i, j, term))
            pair_lhs += term
    pair_rhs = mp.fsum(lam[i] * (npr - T0 + res[i]) for i in Nset)
    return directed, pair_lhs, pair_rhs, pair_terms, E, T0, npr


worst = mp.mpf(0)
worstV = mp.mpf(0)
count = 0
for n in (2, 3, 4, 5, 6, 9):
    m = n - 1
    for trial in range(30):
        G = rng.randint(1, n)
        phi = random_phi(n, G)
        groups, thetas = [], []
        for j in range(n):
            if rng.random() < 0.25:
                groups.append(None)
                thetas.append(mp.mpf(rng.uniform(0, 6.3)))          # arbitrary argument of a point at 0
            else:
                groups.append(rng.randrange(G))
                thetas.append(mp.mpf(rng.uniform(0, 6.3)))
        if all(g is None for g in groups):
            groups[0] = 0
        # force a repeated nonzero point in some trials
        nz = [j for j in range(n) if groups[j] is not None]
        if trial % 3 == 0 and len(nz) >= 2:
            groups[nz[1]] = groups[nz[0]]
            thetas[nz[1]] = thetas[nz[0]]
        directed, pl, pr, terms, E, T0, npr = identities(n, phi, groups, thetas)
        if abs(T0 - n) > TOL:
            FAILS.append('T_c(0) = n')
        for (lhs, rhs, full, fullrhs) in directed:
            worst = max(worst, abs(lhs - rhs) / (1 + abs(lhs)), abs(full - fullrhs) / (1 + abs(full)))
        worst = max(worst, abs(pl - pr) / (1 + abs(pl)))
        # each pair term equals 2 phi_m phi_m V (eq:V) = 2 phi_m phi_m * (eq:Vcosh)
        for (i, j, term) in terms:
            v = 2 * phi[m][groups[i]] * phi[m][groups[j]] * V_cosh(n, phi, groups[i], groups[j], thetas[i] - thetas[j])
            worstV = max(worstV, abs(term - v) / (1 + abs(term)))
        count += 1
report('(P2) directed and pair identities with residuals (zeros, repeated points, equal radii), %d random configurations [MP]' % count,
       worst < TOL and worstV < TOL, 'max err = ' + mp.nstr(max(worst, worstV), 3))


# ---------------------------------------------------------------------------------------------------------------
# (P2x) the same identities as EXACT rational-function identities (sympy), small n, symbolic radial data and angles
#       u_j = e^{i theta_j} (conjugate = 1/u_j), f[k][j] = phi_k(r_j) > 0 symbolic; some points at the origin.
# ---------------------------------------------------------------------------------------------------------------
import sympy as sp


def exact_identities(n, zero_set, same_radius=()):
    m = n - 1
    Nset = [j for j in range(n) if j not in zero_set]
    npr = len(Nset)
    u = sp.symbols('u0:%d' % n)
    f = {k: list(sp.symbols('f%d_0:%d' % (k, n), positive=True)) for k in range(1, m + 1)}
    for (a_, b_) in same_radius:                         # two points on the same circle share all phi_k
        for k in range(1, m + 1):
            f[k][b_] = f[k][a_]
    ck = {k: sp.Rational(n - k, n) for k in range(1, m + 1)}

    def K(j, i):                                         # K_phi(r_j, r_i, theta_j - theta_i)
        return 1 + sum(ck[k] * f[k][j] / f[k][i] * (u[j] ** k * u[i] ** -k + u[j] ** -k * u[i] ** k) for k in range(1, m + 1))

    E = {k: sum(f[k][j] * u[j] ** k for j in Nset) for k in range(1, m + 1)}
    Eb = {k: sum(f[k][j] * u[j] ** -k for j in Nset) for k in range(1, m + 1)}
    res = {i: sum(ck[k] / f[k][i] * (u[i] ** -k * E[k] + u[i] ** k * Eb[k]) for k in range(1, m + 1)) for i in Nset}
    good = True
    for i in Nset:
        expr = sum(K(j, i) for j in Nset if j != i) + (n - npr) - res[i]
        good &= sp.simplify(sp.together(expr)) == 0
    pair = 0
    for a_ in range(npr):
        for b_ in range(a_ + 1, npr):
            i, j = Nset[a_], Nset[b_]
            term = f[m][i] ** 2 * K(j, i) + f[m][j] ** 2 * K(i, j)
            pair += term
            # eq:V / eq:Vcosh for this pair, written without logarithms
            Vc = (f[m][i] / f[m][j] + f[m][j] / f[m][i]) / 2 + sum(
                ck[k] * ((f[k][i] * f[m][j]) / (f[k][j] * f[m][i]) + (f[k][j] * f[m][i]) / (f[k][i] * f[m][j])) / 2
                * (u[i] ** k * u[j] ** -k + u[i] ** -k * u[j] ** k) for k in range(1, m + 1))
            good &= sp.simplify(sp.together(term - 2 * f[m][i] * f[m][j] * Vc)) == 0
    rhs = sum(f[m][i] ** 2 * (-(n - npr) + res[i]) for i in Nset)
    good &= sp.simplify(sp.together(pair - rhs)) == 0
    return good


okx = True
okx &= exact_identities(2, set())
okx &= exact_identities(3, set())
okx &= exact_identities(3, {2})                          # one point at the origin
okx &= exact_identities(3, set(), same_radius=[(0, 1)])  # two points on one circle
okx &= exact_identities(4, set())
okx &= exact_identities(4, {0, 3})                       # two points at the origin
okx &= exact_identities(5, {1})
report('(P2x) eq:directed, eq:pairidentity (residual form) and eq:Vcosh as exact rational identities, n = 2..5, with points at 0 [EXACT]', okx)

# ---------------------------------------------------------------------------------------------------------------
# (P3) genuine non-polygonal solutions of ad hoc radial systems
# ---------------------------------------------------------------------------------------------------------------
def positive_weights(k, thetas, groups, G):
    """weights w_g > 0 (one per radius label) with sum_j w_{g(j)} e^{ik theta_j} = 0, maximising min_g w_g; None if infeasible"""
    A_eq = np.zeros((3, G + 1))
    for th, g in zip(thetas, groups):
        A_eq[0, g] += np.cos(k * th)
        A_eq[1, g] += np.sin(k * th)
    A_eq[2, :G] = 1.0
    b_eq = np.array([0.0, 0.0, 1.0])
    A_ub = np.zeros((G, G + 1))
    for g in range(G):
        A_ub[g, g] = -1.0
        A_ub[g, G] = 1.0
    cost = np.zeros(G + 1)
    cost[G] = -1.0
    res = linprog(cost, A_ub=A_ub, b_ub=np.zeros(G), A_eq=A_eq, b_eq=b_eq, bounds=[(0, None)] * G + [(None, 1)], method='highs')
    if res.status != 0 or res.x[G] < 1e-3:
        return None
    return res.x[:G]


def build_solution(n, groups_nz, repeated, n_zero, seed, max_attempts=400000):
    """Search angles such that a strictly positive radial system has the configuration as a solution.
    groups_nz: radius label for each nonzero point; repeated: list of (a, b) index pairs forced to coincide.
    For every k we need weights w_g > 0 with sum_g w_g v_g = 0, v_g = sum_{j in g} e^{ik theta_j}; this holds iff
    the directions of the v_g do not lie in a closed half-plane (cheap screen), and the weights come from an LP."""
    m = n - 1
    rs = np.random.default_rng(seed)
    G = max(groups_nz) + 1
    garr = np.array(groups_nz)
    for attempt in range(max_attempts):
        th = rs.uniform(0, 2 * np.pi, len(groups_nz))
        for (a_, b_) in repeated:
            th[b_] = th[a_]
        good = True
        for k in range(1, m + 1):
            v = np.array([np.exp(1j * k * th[garr == g]).sum() for g in range(G)])
            if np.abs(v).min() < 1e-2:
                good = False
                break
            ang = np.sort(np.mod(np.angle(v), 2 * np.pi))
            gaps = np.diff(np.concatenate([ang, [ang[0] + 2 * np.pi]]))
            if gaps.max() >= np.pi - 1e-2:
                good = False
                break
        if not good:
            continue
        W = {}
        for k in range(1, m + 1):
            wk = positive_weights(k, th, groups_nz, G)
            if wk is None:
                good = False
                break
            W[k] = wk
        if good:
            return th, W, attempt
    return None


def check_solution(label, n, groups_nz, repeated, n_zero, seed):
    m = n - 1
    out = build_solution(n, groups_nz, repeated, n_zero, seed)
    if out is None:
        report('(P3) ' + label + ': no example found (search exhausted)', False)
        return
    th, W, attempt = out
    npr = len(groups_nz)
    assert npr + n_zero == n
    k = np.arange(1, m + 1)
    ck = 1 - k / n
    phi = np.array([W[kk] for kk in k])                 # phi[k-1, g]
    E = np.array([(phi[kk - 1, groups_nz] * np.exp(1j * kk * th)).sum() for kk in k])

    def K(gr, gR, t):
        return 1 + 2 * (ck * phi[:, gr] / phi[:, gR] * np.cos(k * t)).sum()

    dir_err = 0.0
    for i in range(npr):
        s = sum(K(groups_nz[j], groups_nz[i], th[j] - th[i]) for j in range(npr) if j != i)
        dir_err = max(dir_err, abs(s - (-(n - npr))))
    pm = phi[m - 1]
    lhs = 0.0
    minV = np.inf
    minV_equal_radius = np.inf
    neg_pairs = 0
    for i in range(npr):
        for j in range(i + 1, npr):
            gi, gj = groups_nz[i], groups_nz[j]
            V = (pm[gj] ** 2 * K(gi, gj, th[i] - th[j]) + pm[gi] ** 2 * K(gj, gi, th[i] - th[j])) / (2 * pm[gi] * pm[gj])
            lhs += 2 * pm[gi] * pm[gj] * V
            if gi == gj:
                minV_equal_radius = min(minV_equal_radius, V)
            else:
                minV = min(minV, V)
                neg_pairs += V < 0
    rhs = -(n - npr) * (pm[groups_nz] ** 2).sum()
    ok = (np.abs(E).max() < 1e-9 and dir_err < 1e-7 and abs(lhs - rhs) < 1e-7 * (1 + abs(rhs))
          and neg_pairs >= 1 and minV_equal_radius > -1e-9)
    report('(P3) %s [float]' % label, ok,
           'max|E_k|=%.1e, directed err=%.1e, pair sum=%.6f vs -(n-n\')sum phi_m^2=%.6f, min V (r_i!=r_j)=%.4f, '
           'pairs with V<0: %d, min V on equal radii=%s' % (np.abs(E).max(), dir_err, lhs, rhs, minV, neg_pairs,
                                                            ('%.4f' % minV_equal_radius) if np.isfinite(minV_equal_radius) else 'n/a'))


# Remark (not needed for the paper): no radial system has a solution with exactly 1 or 2 nonzero points (n >= 3),
# nor with exactly 3 nonzero points when n >= 4 (the conditions for k = 1, 2 force all three angular gaps into
# (pi/2, pi), and then the directions e^{3 i theta_j} lie in a closed half-plane).  The random search confirms the
# last statement, and the smallest genuine example with a point at the origin therefore has n = 5, n' = 4.
none_found = build_solution(4, [0, 1, 2], [], 1, 1, max_attempts=200000) is None
report('(P3-) n=4 with exactly three nonzero points: no positive radial data exists (200000 random angle triples) [float]', none_found)

check_solution('n=4: four distinct nonzero points on four radii, not a square (n\' = n)', 4, [0, 1, 2, 3], [], 0, 1)
check_solution('n=5: four nonzero points (distinct radii) + one point at 0', 5, [0, 1, 2, 3], [], 1, 2)
check_solution('n=6: four nonzero points + two points at 0', 6, [0, 1, 2, 3], [], 2, 3)
check_solution('n=5: five nonzero points, one of them repeated (x_1 = x_2), no zero point', 5, [0, 0, 1, 2, 3], [(0, 1)], 0, 4)
check_solution('n=6: repeated point and one point at 0', 6, [0, 0, 1, 2, 3], [(0, 1)], 1, 5)
check_solution('n=5: five distinct nonzero points, two of them on the same circle (non-polygon)', 5, [0, 0, 1, 2, 3], [], 0, 6)
check_solution('n=7: five nonzero points (two on one circle) + two points at 0', 7, [0, 0, 1, 2, 3], [], 2, 7)

# ---------------------------------------------------------------------------------------------------------------
# (P4) Remark rem:forced: general multipliers and weights
# ---------------------------------------------------------------------------------------------------------------
worst = mp.mpf(0)
for n in (2, 3, 5, 8):
    m = n - 1
    for trial in range(20):
        G = rng.randint(1, n)
        phi = random_phi(n, G)
        groups = [None if rng.random() < 0.2 else rng.randrange(G) for _ in range(n)]
        if all(g is None for g in groups):
            groups[0] = 0
        thetas = [mp.mpf(rng.uniform(0, 6.3)) for _ in range(n)]
        gam = {k: mp.mpf(rng.uniform(-1, 1)) for k in range(1, m + 1)}
        lam = {i: mp.exp(mp.mpf(rng.uniform(-2, 2))) for i in range(n)}
        directed, pl, pr, terms, E, T0, npr = identities(n, phi, groups, thetas, gam=gam, lam=lam)
        for (lhs, rhs, full, fullrhs) in directed:
            worst = max(worst, abs(lhs - rhs) / (1 + abs(lhs)))
        worst = max(worst, abs(pl - pr) / (1 + abs(pl)))
report('(P4) rem:forced: arbitrary gamma_k and positive lambda_i give sum_pairs = sum_i lam_i (n\' - T_gamma(0) + res_i) [MP]',
       worst < TOL, 'max err = ' + mp.nstr(worst, 3))


# ---------------------------------------------------------------------------------------------------------------
# (P5) eq:VH for the Nikolov-Rafailov system
# ---------------------------------------------------------------------------------------------------------------
def fk(m, k, H, r):
    return mp.fsum(mp.factorial(m) / (mp.factorial(b) * mp.factorial(b + k) * mp.factorial(m - 2 * b - k))
                   * r ** (2 * b + k) * (H + 1 + r ** 2) ** (m - 2 * b - k) for b in range((m - k) // 2 + 1))


def hk(m, k, y):
    return mp.fsum(mp.binomial(m, b) * mp.binomial(m, b + k) * mp.exp((2 * b + k - m) * y) for b in range(m - k + 1))


def Y(H, r):
    return mp.acosh((H + 1 + r ** 2) / (2 * r))


def V_from_def(n, H, r, s, t):
    """eq:V with phi_k = f_k given by eq:fk (no use of h_k or Y)"""
    m = n - 1
    Krs = 1 + 2 * mp.fsum(c(n, k) * fk(m, k, H, r) / fk(m, k, H, s) * mp.cos(k * t) for k in range(1, m + 1))
    Ksr = 1 + 2 * mp.fsum(c(n, k) * fk(m, k, H, s) / fk(m, k, H, r) * mp.cos(k * t) for k in range(1, m + 1))
    return (s ** (2 * m) * Krs + r ** (2 * m) * Ksr) / (2 * r ** m * s ** m)


def V_formula(n, H, r, s, t):
    """eq:VH"""
    m = n - 1
    yr, ys = Y(H, r), Y(H, s)
    return mp.cosh(m * mp.log(r / s)) + 2 * mp.fsum(c(n, k) * mp.cosh(mp.log(hk(m, k, yr) / hk(m, k, ys))) * mp.cos(k * t)
                                                    for k in range(1, m + 1))


mp.mp.dps = 60
worst = mp.mpf(0)
for n in (2, 3, 4, 7, 12, 25):
    for trial in range(12):
        H = mp.mpf(rng.choice([0, 0, rng.uniform(0, 2), rng.uniform(0, 60)]))
        r = mp.exp(mp.mpf(rng.uniform(-3, 3)))
        s = mp.exp(mp.mpf(rng.uniform(-3, 3)))
        if trial == 0:
            s = r
        if trial == 1:
            r = mp.mpf(1)
        if trial == 2:
            s = (H + 1) / r                       # mirror point, Y_H(r) = Y_H(s)
        t = mp.mpf(rng.uniform(-4, 4))
        a, b = V_from_def(n, H, r, s, t), V_formula(n, H, r, s, t)
        worst = max(worst, abs(a - b) / (abs(a) + mp.cosh((n - 1) * mp.log(r / s))))
report('(P5) eq:VH: V_f from eq:V and eq:fk equals the cosh formula with h_k(Y_H), n in {2,3,4,7,12,25} [MP 60 digits]',
       worst < mp.mpf(10) ** -40, 'max scaled err = ' + mp.nstr(worst, 3))

# ---------------------------------------------------------------------------------------------------------------
# (P6) the paragraph after def:PC
# ---------------------------------------------------------------------------------------------------------------
worst = mp.mpf(0)
neg = 0
eq_fail = 0
strict_fail = 0
for n in (2, 3, 4, 6, 11):
    m = n - 1
    for trial in range(40):
        a = mp.mpf(rng.uniform(-2.5, 2.5))
        b = mp.mpf(rng.uniform(-2.5, 2.5))
        if trial % 8 == 0:
            b = mp.mpf(0)                                  # s = 1
        r, s = mp.exp(a), mp.exp(b)
        t = mp.mpf(rng.uniform(-4, 4))
        lhs = V_from_def(n, 0, r, s, t)                      # definitions only
        rhs = V_from_def(n, 0, mp.exp(abs(a)), mp.exp(abs(b)), t)
        gap = mp.cosh(m * (a - b)) - mp.cosh(m * (abs(a) - abs(b)))
        worst = max(worst, abs((lhs - rhs) - gap) / (1 + abs(lhs)))
        if lhs - rhs < -mp.mpf(10) ** -40 * (1 + abs(lhs)):
            neg += 1
        if a * b >= 0 and abs(lhs - rhs) > mp.mpf(10) ** -40 * (1 + abs(lhs)):
            eq_fail += 1
        if a * b < 0 and not lhs - rhs > 0:
            strict_fail += 1
report('(P6a) V_0(r,s,th) - V_0(e^|log r|, e^|log s|, th) = cosh(m log r/s) - cosh(m(|log r|-|log s|)) >= 0; '
       '= 0 if same sign, > 0 if opposite signs [MP]', worst < mp.mpf(10) ** -40 and neg == 0 and eq_fail == 0 and strict_fail == 0,
       'max err = %s, negative=%d' % (mp.nstr(worst, 3), neg))

# the antipodal case s = 1/r: the comparison value is F_n(theta), which vanishes at the Fejer zeros
ok = True
ex = None
for n in (3, 5, 8):
    m = n - 1
    r = mp.mpf('1.3')
    s = 1 / r
    for l in range(1, n):
        t = 2 * mp.pi * l / n
        rhs = V_from_def(n, 0, mp.exp(abs(mp.log(r))), mp.exp(abs(mp.log(s))), t)      # = V_0(r, r, t) = F_n(t) = 0
        lhs = V_from_def(n, 0, r, s, t)
        ok &= abs(rhs) < mp.mpf(10) ** -40 and abs(lhs - (mp.cosh(2 * m * mp.log(r)) - 1)) < mp.mpf(10) ** -40 * lhs and lhs > 0
        if ex is None:
            ex = (n, l, mp.nstr(rhs, 3), mp.nstr(lhs, 8))
report('(P6b) s = 1/r: V_0(e^|log r|, e^|log s|, 2 pi l/n) = F_n = 0 (PC(n) gives nothing), while V_0(r, 1/r, .) = cosh(2m log r) - 1 + F_n > 0 [MP]',
       ok, 'e.g. n=%d, l=%d, r=1.3: comparison value %s, V_0(r,1/r)=%s' % ex)

# ---------------------------------------------------------------------------------------------------------------
# (P7) the final combinatorial step
# ---------------------------------------------------------------------------------------------------------------
ok = True
for n in range(2, 8):
    cnt = 0
    for tail in itertools.product(range(n), repeat=n - 1):
        l = (0,) + tail
        if all((l[i] - l[j]) % n != 0 for i in range(n) for j in range(i)):
            cnt += 1
            ok &= sorted(l) == list(range(n))
    import math
    ok &= cnt == math.factorial(n - 1)
report('(P7) n residues mod n with pairwise nonzero differences are all of Z/n (so the points are ALL vertices), n=2..7 [EXACT]', ok)

# ---------------------------------------------------------------------------------------------------------------
# (P8) the NR system at regular polygons, and with one residual example
# ---------------------------------------------------------------------------------------------------------------
mp.mp.dps = 50
ok = True
for n in (2, 3, 4, 6, 9):
    m = n - 1
    for H in (mp.mpf(0), mp.mpf('2.5')):
        R = mp.mpf('0.7')
        th = [2 * mp.pi * j / n + mp.mpf('0.4') for j in range(n)]
        for k in range(1, m + 1):
            Ek = mp.fsum(fk(m, k, H, R) * mp.expj(k * t) for t in th)
            ok &= abs(Ek) < mp.mpf(10) ** -40 * fk(m, k, H, R)
        for i in range(n):
            for j in range(i):
                ok &= abs(V_formula(n, H, R, R, th[i] - th[j])) < mp.mpf(10) ** -40
report('(P8) NR system: regular n-gons solve E_k = 0 and all their pair terms vanish (n = 2,3,4,6,9; H = 0, 2.5) [MP]', ok)

print()
print('FAILED CHECKS:', FAILS if FAILS else 'none')
sys.exit(1 if FAILS else 0)

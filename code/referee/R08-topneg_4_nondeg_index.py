#!/usr/bin/env python3
"""
Referee R08-topneg, script 4 (NUMERICAL, mpmath 40 digits; Jacobians by central differences, h = 1e-12).

Nondegeneracy and index of the regular n-gons, n = 3..9.

 (1) Lemma lem:nondeg: for random tangent vectors the differential of E_k(.;H) and of Psi_k(.;beta,s) at a
     labelled regular n-gon agrees with  n R^k (a_k xihat_{-k} + b_k conj(xihat_k)),
     a_k = k g_k(tau) + tau g_k'(tau), b_k = tau g_k'(tau), tau = R^2  (formula in the proof of the lemma).
 (2) For (beta,s) on a 6 x 6 grid of the CLOSED square [0,1]^2 (edges and corners included):
     Psi(a*) = 0, d Psi(a*)[a*] = d Psi(a*)[i a*] = 0, and the restriction of d Psi(a*) to the complex
     orthogonal complement of a* has positive determinant in complex-oriented bases (index +1); its smallest
     singular value is printed (uniform nondegeneracy on the closed square);
     the determinant agrees with the closed form
        prod_k (n R^k)^2 * prod_{k < n/2} (a_k a_{n-k} - b_k b_{n-k})^2 * [a_{n/2}^2 - b_{n/2}^2 if n even]
     derived by the referee from the formula in (1).
 (3) The same for E(.;H) at regular n-gons of several norms rho, for H = -1, -1+1e-6, -0.9, -0.5, 0, 1, 50:
     determinant positive; in particular nondegeneracy and index +1 at H = -1.
 (4) Information only (not claimed in the paper): for H < -1 the hypotheses of Lemma lem:nondeg fail and the
     index can be -1 (n = 4, H = -2, R^2 = 0.75).

No file is read or written.  Run time: about 10 s.
"""
import random
from math import factorial
import mpmath as mp

mp.mp.dps = 40
random.seed(4)
hstep = mp.mpf(10) ** -12

def gamma(m, k, l):
    return factorial(m) // (factorial(l) * factorial(l + k) * factorial(m - 2 * l - k))

def Psi(a, beta, s, m):
    out = []
    for k in range(1, m + 1):
        L = (m - k) // 2
        tot = mp.mpc(0)
        for aj in a:
            t = aj.real ** 2 + aj.imag ** 2
            tot += aj ** k * sum(gamma(m, k, l) * s ** l * (1 - s) ** (L - l) * t ** l * (beta + (1 - beta) * t) ** (m - 2 * l - k)
                                 for l in range(L + 1))
        out.append(tot)
    return out

def Efun(x, H, m):
    out = []
    for k in range(1, m + 1):
        L = (m - k) // 2
        tot = mp.mpc(0)
        for xj in x:
            t = xj.real ** 2 + xj.imag ** 2
            tot += xj ** k * sum(gamma(m, k, l) * t ** l * (H + 1 + t) ** (m - 2 * l - k) for l in range(L + 1))
        out.append(tot)
    return out

def directional(F, a, v):
    """real directional derivative of F at a in the direction v (central difference)"""
    plus = F([aj + hstep * vj for aj, vj in zip(a, v)])
    minus = F([aj - hstep * vj for aj, vj in zip(a, v)])
    return [(p - q) / (2 * hstep) for p, q in zip(plus, minus)]

def regular(n, R):
    perm = list(range(n)); random.shuffle(perm)
    phi = mp.mpf(random.uniform(0, 6.28))
    return [R * mp.expj(phi + 2 * mp.pi * perm[j] / n) for j in range(n)], perm, phi

def complement_basis(astar):
    """complex orthonormal basis of the orthogonal complement of C a*  (Gram-Schmidt on unit vectors)"""
    n = len(astar)
    nrm = mp.sqrt(sum(abs(v) ** 2 for v in astar))
    basis = [[v / nrm for v in astar]]
    for i in range(n):
        e = [mp.mpc(1 if j == i else 0) for j in range(n)]
        for b in basis:
            ip = sum(mp.conj(bj) * ej for bj, ej in zip(b, e))
            e = [ej - ip * bj for ej, bj in zip(e, b)]
        nr = mp.sqrt(sum(abs(v) ** 2 for v in e))
        if nr > mp.mpf('1e-10'):
            basis.append([v / nr for v in e])
        if len(basis) == n:
            break
    return basis[1:]

def restricted_det(F, astar, m, want_sv=False):
    """determinant of dF(a*) restricted to (C a*)^perp, real bases (e, i e) and (Re, Im)"""
    basis = complement_basis(astar)
    M = mp.zeros(2 * m, 2 * m)
    col = 0
    for e in basis:
        for mult in (1, mp.mpc(0, 1)):
            d = directional(F, astar, [mult * ej for ej in e])
            for k in range(m):
                M[2 * k, col] = d[k].real
                M[2 * k + 1, col] = d[k].imag
            col += 1
    if want_sv:
        return mp.det(M), min(mp.svd_r(M, compute_uv=False))
    return mp.det(M)

def gk_and_derivative(kind, par, m, k, tau):
    """g_k(tau), g_k'(tau) for the system 'Psi' (par = (beta,s)) or 'E' (par = H)"""
    L = (m - k) // 2
    if kind == 'Psi':
        beta, s = par
        coef = lambda l: gamma(m, k, l) * s ** l * (1 - s) ** (L - l)
        base = lambda t: beta + (1 - beta) * t
        dbase = 1 - beta
    else:
        H = par
        coef = lambda l: gamma(m, k, l)
        base = lambda t: H + 1 + t
        dbase = 1
    g = sum(coef(l) * tau ** l * base(tau) ** (m - 2 * l - k) for l in range(L + 1))
    dg = mp.mpf(0)
    for l in range(L + 1):
        e = m - 2 * l - k
        term = 0
        if l >= 1:
            term += l * tau ** (l - 1) * base(tau) ** e
        if e >= 1:
            term += tau ** l * e * base(tau) ** (e - 1) * dbase
        dg += coef(l) * term
    return g, dg

def closed_form_det(kind, par, n, R):
    m = n - 1
    tau = R * R
    A = {}; B = {}
    for k in range(1, m + 1):
        g, dg = gk_and_derivative(kind, par, m, k, tau)
        A[k] = k * g + tau * dg; B[k] = tau * dg
    det = mp.mpf(1)
    for k in range(1, m + 1):
        det *= (n * R ** k) ** 2
    for k in range(1, m + 1):
        if 2 * k < n:
            det *= (A[k] * A[n - k] - B[k] * B[n - k]) ** 2
        elif 2 * k == n:
            det *= A[k] ** 2 - B[k] ** 2
    # orthonormal coordinates zeta_l of xdot in (C x*)^perp:  xdot = x* xi,  xihat_l = zeta_l / (R sqrt n),
    # which gives the factor (R sqrt n)^{-2m} for the real determinant
    return det * (R * mp.sqrt(n)) ** (-2 * m), A, B

all_ok = True

# ---------------- (1) the formula in the proof of Lemma lem:nondeg ----------------
worst = mp.mpf(0)
for n in (3, 4, 5, 6, 7):
    m = n - 1
    omega = mp.expj(2 * mp.pi / n)
    for kind, par, R in (('E', mp.mpf('-1'), mp.mpf('0.7')), ('E', mp.mpf('0.3'), mp.mpf('1.3')),
                         ('Psi', (mp.mpf('0.4'), mp.mpf('0.7')), mp.mpf('0.5')), ('Psi', (mp.mpf(1), mp.mpf(1)), mp.mpf('0.9')),
                         ('Psi', (mp.mpf(0), mp.mpf(1)), mp.mpf('1.1'))):
        xstar = [R * omega ** j for j in range(n)]                  # the normal form used in the proof
        F = (lambda v: Efun(v, par, m)) if kind == 'E' else (lambda v: Psi(v, par[0], par[1], m))
        xi = [mp.mpc(random.uniform(-1, 1), random.uniform(-1, 1)) for _ in range(n)]
        xdot = [xs * x_ for xs, x_ in zip(xstar, xi)]
        d = directional(F, xstar, xdot)
        xihat = lambda l: sum(xi[j] * omega ** (-j * l) for j in range(n)) / n
        tau = R * R
        for k in range(1, m + 1):
            g, dg = gk_and_derivative(kind, par, m, k, tau)
            ak = k * g + tau * dg; bk = tau * dg
            pred = n * R ** k * (ak * xihat(-k) + bk * mp.conj(xihat(k)))
            worst = max(worst, abs(d[k - 1] - pred) / (abs(pred) + 1))
print(f"(1) differential formula of Lemma lem:nondeg vs finite differences, n = 3..7: max rel. error {mp.nstr(worst, 3)}")
all_ok = all_ok and worst < mp.mpf(10) ** -15

# ---------------- (2) Psi on the closed square ----------------
grid = [mp.mpf(0), mp.mpf('0.2'), mp.mpf('0.5'), mp.mpf('0.8'), mp.mpf('0.999'), mp.mpf(1)]
for n in range(3, 10):
    m = n - 1
    R = 1 / mp.sqrt(n)
    astar, perm, phi = regular(n, R)
    min_det = mp.inf; min_sv = mp.inf; worst_zero = mp.mpf(0); worst_ker = mp.mpf(0); worst_cf = mp.mpf(0); ok_sign = True
    sub = grid if n <= 6 else [mp.mpf(0), mp.mpf('0.5'), mp.mpf(1)]
    for beta in sub:
        for s in sub:
            F = lambda v: Psi(v, beta, s, m)
            worst_zero = max(worst_zero, max(abs(p) for p in F(astar)))
            for mult in (1, mp.mpc(0, 1)):
                d = directional(F, astar, [mult * aj for aj in astar])
                worst_ker = max(worst_ker, max(abs(v) for v in d))
            det, sv = restricted_det(F, astar, m, want_sv=True)
            cf, A, B = closed_form_det('Psi', (beta, s), n, R)
            ok_sign = ok_sign and det > 0 and all(A[k] > B[k] >= 0 for k in A)
            worst_cf = max(worst_cf, abs(det / cf - 1))
            min_det = min(min_det, det)
            min_sv = min(min_sv, sv)
    print(f"(2) n = {n}: {len(sub) ** 2} points of [0,1]^2 incl. corners: max|Psi(a*)| {mp.nstr(worst_zero, 2)}, "
          f"max|dPsi[a*], dPsi[i a*]| {mp.nstr(worst_ker, 2)}, det > 0 and a_k > b_k >= 0: {'yes' if ok_sign else 'NO'}, "
          f"min det {mp.nstr(min_det, 4)}, smallest singular value on (C a*)^perp {mp.nstr(min_sv, 4)}, "
          f"max |det/closed form - 1| {mp.nstr(worst_cf, 2)}")
    all_ok = all_ok and ok_sign and worst_zero < mp.mpf(10) ** -30 and worst_ker < mp.mpf(10) ** -15 and worst_cf < mp.mpf(10) ** -12

# ---------------- (3) E(.;H), H >= -1 ----------------
for n in range(3, 9):
    m = n - 1
    ok_sign = True; worst_cf = mp.mpf(0); dets = []
    for rho in (mp.mpf('0.05'), mp.mpf(1), mp.mpf(6)):
        R = rho / mp.sqrt(n)
        xstar, perm, phi = regular(n, R)
        for H in (mp.mpf(-1), mp.mpf(-1) + mp.mpf(10) ** -6, mp.mpf('-0.9'), mp.mpf('-0.5'), mp.mpf(0), mp.mpf(1), mp.mpf(50)):
            F = lambda v: Efun(v, H, m)
            det = restricted_det(F, xstar, m)
            cf, A, B = closed_form_det('E', H, n, R)
            ok_sign = ok_sign and det > 0 and all(A[k] > B[k] >= 0 for k in A)
            worst_cf = max(worst_cf, abs(det / cf - 1))
            if H == -1:
                dets.append(det)
    print(f"(3) n = {n}: E(.;H), 3 norms x 7 values of H in [-1,50]: det > 0: {'yes' if ok_sign else 'NO'}; "
          f"at H = -1: {', '.join(mp.nstr(d, 4) for d in dets)}; max |det/closed form - 1| {mp.nstr(worst_cf, 2)}")
    all_ok = all_ok and ok_sign and worst_cf < mp.mpf(10) ** -10

# continuity in H without zeros: closed-form determinant on a fine grid of H in [-1, 10], n = 3..12
ok_grid = True
for n in range(3, 13):
    for rho in (mp.mpf('0.05'), mp.mpf(1), mp.mpf(6)):
        R = rho / mp.sqrt(n)
        for i in range(0, 221):
            H = mp.mpf(-1) + mp.mpf(i) / 20
            cf, A, B = closed_form_det('E', H, n, R)
            ok_grid = ok_grid and cf > 0 and all(A[k] > B[k] >= 0 for k in A)
print(f"    closed form on the grid H = -1, -0.95, ..., 10 (n = 3..12, 3 norms): positive everywhere: {'yes' if ok_grid else 'NO'}")
all_ok = all_ok and ok_grid

# ---------------- (4) information: H < -1 ----------------
n, m, H, R = 4, 3, mp.mpf(-2), mp.sqrt(mp.mpf('0.75'))
xstar, perm, phi = regular(n, R)
det = restricted_det(lambda v: Efun(v, H, m), xstar, m)
cf, A, B = closed_form_det('E', H, n, R)
print(f"(4) information: n = 4, H = -2, regular 4-gon with R^2 = 0.75: det = {mp.nstr(det, 6)} (closed form {mp.nstr(cf, 6)}), "
      f"a_2 = {mp.nstr(A[2], 4)}, b_2 = {mp.nstr(B[2], 4)}  -> index {'-1' if det < 0 else '+1'}")
print("ALL PASS" if all_ok else "SOME CHECK FAILED")

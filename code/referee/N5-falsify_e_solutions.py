"""N5-falsify_e_solutions.py -- part (e): numerical search for solutions that are not regular n-gons.

usage: python3 N5-falsify_e_solutions.py n H [starts] [seed]

System (Lemma lem:fourier of the paper, p = m = n-1; valid for every real H because the exponent is an integer):
   E_k(x) = sum_j f_k(|x_j|) e^{i k arg x_j} = sum_j x_j^k P_k(|x_j|^2) = 0,   k = 1..n-1,
   f_k(r) = sum_l gamma_{k,l} r^(2l+k) (H+1+r^2)^(m-2l-k),   P_k(s) = sum_l gamma_{k,l} s^l (H+1+s)^(m-2l-k).
Unknowns: x in C^n (2n real unknowns, 2n-2 real equations; rotations and, for polygons, the radius are free).
Solver: Levenberg-Marquardt / minimum norm Gauss-Newton on the normalised residuals
   rho_k = E_k / N_k,  N_k = sum_j |x_j|^k sum_l gamma_{k,l} |x_j|^(2l) (|H+1|+|x_j|^2)^(m-2l-k)   (|rho_k| <= 1;
   for H >= -1 this is N_k = sum_j f_k(|x_j|); for H < -1 the modulus keeps N_k > 0 on the circle |x|^2 = -1-H),
first in double precision from random and structured starts, then polished with 50 digits (mpmath).
A point counts as a solution only if max_k |rho_k| < 1e-20 at 50 digits; solutions are then checked against the
DEFINITION (Fourier coefficients of theta -> sum_j (H + |e^{i theta} - x_j|^2)^(n-1), computed by a discrete Fourier
transform with 50 digits), independently of the formula for E_k.
Polygon test: x is a regular n-gon iff the elementary symmetric polynomials e_1..e_{n-1} of x_1..x_n vanish and
x != 0; defect := max_k |e_k| / max_j |x_j|^k.
A non-polygonal solution is recomputed with 100 digits before it is reported.
"""
import importlib
import math
import os
import random
import sys
import time
from math import factorial

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
L = importlib.import_module("N5-falsify_lib")
import numpy as np
import mpmath as mp

n = int(sys.argv[1]) if len(sys.argv) > 1 else 4
H = float(sys.argv[2]) if len(sys.argv) > 2 else -1.0
nstarts = int(sys.argv[3]) if len(sys.argv) > 3 else 400
seed = int(sys.argv[4]) if len(sys.argv) > 4 else 1
m = n - 1
rng = random.Random(100000 * n + int(round(1000 * H)) + seed)
nprng = np.random.default_rng(abs(100000 * n + int(round(1000 * H)) + seed))
t_start = time.time()
GAM = [[factorial(m) // (factorial(l) * factorial(l + k) * factorial(m - 2 * l - k)) for l in range((m - k) // 2 + 1)]
       for k in range(m + 1)]
from fractions import Fraction
H_exact = Fraction(str(H))                   # H is a short decimal; this exact value is used at high precision


# ---------------- double precision -----------------------------------------------------------------
def system_np(x):
    """x: complex array (n,). returns rho (complex (m,)), dE/dx, dE/dxbar (complex (m,n)), N (m,)"""
    s = (x * x.conjugate()).real
    A = H + 1.0 + s
    absA = abs(H + 1.0) + s
    absx = np.sqrt(s)
    E = np.empty(m, complex)
    Nk = np.empty(m)
    Dx = np.empty((m, n), complex)
    Db = np.empty((m, n), complex)
    for k in range(1, m + 1):
        P = np.zeros(n)
        dP = np.zeros(n)
        Pa = np.zeros(n)
        for l, g in enumerate(GAM[k]):
            e = m - 2 * l - k
            P += g * s ** l * A ** e
            Pa += g * s ** l * absA ** e
            if l > 0:
                dP += g * l * s ** (l - 1) * A ** e
            if e > 0:
                dP += g * e * s ** l * A ** (e - 1)
        xk1 = x ** (k - 1)
        xk = xk1 * x
        E[k - 1] = np.sum(xk * P)
        Nk[k - 1] = np.sum(absx ** k * Pa)
        Dx[k - 1] = k * xk1 * P + xk * dP * x.conjugate()
        Db[k - 1] = xk * dP * x
    return E, Nk, Dx, Db


def resid_np(x):
    E, Nk, Dx, Db = system_np(x)
    Nk = np.maximum(Nk, 1e-300)
    rho = E / Nk
    # real Jacobian wrt (u_j, v_j): d/du = Dx + Db, d/dv = i (Dx - Db)
    Ju = (Dx + Db) / Nk[:, None]
    Jv = 1j * (Dx - Db) / Nk[:, None]
    F = np.concatenate([rho.real, rho.imag])
    J = np.concatenate([np.concatenate([Ju.real, Jv.real], axis=1), np.concatenate([Ju.imag, Jv.imag], axis=1)], axis=0)
    return F, J


def solve_np(x0, maxit=400):
    x = x0.copy()
    F, J = resid_np(x)
    f = float(np.dot(F, F))
    mu = 1e-2
    for it in range(maxit):
        if f < 1e-28:
            break
        JJ = J.dot(J.T)
        try:
            y = np.linalg.solve(JJ + mu * np.eye(2 * m), F)
        except np.linalg.LinAlgError:
            mu *= 10
            continue
        d = -J.T.dot(y)
        xn = x + d[:n] + 1j * d[n:]
        Fn, Jn = resid_np(xn)
        fn = float(np.dot(Fn, Fn))
        if fn < f and np.all(np.isfinite(Fn)):
            x, F, J, f = xn, Fn, Jn, fn
            mu = max(mu * 0.3, 1e-14)
        else:
            mu *= 4
            if mu > 1e12:
                break
    return x, math.sqrt(f)


def elem_sym(xs, ctx_one):
    """elementary symmetric polynomials e_0..e_n of the list xs"""
    e = [ctx_one] + [0 * ctx_one] * len(xs)
    for xv in xs:
        for k in range(len(xs), 0, -1):
            e[k] = e[k] + e[k - 1] * xv
    return e


def defect_np(x):
    e = elem_sym(list(x), 1.0 + 0j)
    R = max(abs(v) for v in x)
    if R == 0:
        return float('inf')
    return max(abs(e[k]) / R ** k for k in range(1, n))


# ---------------- high precision -------------------------------------------------------------------
def system_mp(x, Hm):
    """x: list of mpc. returns rho list, J (mp.matrix 2m x 2n), max|rho|"""
    s = [mp.re(v * mp.conj(v)) for v in x]
    A = [Hm + 1 + sv for sv in s]
    E = []
    Nk = []
    Dx = []
    Db = []
    for k in range(1, m + 1):
        Ek = mp.mpc(0)
        Nn = mp.mpf(0)
        rowx = []
        rowb = []
        for j in range(n):
            P = mp.mpf(0)
            dP = mp.mpf(0)
            Pa = mp.mpf(0)
            for l, g in enumerate(GAM[k]):
                e = m - 2 * l - k
                P += g * s[j] ** l * A[j] ** e
                Pa += g * s[j] ** l * (abs(Hm + 1) + s[j]) ** e
                if l > 0:
                    dP += g * l * s[j] ** (l - 1) * A[j] ** e
                if e > 0:
                    dP += g * e * s[j] ** l * A[j] ** (e - 1)
            xk1 = x[j] ** (k - 1)
            xk = xk1 * x[j]
            Ek += xk * P
            Nn += abs(x[j]) ** k * Pa
            rowx.append(k * xk1 * P + xk * dP * mp.conj(x[j]))
            rowb.append(xk * dP * x[j])
        E.append(Ek)
        Nk.append(Nn)
        Dx.append(rowx)
        Db.append(rowb)
    rho = [E[k] / Nk[k] for k in range(m)]
    J = mp.matrix(2 * m, 2 * n)
    for k in range(m):
        for j in range(n):
            ju = (Dx[k][j] + Db[k][j]) / Nk[k]
            jv = 1j * (Dx[k][j] - Db[k][j]) / Nk[k]
            J[k, j] = mp.re(ju)
            J[k, n + j] = mp.re(jv)
            J[m + k, j] = mp.im(ju)
            J[m + k, n + j] = mp.im(jv)
    return rho, J, max(abs(r) for r in rho)


def polish_mp(x0, dps=50, maxit=200):
    mp.mp.dps = dps
    Hm = mp.mpf(H_exact.numerator) / H_exact.denominator
    x = [mp.mpc(complex(v)) if not isinstance(v, mp.mpc) else v for v in x0]
    rho, J, r = system_mp(x, Hm)
    mu = mp.mpf(0)
    hist = [r]
    for it in range(maxit):
        if r < mp.mpf(10) ** (-(dps - 8)):
            break
        F = mp.matrix([mp.re(v) for v in rho] + [mp.im(v) for v in rho])
        JJ = J * J.T
        ok = False
        for attempt in range(8):
            try:
                y = mp.lu_solve(JJ + (mu + r * r) * mp.eye(2 * m), F)
            except ZeroDivisionError:
                mu = max(mu * 10, mp.mpf(10) ** (-30))
                continue
            d = -(J.T * y)
            xn = [x[j] + mp.mpc(d[j], d[n + j]) for j in range(n)]
            rhon, Jn, rn = system_mp(xn, Hm)
            if rn < r:
                x, rho, J, r = xn, rhon, Jn, rn
                mu = mu / 4
                ok = True
                break
            mu = max(mu * 10, mp.mpf(10) ** (-12))
        hist.append(r)
        if not ok:
            break
    return x, r, hist


def direct_check_mp(x, dps=50):
    """max over k = 1..m of |k-th Fourier coefficient| / (0-th coefficient scale) of
       theta -> sum_j (H + |e^{i theta} - x_j|^2)^m, straight from the definition (DFT with 4m+4 points)."""
    mp.mp.dps = dps
    Hm = mp.mpf(H_exact.numerator) / H_exact.denominator
    Np = 4 * m + 4
    vals = []
    for q in range(Np):
        zq = mp.expj(2 * mp.pi * q / Np)
        vals.append(mp.fsum((Hm + abs(zq - xv) ** 2) ** m for xv in x))
    scale = mp.fsum(abs(v) for v in vals) / Np
    # also scale by the sum of |summands| to be safe
    scale2 = mp.fsum(mp.fsum(abs(Hm + abs(mp.expj(2 * mp.pi * q / Np) - xv) ** 2) ** m for xv in x) for q in range(Np)) / Np
    worst = mp.mpf(0)
    for k in range(1, m + 1):
        ck = mp.fsum(vals[q] * mp.expj(-2 * mp.pi * k * q / Np) for q in range(Np)) / Np
        worst = max(worst, abs(ck))
    return worst / scale2


def defect_mp(x):
    e = elem_sym(list(x), mp.mpc(1))
    R = max(abs(v) for v in x)
    if R == 0:
        return mp.inf
    return max(abs(e[k]) / R ** k for k in range(1, n))


# ---------------- starting points -------------------------------------------------------------------
def logu(a, b):
    return math.exp(rng.uniform(math.log(a), math.log(b)))


h = math.sqrt(-H) if H < 0 else 0.0
Rspecial = math.sqrt(-1 - H) if H < -1 else None


def start(kind):
    if kind == 'random':
        r = np.array([logu(0.05, 20) for _ in range(n)])
        t = np.array([rng.uniform(0, 2 * math.pi) for _ in range(n)])
    elif kind == 'narrow':
        r0 = logu(0.1, 8)
        r = np.array([r0 * math.exp(rng.uniform(-0.4, 0.4)) for _ in range(n)])
        t = np.array([rng.uniform(0, 2 * math.pi) for _ in range(n)])
    elif kind == 'unit':                 # radii near 1: for -1 <= H < 0 the non-admissible zone |r-1| < sqrt(-H)
        w = max(h, 0.3)
        r = np.array([max(1e-3, 1 + rng.uniform(-w, w)) for _ in range(n)])
        t = np.array([rng.uniform(0, 2 * math.pi) for _ in range(n)])
    elif kind == 'withzero':             # one or two points close to the origin
        r = np.array([logu(0.05, 20) for _ in range(n)])
        for j in range(rng.choice([1, 2])):
            r[j] = logu(1e-6, 1e-2)
        t = np.array([rng.uniform(0, 2 * math.pi) for _ in range(n)])
    elif kind == 'coincident':           # two (nearly) coincident points
        r = np.array([logu(0.05, 20) for _ in range(n)])
        t = np.array([rng.uniform(0, 2 * math.pi) for _ in range(n)])
        r[1] = r[0] * (1 + rng.uniform(-1e-3, 1e-3))
        t[1] = t[0] + rng.uniform(-1e-3, 1e-3)
    elif kind == 'antipodal':            # pairs +-x (the structure of the solutions for H < -1), random radii
        r = np.empty(n)
        t = np.empty(n)
        for j in range(0, n, 2):
            rj = logu(0.05, 20)
            tj = rng.uniform(0, 2 * math.pi)
            r[j], t[j] = rj, tj
            if j + 1 < n:
                r[j + 1] = rj * math.exp(rng.uniform(-0.05, 0.05))
                t[j + 1] = tj + math.pi + rng.uniform(-0.05, 0.05)
    elif kind == 'flipped':              # regular n-gon with some vertices negated, perturbed
        r0 = logu(0.1, 8)
        t0 = rng.uniform(0, 2 * math.pi)
        r = np.array([r0 * math.exp(rng.uniform(-0.1, 0.1)) for _ in range(n)])
        t = np.array([t0 + 2 * math.pi * j / n + rng.uniform(-0.1, 0.1) for j in range(n)])
        for j in rng.sample(range(n), rng.choice([1, 2]) if n > 3 else 1):
            t[j] += math.pi
    elif kind == 'twoscale':             # two groups of points at different scales
        r1, r2 = logu(0.05, 1), logu(1, 20)
        r = np.array([r1 if j < n // 2 else r2 for j in range(n)]) * np.array([math.exp(rng.uniform(-0.2, 0.2)) for _ in range(n)])
        t = np.array([rng.uniform(0, 2 * math.pi) for _ in range(n)])
    return r * np.exp(1j * t)


KINDS = ['random', 'narrow', 'unit', 'withzero', 'coincident', 'antipodal', 'flipped', 'twoscale']
tally = {k: dict(starts=0, poly=0, nonpoly=0, noconv=0) for k in KINDS}
candidates = []
polys = []
minres_noconv = float('inf')
for i in range(nstarts):
    kind = KINDS[i % len(KINDS)]
    x0 = start(kind)
    x, res = solve_np(x0)
    tally[kind]['starts'] += 1
    if res < 1e-9 and max(abs(x)) > 0:
        d = defect_np(x)
        if d < 1e-7:
            tally[kind]['poly'] += 1
            polys.append((x, res, d))
        else:
            tally[kind]['nonpoly'] += 1
            candidates.append((x, res, d, kind))
    else:
        tally[kind]['noconv'] += 1
        minres_noconv = min(minres_noconv, res)

print("n = %d, H = %s: %d starts (double precision Levenberg-Marquardt), %.1f s" % (n, H, nstarts, time.time() - t_start))
print("  kind        starts  -> polygon   non-polygon candidate   not converged (residual >= 1e-9)")
for k in KINDS:
    t = tally[k]
    print("  %-10s  %5d     %5d      %5d                    %5d" % (k, t['starts'], t['poly'], t['nonpoly'], t['noconv']))
print("  smallest residual among the non-converged runs: %.3e" % minres_noconv)

# ---- polish a sample of the polygons (control of the high precision code) ---------------------------
# the three first ones and the three with the largest defect in double precision
if polys:
    print("  runs classified as polygons (defect < 1e-7 in double precision): largest defect %.3e, largest residual %.3e"
          % (max(d for _, _, d in polys), max(r for _, r, _ in polys)))
samp = polys[:3] + sorted(polys[3:], key=lambda t: -t[2])[:3]
worst_r = mp.mpf(0)
worst_d = mp.mpf(0)
worst_dir = mp.mpf(0)
radii = []
for x, res, d in samp:
    xp, r, hist = polish_mp(list(x), dps=50)
    worst_r = max(worst_r, r)
    worst_d = max(worst_d, defect_mp(xp))
    worst_dir = max(worst_dir, direct_check_mp(xp))
    radii.append(float(abs(xp[0])))
if samp:
    print("  polygons: %d polished with 50 digits: max residual %s, max polygon defect %s, max Fourier coefficient (definition) %s; radii %s"
          % (len(samp), mp.nstr(worst_r, 3), mp.nstr(worst_d, 3), mp.nstr(worst_dir, 3), ", ".join("%.4g" % r for r in radii)))
if polys:
    rr = [float(np.mean(np.abs(x))) for x, _, _ in polys]
    print("  radii of the polygons found: min %.4g, max %.4g" % (min(rr), max(rr)))

# ---- the non-polygon candidates: polish with 50 digits -----------------------------------------------
true_nonpoly = []
became_poly = 0
not_solution = 0
for x, res, d, kind in candidates:
    xp, r, hist = polish_mp(list(x), dps=50)
    dm = defect_mp(xp)
    if r < mp.mpf(10) ** (-20):
        if dm < mp.mpf(10) ** (-15):
            became_poly += 1
        else:
            true_nonpoly.append((xp, r, dm, kind))
    else:
        not_solution += 1
print("  non-polygon candidates: %d ; after polishing with 50 digits: %d are polygons, %d are not solutions (residual >= 1e-20), %d are NON-POLYGONAL SOLUTIONS"
      % (len(candidates), became_poly, not_solution, len(true_nonpoly)))

described = 0
other = 0
shown = 0
for xp, r, dm, kind in true_nonpoly:
    # doubled precision
    x2, r2, hist2 = polish_mp(xp, dps=100)
    d2 = defect_mp(x2)
    dchk = direct_check_mp(x2, dps=100)
    mp.mp.dps = 30
    rad = [abs(v) for v in x2]
    is_described = False
    if Rspecial is not None:
        on_circle = max(abs(rv - mp.sqrt(-1 - mp.mpf(H_exact.numerator) / H_exact.denominator)) for rv in rad) < mp.mpf(10) ** (-20)
        if on_circle:
            if n % 2 == 0:
                # n/2 pairs +-x : the multiset is invariant under x -> -x
                rem = list(x2)
                okp = True
                while rem:
                    v = rem.pop()
                    jbest = min(range(len(rem)), key=lambda j: abs(rem[j] + v)) if rem else None
                    if jbest is None or abs(rem[jbest] + v) > mp.mpf(10) ** (-20):
                        okp = False
                        break
                    rem.pop(jbest)
                is_described = okp
            else:
                # x_j^2 are the squares of the vertices of a regular n-gon: the points +-x_j, i.e. x_j^(2n) all equal
                # and the 2n-th powers agree; described solutions: regular n-gon with some vertices negated
                w = [v ** n for v in x2]
                # after negating suitable vertices all x_j^n are equal: so x_j^n = +-c
                c = w[0]
                same = all(min(abs(wv - c), abs(wv + c)) < mp.mpf(10) ** (-18) * abs(c) for wv in w)
                # and the points +-x_j must be 2n distinct directions n of which form the n-gon
                sq = [v * v for v in x2]
                dist = min(abs(sq[i] - sq[j]) for i in range(n) for j in range(i)) > mp.mpf(10) ** (-10)
                is_described = same and dist
    if is_described:
        described += 1
    else:
        other += 1
    if shown < 6:
        shown += 1
        print("    solution (start kind %s): residual (100 digits) %s, polygon defect %s, Fourier coefficients from the definition %s, %s"
              % (kind, mp.nstr(r2, 3), mp.nstr(d2, 6), mp.nstr(dchk, 3),
                 "of the type described in Proposition prop:negative(i)" if is_described else "NOT of the described type"))
        print("      radii: " + ", ".join(mp.nstr(rv, 12) for rv in rad) + " ; arguments/pi: " + ", ".join(mp.nstr(mp.arg(v) / mp.pi, 8) for v in x2))
if true_nonpoly:
    print("  NON-POLYGONAL SOLUTIONS: %d of the type of Proposition prop:negative(i), %d others" % (described, other))
    if H >= -1:
        print("  *** POTENTIAL COUNTEREXAMPLE for H >= -1 ***")
else:
    print("  no non-polygonal solution found")
# ---- H < -1: the explicit solutions of Proposition prop:negative(i) -----------------------------------
if H < -1:
    mp.mp.dps = 50
    Hm = mp.mpf(H_exact.numerator) / H_exact.denominator
    Rm = mp.sqrt(-1 - Hm)
    print("  explicit configurations of Proposition prop:negative(i) (R = sqrt(-1-H) = %s):" % mp.nstr(Rm, 12))
    for trial in range(3):
        if n % 2 == 0:
            ang = [mp.mpf(rng.uniform(0, 2 * math.pi)) for _ in range(n // 2)]
            xs = []
            for al in ang:
                xs += [Rm * mp.expj(al), -Rm * mp.expj(al)]
            label = "n/2 pairs +-x on |x| = R with random directions"
        else:
            phi = mp.mpf(rng.uniform(0, 2 * math.pi))
            xs = [Rm * mp.expj(phi + 2 * mp.pi * j / n) for j in range(n)]
            neg = [0] if trial < 2 else [0, 2]
            for j in neg:
                xs[j] = -xs[j]
            label = "regular n-gon of radius R with %d vertex(es) negated" % len(neg)
        rho, Jm, r = system_mp(xs, Hm)
        dchk = direct_check_mp(xs, dps=50)
        dfc = defect_mp(xs)
        # rank of the Jacobian (double precision singular values)
        Jn = np.array([[float(Jm[i, j]) for j in range(2 * n)] for i in range(2 * m)])
        sv = np.linalg.svd(Jn, compute_uv=False)
        rank = int(np.sum(sv > 1e-9 * sv[0]))
        # solver started from a perturbed copy (relative perturbation 1e-3) in double precision, then 50 digits
        x0 = np.array([complex(v) for v in xs]) * (1 + 1e-3 * (nprng.standard_normal(n) + 1j * nprng.standard_normal(n)))
        xd, resd = solve_np(x0)
        xp, rp, hist = polish_mp(list(xd), dps=50)
        dist = max(abs(xp[j] - xs[j]) for j in range(n))
        radp = [abs(v) for v in xp]
        onR = max(abs(rv - Rm) for rv in radp)
        print("    %s: residual %s, Fourier coefficients from the definition %s, polygon defect %s, rank of the Jacobian %d (of %d)"
              % (label, mp.nstr(r, 3), mp.nstr(dchk, 3), mp.nstr(dfc, 5), rank, 2 * m))
        print("      solver started at relative distance 1e-3: residual %s after polishing, polygon defect %s, distance to the explicit solution %s, max | |x_j| - R | = %s"
              % (mp.nstr(rp, 3), mp.nstr(defect_mp(xp), 5), mp.nstr(dist, 3), mp.nstr(onR, 3)))
print("  total time %.1f s" % (time.time() - t_start))

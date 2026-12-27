"""R09-topneg-falsify, part 5: shifts H < -1 (sharpness), which is at the same
time the positive control of the searches of parts 1 and 2.

usage:  python3 R09-topneg-falsify_5_sharpness.py explicit
        python3 R09-topneg-falsify_5_sharpness.py scan n H [Nstart] [seed] [t1 t2 ...]
        python3 R09-topneg-falsify_5_sharpness.py explore n H Nstart seed
        python3 R09-topneg-falsify_5_sharpness.py square n s Nstart seed beta1 beta2 ...

"explicit": the points of the proof of Proposition prop:negative (i), n = 3..8,
     H = -1.001, -1.01, -1.1, -2:  E_k(x;H) by the definition (Fourier
     coefficients of the sum, 60 digits, not through the gamma's), their norm,
     and, for H = -2 (R = 1) and even n, in exact rational arithmetic.
"scan": for the norms rho = t*sqrt(n(-1-H)) search ALL zeros of E(.;H) on the
     sphere |x| = rho modulo rotation, permutation and complex conjugation (the
     solver of parts 1 and 2, on the general system); compute for every orbit
     the number of labelled classes and the index (sign of the real determinant
     of the intrinsic derivative with the complex orientations).  If all zeros
     were found and are nondegenerate, the sum of the indices is the Euler
     number (n-1)!.  This is a completeness check of the solver.
"explore": random norms; prints the range of norms at which zeros that are not
     regular n-gons were found.
"square": the same count for the systems Psi(.;beta,s) of Section 9.6, for real
     beta also outside [0,1]; s = 1 is the limit H -> -1, |x| -> 0.  Control of
     part 2.  (For H < -1 and |x| = t sqrt(n(-1-H)) one has beta = 1/(1-n t^2).)
"""
import os
for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS", "MKL_NUM_THREADS"):
    os.environ.setdefault(_v, "1")
import importlib.util
import itertools
import math
import sys
import time
from fractions import Fraction

import numpy as np
import mpmath as mp

HERE = os.path.dirname(os.path.abspath(__file__))
spec = importlib.util.spec_from_file_location("r09lib", os.path.join(HERE, "R09-topneg-falsify_lib.py"))
L = importlib.util.module_from_spec(spec)
spec.loader.exec_module(L)


def fourier_E(x, H, n):
    """(-1)^k times the coefficient of exp(-ik theta) of the sum, k=1..m, by a
    discrete Fourier transform with M > 2m nodes (exact for a trigonometric
    polynomial of degree <= m up to rounding); mpmath."""
    m = n - 1
    M = 2 * m + 3
    z = [mp.expjpi(mp.mpf(2 * q) / M) for q in range(M)]
    f = [mp.fsum((H + abs(zq - xj) ** 2) ** m for xj in x) for zq in z]
    # size for the normalisation: sum of the absolute values of the summands
    # (the sum itself vanishes identically for the pairs with even n)
    size = max(mp.fsum(abs(H + abs(zq - xj) ** 2) ** m for xj in x) for zq in z)
    out = []
    for k in range(1, m + 1):
        out.append((-1) ** k * mp.fsum(f[q] * z[(q * k) % M] for q in range(M)) / M)
    return out, size


def gen_system(n, h1, rho2):
    """parameters of  F_k(a) = E_k(rho a; H)/rho^k,  h1 = 1+H (any real number),
    rho2 = rho^2 (arrays)."""
    rho2 = np.asarray(rho2, dtype=float).reshape(-1)
    W = {(k, l): rho2 ** l for (k, l, e, g, lk) in L.gamma_table(n)}
    return np.full(rho2.shape, float(h1)), rho2, W


def gen_scale(n, h1, rho2):
    """1/(natural size of F_k):  sum_l gamma tau^l rho^{2l} (|h1|+rho^2 tau)^e at
    tau = 1/n, times n^(-k/2)."""
    rho2 = np.asarray(rho2, dtype=float).reshape(-1)
    m = n - 1
    G = np.zeros((rho2.shape[0], m))
    for (k, l, e, g, lk) in L.gamma_table(n):
        G[:, k - 1] += g * (rho2 / n) ** l * (abs(h1) + rho2 / n) ** e
    return n ** (np.arange(1, m + 1) / 2.0)[None, :] / G


def solve_general(n, P, Q, W, rs, a0, maxit=400):
    fun = L.make_fun_general(n, P, Q, W, sphere_r2=1.0, rs=rs)
    u, res, its, lam = L.lm_solve(fun, L.to_u(a0), maxit=maxit, ftol=2e-14)
    return L.to_a(u), res, lam


def solve_on_sphere(n, h1, rho2, a0, maxit=400):
    """zeros of E(.;H) on spheres; rho2 per start.  Returns a, residual, lam."""
    P, Q, W = gen_system(n, h1, rho2)
    return solve_general(n, P, Q, W, gen_scale(n, h1, rho2), a0, maxit)


def psi_system(n, beta, s, N):
    """Psi(.;beta,s) for arbitrary real beta, s in [0,1], as a general system."""
    W = {(k, l): np.full(N, s ** l * (1.0 - s) ** (lk - l)) for (k, l, e, g, lk) in L.gamma_table(n)}
    m = n - 1
    G = np.zeros(m)
    for (k, l, e, g, lk) in L.gamma_table(n):
        G[k - 1] += g * s ** l * (1.0 - s) ** (lk - l) * n ** (-float(l)) * (abs(beta) + abs(1 - beta) / n) ** e
    rs = np.tile(n ** (np.arange(1, m + 1) / 2.0) / G, (N, 1))
    return np.full(N, float(beta)), np.full(N, 1.0 - beta), W, rs


def det_general(a, n, P, Q, W, rs):
    """sign-carrying normalised determinant of the restriction of dF(a) to the
    complex orthogonal complement of C a (complex orientations), and the
    smallest/largest singular value of the row-scaled matrix.  P, Q numbers,
    W dict of numbers, rs (m,)."""
    Wc = {key: np.array([[float(v)]]) for key, v in W.items()}
    F, A, B = L.eval_general(a[None, :], np.array([[float(P)]]), np.array([[float(Q)]]), Wc, n)
    A = A[0] * rs[:, None]
    B = B[0] * rs[:, None]
    # unitary basis of (C a)^perp from the SVD of the row conj(a)
    _, _, Vh = np.linalg.svd(np.conj(a)[None, :])
    basis = np.conj(Vh[1:])                      # rows: vectors v with <v,a> = 0
    m = n - 1
    M = np.zeros((2 * m, 2 * m))
    for l in range(m):
        for c, v in enumerate((basis[l], 1j * basis[l])):
            assert abs(np.vdot(a, v)) < 1e-9
            d = A @ v + B @ np.conj(v)
            M[0::2, 2 * l + c] = d.real
            M[1::2, 2 * l + c] = d.imag
    sv = np.linalg.svd(M, compute_uv=False)
    return np.linalg.det(M), sv[-1], sv[0]


def intrinsic_det(a, n, h1, rho2):
    P, Q, W = gen_system(n, h1, [rho2])
    return det_general(a, n, P[0], Q[0], {key: v[0] for key, v in W.items()}, gen_scale(n, h1, [rho2])[0])


_GROUP = {}


def images(a, n):
    """all images of a under S_n x {1, conj} as rows, as an array (2 n!, n)."""
    if n not in _GROUP:
        _GROUP[n] = np.array(list(itertools.permutations(range(n))))
    im = a[_GROUP[n]]
    return np.concatenate([im, np.conj(im)], axis=0)


def orbits(zs, n, tol=1e-6):
    """representatives of the orbits of the unit vectors zs under
    S_n x O(2); returns list of [a, multiplicity found, orbit size mod rotation]."""
    reps = []
    # invariants for a quick preselection
    def inv(a):
        d = np.abs(a[:, None] - a[None, :])
        return np.concatenate([np.sort(np.abs(a)), np.sort(d[np.triu_indices(n, 1)])])
    for a in zs:
        ia = inv(a)
        for r in reps:
            if np.abs(r[3] - ia).max() < tol:
                r[1] += 1
                break
        else:
            im = images(a, n)
            stab = int((np.abs(im @ np.conj(a)) > 1 - 1e-10).sum())
            size = 2 * math.factorial(n) // stab
            assert size * stab == 2 * math.factorial(n)
            reps.append([a, 1, size, ia])
    return [(r[0], r[1], r[2]) for r in reps]


def describe(a):
    """moduli and angles (in units of 2 pi / 360) of a point, rotated so that
    the largest entry is positive, sorted by angle."""
    i = int(np.abs(a).argmax())
    b = a * np.exp(-1j * np.angle(a[i]))
    ang = np.mod(np.degrees(np.angle(b)) + 1e-9, 360.0)
    o = np.argsort(ang)
    return np.abs(b[o]), ang[o]


def explicit():
    mp.mp.dps = 60
    print("(a) the points of the proof of Proposition prop:negative (i); E_k from the definition, 60 digits")
    rng = np.random.default_rng(5)
    for n in range(3, 9):
        for Hs in ("-1.001", "-1.01", "-1.1", "-2"):
            H = mp.mpf(Hs)
            R = mp.sqrt(-1 - H)
            pts = {}
            om = [mp.expjpi(mp.mpf(2 * j) / n) for j in range(n)]
            if n % 2 == 0:
                pts["pairs, all equal"] = [R * (-1) ** j for j in range(n)]
                th = [mp.mpf(float(v)) for v in rng.uniform(0, 2 * np.pi, n // 2)]
                pts["pairs, random arguments"] = [sg * R * mp.expj(t) for t in th for sg in (1, -1)]
            else:
                x = [R * w for w in om]
                x[0] = -x[0]
                pts["regular n-gon, x_1 -> -x_1"] = x
            for name, x in pts.items():
                E, big = fourier_E(x, H, n)
                nrm2 = mp.fsum(abs(z) ** 2 for z in x)
                a = [z / mp.sqrt(nrm2) for z in x]
                d = L.mp_dist_regular_sphere(a) if n <= 7 else None
                ps = L.mp_power_sum_defect(a)
                rel = max(abs(e) for e in E) / big
                print("  n=%d H=%-6s %-28s max|E_k|/max(sum of |summands|) = %s ; |x|^2 - n(-1-H) = %s ; dist(a,R_n cap S) = %s ; power-sum defect %s"
                      % (n, Hs, name, mp.nstr(rel, 3), mp.nstr(nrm2 - n * (-1 - H), 3),
                         mp.nstr(d, 6) if d is not None else "-", mp.nstr(ps, 6)))
    # exact: H = -2, R = 1, even n, points +-1 and +-(3+4i)/5
    print("    exact rational arithmetic, H = -2 (R = 1), pairs +-1 and +-(3+4i)/5:")
    for n in (4, 6, 8, 10):
        m = n - 1
        u = (Fraction(3, 5), Fraction(4, 5))
        x = []
        for i in range(n // 2):
            v = (Fraction(1), Fraction(0)) if i % 2 == 0 else u
            x += [v, (-v[0], -v[1])]
        allzero = True
        for k in range(1, m + 1):
            tr, ti = Fraction(0), Fraction(0)
            for (re, im) in x:
                t = re * re + im * im
                G = sum(Fraction(g) * t ** l * (-1 + t) ** e for (kk, l, e, g, lk) in L.gamma_table(n) if kk == k)
                pr, pi_ = Fraction(1), Fraction(0)
                for _ in range(k):
                    pr, pi_ = pr * re - pi_ * im, pr * im + pi_ * re
                tr += pr * G
                ti += pi_ * G
            allzero &= (tr == 0 and ti == 0)
        print("      n=%d: E_1 = ... = E_%d = 0 exactly: %s" % (n, m, allzero))


def scan(n, H, Nst, seed, ts):
    h1 = float(Fraction(H) + 1) if isinstance(H, str) else H + 1.0
    kap = -h1
    rng = np.random.default_rng(seed)
    print("(b) n = %d, H = %s, %d starts per norm (seed %d); rho = t sqrt(n(-1-H)); Euler number (n-1)! = %d"
          % (n, H, Nst, seed, math.factorial(n - 1)))
    for t in ts:
        t0 = time.time()
        rho2 = t * t * n * abs(kap)
        a0 = []
        per = Nst // 12 + 1
        for lab, x in L.gen_starts_x(rng, n, 0.5, per):
            keep = np.linalg.norm(x, axis=1) > 1e-9
            a0.append(x[keep] / np.linalg.norm(x[keep], axis=1, keepdims=True))
        k_ = sum(b.shape[0] for b in a0)
        if k_ < Nst:
            a0.append(L.random_sphere(rng, Nst - k_, n))
        a0 = np.concatenate(a0, axis=0)[:max(Nst, k_)]
        N = a0.shape[0]
        a, res, lam = solve_on_sphere(n, h1, np.full(N, rho2), a0)
        conv = res < 1e-12
        d = L.dist_regular(a)[1]
        reg = conv & (d < 1e-7)
        non = conv & ~reg
        orb = orbits(list(a[non]), n) if non.any() else []
        # regular n-gons
        areg = np.exp(2j * np.pi * np.arange(n) / n) / np.sqrt(n)
        dr, smin, smax = intrinsic_det(areg, n, h1, rho2)
        tot = math.factorial(n - 1) * int(np.sign(dr))
        degenerate = smin / smax < 1e-7
        infos = []
        for (b, cnt, size) in orb:
            db, sm, sx = intrinsic_det(b, n, h1, rho2)
            tot += size * int(np.sign(db))
            if sm / sx < 1e-6:
                degenerate = True
            infos.append((size, int(np.sign(db)), sm / sx, cnt, b))
        nnon = sum(i[0] for i in infos)
        print("  t = %-8.5g conv %d/%d; regular %d; NOT regular %d in %d orbits = %d labelled classes; index of the regular ones %+d; sum of all indices %+d%s  (%.1f s)"
              % (t, conv.sum(), N, reg.sum(), non.sum(), len(orb), nnon, int(np.sign(dr)), tot,
                 "  [degenerate zeros present]" if degenerate else "", time.time() - t0))
        infos.sort(key=lambda i: -i[3])
        for (size, ind, cond, cnt, b) in infos[:6]:
            mo, an = describe(b)
            print("        orbit of %d classes, index %+d, sigma_min/sigma_max %.1e, found %d times: |x_j|/sqrt(-1-H) = %s, arg = %s"
                  % (size, ind, cond, cnt, np.array2string(mo * t * np.sqrt(n), precision=5, suppress_small=True),
                     np.array2string(an, precision=3, suppress_small=True)))


def explore(n, H, Nst, seed):
    h1 = float(Fraction(H) + 1) if isinstance(H, str) else H + 1.0
    kap = -h1
    rng = np.random.default_rng(seed)
    t0 = time.time()
    lt = rng.uniform(np.log(0.05), np.log(30.0), Nst)
    rho2 = np.exp(2 * lt) * n * kap
    a0 = L.random_sphere(rng, Nst, n)
    a, res, lam = solve_on_sphere(n, h1, rho2, a0)
    conv = res < 1e-12
    d = L.dist_regular(a)[1]
    reg = conv & (d < 1e-7)
    non = conv & ~reg
    t = np.exp(lt)
    print("(c) n = %d, H = %s: %d starts with t = |x|/sqrt(n(-1-H)) log-uniform in [0.05,30]: converged %d (regular %d, NOT regular %d)"
          % (n, H, Nst, conv.sum(), reg.sum(), non.sum()))
    if non.any():
        print("    zeros that are not regular n-gons: t between %.5f and %.5f, i.e. |x| between %.5g and %.5g"
              % (t[non].min(), t[non].max(), np.sqrt(rho2[non].min()), np.sqrt(rho2[non].max())))
        edges = np.exp(np.linspace(np.log(0.05), np.log(30.0), 33))
        line = "    share of non-regular zeros among the converged runs by t: "
        for lo, hi in zip(edges[:-1], edges[1:]):
            sel = (t >= lo) & (t < hi)
            if (non & sel).any():
                line += "[%.3g,%.3g): %.3f  " % (lo, hi, (non & sel).sum() / max(1, (conv & sel).sum()))
        print(line)
    print("    (%.1f s)" % (time.time() - t0))


def square(n, sval, Nst, seed, betas):
    """zeros of Psi(.;beta,s) on S for given s and a list of real beta (also
    outside [0,1]); index count as in scan()."""
    rng = np.random.default_rng(seed)
    print("(d) n = %d, s = %g, %d starts per beta (seed %d): zeros of Psi(.;beta,s) on S; Euler number %d"
          % (n, sval, Nst, seed, math.factorial(n - 1)))
    for beta in betas:
        t0 = time.time()
        a0 = [L.random_sphere(rng, Nst // 2, n)]
        for lab, x in L.gen_starts_x(rng, n, 0.5, Nst // 18 + 1):
            x = x[np.linalg.norm(x, axis=1) > 1e-9]
            a0.append(x / np.linalg.norm(x, axis=1, keepdims=True))
        a0 = np.concatenate(a0, axis=0)
        N = a0.shape[0]
        P, Q, W, rs = psi_system(n, beta, sval, N)
        a, res, lam = solve_general(n, P, Q, W, rs, a0)
        conv = res < 1e-12
        d = L.dist_regular(a)[1]
        reg = conv & (d < 1e-7)
        non = conv & ~reg
        orb = orbits(list(a[non]), n) if non.any() else []
        W1 = {key: v[0] for key, v in W.items()}
        areg = np.exp(2j * np.pi * np.arange(n) / n) / np.sqrt(n)
        dr, smin, smax = det_general(areg, n, P[0], Q[0], W1, rs[0])
        tot = math.factorial(n - 1) * int(np.sign(dr))
        info = []
        for (b, cnt, size) in orb:
            db, sm, sx = det_general(b, n, P[0], Q[0], W1, rs[0])
            tot += size * int(np.sign(db))
            info.append("%d classes (%+d, sigma ratio %.0e, found %d)" % (size, int(np.sign(db)), sm / sx, cnt))
        print("  beta = %-8.4g conv %d/%d; regular %d (index %+d); NOT regular %d: %s; sum of all indices %+d; smallest residual of the others %.2e  (%.1f s)"
              % (beta, conv.sum(), N, reg.sum(), int(np.sign(dr)), non.sum(), "; ".join(info[:9]) if info else "-", tot,
                 res[~conv].min() if (~conv).any() else float("nan"), time.time() - t0))


if __name__ == "__main__":
    mode = sys.argv[1] if len(sys.argv) > 1 else "explicit"
    if mode == "explicit":
        explicit()
    elif mode == "scan":
        n_ = int(sys.argv[2]); H_ = sys.argv[3]
        Nst_ = int(sys.argv[4]) if len(sys.argv) > 4 else 2000
        seed_ = int(sys.argv[5]) if len(sys.argv) > 5 else 5000 + n_
        ts_ = [float(v) for v in sys.argv[6:]] or [0.3, 0.5, 0.7, 0.8, 0.9, 0.95, 1.0, 1.05, 1.1, 1.2, 1.35, 1.5, 1.7, 2.0, 2.5, 3.0]
        scan(n_, H_, Nst_, seed_, ts_)
    elif mode == "square":
        square(int(sys.argv[2]), float(sys.argv[3]), int(sys.argv[4]), int(sys.argv[5]), [float(v) for v in sys.argv[6:]])
    else:
        explore(int(sys.argv[2]), sys.argv[3], int(sys.argv[4]), int(sys.argv[5]))

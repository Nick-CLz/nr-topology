#!/usr/bin/env python3
"""Referee R2-limits-transfer -- tests of the STATEMENTS of Theorems A, B (and of Corollary cor:606 for tiny n),
independent of the proofs in the paper.

  (a) EXACT (sympy, rational arithmetic + Sturm sequences + mpmath interval arithmetic), n = 3:
      Theorem A:  all real solutions of S_inf with a_1 = 1 (w.l.o.g. by relabelling, rotation, scaling),
                  a_2 = x + i y, a_3 = u + i v.  Method: for each variable the eliminant (lex Groebner basis)
                  is a univariate polynomial over Q; its real roots are isolated exactly; every real solution
                  lies in a product of isolating intervals; each such box is either excluded by interval
                  evaluation of the equations or contains one of the two labelled regular triangles.
      Theorem B:  the same for S_alpha, alpha in {1, 3}, on the slices x_1 = t, t in {1/3, 1, 5/2}.
                  (For n = 3 the shifted system (eq:Ek) IS S_alpha with alpha = H + 1, because eq:fk has only
                  the term b = 0; so this is also a check of NR(3, H) for H = 0 and H = 2 on these slices.)
  (b) FLOAT ONLY (scipy least_squares, multi-start; 120 starts for S_inf, 60 per case otherwise): search for
      solutions of S_inf (n = 3..7), of S_alpha (alpha = 1, n = 3..6, three norms) and of the shifted system
      (n = 4, 5; H in {0, 2}; three norms);
      every converged solution is classified as regular n-gon or not.  Starts: random Gaussian, plus
      structured starts (nested polygons, clusters, points near 0).
  (c) mpmath, 50 digits: the pair identity of Proposition prop:criterion in its general form (valid for ANY
      configuration, with the residuals E_k on the right):
        2 sum_{pairs in N} phi_m(r_i) phi_m(r_j) V_phi(r_i, r_j, th_i - th_j)
          = -(n - n') sum_{i in N} phi_m(r_i)^2 + 2 sum_{i in N} sum_k c_k phi_m(r_i)^2/phi_k(r_i) Re(e^{-i k th_i} E_k),
      for the three radial systems (S_inf, S_alpha, f at shift H), with some points at the origin.
  (d) mpmath, 50 digits: orthogonal-polynomial reformulation.  For random distinct points the S_inf residuals
      equal the inner products <z^m, z^{m-k}> in l^2 of the points, and the monic orthogonal polynomial of
      degree n-1 is z^{n-1} for the regular n-gon but not for a perturbed one.
"""
import os
import sys
import time
import random
import itertools

import mpmath as mp
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, '..'))

FAIL = []


def check(cond, msg):
    if not cond:
        FAIL.append(msg)
        print("   *** FAIL:", msg)


# ----------------------------------------------------------------------------------------------- (a) exact
def exact_real_solutions(eqs, vars_, known, label):
    """All real solutions of a zero-dimensional polynomial system over Q, by eliminants + interval exclusion.
    known: list of exact solutions (tuples of sympy numbers).  Returns (number of surviving boxes, ok)."""
    import sympy as sp
    iso = {}
    degs = {}
    for z in vars_:
        order = [w for w in vars_ if w != z] + [z]
        G = sp.groebner(eqs, *order, order='lex')
        uni = [g for g in G.exprs if g.free_symbols <= {z} and g.free_symbols]
        if not uni:
            return None, False, f"no univariate eliminant in {z} (ideal not zero-dimensional?)"
        p = sp.Poly(uni[-1], z)
        degs[z] = (p.degree(), p.count_roots())
        ivs = p.intervals(eps=sp.Rational(1, 10 ** 40))          # isolating intervals of the distinct real roots
        iso[z] = [iv for (iv, mult) in ivs]
        assert len(iso[z]) == sp.Poly(sp.sqf_part(p.as_expr()), z).count_roots()
    old = mp.iv.dps
    mp.iv.dps = 50

    def iv_eval(e, box):
        # evaluate polynomial e on an interval box with mpmath.iv
        poly = sp.Poly(e, *vars_)
        tot = mp.iv.mpf(0)
        for mon, coeff in poly.terms():
            term = mp.iv.mpf(int(coeff.p)) / mp.iv.mpf(int(coeff.q))
            for b, ex in zip(box, mon):
                if ex:
                    term = term * b ** ex
            tot = tot + term
        return tot

    survivors = []
    nboxes = 0
    for combo in itertools.product(*[iso[z] for z in vars_]):
        nboxes += 1
        # outward-rounded enclosures of the rational isolating intervals
        box = [mp.iv.mpf([(mp.iv.mpf(int(a.p)) / mp.iv.mpf(int(a.q))).a, (mp.iv.mpf(int(b.p)) / mp.iv.mpf(int(b.q))).b])
               for (a, b) in combo]
        excluded = False
        for e in eqs:
            val = iv_eval(e, box)
            if not (val.a <= 0 <= val.b):
                excluded = True
                break
        if not excluded:
            survivors.append(combo)
    # each surviving box must contain exactly one known solution, and each known solution must be found
    ok = True
    matched = set()
    for combo in survivors:
        hit = None
        for idx, sol in enumerate(known):
            if all(a <= s <= b for (a, b), s in zip(combo, sol)):
                hit = idx
        if hit is None:
            ok = False
        else:
            matched.add(hit)
    ok &= (len(matched) == len(known)) and (len(survivors) == len(known))
    # known solutions satisfy the equations exactly
    import sympy as sp2
    for sol in known:
        for e in eqs:
            ok &= sp2.simplify(e.subs(dict(zip(vars_, sol)))) == 0
    mp.iv.dps = old
    info = ", ".join(f"{z}: deg {degs[z][0]}, {len(iso[z])} real root(s)" for z in vars_)
    return (nboxes, len(survivors)), ok, info


def part_a():
    import sympy as sp
    print("== (a) EXACT, n = 3: all real solutions of S_inf (a_1 = 1) and of S_alpha on slices x_1 = t ==")
    x, y, u, v = sp.symbols('x y u v', real=True)
    vars_ = [x, y, u, v]
    s3 = sp.sqrt(3)
    t0 = time.time()
    # S_inf, n = 3, m = 2:  k = 1: sum a |a|^2 = 0;  k = 2: sum a^2 = 0;  a = (1, x + i y, u + i v)
    eqs = [1 + x * (x ** 2 + y ** 2) + u * (u ** 2 + v ** 2),
           y * (x ** 2 + y ** 2) + v * (u ** 2 + v ** 2),
           1 + x ** 2 - y ** 2 + u ** 2 - v ** 2,
           2 * x * y + 2 * u * v]
    known = [(-sp.Rational(1, 2), s3 / 2, -sp.Rational(1, 2), -s3 / 2), (-sp.Rational(1, 2), -s3 / 2, -sp.Rational(1, 2), s3 / 2)]
    res, ok, info = exact_real_solutions(eqs, vars_, known, "S_inf")
    check(ok, "(a) S_inf n=3")
    print(f"   S_inf, a_1 = 1: eliminants [{info}]; candidate boxes {res[0]}, not excluded {res[1]} "
          f"= the two labelled regular triangles: {ok}   [{time.time() - t0:.1f}s]")
    # positive control of the method: a system with two real solutions, only one of them declared as known,
    # must be reported as NOT ok with 2 surviving boxes
    ceqs = [x ** 2 + y ** 2 - 1, x - y, u - 1, v]
    cres, cok, cinfo = exact_real_solutions(ceqs, vars_, [(1 / sp.sqrt(2), 1 / sp.sqrt(2), sp.Integer(1), sp.Integer(0))], "control")
    check(cres == (4, 2) and cok is False, "(a) positive control of the exact method")   # 2 x 2 x 1 x 1 boxes, 2 survive
    print(f"   positive control (system with an undeclared second real solution): boxes {cres[0]}, not excluded {cres[1]}, "
          f"flagged as incomplete: {cok is False}")
    for alpha in (1, 3):
        for t in (sp.Rational(1, 3), sp.Integer(1), sp.Rational(5, 2)):
            t0 = time.time()
            eqs = [t * (alpha + t ** 2) + x * (alpha + x ** 2 + y ** 2) + u * (alpha + u ** 2 + v ** 2),
                   y * (alpha + x ** 2 + y ** 2) + v * (alpha + u ** 2 + v ** 2),
                   t ** 2 + x ** 2 - y ** 2 + u ** 2 - v ** 2,
                   2 * x * y + 2 * u * v]
            known = [(-t / 2, t * s3 / 2, -t / 2, -t * s3 / 2), (-t / 2, -t * s3 / 2, -t / 2, t * s3 / 2)]
            res, ok, info = exact_real_solutions(eqs, vars_, known, "S_alpha")
            check(ok, f"(a) S_alpha n=3 alpha={alpha} t={t}")
            if res is None:
                print(f"   S_alpha, alpha={alpha}, x_1 = {t}: {info}")
            else:
                print(f"   S_alpha (= shifted system with H = {alpha - 1}), alpha={alpha}, x_1 = {t}: [{info}]; boxes {res[0]}, "
                      f"not excluded {res[1]} = the two regular triangles of radius {t}: {ok}   [{time.time() - t0:.1f}s]")


# ----------------------------------------------------------------------------------------------- (b) float
def is_polygon(xc, tol=1e-6):
    n = len(xc)
    r = np.abs(xc)
    if r.min() < 1e-9 or r.max() / r.min() - 1 > tol:
        return False
    ang = np.sort(np.angle(xc) % (2 * np.pi))
    gaps = np.diff(np.append(ang, ang[0] + 2 * np.pi))
    return bool(np.max(np.abs(gaps - 2 * np.pi / n)) < tol)


def make_system(kind, n, par=None):
    """returns phi(r) -> array (n, m) of phi_k(r_j), k = 1..m (float)"""
    m = n - 1
    ks = np.arange(1, m + 1)
    if kind == 'inf':
        return lambda r: r[:, None] ** (2 * m - ks)[None, :]
    if kind == 'alpha':
        al = par
        return lambda r: r[:, None] ** ks[None, :] * (al + r[:, None] ** 2) ** (m - ks)[None, :]
    if kind == 'nr':
        H = par
        from math import factorial

        def phi(r):
            out = np.zeros((len(r), m))
            A = H + 1 + r ** 2
            for k in range(1, m + 1):
                for b in range(0, (m - k) // 2 + 1):
                    g = factorial(m) / (factorial(b) * factorial(b + k) * factorial(m - 2 * b - k))
                    out[:, k - 1] += g * r ** (2 * b + k) * A ** (m - 2 * b - k)
            return out
        return phi
    raise ValueError(kind)


def search(kind, n, par, rho, nstart, rng):
    from scipy.optimize import least_squares
    m = n - 1
    ks = np.arange(1, m + 1)
    phi = make_system(kind, n, par)
    scale = phi(np.full(1, rho))[0] * n          # size of sum_j phi_k(r_j) on the polygon of radius rho

    def resid(zv):
        xc = zv[:n] + 1j * zv[n:]
        r = np.abs(xc)
        th = np.angle(xc)
        E = (phi(r) * np.exp(1j * th[:, None] * ks[None, :])).sum(axis=0) / scale
        return np.concatenate([E.real, E.imag, [(r ** 2).sum() / (n * rho ** 2) - 1.0, zv[n] / rho]])

    nconv = npoly = nother = 0
    others = []
    for it in range(nstart):
        mode = it % 5
        if mode <= 1:
            xc = rng.normal(size=n) + 1j * rng.normal(size=n)
        elif mode == 2:                                    # nested polygons / two radii
            base = np.exp(2j * np.pi * np.arange(n) / n)
            xc = base * np.where(np.arange(n) % 2 == 0, 1.0, rng.uniform(0.2, 3.0)) * np.exp(1j * rng.normal(scale=0.3, size=n))
        elif mode == 3:                                    # some points near the origin
            xc = rng.normal(size=n) + 1j * rng.normal(size=n)
            xc[rng.integers(1, n)] *= 1e-3
        else:                                              # clusters (coincident points)
            xc = rng.normal(size=n) + 1j * rng.normal(size=n)
            j = rng.integers(1, n)
            xc[j] = xc[(j + 1) % n if (j + 1) % n != 0 else 1] * (1 + 1e-3 * rng.normal()) if n > 2 else xc[j]
        xc = xc / np.sqrt((np.abs(xc) ** 2).sum() / (n * rho ** 2))
        xc = xc * np.exp(-1j * np.angle(xc[0]))
        z0 = np.concatenate([xc.real, xc.imag])
        try:
            # 'trf' with 3-point differences; MINPACK 'lm' stalls at residual ~1e-9 for even n because its
            # relative forward-difference step degenerates when a coordinate of the solution is 0.
            sol = least_squares(resid, z0, method='trf', jac='3-point', xtol=1e-15, ftol=1e-15, gtol=1e-15, max_nfev=300)
        except Exception:
            continue
        if np.max(np.abs(sol.fun)) < 1e-11:
            nconv += 1
            xs = sol.x[:n] + 1j * sol.x[n:]
            if is_polygon(xs):
                npoly += 1
            else:
                nother += 1
                others.append(xs)
    return nconv, npoly, nother, others


def part_b():
    print("== (b) FLOAT ONLY: multi-start search for non-polygonal solutions (least squares, residual < 1e-11) ==")
    rng = np.random.default_rng(20261225)
    t0 = time.time()
    tot_other = 0
    tot_conv = 0
    for n in (3, 4, 5, 6, 7):
        nconv, npoly, nother, others = search('inf', n, None, 1.0, 120, rng)
        tot_other += nother
        tot_conv += nconv
        print(f"   S_inf    n={n}: 120 starts, converged {nconv}, regular n-gons {npoly}, other solutions {nother}")
        for o in others[:3]:
            print("        OTHER:", np.round(o, 6))
    for n in (3, 4, 5, 6):
        for rho in (0.3, 1.0, 3.0):
            nconv, npoly, nother, others = search('alpha', n, 1.0, rho, 60, rng)
            tot_other += nother
            tot_conv += nconv
            print(f"   S_alpha  n={n} alpha=1 rms radius {rho}: 60 starts, converged {nconv}, regular n-gons {npoly}, other {nother}")
            for o in others[:3]:
                print("        OTHER:", np.round(o, 6))
    for n in (4, 5):
        for H in (0.0, 2.0):
            for rho in (0.5, 1.0, 2.5):
                nconv, npoly, nother, others = search('nr', n, H, rho, 60, rng)
                tot_other += nother
                tot_conv += nconv
                print(f"   shifted  n={n} H={H} rms radius {rho}: 60 starts, converged {nconv}, regular n-gons {npoly}, other {nother}")
                for o in others[:3]:
                    print("        OTHER:", np.round(o, 6))
    check(tot_other == 0, f"(b) {tot_other} non-polygonal numerical solutions found -- inspect!")
    check(tot_conv > 1500, "(b) too few converged runs for the search to mean anything")
    print(f"   total converged runs: {tot_conv};  total non-polygonal solutions found: {tot_other}   [{time.time() - t0:.1f}s]")


# ----------------------------------------------------------------------------------------------- (c) identity
def part_c():
    print("== (c) general pair identity behind Proposition prop:criterion (any configuration)   [mpmath, 50 digits] ==")
    mp.mp.dps = 50
    rnd = random.Random(123)

    def c(k, n):
        return mp.mpf(n - k) / n

    def f_k(n, H, k, r):
        m = n - 1
        return mp.fsum(mp.factorial(m) / (mp.factorial(b) * mp.factorial(b + k) * mp.factorial(m - 2 * b - k))
                       * r ** (2 * b + k) * (H + 1 + r ** 2) ** (m - 2 * b - k) for b in range(0, (m - k) // 2 + 1))
    for n in (2, 3, 4, 7, 12):
        m = n - 1
        systems = {
            'S_inf': lambda k, r: r ** (2 * m - k),
            'S_alpha(0.7)': lambda k, r: r ** k * (mp.mpf('0.7') + r ** 2) ** (m - k),
            'f, H=0': lambda k, r: f_k(n, mp.mpf(0), k, r),
            'f, H=2.5': lambda k, r: f_k(n, mp.mpf('2.5'), k, r),
        }
        worst = mp.mpf(0)
        for name, phi in systems.items():
            for nzero in (0, 1, max(0, n - 2)):
                r = [mp.e ** mp.mpf(rnd.uniform(-1, 1)) for _ in range(n)]
                th = [mp.mpf(rnd.uniform(0, 6.28)) for _ in range(n)]
                for j in range(nzero):
                    r[j] = mp.mpf(0)
                if nzero == 0 and n >= 3:
                    r[1] = r[0]                               # two equal radii
                Nset = [i for i in range(n) if r[i] > 0]
                npr = len(Nset)
                E = {k: mp.fsum(phi(k, r[j]) * mp.expj(k * th[j]) for j in Nset) for k in range(1, m + 1)}

                def K(a, b, t):
                    return 1 + 2 * mp.fsum(c(k, n) * phi(k, a) / phi(k, b) * mp.cos(k * t) for k in range(1, m + 1))

                def V(a, b, t):
                    pa, pb = phi(m, a), phi(m, b)
                    return (pb ** 2 * K(a, b, t) + pa ** 2 * K(b, a, t)) / (2 * pa * pb)
                lhs = mp.fsum(2 * phi(m, r[i]) * phi(m, r[j]) * V(r[i], r[j], th[i] - th[j]) for i in Nset for j in Nset if i < j)
                rhs = -(n - npr) * mp.fsum(phi(m, r[i]) ** 2 for i in Nset) \
                    + 2 * mp.fsum(c(k, n) * phi(m, r[i]) ** 2 / phi(k, r[i]) * mp.re(mp.expj(-k * th[i]) * E[k])
                                  for i in Nset for k in range(1, m + 1))
                sc = mp.fsum(phi(m, r[i]) ** 2 for i in Nset) * n
                worst = max(worst, abs(lhs - rhs) / sc)
        check(worst < mp.mpf(10) ** (-40), f"(c) n={n}")
        print(f"   n={n:3d}: 4 systems x 3 configurations (0, 1, n-2 points at the origin): max rel defect {mp.nstr(worst, 3)}")


# ----------------------------------------------------------------------------------------------- (d) OP form
def part_d():
    print("== (d) orthogonal-polynomial reformulation of S_inf   [mpmath, 50 digits] ==")
    mp.mp.dps = 50
    rnd = random.Random(55)
    for n in (2, 3, 4, 7, 12):
        m = n - 1
        # random distinct points: S_inf residual_k = <z^m, z^(m-k)>
        a = [mp.mpc(rnd.gauss(0, 1), rnd.gauss(0, 1)) for _ in range(n)]
        e1 = mp.mpf(0)
        for k in range(1, m + 1):
            res = mp.fsum(z ** k * abs(z) ** (2 * (m - k)) for z in a)
            ip = mp.fsum(z ** m * mp.conj(z ** (m - k)) for z in a)
            e1 = max(e1, abs(res - ip) / (1 + abs(ip)))

        def monic_op_coeffs(pts):
            # monic OP of degree m: z^m - sum_l c_l z^l, Gram system  sum_l c_l <z^l, z^q> = <z^m, z^q>, q < m
            G = mp.matrix(m, m)
            b = mp.matrix(m, 1)
            for q in range(m):
                for l in range(m):
                    G[q, l] = mp.fsum(z ** l * mp.conj(z ** q) for z in pts)
                b[q] = mp.fsum(z ** m * mp.conj(z ** q) for z in pts)
            return mp.lu_solve(G, b)
        poly = [mp.mpf('1.3') * mp.expjpi(2 * mp.mpf(j) / n + mp.mpf('0.2')) for j in range(n)]
        cpoly = monic_op_coeffs(poly)
        pert = [z * (1 + mp.mpf('0.05') * rnd.gauss(0, 1)) for z in poly]
        cpert = monic_op_coeffs(pert)
        n_poly = max(abs(cpoly[i]) for i in range(m))
        n_pert = max(abs(cpert[i]) for i in range(m))
        ok = e1 < mp.mpf(10) ** (-40) and n_poly < mp.mpf(10) ** (-35) and n_pert > mp.mpf(10) ** (-4)
        check(ok, f"(d) n={n}")
        print(f"   n={n:3d}: |S_inf residual - <z^m, z^(m-k)>| rel {mp.nstr(e1, 3)};  lower coefficients of the monic OP of degree n-1: "
              f"regular n-gon {mp.nstr(n_poly, 3)}, perturbed n-gon {mp.nstr(n_pert, 3)}")


if __name__ == "__main__":
    t00 = time.time()
    part_a()
    part_b()
    part_c()
    part_d()
    print(f"total time {time.time() - t00:.1f}s")
    print("RESULT:", "ALL CHECKS PASSED" if not FAIL else f"{len(FAIL)} FAILURES: {FAIL}")

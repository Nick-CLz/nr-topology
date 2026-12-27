"""R09-topneg-falsify, part 1: search for zeros of E(.;H) that are not regular
n-gons, for -1 <= H < 0.

usage:  python3 R09-topneg-falsify_1_search.py n [Nc] [seed] [first] [last]
        (first, last: range of indices into the list of the eight values of H,
         to split a run into parts of less than a minute)

For the given n and every H in {-1,-0.999,-0.99,-0.9,-0.7,-0.5,-0.3,-0.1}:
  * 9 categories of starting configurations x (Nc of each; see gen_starts_x in
    the library): random on spheres of radius 10^[-3,3], all points in the
    annulus ||x_j|-1| < sqrt(-H), mixed, points at 0, repeated points, points
    ON the unit circle, regular angles with two radii, regular n'-gons with
    n' < n, and radii 1 -+ sqrt(-H);
  * solver A: zeros on the sphere through the start (norm fixed), i.e. zeros
    of Psi(.;beta,s) on the unit sphere with (beta,s) given by (H,|x|);
  * solver B: the norm is a further unknown (t = log|x|), minimum-norm
    Gauss-Newton / Levenberg-Marquardt steps.

The equations Psi_k = 0 are multiplied by n^(k/2)/G_k(1/n;beta,s), where
Psi_k = sum_j a_j^k G_k(|a_j|^2) (this is the natural size on the unit
sphere); "residual" below is the norm of this scaled vector together with
(|a|^2-1)/2.  A start counts as converged if the residual is < 1e-12.  A
converged point is called regular if its distance to R_n cap S is < 1e-8.
Every converged point that is not regular, every point with residual between
1e-12 and 1e-6, and a random sample of the regular ones are polished with
mpmath (40 digits) and classified again (30 digits required).
"""
import os
for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS", "MKL_NUM_THREADS"):
    os.environ.setdefault(_v, "1")
import importlib.util
import sys
import time

import numpy as np
import mpmath as mp

HERE = os.path.dirname(os.path.abspath(__file__))
spec = importlib.util.spec_from_file_location("r09lib", os.path.join(HERE, "R09-topneg-falsify_lib.py"))
L = importlib.util.module_from_spec(spec)
spec.loader.exec_module(L)

n = int(sys.argv[1]) if len(sys.argv) > 1 else 3
Nc = int(sys.argv[2]) if len(sys.argv) > 2 else 1500
seed = int(sys.argv[3]) if len(sys.argv) > 3 else 1000 + n
NSAMPLE = 24
HS = [-1.0, -0.999, -0.99, -0.9, -0.7, -0.5, -0.3, -0.1]
if len(sys.argv) > 5:
    HS = HS[int(sys.argv[4]):int(sys.argv[5]) + 1]
    seed += 17 * int(sys.argv[4])
m = n - 1
FTOL = 2e-14
rng = np.random.default_rng(seed)
mp.mp.dps = 40
t00 = time.time()

tot = dict(starts=0, convA=0, convB=0, regA=0, regB=0, nonreg=0, slow=0, polished=0, polished_bad=0)
fatal = []


def polish_report(a_np, H, rho):
    """mpmath Newton on the sphere of radius rho (unit sphere for a)."""
    Dm = 1 + mp.mpf(H) + mp.mpf(rho) ** 2
    bm = (1 + mp.mpf(H)) / Dm
    cm = mp.mpf(rho) ** 2 / Dm ** 2
    sm = cm / (1 + cm)
    P, Q, W = L.mp_weights_psi(n, bm, sm)
    sc = [1 / mp.mpf(v) for v in L.row_scale(n, [float(bm)], [float(sm)])[0]]
    a, res, it, conv = L.mp_polish(a_np, P, Q, W, n, sphere_r2=mp.mpf(1), maxit=60, scale=sc)
    d = L.mp_dist_regular_sphere(a)
    ps = L.mp_power_sum_defect(a)
    return a, res, d, ps, conv, it


print("n = %d, Nc = %d per category, seed %d" % (n, Nc, seed))
for H in HS:
    t0 = time.time()
    h = np.sqrt(-H)
    cats = L.gen_starts_x(rng, n, h, Nc)
    labels = []
    xs = []
    for lab, x in cats:
        keep = np.linalg.norm(x, axis=1) > 1e-9
        xs.append(x[keep])
        labels += [lab] * int(keep.sum())
    x0 = np.concatenate(xs, axis=0)
    labels = np.array(labels)
    N = x0.shape[0]
    rho0 = np.linalg.norm(x0, axis=1)
    a0 = x0 / rho0[:, None]
    tot["starts"] += N

    # ---------------- solver A: fixed norm ----------------
    beta, s, c, D = L.chart(H, rho0)
    rsA = L.row_scale(n, beta, s)
    funA = L.make_fun_psi(n, beta, s, rs=rsA)
    uA, resA, itsA, lamA = L.lm_solve(funA, L.to_u(a0), maxit=400, ftol=FTOL)
    # starts that were still moving at the iteration limit get 1500 more steps
    movA = np.nonzero((resA >= 1e-12) & (lamA < 1e12))[0]
    movA = movA[np.argsort(resA[movA])][:400]
    if movA.size:
        funA2 = L.make_fun_psi(n, beta[movA], s[movA], rs=rsA[movA])
        u2, r2, i2, l2 = L.lm_solve(funA2, uA[movA], maxit=1500, ftol=FTOL)
        uA[movA] = u2; resA[movA] = r2; itsA[movA] += i2; lamA[movA] = l2
    aA = L.to_a(uA)
    dA = L.dist_regular(aA)[1]
    convA = resA < 1e-12
    regA = convA & (dA < 1e-8)
    nonregA = convA & ~regA
    slowA = (~convA) & (resA < 1e-6)

    # ---------------- solver B: free norm ----------------
    # the row scales are frozen during a pass and refreshed between the passes
    uB = np.concatenate([L.to_u(a0), np.log(rho0)[:, None]], axis=1)
    itsB = np.zeros(N, dtype=int)
    for pas in range(3):
        bB, sB, cB, DB = L.chart(H, np.exp(np.clip(uB[:, 2 * n], -80, 80)))
        rsB = L.row_scale(n, bB, sB)
        funB = L.make_fun_psi_free(n, np.full(N, H), rs=rsB)
        uB, resB, its_, lamB = L.lm_solve(funB, uB, maxit=[150, 150, 300][pas], ftol=FTOL)
        itsB += its_
    # (for B only those with residual < 0.1: the others slide towards |x| = 0 or
    # infinity, where the residual tends to a positive local minimum of a limit system)
    movB = np.nonzero((resB >= 1e-12) & (resB < 0.1) & (lamB < 1e12) & (np.abs(uB[:, 2 * n]) <= 30))[0]
    movB = movB[np.argsort(resB[movB])][:400]
    nmovB = movB.size
    if movB.size:
        bB, sB, cB, DB = L.chart(H, np.exp(uB[movB, 2 * n]))
        funB2 = L.make_fun_psi_free(n, np.full(movB.size, H), rs=L.row_scale(n, bB, sB))
        u2, r2, i2, l2 = L.lm_solve(funB2, uB[movB], maxit=1500, ftol=FTOL)
        uB[movB] = u2; resB[movB] = r2; itsB[movB] += i2; lamB[movB] = l2
    aB = uB[:, :n] + 1j * uB[:, n:2 * n]
    tB = uB[:, 2 * n]
    dB = L.dist_regular(aB)[1]
    drift = np.abs(tB) > 30
    convB = (resB < 1e-12) & ~drift
    regB = convB & (dB < 1e-8)
    nonregB = convB & ~regB
    slowB = (~convB) & (resB < 1e-6) & ~drift

    tot["convA"] += int(convA.sum()); tot["convB"] += int(convB.sum())
    tot["regA"] += int(regA.sum()); tot["regB"] += int(regB.sum())
    tot["nonreg"] += int(nonregA.sum() + nonregB.sum())
    tot["slow"] += int(slowA.sum() + slowB.sum())

    print("\nH = %g   (%d starts; %.1f s)" % (H, N, time.time() - t0))
    for name, conv, reg, nonreg, slow, res, d, aa in (("A (fixed norm)", convA, regA, nonregA, slowA, resA, dA, aA),
                                                      ("B (free norm) ", convB, regB, nonregB, slowB, resB, dB, aB)):
        nc = ~conv
        line = "  %s: converged %d (regular n-gon %d, NOT regular %d); not converged %d" % (
            name, conv.sum(), reg.sum(), nonreg.sum(), nc.sum())
        if nc.any():
            line += " [final residual min %.2e, median %.2e; residual in (1e-12,1e-6): %d]" % (
                res[nc].min(), np.median(res[nc]), slow.sum())
        print(line)
        if reg.any():
            print("      regular ones: max residual %.1e, max distance to R_n %.1e, max power-sum defect %.1e"
                  % (res[reg].max(), d[reg].max(), L.power_sum_defect(aa[reg]).max()))
    if drift.any():
        print("  B: %d starts drifted to |log|x|| > 30, min residual among them %.2e" % (drift.sum(), resB[drift].min()))
    line = "  converged per category (A/B of %d): " % Nc
    for lab in dict.fromkeys(labels):
        sel = labels == lab
        line += "%s %d/%d; " % (lab, convA[sel].sum(), convB[sel].sum())
    print(line)
    if convA.any():
        print("  A: norms |x| of the spheres with a zero found: min %.3e, max %.3e" % (rho0[convA].min(), rho0[convA].max()))
    if convB.any():
        rhoB = np.exp(tB[convB])
        print("  B: norms |x| of the zeros found: min %.3e, max %.3e" % (rhoB.min(), rhoB.max()))
    ncA = ~convA
    if ncA.any():
        i = np.nonzero(ncA)[0][np.argmin(resA[ncA])]
        print("  A: smallest non-converged residual %.3e at |x| = %.3e (category %s), distance to R_n %.3f, its %d, lam %.1e"
              % (resA[i], rho0[i], labels[i], dA[i], itsA[i], lamA[i]))
        print("     continued with 1500 further steps: A %d, B %d starts; still moving at the end: A %d, B %d"
              % (movA.size, nmovB, int((ncA & (lamA < 1e12)).sum()), int(((~convB) & (lamB < 1e12)).sum())))
        ncB = ~convB & ~drift
        if ncB.any():
            i = np.nonzero(ncB)[0][np.argmin(resB[ncB])]
            print("  B: smallest non-converged residual %.3e at |x| = %.3e (category %s), distance to R_n %.3f, its %d, lam %.1e"
                  % (resB[i], np.exp(tB[i]), labels[i], dB[i], itsB[i], lamB[i]))

    # ---------------- mpmath ----------------
    todo = []
    for i in np.nonzero(nonregA | slowA)[0]:
        todo.append(("A", i, aA[i], rho0[i], "suspect"))
    for i in np.nonzero(nonregB | slowB)[0]:
        todo.append(("B", i, aB[i], float(np.exp(tB[i])), "suspect"))
    nsus = len(todo)
    todo = todo[:30]
    idxA = np.nonzero(regA)[0]
    idxB = np.nonzero(regB)[0]
    if idxA.size:
        for i in rng.choice(idxA, min(NSAMPLE, idxA.size), replace=False):
            todo.append(("A", i, aA[i], rho0[i], "sample"))
    if idxB.size:
        for i in rng.choice(idxB, min(NSAMPLE, idxB.size), replace=False):
            todo.append(("B", i, aB[i], float(np.exp(tB[i])), "sample"))
    worst_res = mp.mpf(0); worst_ps = mp.mpf(0); npol = 0
    for (sv, i, a_np, rho, kind) in todo:
        a, res, d, ps, conv, it = polish_report(a_np, H, rho)
        npol += 1
        tot["polished"] += 1
        if kind == "sample":
            worst_res = max(worst_res, res); worst_ps = max(worst_ps, ps)
            if not (res < mp.mpf(10) ** -30 and ps < mp.mpf(10) ** -30):
                tot["polished_bad"] += 1
                print("  !! sample point %s/%d not confirmed: res %s ps %s" % (sv, i, mp.nstr(res, 5), mp.nstr(ps, 5)))
        else:
            verdict = "regular n-gon" if (res < mp.mpf(10) ** -30 and ps < mp.mpf(10) ** -30) else (
                "ZERO, NOT REGULAR" if res < mp.mpf(10) ** -30 else "no zero (residual does not vanish)")
            print("  suspect %s/%d (category %s, |x| = %.6e): mp residual %s after %d Newton steps, dist to R_n %s, power-sum defect %s -> %s"
                  % (sv, i, labels[i], rho, mp.nstr(res, 5), it, mp.nstr(d, 5), mp.nstr(ps, 5), verdict))
            if verdict.startswith("ZERO"):
                fatal.append((H, rho, [mp.nstr(z, 32) for z in a]))
    print("  mpmath (40 digits): %d suspects (%d examined), %d points polished in all; sample of regular ones: max residual %s, max power-sum defect %s"
          % (nsus, min(nsus, 30), npol, mp.nstr(worst_res, 3), mp.nstr(worst_ps, 3)))

print("\nSUMMARY n = %d: starts %d (each used by solvers A and B); converged A %d (regular %d), B %d (regular %d); "
      "converged but not regular %d; slow/suspect %d; polished in mpmath %d (unconfirmed %d)"
      % (n, tot["starts"], tot["convA"], tot["regA"], tot["convB"], tot["regB"], tot["nonreg"], tot["slow"],
         tot["polished"], tot["polished_bad"]))
if fatal:
    print("NON-REGULAR ZEROS FOUND:")
    for H, rho, a in fatal:
        print("  H = %r, |x| = %r, a = %s" % (H, rho, a))
else:
    print("no zero other than regular n-gons was found")
print("time %.1f s" % (time.time() - t00))

"""R09-topneg-falsify, part 2: zeros of the limit systems Psi(a;beta,s) = 0 on
the unit sphere for (beta,s) on the boundary of the square [0,1]^2.

usage:  python3 R09-topneg-falsify_2_limits.py n [Ne] [seed] [part]
        Ne = number of starts per edge and per solver (default 4500);
        part = 0 (edges s=1 and beta=1), 1 (edges beta=0 and s=0) or 2 (the
        four corners); default: all.

Edges:  s = 1 (beta in [0,1]),  beta = 1 (s in [0,1]),  beta = 0 (H = -1),
        s = 0 (the limit systems of Section 8), and the four corners.
On an edge the free parameter p is 0 or 1 exactly (1/9 of the starts), within
10^-1..10^-8 of 0 or 1 (4/9), or uniform in (0,1) (4/9).
Solver A keeps p fixed.  Solver C treats p = sin^2(v) as a further unknown, so
that it finds zeros at any point of the edge.
Starting points: the nine categories of gen_starts_x (random, points at 0,
repeated points, two radii, sub-polygons, ...), normalised to the unit sphere.
Classification and mpmath polishing as in part 1.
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
Ne = int(sys.argv[2]) if len(sys.argv) > 2 else 4500
seed = int(sys.argv[3]) if len(sys.argv) > 3 else 2000 + n
part = int(sys.argv[4]) if len(sys.argv) > 4 else -1
m = n - 1
FTOL = 2e-14
NSAMPLE = 16
rng = np.random.default_rng(seed + 100 * (part + 1))
mp.mp.dps = 40
t00 = time.time()
fatal = []
tot = dict(starts=0, conv=0, reg=0, nonreg=0, slow=0, polished=0, bad=0)


def starts_on_sphere(N):
    per = N // 9 + 1
    cats = L.gen_starts_x(rng, n, 0.5, per)
    xs = []
    labs = []
    for lab, x in cats:
        keep = np.linalg.norm(x, axis=1) > 1e-9
        xs.append(x[keep])
        labs += [lab] * int(keep.sum())
    x = np.concatenate(xs, axis=0)
    labs = np.array(labs)
    sel = rng.permutation(x.shape[0])[:N]
    x = x[sel]
    return x / np.linalg.norm(x, axis=1, keepdims=True), labs[sel]


def edge_params(N):
    p = rng.uniform(0, 1, N)
    kind = rng.integers(0, 9, N)
    near = 10 ** (-rng.uniform(1, 8, N))
    p = np.where(kind == 0, rng.integers(0, 2, N).astype(float), p)
    p = np.where((kind >= 1) & (kind <= 2), near, p)
    p = np.where((kind >= 3) & (kind <= 4), 1.0 - near, p)
    return p


def make_fun_edge_free(edge, N, rs):
    """unknowns (Re a, Im a, v), p = sin^2 v the parameter along the edge."""
    def fun(u, idx):
        a = u[:, :n] + 1j * u[:, n:2 * n]
        v = u[:, 2 * n:2 * n + 1]
        p = np.sin(v) ** 2
        dp = np.sin(2 * v)
        if edge == "s=1":
            beta, s = p, np.ones_like(p)
        elif edge == "beta=1":
            beta, s = np.ones_like(p), p
        elif edge == "beta=0":
            beta, s = np.zeros_like(p), p
        else:
            beta, s = p, np.zeros_like(p)
        P, Q, W = L.weights_psi(n, beta, s)
        F, A, B = L.eval_general(a, P, Q, W, n)
        rsi = rs[idx]
        R, J0 = L.real_system(a, F, A, B, sphere_r2=1.0, rs=rsi)
        dB, dS = L.psi_param_derivs(a, beta, s)
        dv = (dB if edge in ("s=1", "s=0") else dS) * dp * rsi
        J = np.zeros((J0.shape[0], J0.shape[1], 2 * n + 1))
        J[:, :, :2 * n] = J0
        J[:, 0:2 * m:2, 2 * n] = dv.real
        J[:, 1:2 * m:2, 2 * n] = dv.imag
        return R, J
    return fun


def polish(a_np, beta, s):
    P, Q, W = L.mp_weights_psi(n, mp.mpf(float(beta)), mp.mpf(float(s)))
    sc = [1 / mp.mpf(v) for v in L.row_scale(n, [float(beta)], [float(s)])[0]]
    a, res, it, conv = L.mp_polish(a_np, P, Q, W, n, sphere_r2=mp.mpf(1), maxit=60, scale=sc)
    return a, res, L.mp_dist_regular_sphere(a), L.mp_power_sum_defect(a), it


def report(name, a, res, lam, labs, beta, s, N):
    d = L.dist_regular(a)[1]
    conv = res < 1e-12
    reg = conv & (d < 1e-8)
    nonreg = conv & ~reg
    nc = ~conv
    slow = nc & (res < 1e-6)
    tot["starts"] += N; tot["conv"] += int(conv.sum()); tot["reg"] += int(reg.sum())
    tot["nonreg"] += int(nonreg.sum()); tot["slow"] += int(slow.sum())
    line = "  %-22s: %d starts, converged %d (regular n-gon %d, NOT regular %d); not converged %d" % (
        name, N, conv.sum(), reg.sum(), nonreg.sum(), nc.sum())
    if nc.any():
        i = np.nonzero(nc)[0][np.argmin(res[nc])]
        line += " [residual min %.2e at (beta,s)=(%.3g,%.3g), median %.2e; in (1e-12,1e-6): %d; still moving %d]" % (
            res[i], beta[i], s[i], np.median(res[nc]), slow.sum(), int((nc & (lam < 1e12)).sum()))
    print(line)
    if reg.any():
        print("  %22s  regular ones: max residual %.1e, max distance to R_n %.1e, max power-sum defect %.1e"
              % ("", res[reg].max(), d[reg].max(), L.power_sum_defect(a[reg]).max()))
    todo = [(i, "suspect") for i in np.nonzero(nonreg | slow)[0][:20]]
    ir = np.nonzero(reg)[0]
    if ir.size:
        todo += [(i, "sample") for i in rng.choice(ir, min(NSAMPLE, ir.size), replace=False)]
    wres = mp.mpf(0); wps = mp.mpf(0)
    for i, kind in todo:
        am, r_, d_, ps_, it = polish(a[i], beta[i], s[i])
        tot["polished"] += 1
        if kind == "sample":
            wres = max(wres, r_); wps = max(wps, ps_)
            if not (r_ < mp.mpf(10) ** -30 and ps_ < mp.mpf(10) ** -30):
                tot["bad"] += 1
                print("    !! sample %d not confirmed: res %s ps %s" % (i, mp.nstr(r_, 5), mp.nstr(ps_, 5)))
        else:
            verdict = "regular n-gon" if (r_ < mp.mpf(10) ** -30 and ps_ < mp.mpf(10) ** -30) else (
                "ZERO, NOT REGULAR" if r_ < mp.mpf(10) ** -30 else "no zero (residual does not vanish)")
            print("    suspect %d (beta=%.6g, s=%.6g, category %s): mp residual %s after %d steps, dist %s, power-sum defect %s -> %s"
                  % (i, beta[i], s[i], labs[i], mp.nstr(r_, 5), it, mp.nstr(d_, 5), mp.nstr(ps_, 5), verdict))
            if verdict.startswith("ZERO"):
                fatal.append((beta[i], s[i], [mp.nstr(z, 32) for z in am]))
    if todo:
        print("  %22s  mpmath: %d polished; sample: max residual %s, max power-sum defect %s"
              % ("", len(todo), mp.nstr(wres, 3), mp.nstr(wps, 3)))


def run_fixed(name, beta, s):
    N = beta.shape[0]
    a0, labs = starts_on_sphere(N)
    rs = L.row_scale(n, beta, s)
    fun = L.make_fun_psi(n, beta, s, rs=rs)
    u, res, its, lam = L.lm_solve(fun, L.to_u(a0), maxit=400, ftol=FTOL)
    mov = np.nonzero((res >= 1e-12) & (lam < 1e12))[0]
    mov = mov[np.argsort(res[mov])][:300]
    if mov.size:
        fun2 = L.make_fun_psi(n, beta[mov], s[mov], rs=rs[mov])
        u2, r2, i2, l2 = L.lm_solve(fun2, u[mov], maxit=1500, ftol=FTOL)
        u[mov] = u2; res[mov] = r2; lam[mov] = l2
    report(name, L.to_a(u), res, lam, labs, beta, s, N)


def run_free(edge, p0):
    N = p0.shape[0]
    a0, labs = starts_on_sphere(N)
    v = np.arcsin(np.sqrt(p0))
    u = np.concatenate([L.to_u(a0), v[:, None]], axis=1)
    for pas in range(3):
        p = np.sin(u[:, 2 * n]) ** 2
        if edge == "s=1":
            beta, s = p, np.ones(N)
        elif edge == "beta=1":
            beta, s = np.ones(N), p
        elif edge == "beta=0":
            beta, s = np.zeros(N), p
        else:
            beta, s = p, np.zeros(N)
        rs = L.row_scale(n, beta, s)
        fun = make_fun_edge_free(edge, N, rs)
        u, res, its, lam = L.lm_solve(fun, u, maxit=[150, 150, 300][pas], ftol=FTOL)
    p = np.sin(u[:, 2 * n]) ** 2
    if edge == "s=1":
        beta, s = p, np.ones(N)
    elif edge == "beta=1":
        beta, s = np.ones(N), p
    elif edge == "beta=0":
        beta, s = np.zeros(N), p
    else:
        beta, s = p, np.zeros(N)
    # residual with the final scales
    rs = L.row_scale(n, beta, s)
    fun = L.make_fun_psi(n, beta, s, rs=rs)
    R, J = fun(u[:, :2 * n], np.arange(N))
    res = np.linalg.norm(R, axis=1)
    report(edge + " (p free)", u[:, :n] + 1j * u[:, n:2 * n], res, lam, labs, beta, s, N)
    conv = res < 1e-12
    if conv.any():
        print("  %22s  parameters p of the zeros found: min %.3e, max %.3e" % ("", p[conv].min(), p[conv].max()))


print("n = %d, Ne = %d, seed %d, part %d" % (n, Ne, seed, part))
edges = ["s=1", "beta=1", "beta=0", "s=0"]
if part == 0:
    edges = edges[:2]
elif part == 1:
    edges = edges[2:]
elif part == 2:
    edges = []
for edge in edges:
    t0 = time.time()
    p = edge_params(Ne)
    if edge == "s=1":
        beta, s = p, np.ones(Ne)
    elif edge == "beta=1":
        beta, s = np.ones(Ne), p
    elif edge == "beta=0":
        beta, s = np.zeros(Ne), p
    else:
        beta, s = p, np.zeros(Ne)
    print("\nedge %s" % edge)
    run_fixed(edge + " (p fixed)", beta, s)
    run_free(edge, edge_params(Ne))
    print("  (%.1f s)" % (time.time() - t0))
if part in (-1, 2):
    print("\ncorners")
    for (b, s_) in ((0.0, 0.0), (0.0, 1.0), (1.0, 0.0), (1.0, 1.0)):
        Nc = max(Ne // 2, 10)
        run_fixed("corner (%g,%g)" % (b, s_), np.full(Nc, b), np.full(Nc, s_))

print("\nSUMMARY n = %d: %d solver runs; converged %d (regular %d, NOT regular %d); residual in (1e-12,1e-6): %d; polished in mpmath %d (unconfirmed %d)"
      % (n, tot["starts"], tot["conv"], tot["reg"], tot["nonreg"], tot["slow"], tot["polished"], tot["bad"]))
if fatal:
    print("NON-REGULAR ZEROS FOUND:")
    for b, s_, a in fatal:
        print("  beta = %r, s = %r, a = %s" % (b, s_, a))
else:
    print("no zero other than regular n-gons was found")
print("time %.1f s" % (time.time() - t00))

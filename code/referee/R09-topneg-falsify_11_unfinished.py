"""R09-topneg-falsify, part 1 (continued): what becomes of the starts that solver
B (free norm) of R09-topneg-falsify_1_search.py does not finish?

usage:  python3 R09-topneg-falsify_11_unfinished.py n Nc seed H [H ...]

For the FIRST value H the starts are the same as in ..._1_search.py with the
same n, Nc and seed (there the seed is increased by 17*first when the list of H
is split).  Solver B makes 600 steps as in the search.  Every start whose
residual is then >= 1e-12 is continued with solver A, that is, with the norm
frozen at its present value (the norm is first moved into [1e-12, 1e12] if
necessary), up to 1500 steps, and the ends are classified:
  regular n-gon / OTHER ZERO / stationary (damping parameter >= 1e12, no step
  decreases the residual: a positive local minimum) / still moving.
"""
import os
for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS", "MKL_NUM_THREADS"):
    os.environ.setdefault(_v, "1")
import importlib.util
import sys
import time

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
spec = importlib.util.spec_from_file_location("r09lib", os.path.join(HERE, "R09-topneg-falsify_lib.py"))
L = importlib.util.module_from_spec(spec)
spec.loader.exec_module(L)

n = int(sys.argv[1])
Nc = int(sys.argv[2])
seed = int(sys.argv[3])
HS = [float(v) for v in sys.argv[4:]]
FTOL = 2e-14
rng = np.random.default_rng(seed)
print("n = %d, Nc = %d per category, seed %d" % (n, Nc, seed))
for H in HS:
    t0 = time.time()
    x0 = np.concatenate([x[np.linalg.norm(x, axis=1) > 1e-9] for lab, x in L.gen_starts_x(rng, n, np.sqrt(-H), Nc)], axis=0)
    N = x0.shape[0]
    rho0 = np.linalg.norm(x0, axis=1)
    uB = np.concatenate([L.to_u(x0 / rho0[:, None]), np.log(rho0)[:, None]], axis=1)
    for pas in range(3):
        bB, sB, cB, DB = L.chart(H, np.exp(np.clip(uB[:, 2 * n], -80, 80)))
        fun = L.make_fun_psi_free(n, np.full(N, H), rs=L.row_scale(n, bB, sB))
        uB, resB, its, lamB = L.lm_solve(fun, uB, maxit=[150, 150, 300][pas], ftol=FTOL)
    done = resB < 1e-12
    dB = L.dist_regular(uB[:, :n] + 1j * uB[:, n:2 * n])[1]
    line = "  H = %-7g %d starts; B: %d converged (regular %d, other %d), %d unfinished (smallest residual %.3f)" % (
        H, N, done.sum(), (done & (dB < 1e-8)).sum(), (done & (dB >= 1e-8)).sum(), (~done).sum(), resB[~done].min())
    idx = np.nonzero(~done)[0]
    rho = np.exp(np.clip(uB[idx, 2 * n], np.log(1e-12), np.log(1e12)))
    a = uB[idx, :n] + 1j * uB[idx, n:2 * n]
    a = a / np.linalg.norm(a, axis=1, keepdims=True)
    beta, s, c, D = L.chart(H, rho)
    funA = L.make_fun_psi(n, beta, s, rs=L.row_scale(n, beta, s))
    uA, resA, itsA, lamA = L.lm_solve(funA, L.to_u(a), maxit=1500, ftol=FTOL)
    dA = L.dist_regular(L.to_a(uA))[1]
    conv = resA < 1e-12
    reg = conv & (dA < 1e-8)
    stat = ~conv & (lamA >= 1e12)
    move = ~conv & ~stat
    line += ";  then with the norm frozen: regular n-gon %d, OTHER ZERO %d, stationary %d%s, still moving %d%s  (%.1f s)" % (
        reg.sum(), (conv & ~reg).sum(), stat.sum(), " (smallest residual %.3f)" % resA[stat].min() if stat.any() else "",
        move.sum(), " (smallest residual %.3f)" % resA[move].min() if move.any() else "", time.time() - t0)
    print(line)

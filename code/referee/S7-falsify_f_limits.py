"""S7-falsify_f_limits.py -- target (f): Theorems thm:A (S_inf) and thm:B (S_alpha), confirmation run.

  python3 S7-falsify_f_limits.py <n> [seed]          n in 2..7

Part 1 (kernel, mpmath 60 digits, n = 2..40 when called with n = 0): Lemma lem:Vinf, V_inf(tau, theta) >=
  Delta_1(tau) > 0 on a (tau, theta) grid, the Poisson formula eq:Vinfpoisson, and the identity of the proof of
  Theorem thm:B, V_phi = [cosh m(u-v) - cosh m sigma] + V_inf(sigma, theta), from the definitions eq:K, eq:V.
Part 2 (solution search, float): non-polygonal solutions of
     S_inf :  sum_j a_j^k |a_j|^(2(m-k)) = 0            (homogeneous: one slice ||a|| = 1 suffices)
     S_alpha: sum_j x_j^k (alpha + |x_j|^2)^(m-k) = 0,  alpha = 1 (all alpha > 0 are equivalent by scaling;
              alpha = 0.01 and 100 are run as well, as a check of that remark and of the scaling of the solver)
  with the hunter's own solver in three modes (free / fixed norm / deflated).  For S_inf, points exactly at 0 are
  critical points of every equation, so the solver keeps them at 0: these runs test the statement of Theorem
  thm:A for multisets with points at the origin.
Output: starts, converged, polygons, others, smallest relative residual among non-polygon end states.
NUMERICAL EVIDENCE (float; suspicious end states are refined with mpmath, 50 digits).
No absolute path, no user name.
"""
import importlib.util
import math
import os
import sys
import time

for _v in ('OMP_NUM_THREADS', 'OPENBLAS_NUM_THREADS', 'VECLIB_MAXIMUM_THREADS', 'MKL_NUM_THREADS'):
    os.environ.setdefault(_v, '1')

import numpy as np
import mpmath as mp

HERE = os.path.dirname(os.path.abspath(__file__))
spec = importlib.util.spec_from_file_location('s7lib', os.path.join(HERE, 'S7-falsify_lib.py'))
L = importlib.util.module_from_spec(spec)
spec.loader.exec_module(L)

t0 = time.time()
n = int(sys.argv[1]) if len(sys.argv) > 1 else 0
seed = int(sys.argv[2]) if len(sys.argv) > 2 else 1


def kernel_part():
    mp.mp.dps = 60
    rng = np.random.default_rng(5)
    fails = 0
    pts = 0
    worst_poisson = mp.mpf(0)
    worst_B = mp.mpf(0)
    min_rel = None
    print('Part 1: Lemma lem:Vinf, eq:Vinfpoisson and the identity in the proof of thm:B (mpmath, 60+ digits)')
    for nn in list(range(2, 41)) + [64, 100]:
        m = nn - 1
        N = 4 * nn
        taus = ['1e-8', '1e-4', '0.01', '0.1', '0.5', '1', '2', '5']
        for ts in taus:
            mp.mp.dps = 60 + int(m * float(ts) / 2.3) + 5
            tau = mp.mpf(ts)
            ctab = [mp.cos(2 * mp.pi * q / N) for q in range(N)]
            d = [mp.mpf(nn - k) / nn * mp.cosh((m - k) * tau) for k in range(0, m + 1)] + [mp.mpf(0), mp.mpf(0)]
            Dl = [d[j - 1] - 2 * d[j] + d[j + 1] for j in range(1, nn + 1)]
            if min(Dl) < 0 or not Dl[0] > 0:
                fails += 1
                print(f'   !!! second difference < 0 for S_inf at n={nn}, tau={ts}')
            D1 = Dl[0]
            for p in range(N):
                V = d[0]
                for k in range(1, m + 1):
                    V += 2 * d[k] * ctab[(k * p) % N]
                pts += 1
                if V < D1 * (1 - mp.mpf(10) ** (-40)):
                    fails += 1
                    print(f'   !!! V_inf < Delta_1 at n={nn}, tau={ts}, p={p}')
                rel = (V - D1) / D1
                if min_rel is None or rel < min_rel[0]:
                    min_rel = (rel, nn, ts, p)
            if nn <= 12:
                # Poisson formula at a few random theta
                for _ in range(3):
                    th = mp.mpf(float(rng.uniform(0, 2 * math.pi)))
                    V = d[0] + 2 * sum(d[k] * mp.cos(k * th) for k in range(1, m + 1))
                    rho = mp.exp(-tau)

                    def fej(x):
                        s_ = mp.sin(x / 2)
                        return (mp.sin(nn * x / 2) / s_) ** 2 / nn

                    def poi(x):
                        return (1 - rho ** 2) / (1 - 2 * rho * mp.cos(x) + rho ** 2)

                    rhs = mp.sinh(m * tau) / (2 * m) * sum(poi(mp.pi * q / m) * fej(th + mp.pi * q / m) for q in range(2 * m))
                    worst_poisson = max(worst_poisson, abs(V - rhs) / abs(V))
        # identity of the proof of thm:B, from eq:K and eq:V with phi_k(r) = r^k (alpha + r^2)^(m-k)
        mp.mp.dps = 60
        for _ in range(4):
            alpha = mp.mpf(float(10 ** rng.uniform(-2, 2)))
            u, v = mp.mpf(float(rng.uniform(-2, 2))), mp.mpf(float(rng.uniform(-2, 2)))
            r, s = mp.sqrt(alpha) * mp.exp(u), mp.sqrt(alpha) * mp.exp(v)
            th = mp.mpf(float(rng.uniform(0, 2 * math.pi)))

            def phi(k, x):
                return x ** k * (alpha + x * x) ** (m - k)

            def K(a_, b_):
                return 1 + 2 * sum(mp.mpf(nn - k) / nn * phi(k, a_) / phi(k, b_) * mp.cos(k * th) for k in range(1, m + 1))

            V = (phi(m, s) ** 2 * K(r, s) + phi(m, r) ** 2 * K(s, r)) / (2 * phi(m, r) * phi(m, s))
            sig = mp.log(mp.cosh(u) / mp.cosh(v))
            Vinf = mp.cosh(m * sig) + 2 * sum(mp.mpf(nn - k) / nn * mp.cosh((m - k) * sig) * mp.cos(k * th) for k in range(1, m + 1))
            rhs = (mp.cosh(m * (u - v)) - mp.cosh(m * sig)) + Vinf
            worst_B = max(worst_B, abs(V - rhs) / abs(V))
            if abs(sig) > abs(u - v) or V <= 0:
                fails += 1
                print(f'   !!! thm:B: |sigma| > |u-v| or V <= 0 at n={nn}')
    print(f'  V_inf >= Delta_1: {pts} grid points (n = 2..40, 64, 100; 8 values of tau; theta = 2 pi p/(4n)), failures {fails}')
    print(f'  smallest (V_inf - Delta_1)/Delta_1: {mp.nstr(min_rel[0], 5)} at n={min_rel[1]}, tau={min_rel[2]}, p={min_rel[3]}')
    print(f'  Poisson formula eq:Vinfpoisson, max rel. error (n <= 12): {mp.nstr(worst_poisson, 3)}')
    print(f'  identity in the proof of thm:B, max rel. error: {mp.nstr(worst_B, 3)}')


def search_part(n, seed):
    per = {2: dict(free=1500, slice=1500, deflate=1000), 3: dict(free=1500, slice=1500, deflate=1000),
           4: dict(free=1500, slice=1500, deflate=1000), 5: dict(free=1500, slice=1500, deflate=1000),
           6: dict(free=1000, slice=1000, deflate=700), 7: dict(free=600, slice=600, deflate=400)}[n]
    print(f'Part 2, n = {n}, seed {seed}; starts per kind {per}')
    accA = L.full_hunt(f'S_inf n={n}', n, 0.0, 0.0, 1.0, per, 10 * seed + 1, decades=0.0)
    print('  ' + L.fmt_acc(f'(f) thm:A, S_inf, n={n}', accA) + f"; polygon classes {len(accA['classes'])} of "
          f'{math.factorial(n - 1)}   ({time.time() - t0:.0f} s)', flush=True)
    accB = L.new_totals()
    for alpha, frac in ((1.0, 1.0), (0.01, 0.25), (100.0, 0.25)):
        pera = {k: max(50, int(v * frac)) for k, v in per.items()}
        L.full_hunt(f'S_alpha n={n} alpha={alpha}', n, 0.0, alpha, math.sqrt(alpha), pera, 10 * seed + 2, acc=accB)
    print('  ' + L.fmt_acc(f'(f) thm:B, S_alpha, n={n}', accB) + f"; polygon classes {len(accB['classes'])} of "
          f'{math.factorial(n - 1)}   ({time.time() - t0:.0f} s)', flush=True)


if n == 0:
    kernel_part()
else:
    search_part(n, seed)
print(f'time {time.time() - t0:.1f} s')

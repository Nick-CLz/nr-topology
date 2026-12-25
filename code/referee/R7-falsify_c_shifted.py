"""R7-falsify_c_shifted.py -- referee R7, part (c): numerical attack on Theorem thm:explicitH (and, for small H,
on the literature statement NR(n,H), n <= 18) for the shifted system eq:Ek

        E_k(x) = sum_j f_k(|x_j|) e^{i k theta_j} = sum_j x_j^k g_k(|x_j|^2) = 0,   k = 1..m = n-1,
        g_k(t) = sum_b gamma_{k,b} t^b (H+1+t)^(m-2b-k)                              (eq:fk)

Statement attacked (thm:explicitH): for H >= n^3/2 every solution x != 0 is a regular n-gon (multiset form).
While this referee round was running the theorem was strengthened to:  every solution x != 0 is a regular n-gon
as soon as (sqrt(H+1) + sqrt(H))^2 >= X_n,  X_n = (n-1)(3n^2-13n+16)/4 (n >= 4), X_3 = 1;  i.e. H >= H*(n) :=
(X_n - 1)^2/(4 X_n)  (H* = 0, 1.78, 6.01, 13.9 for n = 3, 4, 5, 6); in particular for H >= X_n/4 and for
H >= 3 n^3/16.  The group "new" tests exactly these three values of H.
For H in {0, 0.3, 1, 3, 10} a non-polygonal solution would contradict the literature (n <= 18); any hit there is
treated as a probable bug of this script and re-polished with 50-digit arithmetic before being reported.

For each n on the command line (default 3 4 5 6) and each H of the chosen group
     --group large : H = n^3/2, n^3, 5 n^3, 1000 n^3
     --group small : H = 0, 0.3, 1, 3, 10
     --group new   : H = H*(n), X_n/4, 3 n^3/16      (thresholds of the strengthened theorem)
     --H h1,h2,..  : explicit list
the generic search attack_system of R7-falsify_common.py is run (slices of fixed norm rho = sqrt(1+H) 10^U(-3,3)
on the unit sphere via eq:normalise, free norm in the original coordinates, strata with repeated points and
points pinned at 0, deflation, scipy cross-checks, mpmath re-polish).  Every converged end point is checked in
the ORIGINAL coordinates with the direct formula eq:fk (max_k |E_k|/S_k < 1e-12), and for a sample of them the
oscillation of f_x on the unit circle (the definition of the conjecture) is evaluated.
In addition (D3, only H <= 10): scipy trf on residuals computed straight from the definition (FFT of f_x on the
unit circle, numerical Jacobian) -- independent of eq:fk.

usage: python3 R7-falsify_c_shifted.py [n ...] [--group large|small|new] [--H list] [--scale f]
Float64 unless marked mpmath.
"""
import os
import sys
import time

for _v in ('OPENBLAS_NUM_THREADS', 'OMP_NUM_THREADS', 'MKL_NUM_THREADS', 'VECLIB_MAXIMUM_THREADS'):
    os.environ.setdefault(_v, '1')          # many tiny matrices: BLAS threads only add contention
import importlib.util

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
spec = importlib.util.spec_from_file_location('r7common', os.path.join(HERE, 'R7-falsify_common.py'))
C = importlib.util.module_from_spec(spec)
spec.loader.exec_module(C)

args = sys.argv[1:]
scale = 1.0
group = 'large'
Hlist = None
if '--scale' in args:
    i = args.index('--scale')
    scale = float(args[i + 1])
    del args[i:i + 2]
if '--group' in args:
    i = args.index('--group')
    group = args[i + 1]
    del args[i:i + 2]
if '--H' in args:
    i = args.index('--H')
    Hlist = [float(v) for v in args[i + 1].split(',')]
    del args[i:i + 2]
NS = [int(a) for a in args] or [3, 4, 5, 6]

t0 = time.time()
anoms = []
summary = []
from scipy.optimize import least_squares  # noqa: E402

for n in NS:
    m = n - 1
    if Hlist is not None:
        Hs = Hlist
    elif group == 'large':
        Hs = [n ** 3 / 2, float(n ** 3), 5.0 * n ** 3, 1000.0 * n ** 3]
    elif group == 'new':
        Xn = 1.0 if n == 3 else (n - 1) * (3 * n * n - 13 * n + 16) / 4.0
        Hs = sorted({(Xn - 1.0) ** 2 / (4.0 * Xn), Xn / 4.0, 3.0 * n ** 3 / 16.0})
    else:
        Hs = [0.0, 0.3, 1.0, 3.0, 10.0]
    for H in Hs:
        rng = np.random.default_rng(9000 + 100 * n + int(round(7 * H)) % 100000)
        label = f"NR(H={H:g})"
        rho_nat = np.sqrt(1.0 + H)
        prof = C.prof_NR(n, H)
        out = C.attack_system(n, label, prof, C.slice_par_NR(H), rho_nat, rng, scale=scale,
                              mp_kind='NR', mp_par=H, H_def=H)
        anoms += out['anomalies']
        d3 = ''
        if H <= 10.0:
            # D3: residuals straight from the definition: c_k / c_0, k = 1..m, c_k = Fourier coefficients of f_x
            def res_def(zz, H=H, n=n):
                c = C.fourier_def(C.z_to_x(zz), H)
                v = c[1:] / c[0].real
                return np.concatenate([v.real, v.imag])
            cnt = dict(poly=0, other=0, notconv=0)
            B3 = max(6, int(30 * scale))
            x0s = C.normalise(C.starts(rng, n, B3, 'gauss')) * rho_nat * 10.0 ** rng.uniform(-0.7, 0.7, (B3, 1))
            for x0 in x0s:
                sol = least_squares(res_def, C.x_to_z(x0), method='trf', x_scale='jac', xtol=1e-15, ftol=1e-15,
                                    gtol=1e-15, max_nfev=400)
                xx = C.z_to_x(sol.x)
                osc = C.circle_oscillation(xx, H)
                if osc < 1e-9 and np.abs(xx).max() > 1e-6:
                    # final verdict with the well-conditioned relative residual of eq:fk after a short LM polish
                    f = lambda z, prof=prof: C.eval_system(z, prof, relative=True)
                    x2, c2, _ = C.solve_batch(f, xx[None, :], maxit=50)
                    rl = C.rel_residual(x2, prof)[0]
                    if rl < 1e-12 and C.is_regular_polygon(x2)[0]:
                        cnt['poly'] += 1
                    else:
                        cnt['other'] += 1
                        anoms.append(('D3', label, n, 'definition-trf', x2[0].copy()))
                else:
                    cnt['notconv'] += 1
            d3 = f"D3 definition-based trf: {B3} starts -> n-gon {cnt['poly']}, other {cnt['other']}, not converged {cnt['notconv']}"
            print(d3)
        summary.append((n, H, out['starts'], out['conv'], out['poly'], out['other'], len(out['classes']),
                        out.get('strata_min', float('nan')), out.get('psi_min', float('nan')),
                        out.get('min_nc', float('nan')), out.get('osc', float('nan'))))
        print(f"   [n={n} H={H:g} done, elapsed {time.time() - t0:.1f}s]")

print("\n================ summary (generic multi-start A1+A2; strata; deflation) ================")
print(f"{'n':>3s} {'H':>9s} {'H/(n^3/2)':>9s} {'starts':>7s} {'conv':>7s} {'n-gons':>7s} {'other':>6s} {'classes':>8s}"
      f" {'strata min':>11s} {'min psi':>8s} {'min rel(nc)':>12s} {'max osc':>9s}")
for s in summary:
    print(f"{s[0]:3d} {s[1]:9g} {s[1] / (s[0] ** 3 / 2):9.3g} {s[2]:7d} {s[3]:7d} {s[4]:7d} {s[5]:6d} {s[6]:8d} {s[7]:11.4f}"
          f" {s[8]:8.4f} {s[9]:12.3e} {s[10]:9.2e}")


def mp_info(lab):
    return 'NR', float(lab.split('=')[1].rstrip(')'))


C.report_anomalies(anoms, mp_info)
print(f"total time {time.time() - t0:.1f}s")

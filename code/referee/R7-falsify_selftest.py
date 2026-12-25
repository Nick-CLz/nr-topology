"""R7-falsify_selftest.py -- validates the referee's own tool chain (R7-falsify_common.py) before it is used
to attack the statements of the paper.  Float64 unless stated.  Prints PASS/FAIL per item; exit code 1 on FAIL.

 T1  eq:fk:   r^k g_k(r^2)  ==  k-th cosine coefficient of (H+1+r^2+2r cos psi)^m   (FFT quadrature, exact rule)
              and == exp(nrcore.log_f_direct)  (the trusted helper)
 T2  lem:fourier: Fourier coefficient c_k of f_x on the unit circle (straight from the definition of the
              conjecture) == (-1)^k conj(E_k(x)), E_k computed from the profile
 T3  family eq:Ffamily: specialisations to NR(H), S_inf, S_alpha, power sums; G_k = eta^(m-k) F_k(a; eps/eta, 1/eta)
 T4  analytic Jacobians (absolute / relative / multiplicities / sphere / deflated) vs central differences
 T5  regular polygons are zeros of all systems; classifier; LM converges from perturbed polygons
 T6  mpmath polisher: perturbed polygon -> polygon, residual and defect < 1e-40 (50 digits)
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
import nrcore  # noqa: E402  (path set by the common module)

t0 = time.time()
rng = np.random.default_rng(20261225)
FAILS = []


def report(name, ok, info=''):
    print(f"[{'PASS' if ok else 'FAIL'}] {name}  {info}")
    if not ok:
        FAILS.append(name)


# ---- T1 -------------------------------------------------------------------------------------------------------
# float: the N-point rule is exact for trigonometric polynomials, but in float64 its absolute error is
# ~1e-16 * max of the integrand, so the comparison is made relative to f_0 (conditioning-aware) ...
worst1 = 0.0
worst1b = 0.0
for n in (2, 3, 4, 5, 6, 7, 9, 12):
    m = n - 1
    for H in (0.0, 0.3, 1.0, 13.5, 108.0, 1e4):
        prof = C.prof_NR(n, H)
        r = np.exp(rng.uniform(-2, 2, 7))
        g, _ = prof(r ** 2)
        N = 4 * m + 16
        psi = 2 * np.pi * np.arange(N) / N
        vals = (H + 1 + r[:, None] ** 2 + 2 * r[:, None] * np.cos(psi)[None, :]) ** m
        cf = np.fft.fft(vals, axis=1).real / N                       # cosine coefficients k = 0..N-1
        lf = nrcore.log_f_direct(n, H, r)
        for k in range(1, m + 1):
            fk = r ** k * g[k - 1]
            worst1 = max(worst1, (np.abs(fk - cf[:, k]) / cf[:, 0]).max())
            worst1b = max(worst1b, np.abs(np.log(fk) - lf[:, k]).max())
report('T1 eq:fk vs quadrature of the integral (float, error relative to f_0)', worst1 < 1e-12, f'max dev {worst1:.2e}')
report('T1 eq:fk vs nrcore.log_f_direct', worst1b < 1e-10, f'max |dlog| {worst1b:.2e}')
# ... and in mpmath (40 digits), relative to f_k itself, including large H
import mpmath as mp  # noqa: E402
mp.mp.dps = 100      # the high modes are ~1e-28 of the mean for large H: 100 digits keep 30 significant ones
worst1m = mp.mpf(0)
for n, H, r in [(3, 0, '0.37'), (5, '13.5', '2.9'), (7, 108, '0.011'), (7, 0, 1), (12, 10000, '31.7'), (9, '0.3', '0.5')]:
    m = n - 1
    Hm = mp.mpf(H)
    rm = mp.mpf(r)
    N = 2 * m + 3
    vals = [(Hm + 1 + rm ** 2 + 2 * rm * mp.cos(2 * mp.pi * p_ / N)) ** m for p_ in range(N)]
    profm = C.mp_profile('NR', n, Hm)
    gm, _ = profm(rm ** 2)
    for k in range(0, m + 1):
        quad = sum(vals[p_] * mp.cos(2 * mp.pi * k * p_ / N) for p_ in range(N)) / N
        if k >= 1:
            worst1m = max(worst1m, abs(rm ** k * gm[k - 1] / quad - 1))
report('T1 eq:fk vs quadrature (mpmath, 100 digits, relative to f_k)', worst1m < mp.mpf(10) ** -30, f'max rel dev {mp.nstr(worst1m, 3)}')

# ---- T2 -------------------------------------------------------------------------------------------------------
worst2 = 0.0
for n in (2, 3, 4, 5, 6, 7):
    m = n - 1
    for H in (0.0, 0.3, 1.0, 3.0, 10.0, 62.5):
        prof = C.prof_NR(n, H)
        for _ in range(20):
            x = C.cgauss(rng, n) * 10.0 ** rng.uniform(-1, 1)
            E, S = C.eval_E(x[None, :], prof)
            c = C.fourier_def(x, H)
            for k in range(1, m + 1):
                worst2 = max(worst2, abs(c[k] - (-1) ** k * np.conj(E[0, k - 1])) / abs(c[0]))
report('T2 lem:fourier: definition (FFT of f_x) vs E_k from eq:fk (float, relative to mean of f_x)', worst2 < 1e-12,
       f'max dev {worst2:.2e}')
worst2m = mp.mpf(0)
for n, H in [(3, 0), (4, '0.3'), (5, '62.5'), (6, 108), (7, 3), (7, 100000)]:
    m = n - 1
    Hm = mp.mpf(H)
    profm = C.mp_profile('NR', n, Hm)
    xs = [mp.mpc(*rng.normal(size=2)) * mp.mpf(10) ** rng.uniform(-1, 1) for _ in range(n)]
    E, S, _ = C.mp_E_and_jac(xs, profm)
    N = 2 * m + 3
    zs = [mp.expjpi(mp.mpf(2 * p_) / N) for p_ in range(N)]
    f = [sum((Hm + abs(zc - xj) ** 2) ** m for xj in xs) for zc in zs]
    for k in range(1, m + 1):
        ck = sum(f[p_] * mp.expjpi(-mp.mpf(2 * k * p_) / N) for p_ in range(N)) / N
        worst2m = max(worst2m, abs(ck - (-1) ** k * mp.conj(E[k - 1])) / S[k - 1])
report('T2 lem:fourier (mpmath, 100 digits, relative to S_k)', worst2m < mp.mpf(10) ** -30, f'max rel dev {mp.nstr(worst2m, 3)}')
mp.mp.dps = 15

# ---- T3 -------------------------------------------------------------------------------------------------------
from math import comb  # noqa: E402
worst3 = 0.0
for n in (2, 3, 4, 5, 6, 7, 10):
    m = n - 1
    t = np.exp(rng.uniform(-3, 3, (4, n)))
    bin_ = np.array([comb(m, k) for k in range(1, m + 1)], float)[:, None, None]
    for H in (0.0, 0.7, 31.0):
        gA, gpA = C.prof_NR(n, H)(t)
        gB, gpB = C.prof_family(n, 1.0 / (1 + H), 1.0 + H, 1.0)(t)
        worst3 = max(worst3, np.abs(gB / gA - 1).max(), np.abs((gpB - gpA) / (np.abs(gpA) + 1e-300)).max())
    gA, gpA = C.prof_Sinf(n)(t)
    gB, gpB = C.prof_family(n, rng.uniform(), 0.0, 1.0)(t)
    worst3 = max(worst3, np.abs(gB / (bin_ * gA) - 1).max(), np.abs(gpB - bin_ * gpA).max() / np.abs(bin_ * gpA + 1e-300).max())
    for al in (0.2, 1.0, 5.0):
        gA, gpA = C.prof_Salpha(n, al)(t)
        gB, gpB = C.prof_family(n, 0.0, al, 1.0)(t)
        worst3 = max(worst3, np.abs(gB / (bin_ * gA) - 1).max())
    gB, gpB = C.prof_family(n, rng.uniform(), 1.0, 0.0)(t)
    worst3 = max(worst3, np.abs(gB / bin_ - 1).max(), np.abs(gpB).max())
    # G_k(a; eps, eta) = eta^(m-k) F_k(a; eps/eta, 1/eta)
    for _ in range(5):
        eps = rng.uniform()
        eta = np.exp(rng.uniform(-3, 3))
        gG, _ = C.prof_family(n, eps, 1.0, eta)(t)
        gF, _ = C.prof_family(n, eps, 1.0 / eta, 1.0)(t)
        fac = np.array([eta ** (m - k) for k in range(1, m + 1)])[:, None, None]
        worst3 = max(worst3, np.abs(gG / (fac * gF) - 1).max())
report('T3 family eq:Ffamily specialisations and G-chart', worst3 < 1e-10, f'max rel dev {worst3:.2e}')

# ---- T4 -------------------------------------------------------------------------------------------------------


def fd_jac(fun, z, h=1e-6):
    B, N = z.shape
    r0, _ = fun(z)
    J = np.empty((B, r0.shape[1], N))
    for i in range(N):
        e = np.zeros(N)
        e[i] = h
        rp, _ = fun(z + e)
        rm, _ = fun(z - e)
        J[:, :, i] = (rp - rm) / (2 * h)
    return J


worst4 = 0.0
for n in (2, 3, 4, 5, 7):
    m = n - 1
    profs = [('Sinf', C.prof_Sinf(n)), ('Salpha', C.prof_Salpha(n, 1.0)), ('NR0', C.prof_NR(n, 0.0)),
             ('NR3', C.prof_NR(n, 3.0)), ('fam', C.prof_family(n, 0.37, 0.6, 0.4))]
    z = C.x_to_z(C.cgauss(rng, (6, n)))
    mult = np.ones(n)
    if n >= 3:
        mult[0] = 2
    for name, prof in profs:
        for kw in (dict(relative=True), dict(relative=False), dict(relative=True, sphere=True),
                   dict(relative=True, mult=mult), dict(relative=False, scale=np.arange(1, m + 1) * 1.5)):
            f = lambda zz, prof=prof, kw=kw: C.eval_system(zz, prof, **kw)
            _, Ja = f(z)
            Jn = fd_jac(f, z)
            worst4 = max(worst4, np.abs(Ja - Jn).max() / (np.abs(Jn).max() + 1e-300))
        f = lambda zz, prof=prof: C.eval_deflated(zz, prof)
        _, Ja = f(z)
        Jn = fd_jac(f, z)
        worst4 = max(worst4, np.abs(Ja - Jn).max() / (np.abs(Jn).max() + 1e-300))
report('T4 analytic Jacobians vs central differences', worst4 < 2e-6, f'max rel dev {worst4:.2e}')

# ---- T5 -------------------------------------------------------------------------------------------------------
worst5 = 0.0
okc = True
for n in (2, 3, 4, 5, 6, 7):
    m = n - 1
    for name, prof in [('Sinf', C.prof_Sinf(n)), ('Salpha', C.prof_Salpha(n, 1.0)), ('NR0', C.prof_NR(n, 0.0)),
                       ('NR', C.prof_NR(n, n ** 3 / 2)), ('fam', C.prof_family(n, 0.2, 0.3, 0.7))]:
        R = 10.0 ** rng.uniform(-1, 1, 8)
        x = R[:, None] * np.exp(2j * np.pi * (rng.permuted(np.tile(np.arange(n), (8, 1)), axis=1) / n + rng.uniform(size=(8, 1))))
        worst5 = max(worst5, C.rel_residual(x, prof).max())
        okc &= bool(C.is_regular_polygon(x).all()) and C.polygon_defect(x).max() < 1e-12
        y = x * (1 + 1e-4 * C.cgauss(rng, x.shape))
        okc &= not bool(C.is_regular_polygon(y).any())
        # LM from perturbed polygons
        f = lambda zz, prof=prof: C.eval_system(zz, prof, relative=True)
        zs, c, nit = C.lm_batch(f, C.x_to_z(x * np.exp(0.05 * C.cgauss(rng, x.shape))))
        zs, c = C.gn_polish(f, zs, c)
        xs = C.z_to_x(zs)
        okc &= bool((C.rel_residual(xs, prof) < 1e-12).all()) and bool(C.is_regular_polygon(xs).all())
    if n >= 3:   # things that must NOT be classified as polygons
        x = np.exp(2j * np.pi * np.arange(n) / n)
        bad = [np.concatenate([x[:-1], [x[0]]]), np.concatenate([x[:-1], [0.0]]), x * np.linspace(1, 1.001, n)]
        okc &= not any(bool(C.is_regular_polygon(b[None, :])[0]) for b in bad)
report('T5 polygons are zeros (rel. residual)', worst5 < 1e-13, f'max {worst5:.2e}')
report('T5 classifier and LM from perturbed polygons', okc)

# ---- T6 -------------------------------------------------------------------------------------------------------
import mpmath as mp  # noqa: E402
ok6 = True
info6 = []
for n, kind, par in [(3, 'Sinf', None), (5, 'Salpha', 1), (4, 'NR', 0), (6, 'NR', 108), (5, 'family', (0.3, 0.4, 0.6))]:
    x = np.exp(2j * np.pi * rng.permutation(n) / n) * 0.8
    x = x * np.exp(0.02 * C.cgauss(rng, n))
    xs, rel, it, last = C.mp_polish(x, kind, par, dps=50)
    dfc = C.mp_polygon_defect(xs, dps=50)
    info6.append(f"{kind}{n}: res {mp.nstr(rel, 3)}, defect {mp.nstr(dfc, 3)}, it {it}")
    ok6 &= (rel < mp.mpf(10) ** -40) and (dfc < mp.mpf(10) ** -40)
report('T6 mpmath polisher (50 digits)', ok6, '; '.join(info6))

print(f"time {time.time() - t0:.1f}s")
if FAILS:
    print('FAILED:', FAILS)
    sys.exit(1)
print('ALL SELF-TESTS PASSED')

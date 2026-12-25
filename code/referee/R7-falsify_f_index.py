"""R7-falsify_f_index.py -- referee R7, part (f): numerical attack on Theorem thm:index (ii):
"for every mu in Q each polygon class is a nondegenerate zero of sigma_mu of index +1".

The index of a nondegenerate zero [a*] is the sign of the determinant of the intrinsic derivative, i.e. of the
restriction of the real differential dF(a*) : C^n -> C^m to the complex orthogonal complement (C a*)^perp,
computed with the complex orientations of source and target:
     source basis (v_1, i v_1, ..., v_m, i v_m)  for a complex basis v_1..v_m of (C a*)^perp,
     target coordinates (Re F_1, Im F_1, ..., Re F_m, Im F_m).
The sign does not depend on the complex basis (a complex-linear change of basis has positive real determinant);
this is itself tested by using random complex bases.

F1 (float64)  n = 2..8, parameters of the closed rectangle (interior, the four sides, the corners, both charts
              F(.; eps*delta, delta) and G(.; eps, eta)), ALL (n-1)! labellings of the polygon up to n = 6 (random
              ones beyond), random complex bases: sign of det, and log10 of the smallest |det| normalised.
F2 (float64)  standard labelling a*_j = R w^j and the Fourier basis v_l = (w^{jl} a*_j)_j, l = 1..m: the determinant is
              compared with the closed formula that follows from the computation in the proof of lem:nondeg,
                  det = prod_{k < n-k} [ n^2 R^n (a_k a_{n-k} - b_k b_{n-k}) ]^2 * prod_{2k = n} n^2 R^n (a_k^2 - b_k^2) * R^(2 m)... (see code)
              (value AND sign).
F3 (mpmath, 40 digits)  n = 3, 4, 5 at the corners, on the sides and at interior points: sign of det.
F4 (float64)  control: the same procedure applied to the complex conjugate section conj(F) gives sign (-1)^m
              (so the procedure is able to return -1).

NOTE on notation.  While this referee round was running the paper was revised: the two charts F(.; eps*delta, delta)
and G(.; eps, eta) were replaced by the single polynomial family eq:Phifamily,
     Phi_k(a; eps, s) = sum_j a_j^k sum_b gamma_{k,b} eps^b [s(1-s)]^b |a_j|^{2b} (s + (1-s)|a_j|^2)^(m-2b-k),   (eps, s) in [0,1]^2,
with s = delta/(1+delta).  This script works with homogeneous parameters (eps, p, q),
     g_k(t) = sum_b gamma_{k,b} (eps p q)^b t^b (p + q t)^(m-2b-k),
for which (p,q) = (delta,1) is F, (p,q) = (1,eta) is G and (p,q) = (s,1-s) is Phi; g_k is homogeneous of degree m-k
in (p,q), so the three forms differ only by positive factors on the components k, which change neither the rank,
nor the kernel, nor the sign of the determinant below.  The categories 'Phi square' and 'Phi sides' sample (eps, s)
directly in the closed square of the revised paper (sides s = 0, s = 1, eps = 0, eps = 1).

usage: python3 R7-falsify_f_index.py [--nmax 8] [--samples 4000]
"""
import os
import sys
import time
import math
import itertools

for _v in ('OPENBLAS_NUM_THREADS', 'OMP_NUM_THREADS', 'MKL_NUM_THREADS', 'VECLIB_MAXIMUM_THREADS'):
    os.environ.setdefault(_v, '1')
import importlib.util

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
spec = importlib.util.spec_from_file_location('r7common', os.path.join(HERE, 'R7-falsify_common.py'))
C = importlib.util.module_from_spec(spec)
spec.loader.exec_module(C)

args = sys.argv[1:]


def opt(name, default, typ):
    if name in args:
        return typ(args[args.index(name) + 1])
    return default


NMAX = opt('--nmax', 8, int)
NS_ = opt('--samples', 4000, int)
t0 = time.time()
rng = np.random.default_rng(271828)


def param_sample(rng, cat):
    if cat == 'interior':
        return rng.uniform(), 10.0 ** rng.uniform(-6, 6), 1.0
    if cat == 'interiorG':
        return rng.uniform(), 1.0, 10.0 ** rng.uniform(-6, 6)
    if cat == 'delta=0':
        return rng.uniform(), 0.0, 1.0
    if cat == 'eps=0':
        return 0.0, 10.0 ** rng.uniform(-6, 6), 1.0
    if cat == 'eps=1':
        return 1.0, 10.0 ** rng.uniform(-6, 6), 1.0
    if cat == 'delta=inf':
        return rng.uniform(), 1.0, 0.0
    if cat == 'near delta=0':
        return rng.uniform(), 10.0 ** rng.uniform(-14, -6), 1.0
    if cat == 'near delta=inf':
        return rng.uniform(), 1.0, 10.0 ** rng.uniform(-14, -6)
    if cat == 'corners':
        c = rng.integers(0, 4)
        return [(0.0, 0.0, 1.0), (1.0, 0.0, 1.0), (0.0, 1.0, 0.0), (1.0, 1.0, 0.0)][c]
    if cat == 'Phi square':
        s_ = rng.uniform()
        return rng.uniform(), s_, 1.0 - s_
    if cat == 'Phi sides':
        side = rng.integers(0, 4)
        u_ = rng.uniform()
        return [(u_, 0.0, 1.0), (u_, 1.0, 0.0), (0.0, u_, 1.0 - u_), (1.0, u_, 1.0 - u_)][side]
    raise ValueError(cat)


CATS = ['interior', 'interiorG', 'delta=0', 'eps=0', 'eps=1', 'delta=inf', 'near delta=0', 'near delta=inf', 'corners', 'Phi square', 'Phi sides']


def complement_basis(a, rng, kind='random'):
    """complex basis (n x m) of {v : sum_j conj(a_j) v_j = 0}."""
    n = a.size
    m = n - 1
    if kind == 'fourier':
        w = np.exp(2j * np.pi * np.arange(n) / n)
        return np.stack([w ** l * a for l in range(1, m + 1)], axis=1)
    V = C.cgauss(rng, (n, m))
    V = V - np.outer(a, np.conj(a) @ V) / (np.conj(a) @ a)
    return V


def real_basis(V):
    """columns (v_1, i v_1, ..., v_m, i v_m) in the real coordinates (Re, Im)."""
    n, m = V.shape
    B = np.empty((2 * n, 2 * m))
    for l in range(m):
        v = V[:, l]
        B[:, 2 * l] = np.concatenate([v.real, v.imag])
        B[:, 2 * l + 1] = np.concatenate([-v.imag, v.real])
    return B


def intrinsic(n, prof, a, V, conj=False):
    r, J = C.eval_system(C.x_to_z(a)[None, :], prof, relative=False)
    J = J[0].copy()
    if conj:
        J[1::2] *= -1.0                      # conjugate section: Im F_k -> -Im F_k
    # row scaling by positive numbers does not change the sign; it only keeps the determinant in range
    sc = np.array([np.linalg.norm(J[2 * k:2 * k + 2]) for k in range(n - 1)])
    M = (J / np.repeat(sc, 2)[:, None]) @ real_basis(V)
    return M, sc


print("F1 (float64): sign of the determinant of the intrinsic derivative at polygon classes")
print(f"{'n':>3s} {'samples':>8s} {'labellings':>11s} {'sign +':>8s} {'sign -':>7s} {'min smallest sing. value (orthonormalised)':>43s}")
tot_minus = 0
for n in range(2, NMAX + 1):
    m = n - 1
    if n <= 6:
        perms = [(0,) + p for p in itertools.permutations(range(1, n))]
    else:
        perms = None
    plus = minus = 0
    seen = set()
    smin = np.inf
    for it in range(NS_):
        cat = CATS[it % len(CATS)]
        eps, p, q = param_sample(rng, cat)
        prof = C.prof_family(n, eps, p, q)
        if perms is not None:
            perm = np.array(perms[it % len(perms)])
        else:
            perm = np.concatenate([[0], 1 + rng.permutation(n - 1)])
        seen.add(tuple(int(v) for v in perm))
        R = 1.0 / math.sqrt(n) if it % 4 else 10.0 ** rng.uniform(-2, 2)
        a = R * np.exp(2j * np.pi * (perm / n + rng.uniform()))
        V = complement_basis(a, rng)
        M, sc = intrinsic(n, prof, a, V)
        s, ld = np.linalg.slogdet(M)
        if s > 0:
            plus += 1
        else:
            minus += 1
        # conditioning with an orthonormal complex basis (QR of V)
        Qm, _ = np.linalg.qr(V)
        Mo, _ = intrinsic(n, prof, a, Qm)
        smin = min(smin, np.linalg.svd(Mo, compute_uv=False)[-1])
        if np.linalg.slogdet(Mo)[0] != s:
            minus += 1000000            # sign depends on the basis: would be a bug or a degenerate zero
    tot_minus += minus
    print(f"{n:3d} {NS_:8d} {len(seen):11d} {plus:8d} {minus:7d} {smin:43.4e}")
print(f"   total number of negative signs: {tot_minus}   [elapsed {time.time() - t0:.1f}s]")

# ----------------------------------------------------------------------------------------------------- F2
print("\nF2 (float64): standard labelling, Fourier basis: determinant vs the closed formula from the proof of lem:nondeg")
# In the basis v_l = w^{.l} a* (xi = e_l, xihat_{l'} = delta_{l l'}):  dF_k[v_l] = n R^k ( a_k [l = n-k] + b_k conj-part [l = k] ),
# and on i v_l:  n R^k ( i a_k [l = n-k] - i b_k [l = k] ).  For the pair {k, n-k}, k < n-k, the real 4x4 block has
# determinant (n R^k)^2 (n R^(n-k))^2 (a_k a_{n-k} - b_k b_{n-k})^2 ; for 2k = n the 2x2 block has determinant
# (n R^k)^2 (a_k^2 - b_k^2).  Total: det = prod_k (n R^k)^2 * prod_{k<n-k} (a_k a_{n-k} - b_k b_{n-k})^2 * prod_{2k=n} (a_k^2 - b_k^2).
maxdev = 0.0
allpos = True
for n in range(2, NMAX + 1):
    m = n - 1
    for it in range(300):
        cat = CATS[it % len(CATS)]
        eps, p, q = param_sample(rng, cat)
        prof = C.prof_family(n, eps, p, q)
        R = 10.0 ** rng.uniform(-0.5, 0.5)
        a = R * np.exp(2j * np.pi * np.arange(n) / n)
        V = complement_basis(a, rng, 'fourier')
        r, J = C.eval_system(C.x_to_z(a)[None, :], prof, relative=False)
        M = J[0] @ real_basis(V)
        s, ld = np.linalg.slogdet(M)
        g, gp = prof(np.array([R * R]))
        t = R * R
        ak = np.array([k * g[k - 1, 0] + t * gp[k - 1, 0] for k in range(1, m + 1)])
        bk = np.array([t * gp[k - 1, 0] for k in range(1, m + 1)])
        logpred = sum(2 * math.log(n * R ** k) for k in range(1, m + 1))
        for k in range(1, m + 1):
            if k < n - k:
                logpred += 2 * math.log(ak[k - 1] * ak[n - k - 1] - bk[k - 1] * bk[n - k - 1])
            elif 2 * k == n:
                logpred += math.log(ak[k - 1] ** 2 - bk[k - 1] ** 2)
        allpos &= (s > 0)
        maxdev = max(maxdev, abs(ld - logpred) / max(1.0, abs(logpred)))
print(f"   n = 2..{NMAX}, 300 parameter values each: all signs +: {allpos};  max relative deviation of log|det| from the formula: {maxdev:.2e}")

# ----------------------------------------------------------------------------------------------------- F3
import mpmath as mp  # noqa: E402
mp.mp.dps = 40
print("\nF3 (mpmath, 40 digits): sign of det at corners / sides / interior, n = 3, 4, 5, all labellings")
cases = [('corner eps=0,delta=0', (0, 0, 1)), ('corner eps=1,delta=0', (1, 0, 1)), ('corner eps=0,delta=inf', (0, 1, 0)),
         ('corner eps=1,delta=inf', (1, 1, 0)), ('side delta=0', ('0.37', 0, 1)), ('side eps=0', (0, '2.5', 1)),
         ('side eps=1 (H=0)', (1, '0.8', 1)), ('side delta=inf', ('0.61', 1, 0)), ('interior', ('0.3', '1.7', 1)),
         ('interior G-chart', ('0.9', 1, '0.004')), ('Phi (eps,s)=(0.3,0.6)', ('0.3', '0.6', '0.4')), ('Phi (eps,s)=(1,0.999)', (1, '0.999', '0.001'))]
neg3 = 0
cnt3 = 0
mindet = mp.inf
for n in (3, 4, 5):
    m = n - 1
    for name, par in cases:
        prof = C.mp_profile('family', n, par)
        for perm in itertools.permutations(range(1, n)):
            perm = (0,) + perm
            R = 1 / mp.sqrt(n)
            ph = mp.mpf(float(rng.uniform()))
            xs = [R * mp.expjpi(2 * (mp.mpf(perm[j]) / n + ph)) for j in range(n)]
            E, S, J = C.mp_E_and_jac(xs, prof)
            # random complex basis of the complement
            Vr = C.cgauss(rng, (n, m))
            V = [[mp.mpc(complex(Vr[j, l])) for l in range(m)] for j in range(n)]
            nrm = sum(abs(v) ** 2 for v in xs)
            for l in range(m):
                ip = sum(mp.conj(xs[j]) * V[j][l] for j in range(n)) / nrm
                for j in range(n):
                    V[j][l] -= xs[j] * ip
            B = mp.matrix(2 * n, 2 * m)
            for l in range(m):
                for j in range(n):
                    B[j, 2 * l] = V[j][l].real
                    B[n + j, 2 * l] = V[j][l].imag
                    B[j, 2 * l + 1] = -V[j][l].imag
                    B[n + j, 2 * l + 1] = V[j][l].real
            # normalise rows of J (positive factors)
            for k in range(m):
                s = mp.sqrt(sum(J[2 * k, c] ** 2 + J[2 * k + 1, c] ** 2 for c in range(2 * n)))
                for c in range(2 * n):
                    J[2 * k, c] /= s
                    J[2 * k + 1, c] /= s
            M = J * B
            d = mp.det(M)
            cnt3 += 1
            if d <= 0:
                neg3 += 1
                print(f"     NEGATIVE: n={n} {name} perm={perm} det={mp.nstr(d, 10)}")
            mindet = min(mindet, d)
print(f"   {cnt3} determinants, non-positive: {neg3}; smallest determinant (rows normalised, random basis): {mp.nstr(mindet, 5)}")

# ----------------------------------------------------------------------------------------------------- F4
print("\nF4 (float64) control: conjugate section conj(F) -> expected sign (-1)^m")
okc = True
for n in range(2, NMAX + 1):
    m = n - 1
    signs = set()
    for it in range(200):
        eps, p, q = param_sample(rng, CATS[it % len(CATS)])
        prof = C.prof_family(n, eps, p, q)
        a = np.exp(2j * np.pi * (rng.permutation(n) / n + rng.uniform())) / math.sqrt(n)
        M, _ = intrinsic(n, prof, a, complement_basis(a, rng), conj=True)
        signs.add(int(np.linalg.slogdet(M)[0]))
    okc &= (signs == {(-1) ** m})
    print(f"   n={n}: signs found {sorted(signs)}, expected {(-1) ** m}")
print(f"   control behaves as expected: {okc}")
print(f"\nRESULT: {'index +1 at every polygon class in every sample' if (tot_minus == 0 and allpos and neg3 == 0) else 'ANOMALY -- see above'}")
print(f"total time {time.time() - t0:.1f}s")

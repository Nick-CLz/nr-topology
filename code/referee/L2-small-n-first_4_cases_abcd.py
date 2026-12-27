"""L2-small-n-first, script 4: every intermediate claim of the cases (a)-(d), n = 4, on random admissible data.

"Admissible for k" means: there are weights 0 < w1 <= w2 <= w3 <= w4 with sum_j w_j z_j^k = 0, where
    z4 = e^{-i al}, z3 = e^{i al}, z2 = -e^{i(De-de)}, z1 = -e^{i(De+de)}.
With w1 = a, w2 = a+b, w3 = a+b+c, w4 = a+b+c+d (a > 0; b, c, d >= 0) the equation is
    a S4 + b S3 + c S2 + d S1 = 0,   S1 = z4^k, S2 = z4^k+z3^k, S3 = S2+z2^k, S4 = S3+z1^k,
and the solutions form a polyhedral cone whose extreme rays have at most three nonzero coefficients.
We enumerate the extreme rays and take random combinations, so that ALL admissible weights can occur.
The angles (al, de, De) are sampled without using any claim of the text.
"""
import os
for _v in ('OMP_NUM_THREADS', 'OPENBLAS_NUM_THREADS', 'VECLIB_MAXIMUM_THREADS', 'MKL_NUM_THREADS'):
    os.environ[_v] = '1'                              # one core
import numpy as np

rng = np.random.default_rng(31415926)
deg = np.pi / 180
TRIPLES = [(0, 1, 2), (0, 1, 3), (0, 2, 3), (1, 2, 3)]


def wrap(t, period=360.0):
    """representative in (-period/2, period/2]"""
    h = period / 2
    t = np.mod(t + h, period) - h
    return np.where(t <= -h, h, t)


def zs(al, de, De):
    al, de, De = al * deg, de * deg, De * deg
    return np.array([-np.exp(1j * (De + de)), -np.exp(1j * (De - de)), np.exp(1j * al), np.exp(-1j * al)])


def rays(al, de, De, k):
    """array (4 triples, 4 coefficients of S1..S4, m) of extreme rays (NaN if not a ray)"""
    z = zs(al, de, De) ** k
    S2 = 2 * np.cos(k * al * deg) + 0j                 # z3^k + z4^k; exactly 0 for alpha = 45, k = 2
    S2 = np.where(abs(S2) < 1e-14, 0, S2)              # (otherwise rounding creates spurious rays there)
    S = np.array([z[3], S2, S2 + z[1], S2 + z[1] + z[0]])
    cr = lambda u, v: u.real * v.imag - u.imag * v.real
    out = np.full((4, 4, len(al)), np.nan)
    for t, (i, j, l) in enumerate(TRIPLES):
        ci, cj, cl = cr(S[j], S[l]), cr(S[l], S[i]), cr(S[i], S[j])
        s = np.sign(ci + cj + cl)
        ci, cj, cl = ci * s, cj * s, cl * s
        good = (ci >= 0) & (cj >= 0) & (cl >= 0) & (s != 0)
        tot = np.where(good, ci + cj + cl, 1.0)
        r = np.zeros((4, len(al)))
        r[i], r[j], r[l] = ci / tot, cj / tot, cl / tot
        out[t] = np.where(good, r, np.nan)
    return out


def feasible(R):
    """is there a solution with a > 0 (a = coefficient of S4)?"""
    return np.any(np.nan_to_num(R[:, 3], nan=0.0) > 0, axis=0)


def weights(R):
    """random element of the cone, as w1..w4 (columns with a > 0 almost surely)"""
    m = R.shape[2]
    lam = rng.exponential(size=(4, m)) * np.where(rng.random((4, m)) < 0.3, 1e-3, 1.0)
    c = np.einsum('tm,tcm->cm', lam, np.nan_to_num(R, nan=0.0))   # coefficients of S1..S4 = (d, c, b, a)
    a, b, cc, d = c[3], c[2], c[1], c[0]
    return np.array([a, a + b, a + b + cc, a + b + cc + d])


def PR(w, al, de, k):
    P = w[3] * np.exp(-1j * k * al * deg) + w[2] * np.exp(1j * k * al * deg)
    R = w[1] * np.exp(-1j * k * de * deg) + w[0] * np.exp(1j * k * de * deg)
    return P, R


def between(t, u, v, eps=1e-6):
    lo, hi = np.minimum(u, v), np.maximum(u, v)
    return (t >= lo - eps) & (t <= hi + eps)


A = lambda x: np.angle(x) / deg          # argument in degrees
TOL = 1e-6


def report(name, ok):
    print(f'   {"ok  " if np.all(ok) else "FAIL"} {name}: {np.size(ok)} data, {np.size(ok) - np.count_nonzero(ok)} violations')


# ====================================================================== (a) alpha = 90
print('(a) alpha = 90')
M = 1_000_000
de = rng.uniform(-90, 90, M)
De = rng.uniform(-180, 180, M)
R2 = rays(np.full(M, 90.0), de, De, 2)
f = feasible(R2)
# the k=2 equation needs z1^2 = z2^2 = 1; random points never satisfy this: the slack is w3+w4-Re(w2 z2^2+w1 z1^2) > 0
print(f'   k=2 admissible for random (delta, Delta): {f.sum()} of {M} (claim: only z1^2 = z2^2 = 1)')
w = np.sort(rng.exponential(size=(4, M)), axis=0)
z = zs(np.full(M, 90.0), de, De)
slack = w[2] + w[3] - (w[1] * z[1] ** 2 + w[0] * z[0] ** 2).real
lowb = w[0] * (1 - (z[0] ** 2).real) + w[1] * (1 - (z[1] ** 2).real)
report('w3+w4 - Re(w2 z2^2+w1 z1^2) >= w1(1-Re z1^2)+w2(1-Re z2^2) >= 0', (slack >= lowb - 1e-12) & (lowb >= 0))
for s1 in (1, -1):
    for s2 in (1, -1):
        print(f'   z1={s1:+d}, z2={s2:+d}: real part for k=1 is {s1:+d} w1 {s2:+d} w2, zero for positive weights: {s1 * s2 < 0}')

# ====================================================================== (b) alpha = |delta| = 45
print('(b) alpha = |delta| = 45')
w = np.sort(rng.exponential(size=(4, M)), axis=0)
for sgn in (1, -1):
    P, R = PR(w, np.full(M, 45.0), np.full(M, 45.0 * sgn), 1)
    e = max(np.max(abs(abs(P) ** 2 - w[2] ** 2 - w[3] ** 2)), np.max(abs(abs(R) ** 2 - w[0] ** 2 - w[1] ** 2)))
    diff = abs(P) ** 2 - abs(R) ** 2
    # |P|^2-|R|^2 = (w3^2-w1^2)+(w4^2-w2^2), both terms >= 0
    report(f'delta={45*sgn:+d}: |P_1|^2-|R_1|^2 = (w3^2-w1^2)+(w4^2-w2^2) >= 0 (error {e:.1e})',
           (abs(diff - (w[2] ** 2 - w[0] ** 2) - (w[3] ** 2 - w[1] ** 2)) < 1e-9 * (1 + w[3] ** 2)) & (diff > 0))

# ====================================================================== (c) alpha <= 45
print('(c) 0 <= alpha <= 45, not alpha = |delta| = 45; delta in (-90, 90], Delta in (-180, 180]')
M = 6_000_000
al = rng.uniform(0, 45, M)
al[:M // 20] = 45.0                                   # alpha = 45 exactly
al[M // 20:M // 10] = 45.0 * (1 - 10 ** rng.uniform(-6, 0, M // 10 - M // 20))
de = rng.uniform(-90, 90, M)
De = rng.uniform(-180, 180, M)
half = rng.random(M) < 0.5
De[half] = rng.uniform(-60, 60, half.sum())           # denser sampling of a part of the circle
R1 = rays(al, de, De, 1)
f1 = feasible(R1)
R2 = rays(al, de, De, 2)
f2 = feasible(R2)
print(f'   admissible for k=1: {f1.sum()}, for k=2: {f2.sum()}, for both: {(f1 & f2).sum()}  (claim: never both)')
report('k=1 admissible => |delta| <= alpha', abs(de[f1]) <= al[f1] + TOL)
i = np.flatnonzero(f1)
a_, d_, D_ = al[i], de[i], De[i]
w = weights(R1[:, :, i])
assert np.all(np.diff(w, axis=0) >= -1e-12) and np.all(w[0] > 0)
P, R = PR(w, a_, d_, 1)
report('k=1: equation P_1 = e^(i Delta) R_1 holds for the sampled weights', abs(P - np.exp(1j * D_ * deg) * R) < 1e-9)
sigma, tau = -A(P), -A(R)
report('k=1: sigma in [0, alpha]', (sigma >= -TOL) & (sigma <= a_ + TOL))
report('k=1: tau between 0 and delta', between(tau, 0 * d_, d_))
report('k=1: Delta = tau - sigma (mod 360)', abs(wrap(D_ - (tau - sigma))) < 1e-5)
big = a_ > 5
print(f'   power of the test, k=1: max |delta|/alpha = {np.max(abs(d_[big])/a_[big]):.4f}, max sigma/alpha = {np.max(sigma[big]/a_[big]):.4f}, '
      f'max tau/delta = {np.max((tau/d_)[abs(d_) > 1]):.4f}; '
      f'the false claim |delta| <= 0.98 alpha is violated by {np.sum(abs(d_) > 0.98 * a_)} data')
# k = 2: here the text uses |delta| < 45 (known from k=1), so restrict to |delta| <= alpha
i2 = np.flatnonzero(f2 & (abs(de) <= al) & (abs(de) < 45))
a2, d2, D2 = al[i2], de[i2], De[i2]
w2 = weights(R2[:, :, i2])
P2, Q2 = PR(w2, a2, d2, 2)
sigmap, taup = -A(P2), -A(Q2)
print(f'   k=2 data with |delta| <= alpha <= 45: {len(i2)}, of them alpha = 45: {(a2 == 45.0).sum()}')
report('k=2: equation P_2 = - e^(2i Delta) R_2', abs(P2 + np.exp(2j * D2 * deg) * Q2) < 1e-9)
report('k=2: tau\' between 0 and 2 delta, R_2 != 0', between(taup, 0 * d2, 2 * d2) & (abs(Q2) > 0))
report('k=2: sigma\' in [0, 2 alpha], P_2 != 0', (sigmap >= -TOL) & (sigmap <= 2 * a2 + TOL) & (abs(P2) > 0))
e45 = a2 == 45.0
report('k=2, alpha = 45: P_2 = -i(w4-w3), w4 > w3, sigma\' = 90 = 2 alpha',
       (abs(P2 + 1j * (w2[3] - w2[2]))[e45] < 1e-14) & (w2[3] > w2[2])[e45] & (abs(sigmap[e45] - 90) < 1e-6))
report('k=2: 2 Delta = tau\' - sigma\' + 180 (mod 360)', abs(wrap(2 * D2 - (taup - sigmap + 180))) < 1e-5)

big = a2 > 5
print(f'   power of the test, k=2: max sigma\'/(2 alpha) = {np.max(sigmap[big]/(2*a2[big])):.4f}, min {np.min(sigmap[big]/(2*a2[big])):.4f}; '
      f'max tau\'/(2 delta) = {np.max((taup/(2*d2))[abs(d2) > 1]):.4f}')
# pairs of data for k=1 and k=2 with the same (alpha, delta) but independent Delta_1, Delta_2:
# (2 sigma - sigma') + (tau' - 2 tau) - 180 = 2(Delta_2 - Delta_1) mod 360, and the left bracket sum has modulus <= 2 alpha + 2|delta|
m = 400_000
al3 = rng.uniform(0, 45, m)
al3[:m // 10] = 45.0
de3 = al3 * rng.uniform(-1, 1, m)
de3[m // 2:] = al3[m // 2:] * rng.choice([-1, 1], m - m // 2) * (1 - 10 ** rng.uniform(-5, 0, m - m // 2))


def sample_lengths(al, de, k, tries=60):
    """ordered weights with |P_k| = |R_k| (rejection), returns weights and mask"""
    n = len(al)
    W = np.full((4, n), np.nan)
    todo = np.arange(n)
    for t in range(tries):
        q = len(todo)
        if q == 0:
            break
        r = rng.random(q)
        r = np.where(rng.random(q) < 0.4, 1 - rng.random(q) ** 4 * 10 ** (-t / 10), r)         # w1/w2
        s = 1 + np.where(rng.random(q) < 0.4, 10 ** rng.uniform(-6, 0, q), rng.exponential(size=q)) * (rng.random(q) < 0.9)  # w4/w3
        absR = abs(np.exp(-1j * k * de[todo] * deg) + r * np.exp(1j * k * de[todo] * deg))
        absP = abs(s * np.exp(-1j * k * al[todo] * deg) + np.exp(1j * k * al[todo] * deg))
        with np.errstate(divide='ignore'):
            w3 = absR / absP
        good = np.isfinite(w3) & (w3 >= 1) & (r > 0)
        W[:, todo[good]] = np.array([r[good], np.ones(good.sum()), w3[good], (s * w3)[good]])
        todo = todo[~good]
    return W, ~np.isnan(W[0])


W1, g1 = sample_lengths(al3, de3, 1)
W2, g2 = sample_lengths(al3, de3, 2)
g = g1 & g2
a_, d_ = al3[g], de3[g]
P1, Q1 = PR(W1[:, g], a_, d_, 1)
P2, Q2 = PR(W2[:, g], a_, d_, 2)
s1, t1, s2, t2 = -A(P1), -A(Q1), -A(P2), -A(Q2)
D1 = A(P1 / Q1)                         # Delta from k = 1
DD2 = A(-P2 / Q2) / 2                   # Delta from k = 2 (mod 180)
L = (2 * s1 - s2) + (t2 - 2 * t1)
report('pairs: (2sigma-sigma\')+(tau\'-2tau) - 180 = 2(Delta_2-Delta_1) mod 360', abs(wrap(L - 180 - 2 * (DD2 - D1))) < 1e-5)
report('pairs: |2sigma-sigma\'| <= 2 alpha', abs(2 * s1 - s2) <= 2 * a_ + 1e-5)
report('pairs: |tau\'-2tau| <= 2|delta|', abs(t2 - 2 * t1) <= 2 * abs(d_) + 1e-5)
gap = abs(wrap(2 * (DD2 - D1)))
report('pairs: distance of 2Delta_1 and 2Delta_2 mod 360 >= 180 - 2alpha - 2|delta| > 0', gap >= 180 - 2 * a_ - 2 * abs(d_) - 1e-5)
slack = gap - (180 - 2 * a_ - 2 * abs(d_))
print(f'      power of the test: smallest value of distance - (180-2alpha-2|delta|) = {slack[(a_ < 40)].min():.4f} for alpha < 40; '
      f'max |2sigma-sigma\'|/(2alpha) = {np.max((abs(2*s1-s2)/(2*a_))[a_ > 1]):.4f}, max |tau\'-2tau|/(2|delta|) = '
      f'{np.max((abs(t2-2*t1)/(2*abs(d_)))[abs(d_) > 1]):.4f}')
print(f'      smallest distance {gap.min():.4f} degrees, at alpha = {a_[gap.argmin()]:.4f}, delta = {d_[gap.argmin()]:.4f} '
      f'(it can only tend to 0 at the square alpha = |delta| = 45)')

# ====================================================================== (d) 45 < alpha < 90, |delta| <= 45
print('(d) 45 < alpha < 90, |delta| <= 45, Delta in (-180, 180]')
M = 7_000_000
al = rng.uniform(45, 90, M)
q = M // 10
al[:q] = 45 + 45 * 10 ** rng.uniform(-6, 0, q)
al[q:2 * q] = 90 - 45 * 10 ** rng.uniform(-6, 0, q)
de = rng.uniform(-45, 45, M)
de[2 * q:3 * q] = 45.0 * rng.choice([-1, 1], q)
de[3 * q:4 * q] = 10 ** rng.uniform(-5, 1.6, q) * rng.choice([-1, 1], q)
De = rng.uniform(-180, 180, M)
half = rng.random(M) < 0.7                             # denser sampling near Delta = 0 (still beyond |Delta| <= |delta|)
De[half] = rng.uniform(-60, 60, half.sum())
quarter = rng.random(M) < 0.3
De[quarter] = de[quarter] * rng.uniform(-1.5, 1.5, quarter.sum())
alp = 90 - al
R1, R2 = rays(al, de, De, 1), rays(al, de, De, 2)
f1, f2 = feasible(R1), feasible(R2)
R3 = rays(al, de, De, 3)
f3 = feasible(R3)
print(f'   admissible for k=1: {f1.sum()}, k=2: {f2.sum()}, k=3: {f3.sum()}; k=1,2: {(f1&f2).sum()}, k=1,3: {(f1&f3).sum()}, '
      f'k=2,3: {(f2&f3).sum()}; all three: {(f1&f2&f3).sum()}  (claim: never all three)')
s = f2 & (alp <= 30)
report('alpha\' <= 30, k=2 admissible => |delta| <= alpha\'', abs(de[s]) <= alp[s] + TOL)
big = s & (alp > 1)
print(f'      power of the test: max |delta|/alpha\' = {np.max(abs(de[big])/alp[big]):.4f}; the false claim |delta| <= 0.98 alpha\' '
      f'is violated by {np.sum(abs(de[s]) > 0.98 * alp[s])} data; max |delta| = {np.max(abs(de[s])):.3f}')
s0 = f2 & (alp > 30)
print(f'      (for alpha\' > 30 the k=2 equation alone would allow |delta| up to {np.max(abs(de[s0])):.3f}, so k=3 is really needed there)')
s = f3 & (alp > 30)
report('alpha\' > 30, k=3 admissible => 3|delta| < 45', 3 * abs(de[s]) < 45 + TOL)
print(f'      largest 3|delta| there: {np.max(3*abs(de[s])):.4f}')
s = alp > 30
report('alpha\' > 30: |cos 3alpha| = sin 3alpha\' > 1/sqrt 2',
       (np.sin(3 * alp[s] * deg) > np.sqrt(0.5) - 1e-12) & (abs(abs(np.cos(3 * al[s] * deg)) - np.sin(3 * alp[s] * deg)) < 1e-12))
# data for the second part: k=1 and k=2 admissible, |delta| <= 30
i = np.flatnonzero(f1 & f2 & (abs(de) <= 30))
a_, ap_, d_, D_ = al[i], alp[i], de[i], De[i]
P1, Q1 = PR(weights(R1[:, :, i]), a_, d_, 1)
P2, Q2 = PR(weights(R2[:, :, i]), a_, d_, 2)
report('equations k=1 and k=2 hold for the sampled weights',
       (abs(P1 - np.exp(1j * D_ * deg) * Q1) < 1e-9) & (abs(P2 + np.exp(2j * D_ * deg) * Q2) < 1e-9))
sigma, tau = -A(P1), -A(Q1)
report('k=1: sigma in [0, alpha)', (sigma >= -TOL) & (sigma < a_))
report('k=1: tau between 0 and delta', between(tau, 0 * d_, d_))
report('k=1: Delta = tau - sigma (mod 360)', abs(wrap(D_ - tau + sigma)) < 1e-5)
rho = wrap(A(P2) + 180) / 2
taup = -A(Q2) / 2
report('k=2: arg P_2 = -180+2rho with rho in [0, alpha\')', (rho >= -TOL) & (rho < ap_))
report('k=2: arg R_2 = -2tau\' with tau\' between 0 and delta', between(taup, 0 * d_, d_))
report('k=2: Delta = rho + tau\' (mod 180)', abs(wrap(D_ - rho - taup, 180.0)) < 1e-5)
X = (tau - sigma) - (rho + taup)
report('-120 < (tau-sigma)-(rho+tau\') <= 30', (X > -120) & (X <= 30 + TOL))
report('(tau-sigma)-(rho+tau\') = 0', abs(X) < 1e-5)
report('tau\' <= Delta <= tau (with Delta = tau - sigma)', (taup <= tau - sigma + 1e-5) & (tau - sigma <= tau + 1e-5))
report('Delta (as given, mod 360) lies between 0 and delta', between(D_, 0 * d_, d_, 1e-5))
b1, b2, b3 = a_ > 50, ap_ > 5, abs(d_) > 1
print(f'      power of the test: max sigma/alpha = {np.max(sigma[b1]/a_[b1]):.4f}, max rho/alpha\' = {np.max(rho[b2]/ap_[b2]):.4f}, '
      f'tau/delta in [{np.min((tau/d_)[b3]):.4f}, {np.max((tau/d_)[b3]):.4f}], tau\'/delta in [{np.min((taup/d_)[b3]):.4f}, {np.max((taup/d_)[b3]):.4f}], '
      f'Delta/delta in [{np.min((D_/d_)[b3]):.4f}, {np.max((D_/d_)[b3]):.4f}]')
# k = 3: arbitrary ordered weights (not coupled to anything)
w = np.sort(rng.exponential(size=(4, len(i))) * np.exp(rng.normal(size=(4, len(i)))), axis=0)
P3, Q3 = PR(w, a_, d_, 3)
report('k=3: Re e^(3i Delta) R_3 >= 0 for all ordered w1 <= w2', (np.exp(3j * D_ * deg) * Q3).real >= -1e-9)
report('k=3: Re P_3 = -(w3+w4) sin 3alpha\' < 0', (P3.real < 0) & (abs(P3.real + (w[2] + w[3]) * np.sin(3 * ap_ * deg)) < 1e-9 * (1 + w[3])))

# the bound on X is a bound for arbitrary sigma, tau, rho, tau' in the stated ranges (not only for solutions)
m = 2_000_000
al4 = rng.uniform(45, 90, m)
de4 = rng.uniform(-30, 30, m)
X = (de4 * rng.random(m) - al4 * rng.random(m)) - ((90 - al4) * rng.random(m) + de4 * rng.random(m))
report('ranges alone imply -120 < X <= 30', (X > -120) & (X <= 30))
print(f'      extreme values of X reached: {X.min():.2f} and {X.max():.2f}')
# and Re(e^{3i Delta} R_3) >= 0 follows from the ranges alone
De4 = de4 * rng.random(m)
w = np.sort(rng.exponential(size=(2, m)), axis=0)
report('ranges alone imply Re e^(3i Delta) R_3 >= 0',
       (np.exp(3j * De4 * deg) * (w[1] * np.exp(-3j * de4 * deg) + w[0] * np.exp(3j * de4 * deg))).real >= -1e-12)

"""L2-small-n-first, script 3: the two observations in the case n = 4.

LENGTHS.  If 0 < w1 <= w2 <= w3 <= w4 and |P| = |R| with P = w4 e^{-ia}+w3 e^{ia}, R = w2 e^{-id}+w1 e^{id}
(a = k alpha, d = k delta), then |cos a| <= |cos d| or |cos a| < 1/2.
We test the claim on random data and also determine the exact set of (|cos a|, |cos d|) for which such weights exist:
|P|/w3 takes all values >= 2|cos a|, and |R|/w3 takes values with supremum max(1, 2|cos d|), which is attained with
w1 > 0 if and only if |cos d| >= 1/2.  So weights exist iff (|cos d| >= 1/2 and |cos a| <= |cos d|) or
(|cos d| < 1/2 and |cos a| < 1/2), which is equivalent to the claim: the observation is sharp.

DIRECTIONS.  For w >= w' > 0, cos psi != 0, c = nearest multiple of 180 degrees: the number w e^{-i psi}+w' e^{i psi}
is != 0 and has an argument -sigma with sigma between c and psi, sigma != psi if psi != c.
"""
import os
for _v in ('OMP_NUM_THREADS', 'OPENBLAS_NUM_THREADS', 'VECLIB_MAXIMUM_THREADS', 'MKL_NUM_THREADS'):
    os.environ[_v] = '1'                              # one core
import numpy as np

rng = np.random.default_rng(4711)
deg = np.pi / 180
D = lambda t: t / deg


def wrap(t):
    """representative in (-180, 180] (degrees)"""
    t = np.mod(t + 180.0, 360.0) - 180.0
    return np.where(t <= -180.0, 180.0, t)


def ratios(m):
    """random numbers in (0,1] with extra mass near 0, near 1 and at 1"""
    r = rng.random(m)
    s = rng.random(m)
    r = np.where(s < 0.2, r ** 6, r)
    r = np.where((s >= 0.2) & (s < 0.4), 1 - r ** 6 * 0.999, r)
    r = np.where(s > 0.9, 1.0, r)
    return np.clip(r, 1e-12, 1.0)


# ------------------------------------------------------------------ LENGTHS, random data
M = 4_000_000
a = rng.uniform(-np.pi, np.pi, M)
d = rng.uniform(-np.pi, np.pi, M)
near = rng.random(M) < 0.3                       # |cos a| close to |cos d|
d[near] = a[near] + rng.normal(size=near.sum()) * 0.02
r = ratios(M)                                    # w1/w2
t = 1 / ratios(M)                                # w4/w3 >= 1
absR = abs(np.exp(-1j * d) + r * np.exp(1j * d))             # w2 = 1
absP = abs(t * np.exp(-1j * a) + np.exp(1j * a))             # for w3 = 1
with np.errstate(divide='ignore', invalid='ignore'):
    w3 = absR / absP                             # then |P| = |R|
adm = np.isfinite(w3) & (w3 >= 1)                # w3 >= w2 = 1
ca, cd = abs(np.cos(a[adm])), abs(np.cos(d[adm]))
viol = (ca > cd + 1e-12) & (ca >= 0.5 + 1e-12)
print(f'LENGTHS: {adm.sum()} random admissible data (|P|=|R|, w1<=w2<=w3<=w4), violations of the claim: {viol.sum()}')
sel = ca >= 0.5
print(f'         largest value of |cos a|-|cos d| among the {sel.sum()} data with |cos a|>=1/2: {np.max(ca[sel]-cd[sel]):.3e}')
print(f'         largest value of |cos a| among the data with |cos a|>|cos d|: {np.max(ca[ca > cd + 1e-12]):.6f}  (claim: < 1/2)')

# exact description: compare "claim" with existence of weights, on a grid of (|cos a|, |cos d|)
g = np.linspace(0, 1, 401)
CA, CD = np.meshgrid(g, g, indexing='ij')
exists = np.where(CD >= 0.5, CA <= CD, CA < 0.5)
claim = (CA <= CD) | (CA < 0.5)
print(f'         "claim" and "weights exist" agree at all {CA.size} grid points: {np.array_equal(exists, claim)}')
# explicit weights at each grid point where existence is asserted (w3 = 1)
cnt = 0
worst = 0.0
for ca_, cd_ in zip(CA[exists], CD[exists]):
    a_, d_ = np.arccos(ca_), np.arccos(cd_)
    # want |R| = L with L >= 2 ca (then w4 >= 1 with |P| = L exists), 0 < w1 <= w2 <= 1
    if cd_ >= 0.5:
        w1, w2 = 1.0, 1.0
    else:
        w2 = 1.0
        w1 = min(1.0, (1 - 2 * ca_) / 2 + 1e-9) if ca_ > 0 else 0.5
    L = abs(w2 * np.exp(-1j * d_) + w1 * np.exp(1j * d_))
    if L < 2 * ca_ - 1e-9:                       # try smaller w1
        w1 = 1e-6
        L = abs(w2 * np.exp(-1j * d_) + w1 * np.exp(1j * d_))
    B = np.cos(2 * a_)                           # w4^2 + 2 B w4 + 1 = L^2
    w4 = -B + np.sqrt(max(B * B - 1 + L * L, 0))
    ok = w4 >= 1 - 1e-6 and 0 < w1 <= w2 <= 1
    cnt += ok
    worst = max(worst, abs(abs(w4 * np.exp(-1j * a_) + np.exp(1j * a_)) - L))
print(f'         explicit weights found at {cnt} of {exists.sum()} grid points (max error of |P|=|R|: {worst:.1e}) '
      f'-> the observation is sharp')

# the two elementary bounds, separately
w = np.sort(rng.random((M, 4)) * np.exp(rng.normal(size=(M, 4))), axis=1)
P = w[:, 3] * np.exp(-1j * a) + w[:, 2] * np.exp(1j * a)
R = w[:, 1] * np.exp(-1j * d) + w[:, 0] * np.exp(1j * d)
v1 = np.min(abs(P) - 2 * w[:, 2] * abs(np.cos(a)))
bound = (w[:, 1] - w[:, 0]) + 2 * w[:, 0] * abs(np.cos(d))
v2 = np.min(bound - abs(R))
big = abs(np.cos(d)) >= 0.5
v3 = np.min((2 * w[:, 1] * abs(np.cos(d)) - bound)[big])
v4 = np.min((w[:, 1] - bound)[~big])
print(f'         min of |P|-2w3|cos a| = {v1:.1e}, of bound-|R| = {v2:.1e}, of 2w2|cos d|-bound (|cos d|>=1/2) = {v3:.1e}, '
      f'of w2-bound (|cos d|<1/2) = {v4:.1e}')

# ------------------------------------------------------------------ DIRECTIONS
psi = rng.uniform(-720, 720, M)
psi[:1000] = 180.0 * rng.integers(-4, 5, 1000)                    # psi = c exactly
psi[1000:200000] = 180.0 * rng.integers(-4, 5, 199000) + rng.choice([-1, 1], 199000) * (90 - 10 ** rng.uniform(-6, 0, 199000))
c = 180.0 * np.rint(psi / 180.0)
rr = ratios(M)
x = np.exp(-1j * psi * deg) + rr * np.exp(1j * psi * deg)          # w = 1, w' = rr
ok = abs(np.cos(psi * deg)) > 1e-9
arg = D(np.angle(x))                                               # = -sigma mod 360
sigma = c + wrap(-arg - c)                                         # representative closest to c
lo, hi = np.minimum(c, psi), np.maximum(c, psi)
inside = (sigma >= lo - 1e-7) & (sigma <= hi + 1e-7)
print(f'DIRECTIONS: {ok.sum()} data; |number| > 0: {np.all(abs(x[ok]) > 0)}; sigma between c and psi: {np.all(inside[ok])}')
res = ok & (psi != c) & (rr * abs(np.sin(2 * psi * deg)) > 1e-9)      # differences that double precision can resolve
gap = abs(psi - sigma)[res]
print(f'            smallest |psi - sigma| among the {res.sum()} data with psi != c and w\'|sin 2psi| > 1e-9: {gap.min():.2e} degrees '
      f'(positive: {bool(np.all(gap > 0))}); cases with psi = c have sigma = c: {np.all(abs(sigma[:1000]-c[:1000]) < 1e-9)}')
# exact statement behind sigma != psi: the component of the number orthogonal to e^{-i psi} is 2 w' cos(psi) sin(psi) != 0
orth = np.imag(x * np.exp(1j * psi * deg))
print(f'            Im(x e^(i psi)) = 2w\'cos(psi)sin(psi): max error {np.max(abs(orth - rr*np.sin(2*psi*deg))):.1e}')

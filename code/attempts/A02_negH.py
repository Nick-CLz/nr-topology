"""A02_negH.py -- what the pair method gives for -1 <= H < 0, and the monotonicity of the pair criterion in H.

Notation: c_H(r) = (H+1+r^2)/(2r) (> 0 for H >= -1, r > 0),  calH_k(c) = [w^k](2c + w + 1/w)^m  (polynomial, positive for c > 0),
          f_k(r) = r^m calH_k(c_H(r))  for every H >= -1,
          V_H(r,s,th) = cosh(m log(r/s)) + 2 sum c_k cosh(log calH_k(c_r) - log calH_k(c_s)) cos k th.
 (a) [mpmath 50 d] general transfer: for -1 <= H' < H and r' := c + sqrt(c^2 - 1 - H') (c = c_H(r)), same for s':
        V_H(r,s,th) = V_H'(r',s',th) + [cosh(m log(r/s)) - cosh(m log(r'/s'))],  bracket >= 0.
     Both sides are computed from the DEFINITION of V (iterated-convolution f_k), independently.
     Also: for -1 < H < 0 and r, s on the same side outside the annulus |r-1| < sqrt(-H): |Y_r - Y_s| >= |log(r/s)|  (reversal).
 (b) [mpmath 40 d] grids: min of V_H/(cosh(m log(r/s)) - 1) for H in {-1, -0.99, -0.9, -0.5}, n in NS_MP.
 (c) [float64]     master criterion H = -1 (i.e. V^(0)(a,b,th) = cosh(m log(a/b)) + Phi(a,b,th)) on finer grids for larger n,
                   with the H = 0 criterion scanned by the same code for comparison; near-diagonal coefficient
                   W_{-1}(c, th_l)/m^2 = 1 + (2/m^2) sum c_k (d log calH_k/d log c)^2 cos(k th_l) at all Fejer zeros.
 All of (b), (c) is NUMERICAL EVIDENCE on grids, not a proof.
"""
import random
import sys
import numpy as np
import mpmath as mp
from scipy.special import gammaln, logsumexp

mpf = mp.mpf
rnd = random.Random(5)


def f_conv(m, H, r):
    A = H + 1 + r * r
    poly = [mpf(1)]
    for _ in range(m):
        new = [mpf(0)] * (len(poly) + 2)
        for i, c in enumerate(poly):
            new[i] += c * r
            new[i + 1] += c * A
            new[i + 2] += c * r
        poly = new
    return [poly[m + k] for k in range(m + 1)]


def coeffs(n, fr, fs, r, s):
    m = n - 1
    lr, ls = mp.log(r), mp.log(s)
    d = [(mp.exp(m * (ls - lr)) + mp.exp(m * (lr - ls))) / 2]
    for k in range(1, n):
        q = mp.exp(m * (ls - lr)) * fr[k] / fs[k]
        d.append((1 - mpf(k) / n) * (q + 1 / q) / 2)
    return d


def V_from(d, n, t):
    return d[0] + 2 * sum(d[k] * mp.cos(k * t) for k in range(1, n))


# ---------------------------------------------------------------- (a)
mp.mp.dps = 50
print("== (a) general transfer V_H = V_H'(mapped) + bracket for -1 <= H' < H (mpmath, 50 digits) ==")
wres = mpf(0)
minbr = mp.inf
nneg = 0
for trial in range(160):
    n = rnd.choice([3, 4, 5, 7, 10, 14, 19, 26])
    m = n - 1
    kind = trial % 4
    if kind == 0:
        Hp, H = mpf(-1), mpf(rnd.uniform(-0.999, 3))
    elif kind == 1:
        Hp, H = mpf(-1), mpf(0)
    elif kind == 2:
        Hp = mpf(rnd.uniform(-0.999, -0.01)); H = mpf(0) if trial % 8 == 2 else Hp + mpf(10) ** mpf(rnd.uniform(-3, 2))
    else:
        Hp = mpf(rnd.uniform(-1, 2)); H = Hp + mpf(10) ** mpf(rnd.uniform(-3, 3))
    kap = mp.sqrt(H + 1)
    u, v = mpf(rnd.uniform(-3, 3)), mpf(rnd.uniform(-3, 3))
    if trial % 5 == 0:
        v = -u
    r, s = kap * mp.exp(u), kap * mp.exp(v)
    cr, cs = (H + 1 + r * r) / (2 * r), (H + 1 + s * s) / (2 * s)
    rp, sp_ = cr + mp.sqrt(cr * cr - 1 - Hp), cs + mp.sqrt(cs * cs - 1 - Hp)
    assert abs((Hp + 1 + rp * rp) / (2 * rp) - cr) < mpf(10) ** (-40) * cr
    t = mpf(rnd.uniform(0, 6.283185307179586))
    VH = V_from(coeffs(n, f_conv(m, H, r), f_conv(m, H, s), r, s), n, t)
    VHp = V_from(coeffs(n, f_conv(m, Hp, rp), f_conv(m, Hp, sp_), rp, sp_), n, t)
    br = mp.cosh(m * mp.log(r / s)) - mp.cosh(m * mp.log(rp / sp_))
    wres = max(wres, abs(VH - VHp - br) / mp.cosh(m * mp.log(r / s)))
    if u != v:
        minbr = min(minbr, br / (mp.cosh(m * mp.log(r / s)) - 1))
        if br <= 0:
            nneg += 1
print("   160 random (n <= 26, -1 <= H' < H, r, s, th), incl. H' = -1, H = 0, and pairs with c_r = c_s:")
print("   max |V_H - V_H'(mapped) - bracket|/cosh(m log(r/s)) =", mp.nstr(wres, 5), ";  min bracket/(cosh(m log(r/s))-1) =", mp.nstr(minbr, 5), ";  #(bracket <= 0, r != s) =", nneg)

nrev = ntot = 0
minratio = mp.inf
ex = None
for trial in range(20000):
    H = -mpf(rnd.uniform(0.001, 0.999))
    kap = mp.sqrt(H + 1)
    u0 = mp.acosh(1 / kap)                      # annulus = {|u| < u0}
    sgn = rnd.choice([-1, 1])
    u = sgn * (u0 + mpf(10) ** mpf(rnd.uniform(-4, 0.7)))
    v = sgn * (u0 + mpf(10) ** mpf(rnd.uniform(-4, 0.7)))
    if u == v:
        continue
    Yu, Yv = mp.acosh(kap * mp.cosh(u)), mp.acosh(kap * mp.cosh(v))
    ntot += 1
    ratio = abs(Yu - Yv) / abs(u - v)
    if ratio < 1:
        nrev += 1
    if ratio < minratio:
        minratio = ratio
print(f"   reversal for -1 < H < 0, same side outside the annulus: {ntot} samples, #(|Y_r - Y_s| < |log(r/s)|) = {nrev}, min |dY|/|du| = {mp.nstr(minratio, 8)}")
n, H = 7, mpf('-0.5')
kap = mp.sqrt(H + 1); m = n - 1
r, s = mpf('2.0'), mpf('2.3')
Yr, Ys = mp.acosh((H + 1 + r * r) / (2 * r)), mp.acosh((H + 1 + s * s) / (2 * s))
t = 2 * mp.pi * 3 / n
VH = V_from(coeffs(n, f_conv(m, H, r), f_conv(m, H, s), r, s), n, t)
a, b = mp.exp(Yr), mp.exp(Ys)
V0 = V_from(coeffs(n, f_conv(m, 0, a), f_conv(m, 0, b), a, b), n, t)
print(f"   example n=7, H=-0.5, r=2.0, s=2.3, th=6 pi/7:  V_H = {mp.nstr(VH, 12)}  <  V_0(e^Y_r, e^Y_s) = {mp.nstr(V0, 12)};  difference = bracket = {mp.nstr(mp.cosh(m * mp.log(r / s)) - mp.cosh(m * (Yr - Ys)), 12)}")

# ---------------------------------------------------------------- (b)
mp.mp.dps = 40
print("== (b) grids of V_H/(cosh(m log(r/s)) - 1) for H < 0 (mpmath 40 digits; r = sqrt(1+H) e^u, or r = 2 e^l at H = -1) ==")
NS_MP = [3, 4, 5, 7, 12, 19, 30]
UG = [mpf(x) for x in ('-5', '-3.5', '-2.5', '-1.8', '-1.2', '-0.8', '-0.5', '-0.25', '-0.08', '0', '0.08', '0.25', '0.5', '0.8', '1.2', '1.8', '2.5', '3.5', '5')]
UN = [mpf(x) for x in ('-4', '-3', '-2', '-1.3', '-0.7', '-0.3', '0', '0.3', '0.7', '1.3', '2', '3', '4')]
DL = [mpf(x) for x in ('0.001', '0.03', '0.3', '1')]


def scan(n, H):
    m = n - 1
    N = 4 * n
    T = [mp.cos(mp.pi * j / N) for j in range(2 * N)]
    scale = mp.sqrt(H + 1) if H > -1 else mpf(2)
    cache = {}

    def data(u):
        if u not in cache:
            r = scale * mp.exp(u)
            cache[u] = (r, f_conv(m, H, r))
        return cache[u]
    pairs = [(UG[i], UG[j]) for i in range(len(UG)) for j in range(i)] + [(u, u + dl / m) for u in UN for dl in DL]
    best, arg, nonpos, npts = mp.inf, None, 0, 0
    for (u, v) in pairs:
        r, fr = data(u)
        s, fs = data(v)
        d = coeffs(n, fr, fs, r, s)
        den = d[0] - 1
        for p in range(N + 1):
            V = d[0] + 2 * sum(d[k] * T[(k * p) % (2 * N)] for k in range(1, n))
            npts += 1
            if V <= 0:
                nonpos += 1
            if V / den < best:
                best, arg = V / den, (round(float(u), 4), round(float(v), 4), p)
    return best, arg, nonpos, npts


for n in NS_MP:
    row = []
    for H in (mpf(-1), mpf('-0.99'), mpf('-0.9'), mpf('-0.5')):
        best, arg, nonpos, npts = scan(n, H)
        row.append(f"H={mp.nstr(H, 3)}: min={mp.nstr(best, 5)} at {arg}, #V<=0: {nonpos}/{npts}")
    print(f"   n={n:<3d} " + " | ".join(row))
    sys.stdout.flush()

# ---------------------------------------------------------------- (c)
print("== (c) float64 scans: master criterion (H = -1) versus H = 0, larger n ==")


def tables(n):
    m = n - 1
    K = np.arange(m + 1)[:, None]
    B = np.arange(m // 2 + 1)[None, :]
    E = m - 2 * B - K                                   # exponent of 2c
    mask = E >= 0
    Es = np.where(mask, E, 0)
    C = gammaln(m + 1) - gammaln(B + K + 1) - gammaln(B + 1) - gammaln(Es + 1)
    C = np.where(mask, C, -np.inf)
    return m, Es.astype(float), C


def logH_and_beta(tab, c):
    """log calH_k(c) and betat_k(c) = d log calH_k / d log c, k = 0..m (float)."""
    m, Es, C = tab
    Tm = C + Es * np.log(2 * c)
    ls = logsumexp(Tm, axis=1)
    w = np.exp(Tm - ls[:, None])
    return ls, (w * Es).sum(axis=1)


def logcosh(x):
    x = np.abs(x)
    return x + np.log1p(np.exp(-2 * x)) - np.log(2.0)


def pairmin(n, tab, la, lb, Ddiag):
    """min over th in (2 pi/8n) Z of V/(cosh(m Ddiag) - 1), V = cosh(m Ddiag) + 2 sum c_k cosh(L_k) cos k th."""
    m = n - 1
    k = np.arange(m + 1)
    N = 8 * n
    a = np.zeros(N)
    a[:m + 1] = (1 - k / n) * np.exp(logcosh(la - lb) - logcosh(m * Ddiag))
    a[0] = 1.0
    Vn = 2 * np.fft.fft(a).real - 1.0                   # V / cosh(m Ddiag)
    j = int(np.argmin(Vn))
    x = m * abs(Ddiag)
    return Vn[j] / (-np.expm1(-logcosh(x))), j          # divide by 1 - 1/cosh


def master_scan(n, kappa):
    """kappa = 0: H = -1 criterion on c in (0, inf); kappa = 1: H = 0 criterion on c >= 1 (same code)."""
    tab = tables(n)
    m = n - 1
    if kappa == 0:
        ells = np.concatenate((np.linspace(-6, -1, 11), np.linspace(-0.8, 3, 39), np.linspace(3.25, 9, 24)))
        U = lambda c: np.log(c)
    else:
        ys = np.concatenate((np.array([1e-3, 0.01, 0.03]), np.linspace(0.06, 3, 50), np.linspace(3.25, 9, 24)))
        ells = np.log(np.cosh(ys))
        U = lambda c: np.arccosh(c)
    best = (np.inf, None)
    for l1 in ells:
        c1 = np.exp(l1)
        la, _ = logH_and_beta(tab, c1)
        for md in (1e-3, 1e-2, 0.05, 0.2, 0.6, 1.5, 4.0, 12.0, 40.0):
            # choose c2 > c1 with m (U(c2) - U(c1)) = md
            if kappa == 0:
                c2 = c1 * np.exp(md / m)
            else:
                c2 = np.cosh(np.arccosh(c1) + md / m)
            lb, _ = logH_and_beta(tab, c2)
            val, j = pairmin(n, tab, lb, la, U(c2) - U(c1))
            if val < best[0]:
                best = (val, (float(np.round(l1, 3)), md, j))
    return best


def W_scan(n):
    """min over c-grid and all Fejer zeros th_l of W_{-1}(c, th_l)/m^2 = 1 + (2/m^2) sum c_k betat_k(c)^2 cos(k th_l)."""
    tab = tables(n)
    m = n - 1
    k = np.arange(m + 1)
    best = (np.inf, None)
    for ell in np.linspace(-7, 9, 321):
        _, bt = logH_and_beta(tab, np.exp(ell))
        a = np.zeros(n)
        a[:m + 1] = (1 - k / n) * bt ** 2
        a[0] = m * m / 1.0                               # coefficient of k = 0 is m^2 (diagonal term), not betat_0^2
        W = 2 * np.fft.fft(a).real - a[0]                # values at th_l = 2 pi l/n, l = 0..n-1
        l = 1 + int(np.argmin(W[1:]))
        if W[l] / m ** 2 < best[0]:
            best = (W[l] / m ** 2, (float(np.round(ell, 3)), l))
    return best


for n in (7, 19, 60, 100, 200, 400):
    b0 = master_scan(n, 0)
    b1 = master_scan(n, 1)
    w = W_scan(n)
    print(f"   n={n:<4d} H=-1: min V/(cosh(mD)-1) = {b0[0]:.5f} at (log c, mD, j)={b0[1]} | H=0 (same code): {b1[0]:.5f} at (log c, mD, j)={b1[1]} | "
          f"min_l,c W_-1/m^2 = {w[0]:.6f} at (log c, l)={w[1]};  1.5/n = {1.5 / n:.5f}")
    sys.stdout.flush()

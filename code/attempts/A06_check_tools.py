"""A06_check_tools.py -- sanity checks of the exact tools (R1)-(R3) of A06_lib and of the brief's identities.
(a) Moebius recurrence b_k vs. nrcore.log_h(want_b=True) (independent: direct exponential sums)       [float]
(b) ladder relation (R1) and Riccati equation, mpmath 40 digits, small n                               [mpmath]
(c) symmetrisation (R3) and the periodic second-difference identity
        hat G(l) = (sigma_l/2) sum_{k=1}^{n-1} D_k sin^2(pi l k/n),  D_k = G(k-1) - 2 G(k) + G(k+1)   [float, random G]
(d) brief identity  W = m^2 - b_0^2 + 2 m coth(y) A_l - A_l' - n sigma_l/2  and  W(inf) = sigma_l (2m - n/2)
"""
import sys
import os
import numpy as np
import mpmath as mp
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..'))
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import nrcore as nc
import A06_lib as L

print("== (a) Moebius recurrence vs direct sums ==")
for n in (3, 4, 7, 19, 60, 200, 607):
    ys = np.array([0.01, 0.05, 0.3, 1.0, 2.5, 6.0, 12.0])
    _, bd = nc.log_h(n, ys, want_b=True)
    b1 = L.b_table(n, ys)
    b2 = L.b_table_tanhform(n, ys)
    print(f"   n={n}: max|b_moebius - b_direct| = {np.abs(b1-bd).max():.2e} (coth form), {np.abs(b2-bd).max():.2e} (tanh form); max b = {bd.max():.1f}")

print("== (b) ladder relation and Riccati (mpmath, 40 digits) ==")
mp.mp.dps = 40
def h_mp(m, k, y, der=0):
    return mp.fsum(mp.binomial(m, b) * mp.binomial(m, b + k) * (2*b + k - m)**der * mp.exp((2*b + k - m) * y) for b in range(0, m - k + 1))
worst1 = worst2 = worst3 = mp.mpf(0)
for n in (3, 5, 12, 30):
    m = n - 1
    for y in (mp.mpf('0.07'), mp.mpf('0.9'), mp.mpf('3.3')):
        for k in range(0, m + 1):
            h0, h1, h2 = h_mp(m, k, y), h_mp(m, k, y, 1), h_mp(m, k, y, 2)
            hk1 = h_mp(m, k + 1, y) if k < m else mp.mpf(0)
            worst1 = max(worst1, abs(mp.sinh(y) * h1 - (m - k) * mp.cosh(y) * h0 + (m + k + 1) * hk1) / h0)
            b = h1 / h0; bp = h2 / h0 - b * b
            worst2 = max(worst2, abs(bp - (-b * b + 2 * m * mp.coth(y) * b - (m * m - k * k))))
            if k >= 1:
                bkm1 = h_mp(m, k - 1, y, 1) / h_mp(m, k - 1, y)
                c = mp.coth(y)
                worst3 = max(worst3, abs(((m + k) * c - b) * ((m - k + 1) * c - bkm1) - (m - k + 1) * (m + k) / mp.sinh(y)**2))
print("   max residual of (R1) sinh*h_k' = (m-k)cosh*h_k - (m+k+1)h_{k+1} (relative):", mp.nstr(worst1, 3))
print("   max residual of Riccati b' = -b^2 + 2m coth(y) b - (m^2-k^2):", mp.nstr(worst2, 3))
print("   max residual of ((m+k)c - b_k)((m-k+1)c - b_{k-1}) = (m-k+1)(m+k)/sinh^2:", mp.nstr(worst3, 3))

print("== (c) symmetrisation and second-difference identity (random sequences) ==")
rng = np.random.default_rng(0)
for n in (3, 4, 9, 50):
    g = rng.normal(size=n)
    k = np.arange(n); ck = 1 - k / n
    lhs = np.array([g[0] + 2 * (ck[1:] * g[1:] * np.cos(2 * np.pi * l * k[1:] / n)).sum() for l in range(n)])
    G = L.symmetrise(g)
    rhs = np.fft.fft(G).real
    Gp = np.r_[G, G[0]]
    Dk = Gp[:-2] - 2 * Gp[1:-1] + Gp[2:]          # k = 1..n-1
    kk = np.arange(1, n)
    sig = np.array([1 / np.sin(np.pi * l / n)**2 for l in range(1, n)])
    rhs2 = np.array([sig[l-1] / 2 * (Dk * np.sin(np.pi * l * kk / n)**2).sum() for l in range(1, n)])
    print(f"   n={n}: max|cos-sum - DFT(G)| = {np.abs(lhs-rhs).max():.2e};  max|DFT(G)(l) - (sigma_l/2) sum D_k sin^2| (l>=1) = {np.abs(rhs[1:]-rhs2).max():.2e}")

print("== (d) brief identity for W at Fejer zeros and the value at infinity ==")
for n in (3, 5, 19, 100):
    m = n - 1
    for y in (0.2, 0.9, 2.0):
        eps = 1e-5
        W, A, b = L.W_table(n, [y])
        _, Ap, _ = L.W_table(n, [y + eps]); _, Am, _ = L.W_table(n, [y - eps])
        dA = (Ap - Am)[0] / (2 * eps)
        l = np.arange(1, n); sig = 1 / np.sin(np.pi * l / n)**2
        rhs = m * m - b[0, 0]**2 + 2 * m / np.tanh(y) * A[0, 1:] - dA[1:] - n * sig / 2
        print(f"   n={n} y={y}: max rel. diff = {np.abs(W[0,1:]-rhs).max()/np.abs(W[0,1:]).max():.2e};  min_l A_l = {A[0,1:].min():.4f}")
    W, A, b = L.W_table(n, [40.0])
    l = np.arange(1, n); sig = 1 / np.sin(np.pi * l / n)**2
    print(f"   n={n} y=40: max|W - sigma_l(2m - n/2)|/W = {np.abs(W[0,1:]/(sig*(2*m-n/2)) - 1).max():.2e};  max|A_l - sigma_l|/sigma_l = {np.abs(A[0,1:]/sig-1).max():.2e}")

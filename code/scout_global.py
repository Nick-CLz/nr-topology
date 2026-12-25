"""Global scan of the Khandhawit-weighted pair term at H=0 for large n.
V(y1,y2,th) = cosh(m D) + 2 sum_{k=1}^m (1-k/n) cosh(psi_k(y1)-psi_k(y2)) cos(k th),  D=y1-y2,
psi_k(y) = log h_k(y), h_k(y) = sum_b C(m,b)C(m,b+k) exp((2b+k-m) y)   (even in y).
Also the near-diagonal coefficient W(y,l) = m^2 + 2 sum (1-k/n) b_k(y)^2 cos(2 pi l k/n), b_k = psi_k'.
Usage: python3 scout_global.py n [n ...]
"""
import sys, time
import numpy as np
from scipy.special import gammaln, logsumexp

def tables(n, ys):
    m = n-1
    j = np.arange(m+1)
    lb = gammaln(m+1) - gammaln(j+1) - gammaln(m-j+1)
    psi = np.empty((len(ys), m+1)); bk = np.empty((len(ys), m+1))
    for k in range(m+1):
        bb = np.arange(0, m-k+1)
        e = (2*bb + k - m).astype(float)
        T = (lb[bb] + lb[bb+k])[None, :] + np.outer(ys, e)
        ls = logsumexp(T, axis=1)
        psi[:, k] = ls
        bk[:, k] = (np.exp(T - ls[:, None]) * e[None, :]).sum(axis=1)
    return psi, bk

def logcosh(x):
    x = np.abs(x)
    return x + np.log1p(np.exp(-2*x)) - np.log(2.0)

def main(n):
    t0 = time.time()
    m = n-1
    base = np.r_[0.0, np.geomspace(1e-3, 12.0, 56)]
    offs = np.array([0.003, 0.01, 0.03, 0.1, 0.3, 1.0, 2.0, 4.0, 8.0, 16.0, 32.0, 64.0])/m
    ys = np.unique(np.r_[base, (base[:, None] + offs[None, :]).ravel()])
    psi, bk = tables(n, ys)
    idx = {float(y): i for i, y in enumerate(ys)}
    k = np.arange(0, m+1); c = 1 - k/n
    N = 8*n
    # near-diagonal coefficient
    worstW = (np.inf, None)
    for i, y in enumerate(ys):
        a = c*bk[i]**2; a[0] = m*m
        W = 2*np.fft.fft(a, n).real - a[0]
        l = 1 + int(np.argmin(W[1:]))
        if W[l]/m**2 < worstW[0]: worstW = (W[l]/m**2, (float(y), l))
    # pairs
    pairs = []
    for yb in base:
        for o in offs:
            pairs.append((idx[float(yb+o)], idx[float(yb)]))
    bi = [idx[float(y)] for y in base]
    for a_ in range(len(bi)):
        for b_ in range(a_):
            pairs.append((bi[a_], bi[b_]))
    worst = (np.inf, None); nneg = 0; worstrel = (np.inf, None)
    for (i1, i2) in pairs:
        D = m*(ys[i1]-ys[i2])
        L = psi[i1] - psi[i2]
        a = np.zeros(N)
        a[:m+1] = c*np.exp(logcosh(L) - logcosh(D)); a[0] = 1.0
        V = 2*np.fft.fft(a).real - 1.0          # V / cosh(mD) on theta = 2 pi p / N
        p = int(np.argmin(V[:N//2+1])); v = V[p]
        if v < 0: nneg += 1
        rel = v/(-np.expm1(-logcosh(D)))     # V/(cosh(mD)-1)
        if v < worst[0]: worst = (v, (float(ys[i1]), float(ys[i2]), D, p*n/N))
        if rel < worstrel[0]: worstrel = (rel, (float(ys[i1]), float(ys[i2]), D, p*n/N))
    print(f"n={n}: {len(pairs)} pairs, {len(ys)} radii, theta grid {N}; negative pairs: {nneg}")
    print(f"   min V/cosh(mD)      = {worst[0]:.4e} at (y1,y2,mD,l)={worst[1]}")
    print(f"   min V/(cosh(mD)-1)  = {worstrel[0]:.4e} at (y1,y2,mD,l)={worstrel[1]}")
    print(f"   near-diagonal: min_y min_l W/m^2 = {worstW[0]:.4e} at (y,l)={worstW[1]};  n*that = {n*worstW[0]:.3f}   [{time.time()-t0:.0f}s]")

if __name__ == '__main__':
    for a in sys.argv[1:]:
        main(int(a))

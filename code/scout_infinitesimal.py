"""Infinitesimal (near-diagonal) condition for the re-weighted paired Fejer test, H=0.
a_k(y) = d/dy log f_k(e^y) = k + 2 x p_k'(x)/p_k(x), x=e^{2y}   (k=1..m), in [k, 2m-k].
Weight lambda(r) = exp(2 omega(log r)).  Second-order coefficient of the pair term at the Fejer zero th_l=2 pi l/n:
   Q(y,l) = A2(y,l) - 2 omega'(y) A1(y,l),   A_j(y,l) = 2 sum_k (1-k/n) a_k(y)^j cos(k th_l).
Feasible omega'(y): Q(y,l) > 0 for all l=1..n-1.  Prints the feasible interval (lo, hi) for omega'/m.
Khandhawit's weight is omega' = m (ratio 1).
"""
import numpy as np, sys
from scipy.special import gammaln, logsumexp

def a_table(n, ys):
    m = n-1
    lb = gammaln(m+1) - gammaln(np.arange(m+1)+1) - gammaln(m-np.arange(m+1)+1)
    out = np.empty((len(ys), m))
    for k in range(1, m+1):
        bb = np.arange(0, m-k+1)
        coef = lb[bb] + lb[bb+k]
        lw = coef[None, :] + 2*np.outer(ys, bb)
        lw -= lw.max(axis=1, keepdims=True)
        w = np.exp(lw)
        out[:, k-1] = k + 2*(w @ bb)/w.sum(axis=1)
    return out

def feasible(n, ys):
    m = n-1
    A = a_table(n, ys)                      # (ny, m)
    k = np.arange(1, m+1)
    wk = (1-k/n)
    res = []
    for i, y in enumerate(ys):
        c1 = np.zeros(n); c2 = np.zeros(n)
        c1[1:] = wk*A[i]; c2[1:] = wk*A[i]**2
        A1 = 2*np.fft.fft(c1).real[1:]      # l=1..n-1
        A2 = 2*np.fft.fft(c2).real[1:]
        neg = A1 < 0; pos = A1 > 0
        lo = np.max(A2[neg]/(2*A1[neg])) if neg.any() else -np.inf
        hi = np.min(A2[pos]/(2*A1[pos])) if pos.any() else np.inf
        Qk = (A2 - 2*m*A1)                  # Khandhawit omega'=m
        Q3 = (A2 - 3*m*A1)                  # omega' = 1.5 m
        res.append((y, lo/m, hi/m, Qk.min()/m**2, Q3.min()/m**2, int(np.argmin(Qk))+1))
    return res

if __name__ == '__main__':
    ns = [int(a) for a in sys.argv[1:]] or [19, 100, 607]
    ys = np.array([-8, -4, -2, -1.5, -1, -0.8, -0.6, -0.5, -0.4, -0.3, -0.2, -0.1, -0.05, 0, 0.05, 0.1, 0.2, 0.3, 0.4, 0.5, 0.6, 0.8, 1, 1.5, 2, 4, 8.0])
    for n in ns:
        print(f"n={n}: y, feasible omega'/m in (lo,hi), min_l Q/m^2 at omega'=m [argmin l], min_l Q/m^2 at omega'=1.5m")
        for (y, lo, hi, qk, q3, l) in feasible(n, ys):
            flag = '' if lo < hi else '   <-- EMPTY'
            print(f"  y={y:6.2f}  ({lo: .4f}, {hi: .4f})   Qk/m^2={qk: .5f} [l={l}]   Q3/m^2={q3: .5f}{flag}")

"""Scout: re-weighted paired Fejer test for the FINITE problem (H=0), general weight lambda(r)=r^beta.
f_k(r) = r^k p_k(r^2),  p_k(t) = sum_b C(m,b) C(m,b+k) t^b,  m=n-1.
K(r,R,th) = 1 + 2 sum_k (1-k/n) f_k(r)/f_k(R) cos(k th)       (directed Fejer test at radius R)
P_beta(r,s,th) = s^beta K(r,s,th) + r^beta K(s,r,th)             (pair term; beta=2m is Khandhawit's V)
P/(2 (rs)^(beta/2)) = cosh(beta/2 (y1-y2)) + 2 sum_k (1-k/n) cosh(phi_k(y1)-phi_k(y2)) cos(k th),
   phi_k(y) = log f_k(e^y) - (beta/2) y.
We report the relative margin  R = [P/(2 (rs)^(beta/2))] / (cosh(beta/2 (y1-y2)) - 1)   minimised over a grid.
"""
import numpy as np, sys
from scipy.special import gammaln, logsumexp

def logbinom(m, k):
    return gammaln(m+1) - gammaln(k+1) - gammaln(m-k+1)

def logf_table(n, ys):
    """L[i,k-1] = log f_k(e^{y_i}), k=1..m"""
    m = n-1
    ys = np.asarray(ys, float)
    L = np.empty((len(ys), m))
    b = np.arange(0, m+1)
    lb = logbinom(m, b)
    for k in range(1, m+1):
        bb = np.arange(0, m-k+1)
        coef = lb[bb] + lb[bb+k]                      # log C(m,b) C(m,b+k)
        L[:, k-1] = logsumexp(coef[None, :] + 2*np.outer(ys, bb), axis=1) + k*ys
    return L

def scan(n, beta, a_grid, eps_grid, nth_mult=8, chunk=64):
    m = n-1
    k = np.arange(1, m+1)
    c = 2*(1-k/n)
    ths = np.linspace(0, np.pi, nth_mult*n+1)
    C = np.cos(np.outer(k, ths))                      # (m, nth)
    best = (np.inf, None)
    bestabs = (np.inf, None)
    La = logf_table(n, a_grid)
    for ia, a in enumerate(a_grid):
        y2 = a + eps_grid
        L2 = logf_table(n, y2)                       # (ne, m)
        d0 = (beta/2)*eps_grid                       # omega(y2)-omega(y1) >= 0
        dk = (L2 - La[ia][None, :]) - d0[:, None]    # phi_k(y2)-phi_k(y1)
        # ratio cosh(dk)/cosh(d0) computed stably
        logratio = np.abs(dk) - np.abs(d0)[:, None] + np.log1p(np.exp(-2*np.abs(dk))) - np.log1p(np.exp(-2*np.abs(d0)))[:, None]
        ratio = np.exp(logratio)                      # (ne, m)
        S = (ratio*c[None, :]) @ C                    # (ne, nth)
        Vn = 1.0 + S                                  # P / (2 (rs)^(beta/2) cosh(d0))
        # relative margin: Vn * cosh(d0)/(cosh(d0)-1)
        fac = 1.0/(1.0 - 1.0/np.cosh(np.minimum(d0, 700)))
        R = Vn*fac[:, None]
        j = np.unravel_index(np.argmin(R), R.shape)
        if R[j] < best[0]: best = (R[j], (a, eps_grid[j[0]], ths[j[1]]*n/(2*np.pi)))
        j2 = np.unravel_index(np.argmin(Vn), Vn.shape)
        if Vn[j2] < bestabs[0]: bestabs = (Vn[j2], (a, eps_grid[j2[0]], ths[j2[1]]*n/(2*np.pi)))
    return best, bestabs

if __name__ == '__main__':
    ns = [int(a) for a in sys.argv[1:]] or [19, 30, 60]
    a_grid = np.concatenate([np.linspace(-6, 6, 49), [-12, -9, 9, 12]])
    eps_grid = np.concatenate([np.logspace(-4, 0, 33), np.linspace(1.2, 6, 13)])
    for n in ns:
        m = n-1
        for name, beta in [('2m', 2*m), ('3m', 3*m), ('4m-n/2', 4*m-n/2), ('2.5m', 2.5*m), ('3.5m', 3.5*m)]:
            (r, where), (va, wherea) = scan(n, beta, a_grid, eps_grid)
            print(f"n={n:4d} beta={name:7s} min rel margin R = {r: .5f} at (a,eps,th*n/2pi)=({where[0]:.2f},{where[1]:.2e},{where[2]:.3f}) | min V/cosh = {va: .3e} at ({wherea[0]:.2f},{wherea[1]:.2e},{wherea[2]:.3f})", flush=True)

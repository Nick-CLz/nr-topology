"""Scout: paired test at infinity with general weight exponent beta.
Lambda(x,th) = 1 + 2 sum_{k=1}^{m} (1-k/n) x^(2m-k) cos(k th)
Phi_beta(x,th) = Lambda(x,th) + x^beta Lambda(1/x,th),  0 < x <= 1
beta = 2m is Khandhawit's paired weight (large-radius limit). Claim to test: beta* = 4m - n/2 has O(1) margin.
"""
import numpy as np, sys

def phi(n, beta, xs, ths):
    m = n-1
    k = np.arange(1, m+1)
    c = 2*(1-k/n)
    # exponents
    e1 = 2*m-k            # x^(2m-k)
    e2 = beta-2*m+k       # x^(beta-2m+k)
    X = xs[:, None]
    A = c[None, :]*(X**e1[None, :] + X**e2[None, :])       # (nx, m)
    C = np.cos(np.outer(k, ths))                           # (m, nth)
    return 1 + xs[:, None]**beta + A @ C                   # (nx, nth)

def scan(n, beta, nx=400, nth=None):
    m = n-1
    nth = nth or 16*n
    ths = np.linspace(0, np.pi, nth+1)
    # x = exp(-tau), tau from 1e-6 to large (log grid)
    taus = np.concatenate([np.logspace(-6, 0, nx//2)/1.0, np.linspace(1.0, 12.0, nx//2)])/max(1, 1)
    taus = np.unique(np.concatenate([taus/n, taus/np.sqrt(n), taus]))
    xs = np.exp(-taus)
    P = phi(n, beta, xs, ths)
    # normalisation: compare with tau^2-type scale near the diagonal:  N = (1-x)^2 * m^2 + Fejer part
    k = np.arange(1, m+1)
    F = 1 + (2*(1-k/n))[None, :] @ np.cos(np.outer(k, ths))  # Fejer kernel values
    F = F.ravel()
    scale = (m*taus)[:, None]**2/(1+(m*taus)[:, None]**2) + 0*F[None, :]
    rel = P/np.maximum(scale, 1e-300)
    i = np.unravel_index(np.argmin(P), P.shape); j = np.unravel_index(np.argmin(rel), rel.shape)
    return P.min(), taus[i[0]], ths[i[1]], rel.min(), taus[j[0]], ths[j[1]]

if __name__ == '__main__':
    ns = [int(a) for a in sys.argv[1:]] or [4, 8, 19, 30, 60, 100]
    for n in ns:
        m = n-1
        for name, beta in [('2m', 2*m), ('4m-n/2', 4*m-n/2), ('3m', 3*m), ('2.5m', 2.5*m)]:
            pm, t1, th1, rm, t2, th2 = scan(n, beta)
            print(f"n={n:5d} beta={name:8s} min Phi = {pm: .4e} at tau={t1:.3e}, th={th1:.4f} (th*n/2pi={th1*n/(2*np.pi):.3f}) | min Phi/scale = {rm: .4e} at tau={t2:.3e}, th*n/2pi={th2*n/(2*np.pi):.3f}")

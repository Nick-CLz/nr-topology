# Search for nonpositive values of calV(C1,C2,theta) (Theorem 9.1), n=3..24; also the infinitesimal kernel
# P(theta;C)=m^2+2 sum c_k beta_k(C)^2 cos k theta at the zeros theta=2 pi j/n of the Fejer kernel.
import numpy as np, sys
from math import lgamma
def logg(m, k, C):
    N = (m-k)//2
    a = np.array([lgamma(m+1)-lgamma(l+1)-lgamma(l+k+1)-lgamma(m-2*l-k+1) for l in range(N+1)])
    ex = np.array([m-2*l-k for l in range(N+1)], float)
    E = a[None, :]+np.log(C)[:, None]*ex[None, :]; M = E.max(1)
    w = np.exp(E-M[:, None]); s = w.sum(1)
    return M+np.log(s), (w*ex).sum(1)/s
rng = np.random.default_rng(1)
print(" n | min over C of P(2 pi j/n;C)/m^2 [C, j] | min of (calV)/cosh(m tau) over grid [C1,C2,theta]  | min of (calV-F_n)/(cosh(m tau)-1)")
for n in list(range(3, 21))+[24, 30, 40]:
    m = n-1; c = 1-np.arange(1, m+1)/n
    C = np.concatenate([np.exp(np.linspace(np.log(1e-4), np.log(30), 260)), [2.0, 4.0]]); C.sort()
    LB = [logg(m, k, C) for k in range(m+1)]; L = np.array([x[0] for x in LB]); B = np.array([x[1] for x in LB])
    thz = 2*np.pi*np.arange(1, n)/n
    P = m*m+2*np.einsum('k,kc,kt->ct', c, B[1:]**2, np.cos(np.outer(np.arange(1, m+1), thz)))
    i = np.unravel_index(P.argmin(), P.shape)
    th = np.concatenate([np.linspace(0, np.pi, 361), thz[thz <= np.pi+1e-9]])
    cs = np.cos(np.outer(np.arange(1, m+1), th)); Fn = 1+2*(c[:, None]*cs).sum(0)
    best = (9., None); best2 = (9., None)
    for a in range(1, len(C)):
        tau = np.log(C[a]/C[:a]); d = np.abs(L[1:, a][:, None]-L[1:, :a])          # k x b
        mt = m*tau; s = np.exp(-mt)
        ch = (np.exp(d-mt)+np.exp(-d-mt))/(1+s*s)                                    # cosh(L)/cosh(m tau)
        V = 1+2*np.einsum('k,kb,kt->bt', c, ch, cs)
        j = np.unravel_index(V.argmin(), V.shape)
        if V[j] < best[0]: best = (V[j], (C[a], C[j[0]], th[j[1]]))
        # (cosh L -1)/(cosh m tau -1) = sinh^2(L/2)/sinh^2(m tau/2)
        q = (np.sinh(np.minimum(d, 600)/2)/np.sinh(np.minimum(mt, 600)/2)[None, :])**2 if mt.max() < 600 else np.exp(d-mt)*((1-np.exp(-d))/(1-s))**2
        U = 1+2*np.einsum('k,kb,kt->bt', c, q, cs)
        j = np.unravel_index(U.argmin(), U.shape)
        if U[j] < best2[0]: best2 = (U[j], (C[a], C[j[0]], th[j[1]]))
    print("%2d | %.5f [%.3g, %d] | %.5f [%.3g,%.3g,%.3f] | %.5f [%.3g,%.3g,%.3f]" % (n, P[i]/m**2, C[i[0]], i[1]+1, best[0], *best[1], best2[0], *best2[1]))

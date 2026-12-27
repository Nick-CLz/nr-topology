# L6-sceptic, script 3: part (i) of Theorem thm:limits and Remark rem:three.
# A. n = 3, 4 (and n = 5 as a positive control): search for unit vectors z_j and weights
#    0 < w_1(k) <= ... <= w_n(k), chosen freely for every k, with sum_j w_j(k) z_j^k = 0 (k = 1..n-1).
#    The draft claims: for n = 3, 4 the z_j are then the vertices of a regular polygon.
# B. n = 3, H >= -1: number of solutions modulo rotation (critical points of Phi on S^2);
#    H < -1: exact range of rho^2/(-1-H) with solutions that are not equilateral triangles.
import os
for v in ("OMP_NUM_THREADS", "VECLIB_MAXIMUM_THREADS", "OPENBLAS_NUM_THREADS"): os.environ.setdefault(v, "1")
import numpy as np, time
from scipy.optimize import least_squares, brentq
rng = np.random.default_rng(20261227)

def weights(y, n, lo):                       # y: (n-1) x n ; ordered, positive, normalised
    w = np.cumsum(y**2, axis=1) + lo
    return w/w.sum(1, keepdims=True)
def res(v, n, lo):
    th = np.append(v[:n-1], 0.0); w = weights(v[n-1:].reshape(n-1, n), n, lo)
    k = np.arange(1, n)[:, None]; E = (w*np.exp(1j*k*th)).sum(1)
    return np.concatenate([E.real, E.imag])
def gapdev(v, n):
    a = np.sort(np.mod(np.append(v[:n-1], 0.0), 2*np.pi)); g = np.diff(np.append(a, a[0]+2*np.pi))
    return abs(g-2*np.pi/n).max()
print("A. search with free ordered weights (each weight at least lo times the first increment scale)")
for n, T in ((3, 5), (4, 14), (5, 9)):
    for lo in (0.3, 0.01):
        t0 = time.time(); tries = reg = non = 0; worst = 0; stuck = []
        while time.time()-t0 < T/2:
            tries += 1
            v = np.concatenate([rng.uniform(0, 2*np.pi, n-1), (rng.normal(0, 1, (n-1, n))*np.exp(rng.normal(0, 1, (n-1, n)))).ravel()])
            s = least_squares(res, v, args=(n, lo), method='trf', xtol=1e-15, ftol=1e-15, gtol=1e-15, max_nfev=300)
            r = np.abs(s.fun).max(); d = gapdev(s.x, n)
            if r < 1e-11:
                if d < 1e-4: reg += 1
                else: non += 1; worst = max(worst, d)
            else: stuck.append(r)
        print(f"  n={n} lo={lo}: starts {tries}, zeros with regular directions {reg}, zeros with non-regular directions {non}"
              + (f" (largest gap deviation {worst:.3f} rad)" if non else "") + f", smallest positive local minimum {min(stuck) if stuck else None}")

print("B. n = 3")
def sols(s, rho2, N=400):
    """all n in S^2 with Y = kappa*n, Y_j = s + rho2/2 (1-n_j^2) -- found by multistart Newton"""
    out = []
    def f(q):
        nn = q[:3]; Y = s + rho2/2*(1-nn**2); return np.append(Y-q[3]*nn, nn@nn-1)
    def J(q):
        nn = q[:3]; A = np.zeros((4, 4)); A[:3, :3] = np.diag(-rho2*nn-q[3]); A[:3, 3] = -nn; A[3, :3] = 2*nn; return A
    for _ in range(N):
        nn = rng.normal(size=3); nn /= np.linalg.norm(nn); q = np.append(nn, (s+rho2/2*(1-nn**2))@nn)
        for _ in range(60):
            try: dq = np.linalg.solve(J(q), f(q))
            except np.linalg.LinAlgError: break
            nrm = np.linalg.norm(dq); q = q-dq*min(1, 0.5/nrm if nrm > 0 else 1)
            if nrm < 1e-13: break
        if np.abs(f(q)).max() < 1e-10 and not any(np.linalg.norm(q[:3]-p[:3]) < 1e-5 for p in out): out.append(q)
    return out
cnt = set(); definite = True
for _ in range(25):
    s = float(rng.choice([0, 1e-3, 0.1, 1, 10])*rng.uniform(0.5, 2)); rho2 = float(np.exp(rng.uniform(-3, 3)))
    S = sols(s, rho2, 150); cnt.add(len(S))
    for q in S:
        nn, ka = q[:3], q[3]; B = np.linalg.svd(nn[None, :])[2][1:].T; Hs = -B.T@np.diag(rho2*nn+ka)@B
        e = np.linalg.eigvalsh(Hs); definite &= bool(e[0]*e[1] > 0)
        # translate back: x = rho/sqrt2 (u+iv) with u,v,n orthonormal; check both equations
        u, v = B[:, 0], B[:, 1]; x = np.sqrt(rho2/2)*(u+1j*v)
        assert abs((x**2).sum()) < 1e-9*rho2 and abs((x*(s+abs(x)**2)).sum()) < 1e-7*(1+s+rho2)**1.5
print("  H>=-1: numbers of solutions modulo rotation found for 25 random (H,rho):", cnt, " Hessian definite at all of them:", definite)
lo, hi = (16-4*np.sqrt(2))/7, (16+4*np.sqrt(2))/7
print("  claimed range for rho^2/(-1-H): [%.6f, %.6f]; the value 3 of Theorem thm:topneg(ii) lies inside: %s" % (lo, hi, lo <= 3 <= hi))
bad = []
for q in np.concatenate([np.linspace(0.5, 5, 40), [lo-1e-3, lo+1e-3, hi-1e-3, hi+1e-3, 3.0]]):
    S = sols(-1.0, float(q), 120)                       # s = H+1 = -1, rho^2 = q
    nonreg = any(np.ptp(p[:3]) > 1e-3 for p in S)
    if nonreg != (lo <= q <= hi): bad.append(float(q))
print("  values of rho^2/(-1-H) in [0.5,5] where the search contradicts the claimed range:", bad)

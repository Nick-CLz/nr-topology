# L6-sceptic, script 6: search for zeros that are not regular n-gons, for systems
#   sum_j x_j^k g_k(|x_j|^2) = 0 (1<=k<=n-1),  g_k polynomials with free nonnegative coefficients,
# (A) with deg g_k <= n-1-k (the degrees of E_k(.;H)), 5 <= n <= 14, no symmetry assumed;
# (B) control: n = 7, the same search with degrees up to 128 does find such zeros.
# Unknowns: log-moduli, arguments, coefficients (squares).  Levenberg-Marquardt from random starts.  Evidence only.
import os
for v in ("OMP_NUM_THREADS", "VECLIB_MAXIMUM_THREADS", "OPENBLAS_NUM_THREADS"): os.environ.setdefault(v, "1")
import numpy as np, time
def solve(n, E, v, maxit=120, tol=1e-12):
    nE = [len(e) for e in E]; off = np.cumsum([0]+nE)+2*n-2; N = 2*n-2+sum(nE); lam = 1e-2
    def F(v, jac):
        lr = np.append(v[:n-1], 0.); th = np.append(v[n-1:2*n-2], 0.); jm = np.argmax(lr); lr0 = lr-lr[jm]
        out = np.empty(2*(n-1)); J = np.zeros((2*(n-1), N)) if jac else None
        for i, k in enumerate(range(1, n)):
            y = v[off[i]:off[i+1]]; c = y*y; P = np.exp(np.outer(lr0, E[i])); w = P@c; zk = np.exp(1j*k*th); S = w.sum()
            e = (w*zk).sum()/S; out[2*i], out[2*i+1] = e.real, e.imag
            if jac:
                dw = (P*E[i])@c; dlr = (dw*zk)/S-e*dw/S; dlr[jm] -= dlr.sum()
                row = np.concatenate([dlr[:n-1], (1j*k*w*zk/S)[:n-1]]); dy = 2*y*((zk@P)/S-e*P.sum(0)/S)
                J[2*i, :2*n-2], J[2*i+1, :2*n-2] = row.real, row.imag
                J[2*i, off[i]:off[i+1]], J[2*i+1, off[i]:off[i+1]] = dy.real, dy.imag
        return out, J
    f, J = F(v, True); c0 = f@f
    for it in range(maxit):
        A = J@J.T; ok = False
        for _ in range(12):
            vn = v+J.T@np.linalg.solve(A+lam*np.eye(len(A)), -f); fn, _x = F(vn, False)
            if fn@fn < c0: v = vn; lam = max(lam*0.2, 1e-13); ok = True; break
            lam *= 5
        if not ok: break
        for i in range(n-1): y = v[off[i]:off[i+1]]; v[off[i]:off[i+1]] = y/np.sqrt(y@y)
        prev = c0; f, J = F(v, True); c0 = f@f
        if c0 < tol**2 or (it > 25 and prev-c0 < 1e-9*prev): break
    return v, np.sqrt(c0)
def dev(v, n):
    lr = np.append(v[:n-1], 0.); a = np.sort(np.mod(np.append(v[n-1:2*n-2], 0.), 2*np.pi)); g = np.diff(np.append(a, a[0]+2*np.pi))
    return max(np.ptp(lr), abs(g-2*np.pi/n).max()*n/6.28)
def search(n, E, T, seed):
    rng = np.random.default_rng(seed); t0 = time.time(); tries = reg = non = 0; tot = sum(map(len, E))
    while time.time()-t0 < T:
        tries += 1; lr = rng.normal(0, rng.choice([0.02, 0.1, 0.3])*rng.choice([1, 2, 4]), n-1)
        th = rng.uniform(0, 2*np.pi, n-1) if rng.random() < 0.5 else 2*np.pi*np.arange(1, n)/n+rng.normal(0, rng.choice([0.3, 1.0, 2.0])/n*2, n-1)
        v, r = solve(n, E, np.concatenate([lr, th, rng.normal(0, 1, tot)*np.exp(rng.normal(0, 1, tot))]))
        if r < 1e-10:
            if dev(v, n) < 1e-3: reg += 1
            else: non += 1
    return tries, reg, non
for n, T in ((5, 4), (6, 5), (7, 5), (8, 5), (10, 6), (12, 6), (14, 7)):
    E = [np.array([k+2*l for l in range(n-k)], float) for k in range(1, n)]
    print("(A) n=%d, deg g_k <= n-1-k: starts %d, regular %d, NOT regular %d" % ((n,)+search(n, E, T, 100+n)), flush=True)
ls = np.array([0, 1, 2, 4, 7, 13, 23, 40, 72, 128])
print("(B) control n=7, degrees up to 128: starts %d, regular %d, NOT regular %d" % search(7, [k+2.0*ls for k in range(1, 7)], 10, 7128))

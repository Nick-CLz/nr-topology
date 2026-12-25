import numpy as np, mpmath as mp
import nrcore as nc
rng = np.random.default_rng(1)
print("== (a) exact identity f_k(r) = r^m h_k(Y_H(r)) ==")
worst = 0
for n in (3, 5, 12, 40, 150):
    m = n-1
    for H in (0.0, 0.3, 2.0, 50.0, 1e4):
        rs = np.exp(rng.uniform(-3, 3, 6))
        lf = nc.log_f_direct(n, H, rs)
        lh = nc.log_h(n, nc.Ymap(H, rs)) + m*np.log(rs)[:, None]
        worst = max(worst, np.abs(lf-lh).max())
print("   max |log f_k - (m log r + log h_k(Y))| =", worst)
print("== (b) polygons solve the system; random configs do not; direct f(z) agrees ==")
for n in (3, 4, 7, 11):
    for H in (0.0, 1.7):
        R = 1.9; x = R*np.exp(2j*np.pi*(np.arange(n)+0.3)/n)
        e = np.abs(nc.E_residuals(x, H)).max(); osc = np.ptp(nc.f_on_circle(x, H))
        y = x*np.exp(0.2*rng.normal(size=n)+0.2j*rng.normal(size=n))
        print(f"   n={n} H={H}: polygon max|E_k|/scale={e:.1e}, osc f={osc:.1e};  perturbed: {np.abs(nc.E_residuals(y,H)).max():.2e}, osc {np.ptp(nc.f_on_circle(y,H)):.2e}")
print("== (c) directed identity: sum_{j!=i} K(r_j,r_i,th_j-th_i) = n - K_ii + (comb. of E_k); K_ii = n ==")
n = 9; m = n-1; H = 0.0
x = np.exp(rng.uniform(-0.5, 0.5, n) + 1j*rng.uniform(0, 2*np.pi, n))
lf = nc.log_f_direct(n, H, np.abs(x)); th = np.angle(x); k = np.arange(1, m+1); c = 1-k/n
i = 2
Kall = sum(1 + 2*(c*np.exp(lf[j, 1:]-lf[i, 1:])*np.cos(k*(th[j]-th[i]))).sum() for j in range(n))
E = np.array([(np.exp(lf[:, kk])*np.exp(1j*kk*th)).sum() for kk in k])
pred = n + 2*(c*np.real(np.exp(-1j*k*th[i])*E)/np.exp(lf[i, 1:])).sum()
print("   sum_j K =", Kall, " predicted n + 2 sum c_k Re(e^{-ik th_i} E_k)/f_k(r_i) =", pred)
print("== (d) S_inf convexity (mpmath, 50 digits): second differences of d_k and V_inf >= D_1 ==")
mp.mp.dps = 50
for n in (2, 3, 4, 19, 100, 607, 2000):
    m = n-1; ok = True; worst = mp.inf
    for tau in ('1e-6', '1e-3', '0.05', '0.7', '3'):
        t = mp.mpf(tau)
        d = [mp.cosh(m*t)] + [(1-mp.mpf(k)/n)*mp.cosh((m-k)*t) for k in range(1, n)] + [mp.mpf(0)]*3
        D = [d[j-1]-2*d[j]+d[j+1] for j in range(1, n+1)]
        ok &= all(v >= 0 for v in D)
        for th in [mp.pi*j/(4*n) for j in range(1, 8*n+1, max(1, n//25))] + [2*mp.pi*l/n for l in range(1, n)][:40] + [mp.pi]:
            V = d[0] + 2*sum(d[k]*mp.cos(k*th) for k in range(1, n))
            worst = min(worst, (V - D[0])/D[0])
    print(f"   n={n}: all second differences >= 0: {ok};  min (V_inf - D_1)/D_1 = {mp.nstr(worst, 5)}")
print("== (e) H>0 pair term dominates H=0 pair term at mapped radii: |log(r/s)| >= |Y_r - Y_s| ==")
bad = 0
for _ in range(200000):
    H = 10**rng.uniform(-3, 4); r, s = np.exp(rng.uniform(-6, 6, 2))
    if abs(np.log(r/s)) < abs(nc.Ymap(H, r)-nc.Ymap(H, s)) - 1e-12: bad += 1
print("   violations of |log(r/s)| >= |Y_H(r)-Y_H(s)| in 200000 samples:", bad)

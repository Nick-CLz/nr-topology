"""(1) Is Omega(th) = w_0 + 2 sum (1-k/n)(cosh L_k - 1) cos k th  > 0 (i.e. V - F_n > 0)?   w_0 = cosh(m D) - 1.
(2) Convexity threshold: smallest y* such that the sequence (cosh(mD), d_1..d_m, 0, 0) is convex for all pairs y1>y2>=y*."""
import sys, numpy as np
import nrcore as nc

def omega_scan(n):
    m = n-1
    base = np.r_[0.0, np.geomspace(1e-2, 10.0, 40)]
    offs = np.array([0.01, 0.03, 0.1, 0.3, 1.0, 2.0, 4.0, 8.0, 16.0, 32.0])/m
    ys = np.unique(np.r_[base, (base[:, None]+offs[None, :]).ravel()])
    psi = nc.log_h(n, ys); idx = {float(y): i for i, y in enumerate(ys)}
    k = np.arange(m+1); c = 1-k/n; N = 8*n
    worst = (np.inf, None); nneg = 0; tot = 0
    for yb in base:
        for o in offs:
            i1, i2 = idx[float(yb+o)], idx[float(yb)]
            D = m*(ys[i1]-ys[i2]); L = psi[i1]-psi[i2]
            a = np.zeros(N); a[:m+1] = c*np.expm1(nc.logcosh(L)+np.log(2.0)-np.abs(L))  # placeholder, replaced below
            # cosh(L)-1 = 2 sinh^2(L/2); normalise by cosh(mD)-1 = 2 sinh^2(mD/2)
            a[:m+1] = c*(np.sinh(L/2)/np.sinh(D/2))**2 if D < 600 else c*np.exp(np.abs(L)-D)
            a[0] = 1.0
            Om = 2*np.fft.fft(a).real - 1.0
            p = int(np.argmin(Om)); tot += 1
            if Om[p] < 0: nneg += 1
            if Om[p] < worst[0]: worst = (Om[p], (float(ys[i1]), float(ys[i2]), D, p*n/N))
    print(f"   n={n}: Omega/(cosh(mD)-1): min = {worst[0]:.4e} at (y1,y2,mD,l)={worst[1]}; negative in {nneg}/{tot} pairs")

def convex_threshold(n):
    m = n-1
    ygrid = np.geomspace(0.05, 30.0, 140)
    offs = np.array([0.1, 0.3, 1.0, 3.0, 10.0, 30.0])/m
    ys = np.unique(np.r_[ygrid, (ygrid[:, None]+offs[None, :]).ravel()])
    psi = nc.log_h(n, ys); idx = {float(y): i for i, y in enumerate(ys)}
    k = np.arange(m+1); c = 1-k/n
    fails = []
    for yb in ygrid:
        ok = True
        for o in offs:
            i1, i2 = idx[float(yb+o)], idx[float(yb)]
            D = m*(ys[i1]-ys[i2]); L = psi[i1]-psi[i2]
            a = np.zeros(m+4); a[:m+1] = c*np.exp(nc.logcosh(L)-nc.logcosh(D)); a[0] = 1.0
            D2 = a[:-2]-2*a[1:-1]+a[2:]
            if (D2 < -1e-11*a[1:-1].max()).any(): ok = False
        fails.append(not ok)
    fails = np.array(fails)
    ystar = ygrid[np.where(fails)[0].max()+1] if fails.any() and not fails[-1] else (ygrid[0] if not fails.any() else np.inf)
    print(f"   n={n}: convex for all tested pairs with y2 >= y* = {ystar:.3f}  (radius e^y* = {np.exp(ystar):.3g}; e^y*/n = {np.exp(ystar)/n:.3g}; e^y*/n^1.5 = {np.exp(ystar)/n**1.5:.3g};  H* = (cosh y*)^2-1 = {np.cosh(ystar)**2-1:.3g}, H*/n^3 = {(np.cosh(ystar)**2-1)/n**3:.3g})")

if __name__ == '__main__':
    print("(1) Omega = V - F_n")
    for n in (4, 19, 100, 607): omega_scan(n)
    print("(2) convexity threshold")
    for n in (4, 8, 19, 50, 100, 300, 607, 1200): convex_threshold(n)

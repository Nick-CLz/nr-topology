# U1 / s7: Proposition 9.7 by direct summation with adversarial choice of zeta (J >= 2), and the remarks after it on J = 1
import numpy as np, time
from scipy.optimize import minimize, minimize_scalar
t0 = time.time(); rng = np.random.default_rng(3)
def kapn(m, z):                                       # kappa(z;k)/z-normalised: kappa/kappa_0, stable for z -> 0
    k = np.arange(m + 1.); a = np.sqrt(m*m - k*k); return a*a/(m*z + np.sqrt(4*a*a + (z*k)**2))*(z + 2)/m      # kappa_k / kappa_0
def C(m, th): c = np.cos(np.outer(th, np.arange(m + 1))); c[:, 1:] *= 2; return c
def smin(co, m, c, th):
    v = c @ co; i = int(np.argmin(v)); lo, hi = th[max(i - 1, 0)], th[min(i + 1, len(th) - 1)]; k = np.arange(m + 1); w = co.copy(); w[1:] *= 2
    s = minimize_scalar(lambda t: float((w*np.cos(k*t)).sum()), bounds=(lo, hi), method='bounded', options={'xatol': 1e-12}); return min(float(v[i]), s.fun), s.x
# --- J >= 2
print('J >= 2: smallest value of (sum)/(sum of all coefficients), over zeta in (0,4]^J')
for m in (8, 9, 10, 11, 12, 15, 25, 60, 200):
    ck = 1 - np.arange(m + 1)/(m + 1); th = np.linspace(0, np.pi, 40*(m + 1) + 1); c = C(m, th); best = (9, None)
    for J in (2, 3, 4, 8):
        for _ in range(60 if m < 100 else 12):
            z = np.where(rng.random(J) < .5, 4*10.**(-9*rng.random(J)), 4*rng.random(J)); z = np.where(rng.random(J) < .15, 4., z)
            co = ck*np.prod([kapn(m, q) for q in z], 0); v, _ = smin(co, m, c, th); tot = co[0] + 2*co[1:].sum()
            if v/tot < best[0]: best = (v/tot, z)
    # local improvement for J = 2
    f = lambda p: (lambda co: smin(co, m, c, th)[0]/(co[0] + 2*co[1:].sum()))(ck*kapn(m, 4/(1 + np.exp(p[0])))*kapn(m, 4/(1 + np.exp(p[1]))))
    s = min((minimize(f, p0, method='Nelder-Mead', options={'maxiter': 60 if m > 50 else 200}) for p0 in ([0, 0], [15., 15.], [-5., 15.], [3., 3.])), key=lambda q: q.fun)
    print(f'  m = {m}: random {best[0]:.3e}; J = 2 optimised {s.fun:.3e} at zeta = {4/(1 + np.exp(s.x[0])):.3g}, {4/(1 + np.exp(s.x[1])):.3g}', flush=True); assert best[0] > 0 and s.fun > 0
# --- J = 1, m small: limit zeta -> 0 is proportional to sum c_k sqrt(m^2-k^2) e^{ik theta}
print('J = 1: minimum over theta, normalised by the value at theta = 0')
zs = [1e-8, 1e-3, 1e-2, .03, .1, .2, .3, .5, 1, 2, 3, 4]
for m in range(1, 13):
    ck = 1 - np.arange(m + 1)/(m + 1); th = np.linspace(0, np.pi, 60*(m + 1) + 1); c = C(m, th); row = []
    for z in zs: co = ck*kapn(m, z); v, a = smin(co, m, c, th); row.append(v/(co[0] + 2*co[1:].sum()))
    print(f'  m = {m}:', ' '.join(f'{v:+.1e}' for v in row))
print('   zeta:', zs, f'{time.time() - t0:.0f} s')

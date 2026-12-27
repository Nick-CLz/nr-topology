# U1 / s6: Steps 2-5 of the proof of Proposition 9.7: adversarial minimisation of every claimed margin, and constants in exact arithmetic
import numpy as np, time
from fractions import Fraction as F
from scipy.optimize import minimize
t0 = time.time(); rng = np.random.default_rng(12)
# exact constants
assert F(9, 16)**2 == F(81, 256) and 1 - F(8, 3)*F(81, 256) > 0 and F(9, 8)*F(9, 8) + F(8, 3)*F(9, 8) == F(273, 64) and F(9, 8)*2 + F(8, 3) == F(59, 12) and 4*F(59, 12) == F(59, 3) and F(273, 64)**2 < F(59, 3)
assert F(4, 3) > F(9, 8)**2 and F(9, 8)**2/4 == F(81, 256) and 3*F(81, 256) == F(243, 256) and F(9, 16)**2 < F(1, 3) and F(8, 1)*F(9, 8) == 9
print('bracket of Step 4: value for x >= 9/16 at least', float(1 - F(8, 3)*F(81, 256)), '; minimum of 1-273/64 x+59/12 x^2 =', float(1 - F(273, 64)**2/(4*F(59, 12))))
def one(x, r):
    # S^2 = t + r^2 x^2 ; t = (1-x)(1+x)
    t = (1 - x)*(1 + x); S = np.sqrt(t + (r*x)**2); u = r/S; sg = 1 + u; la = 1 + r; B = (1 - r*r)/S**2 + 1 + r
    sml = x*x*sg*(1 + r)*(1 - r/(1 + S))                                     # sigma - lambda t (stable form, proved in s5)
    return t, S, u, sg, la, B, sml
def omega_(x, r, nu):
    t, S, u, sg, la, B, sml = one(x, r); return x*sg - (nu - 2*x)*sml - x*x*(nu - x)*sg*B
def X_(x, ri, rj, nu):
    t, _, _, si, li, _, ai = one(x, ri); t, _, _, sj, lj, _, aj = one(x, rj); return x*x*(nu - x)*(si*aj + sj*ai)/t
third = 1/np.sqrt(3)
marg = {
 '9/8 - (1+r)(1-r/(1+S))': (lambda x, r: 9/8 - (1 + r)*(1 - r/(1 + one(x, r)[1])), (0, 1)),
 '(1+r)(1-r/(1+S))': (lambda x, r: (1 + r)*(1 - r/(1 + one(x, r)[1])), (0, 1)),
 '3/2 sigma - lambda': (lambda x, r: 1.5*one(x, r)[3] - one(x, r)[4], (0, 1)),
 '8/3 - B for x^2 <= 1/3': (lambda x, r: 8/3 - one(x, r)[5], (0, third)),
 '1/t + 3/2 - B for x^2 >= 1/3': (lambda x, r: 1/one(x, r)[0] + 1.5 - one(x, r)[5], (third, 1)),
 'r<=1: 1/t + 5/4 - B': (lambda x, r: np.where(r <= 1, 1/one(x, r)[0] + 1.25 - one(x, r)[5], 9), (third, 1)),
 'r>=1: 9/4 - B': (lambda x, r: np.where(r >= 1, 9/4 - one(x, r)[5], 9), (0, 1)),
}
def sample(a, b, k):
    x = a + (b - a)*rng.random(k); q = rng.random(k); x = np.where(q < .15, a + (b - a)*10.**(-8*rng.random(k)), x); x = np.where(q > .85, b - (b - a)*10.**(-8*rng.random(k)), x)
    r = 2*rng.random(k); q = rng.random(k); r = np.where(q < .25, 2*10.**(-10*rng.random(k)), r); r = np.where((q > .25) & (q < .35), 1 + (rng.random(k) - .5)*10.**(-6*rng.random(k)), r); r = np.where(q > .9, 2 - 10.**(-9*rng.random(k)), r)
    return np.clip(x, a + 1e-12, b - 1e-12 if b == 1 else b), np.clip(r, 1e-12, 2)
for name, (f, (a, b)) in marg.items():
    x, r = sample(a, b, 1500000); v = f(x, r); i = int(np.argmin(v)); 
    g = lambda p: float(f(np.clip(p[0], a + 1e-9, b - 1e-9 if b == 1 else b), np.clip(p[1], 1e-9, 2)))
    s = minimize(g, [x[i], r[i]], method='Nelder-Mead', options={'xatol': 1e-10, 'fatol': 1e-14}); w = min(v[i], s.fun)
    print(f'  {name}: minimum {w:.3e} near x = {s.x[0]:.6f}, r = {s.x[1]:.6f}'); assert w > -1e-9
# Step 2, 4, 5 and the lower bounds displayed there
for nu, lab in ((9/8, 'nu = 9/8'), (1 + 1/9, 'm = 9'), (1 + 1/50, 'm = 50'), (1 + 1e-6, 'm = 10^6')):
    x, r = sample(0, third, 1000000); sg = one(x, r)[3]; o = omega_(x, r, nu)/(x*sg); br = 1 - 9/8*x*np.maximum(nu - 2*x, 0) - 8/3*x*(nu - x)
    assert (o - br).min() > -1e-9 and br.min() > 0
    x5, ri = sample(third, 1, 1000000); _, rj = sample(third, 1, 1000000); t, S, u, si, li, Bi, _ = one(x5, ri); _, _, _, sj, lj, _, _ = one(x5, rj)
    val = (omega_(x5, ri, nu) + X_(x5, ri, rj, nu)/2)/(x5*si); brk = Bi - sj/t + lj/2 + li*sj/(2*si); low = 1 - x5*(nu - x5)*brk
    # relative rounding error of the terms with 1/t is about 1e-16/t^2
    tol = 1e-9 + 1e-14/t**2*(1 - 0)
    ok = (1 - x5) > 1e-6
    assert ((val - low) > -1e-7)[ok].all() and (brk[ok] <= 3 + 1e-6).all() and X_(x5, ri, rj, nu).min() >= 0 and val[ok].min() >= 13/256
    print(f'  {lab}: Step 4 min Omega/(x sigma) = {o.min():.4f} (bracket {br.min():.4f}); Step 5 min (Omega_i+X_ij/2)/(x sigma_i) = {val[ok].min():.4f}, max of the bracket {brk[ok].max():.4f}')
# G' <= 0 for J = 2..5: minimise -tG'/(x F)
def full(x, rs, nu):
    J = len(rs); return sum(omega_(x, r, nu) for r in rs) + sum(X_(x, rs[i], rs[j], nu) for i in range(J) for j in range(i))
best = 9.
for J in (2, 3, 5):
    for _ in range(12):
        k = 200000; x, _ = sample(0, 1, k); x = np.minimum(x, 1 - 1e-7); rs = [sample(0, 1, k)[1] for _ in range(J)]; nu = 1 + 1/float(rng.choice([8, 8, 9, 20, 1000])); v = full(x, rs, nu)/x; best = min(best, float(v.min()))
print("  smallest -tG'/(xF), J = 2, 3, 5:", round(best, 4)); assert best > 0
# remark after the proof: sign of Omega near x = 1 against r + r^-2 > 2m-1 ; exact value at x = 1
for m in (8, 9, 30):
    nu = F(m + 1, m)
    for r in (F(1, 100), F(1, 10), F(1, 4), F(1, 5), F(26, 100), F(27, 100), F(1, 3), F(1), F(2)):
        lim = 2*(3 - nu - (nu - 1)*(r + 1/r**2)); assert (lim < 0) == (r + 1/r**2 > 2*m - 1); num = omega_(1 - 1e-9, float(r), float(nu)); assert abs(num - float(lim)) < 1e-4*(1 + abs(float(lim)))
print('  remark after the proof: Omega(1-) = (2/m)(2m-1-r-r^-2) confirmed', f'{time.time() - t0:.0f} s')

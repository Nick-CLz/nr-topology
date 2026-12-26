#!/usr/bin/env python3
"""N2-elementary: numbers for the report (margins of every line of the hand proof of step 8).  NUMERICAL (mpmath 30
digits for the minimiser, float64 grids for the tables); nothing here is used as a proof.

 1. the minimiser of G(x; 1/2) = [(1-x)c(x) - delta u(x)]/t for m = 29 (= the infimum of LHS/sigma), to 12 digits;
 2. the same infimum kappa(m) for m = 14..29 and some larger m;
 3. the smallest LHS/sigma over configurations with U < 0 (m = 29), compared with the hand bound a - 27/(32a);
 4. how much room each line of the hand proof has (m = 29): true minimum of t G on [0,3/5], [3/5,5/6], on
    [5/6,1) with t >= theta, and of G in the layer t < theta, next to the bound used in the note;
 5. the layer for large m (m up to 1e8): min of G over t < theta_m;
 6. the real threshold m0 below which the inequality of step 8 fails (zero of kappa), and the real thresholds of the
    individual lines of the hand proof.
"""
import mpmath as mp
import numpy as np

mp.mp.dps = 30

def G_half(x, m):
    dl = mp.mpf(1)/(m + 1); t = 1 - x*x
    c = 1 - 3*x + x**2 + 4*x**3; u = 2 - (2*x**2 - 1)**2
    return ((1 - x)*c - dl*u)/t

print('1. minimiser of G(x;1/2), m = 29')
xs = mp.findroot(lambda x: mp.diff(lambda y: G_half(y, 29), x), mp.mpf('0.455'))
val = G_half(xs, 29)
a = mp.mpf(29)/30; t = 1 - xs**2; D = (1 - a*xs)/t; U = 2*a*xs - 1 + 2*xs**2*D
print(f'   x* = {mp.nstr(xs, 15)},  G = {mp.nstr(val, 15)},  U(J=2, s=(1/2,1/2)) = {mp.nstr(U, 8)} > 0,  t = {mp.nstr(t, 8)} >= theta_29 = {mp.nstr(mp.mpf(236)/2523, 8)}')

def kappa(m, n=400001):
    """float64 grid minimum of G(x; s_min(x)) over (0,1) (h = 1 - x used near 1)"""
    dl = 1.0/(m + 1); a = m/(m + 1.0); th = (8*m + 4)/(3.0*m*m)
    h = np.concatenate([np.linspace(1e-7, 1 - 1e-7, n), 10.0**np.linspace(-14, -7, 2000)])
    x = 1 - h; t = h*(2 - h); D = (dl + a*h)/t
    smin = 1 - np.minimum(0.5, t/(th + t))
    G = a*(1 + 2*x*x) - x - 2*x*D*(2 - smin*(1 + 2*x*x))
    i = int(np.argmin(G))
    return float(G[i]), float(x[i])

print('2. kappa(m) = inf of G(x; s_min(x)) over (0,1)   [= inf LHS/sigma when it is attained with U >= 0]')
for m in list(range(12, 30)) + [30, 40, 60, 100, 1000, 10**6]:
    k, xk = kappa(m)
    print(f'   m = {m:<8d} kappa = {k:+.8f} at x = {xk:.5f}')

print('3. configurations with U < 0, m = 29')
m = 29; a = m/(m + 1.0); th = (8*m + 4)/(3.0*m*m)
best = (9.0, None)
x = np.linspace(1e-6, 0.6, 60001); t = 1 - x*x; D = (1 - a*x)/t
smin = np.maximum(0.5, th/(th + t))
for J in range(2, 8):
    for k in range(0, J + 1):                   # k factors at s, J-k at 1
        for y in np.linspace(0, 1, 21):
            s = smin + (1 - smin)*y
            sigma = k*s + (J - k)
            q = k*s*(2 - s) + (J - k)
            mustar = k*s*(1 + t - s)/(1 - x*x*s) + (J - k)
            U = 2*a*x - 1 + 2*x*x*D*sigma
            val = (a*sigma + x*np.minimum(sigma*U, mustar*U) - 2*x*D*q)/sigma
            val = np.where(U < 0, val, np.inf)
            i = int(np.argmin(val))
            if val[i] < best[0]:
                best = (float(val[i]), dict(J=J, k=k, y=float(y), x=float(x[i]), U=float(U[i])))
print(f'   smallest LHS/sigma with U < 0: {best[0]:.8f} at {best[1]}')
print(f'   hand bound for this case: a - 27/(32a) = {a - 27/(32*a):.8f} (min over x of a - 4.5x + 6ax^2, at x = {4.5/(12*a):.5f})')

print('4. room in each line, m = 29 (delta = 1/30, theta = 236/2523)')
m = 29; dl = 1.0/30; a = 29/30.0; th = 236/2523.0
def tG(x):
    return (1 - x)*(1 - 3*x + x**2 + 4*x**3) - dl*(2 - (2*x*x - 1)**2)
x1 = np.linspace(0, 0.6, 600001); x2 = np.linspace(0.6, 5/6, 600001)
xth = np.sqrt(1 - th)
x3 = np.linspace(5/6, xth, 600001)
print(f'   [0,3/5]    : true min of tG = {tG(x1).min():.6f} at x = {x1[tG(x1).argmin()]:.5f};  bound of the note 41/5145 = {41/5145:.6f}')
print(f'   [3/5,5/6]  : true min of tG = {tG(x2).min():.6f} at x = {x2[tG(x2).argmin()]:.5f};  bound of the note 1/250 = {1/250:.6f}')
print(f'   [5/6,x_th] : true min of tG = {tG(x3).min():.6f} at x = {x3[tG(x3).argmin()]:.5f} (x_th = sqrt(1-theta) = {xth:.5f});'
      f'  bound of the note (53/324) delta = {53/324*dl:.6f}')
r = np.linspace(1e-9, 1, 2000001); t = r*th; h = t/(1 + np.sqrt(1 - t)); x = 1 - h
D = (dl + a*h)/t; smin = th/(th + t)
Gl = a*(1 + 2*x*x) - x - 2*x*D*(2 - smin*(1 + 2*x*x))
i = int(np.argmin(Gl))
print(f'   layer t<theta: true min of G = {Gl[i]:.6f} at t/theta = {r[i]:.5f} (x = {x[i]:.6f});  bound of the note 0.116')
br = 2 - smin*(1 + 2*x*x)
print(f'   layer: max of the bracket 2 - s_min(1+2x^2) = {br.max():.5f} (note: <= 0.6);  bracket > 0 for t/theta > {r[br > 0].min():.5f}'
      f' (note: > 5/11 = {5/11:.5f});  max of 2xD where the bracket is positive = {(2*x*D)[br > 0].max():.5f} (note: < 2.65);'
      f'  min of a(1+2x^2) - x = {(a*(1 + 2*x*x) - x).min():.5f} (note: >= 1.706)')

print('5. layer for large m: min of G over t < theta_m, and the bound 2.8a - 1 - 1.59 of the note')
for m in (29, 30, 50, 100, 10**3, 10**4, 10**6, 10**8):
    dl = 1.0/(m + 1); a = m/(m + 1.0); th = (8*m + 4)/(3.0*m*m)
    t = r*th; h = t/(1 + np.sqrt(1 - t)); x = 1 - h
    D = (dl + a*h)/t; smin = th/(th + t)
    Gl = a*(1 + 2*x*x) - x - 2*x*D*(2 - smin*(1 + 2*x*x))
    i = int(np.argmin(Gl))
    print(f'   m = {m:<10d} min G = {Gl[i]:.6f} at t/theta = {r[i]:.4f};  2.8a - 1 - 1.59 = {2.8*a - 2.59:.6f}')

print('6. thresholds (real m)')
ratio = lambda x: (1 - x)*(1 - 3*x + x**2 + 4*x**3)/(2 - (2*x**2 - 1)**2)
x0 = mp.findroot(lambda x: mp.diff(ratio, x), mp.mpf('0.48'))
d0 = ratio(x0)
print(f'   t G(x;1/2) = (1-x)c - delta u > 0 on the region s_min = 1/2  <=>  delta < min (1-x)c/u = {mp.nstr(d0, 12)} (at x = {mp.nstr(x0, 10)})')
print(f'   => the inequality of step 8 holds for real m > m0 = 1/delta0 - 1 = {mp.nstr(1/d0 - 1, 10)} and fails for m <= m0'
      f'  (layer and U < 0 case are not binding there: see the exact certificate in N2-elementary_f_smallm.py)')
print(f'   hand proof: [0,3/5] needs m > 1715/64 - 1 = {1715/64 - 1:.4f};  [3/5,5/6] needs m > 1500/53 - 1 = {1500/53 - 1:.4f};')
print(f'               theta_m < 1/10 needs m > (40 + sqrt(1720))/3 = {(40 + 1720**0.5)/3:.4f};  2.8a - 1 > 1.59 needs m > {2.59/0.21:.4f};'
      f'  U < 0 case needs m > {float(mp.sqrt(mp.mpf(27)/32)/(1 - mp.sqrt(mp.mpf(27)/32))):.4f}')
print(f'               literal constants: "1/15" needs m >= 29;  "2.8a - 1 >= 1.706" needs m >= {2.706/0.094:.4f}')

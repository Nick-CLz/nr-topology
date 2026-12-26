# One-variable inequalities to which the criterion (A7) reduces (my reduction).  NUMERICAL grid check, double precision is enough here.
import numpy as np
def check(m, npts=200001):
    a = m / (m + 1.0); gam = 3.0 * m * m / (8 * m + 4)
    x = np.linspace(1e-9, 1 - 1e-9, npts); t = 1 - x * x; D = (1 - a * x) / t
    emin = np.maximum(0.5, 1 / (1 + gam * t))
    # (I)  K >= 0 :  G_2 = a - x + 2 a x^2 - 4 x D + 2 x D emin (2 x^2 + 1)  >= 0   (multiplied by t to remove the singularity)
    G2t = (a - x + 2 * a * x * x) * t - 4 * x * (1 - a * x) + 2 * x * (1 - a * x) * emin * (2 * x * x + 1)
    # (II) K < 0 (possible only if kappa0 := 1 - 2 a x - 2 x^2 D > 0):  chi = a - x kappa0 (3/2 - x^2)/(1 - x^2/2) - 3 x D >= 0
    k0 = 1 - 2 * a * x - 2 * x * x * D
    chi = a - x * np.maximum(k0, 0) * (1.5 - x * x) / (1 - x * x / 2) - 3 * x * D
    chi_dom = chi[k0 > 0]
    return G2t.min(), x[G2t.argmin()], chi_dom.min(), x[k0 > 0][chi_dom.argmin()], x[k0 > 0].max()
print(' m    min G2*t   at x     min chi (K<0 range)  at x    x_K')
for m in (5, 8, 10, 12, 13, 14, 15, 16, 20, 29, 30, 50, 100, 1000, 10**5):
    r = check(m); print(f'{m:6d} {r[0]:10.5f} {r[1]:7.4f} {r[2]:12.5f} {r[3]:9.4f} {r[4]:8.4f}')

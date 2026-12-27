# J=1, stronger numerics: all m in 8..600 with a grid of zeta; FFT evaluation on >= 64 m points.
import numpy as np, sys
def coef(m, z):
    k = np.arange(m + 1, dtype=float); n = m + 1
    if z == 0:
        a = np.sqrt((m - k) * (m + k)) / m
    else:
        f = (m - k) * (m + k) / (m + np.sqrt(k * k + 4 / z**2 * (m - k) * (m + k)))
        a = f / f[0]
    return a * (1 - k / n)
def minfft(a, over=64):
    m = len(a) - 1
    N = 1
    while N < over * (m + 1): N *= 2
    spec = np.zeros(N // 2 + 1); spec[:m + 1] = a          # sum a_k e^{ik th} + c.c. for k>=1
    v = np.fft.irfft(spec, N) * N
    i = v[:N // 2 + 1].argmin()
    return v[i], 2 * i / N, N
worst = {}
glob = (np.inf,)
fails = []
for m in range(1, 601):
    zs = [0, 1e-4, 1e-3, 3e-3, .01, .02, .05, .1, .2, .3, .5, .7, 1, 1.4, 1.7, 2, 2.5, 3, 4]
    res = [(minfft(coef(m, z)), z) for z in zs]
    (v, th, N), z = min(res, key=lambda q: q[0][0])
    # rounding/grid error bound: between grid points a trig polynomial of degree m changes by <= (pi m/N)^2/2 * sum|a_k| k^2/m^2 ...
    if v <= 0:
        fails.append(m)
    if m >= 8 and 2 * m * v < glob[0]:
        glob = (2 * m * v, m, z, th)
    if m in (8, 9, 10, 20, 50, 100, 200, 400, 600):
        print("m=%3d: min over zeta grid, theta: %.7f  (2m*min=%.4f) zeta=%g theta/pi=%.4f" % (m, v, 2 * m * v, z, th))
print("m in 1..600 with a negative value for J=1:", fails)
print("smallest 2m*min for m>=8:", glob)

# fine zeta grid for 8<=m<=40
bad = []
for m in range(8, 41):
    lo = min(minfft(coef(m, z))[0] for z in np.concatenate([[0], np.geomspace(1e-6, 4, 1500)]))
    if lo <= 0: bad.append(m)
print("fine grid (1501 zeta values), 8<=m<=40, failures:", bad)

# continuum limit m->infinity: xi^2 * hat(omega)(xi) for omega=(1-x) A_r(x)/A_r(0)
from numpy.polynomial.legendre import leggauss
gx, gw = leggauss(4000)
ph = (gx + 1) * np.pi / 4; pw = gw * np.pi / 4
xx = np.sin(ph); jac = np.cos(ph) * pw
xi = np.concatenate([np.linspace(0.01, 60, 6000), np.linspace(60, 1500, 6000)])
for r in (0, 1e-3, 1e-2, .05, .1, .3, 1, 2):
    tt = np.cos(ph)**2
    A = np.sqrt(tt) if r == 0 else tt * (1 + r) / (r + np.sqrt(tt + r * r * xx * xx))
    om = (1 - xx) * A * jac
    h = np.array([np.dot(om, np.cos(q * xx)) for q in xi])
    j = (h * xi**2)[xi > 2].argmin(); w = (h * xi**2)[xi > 2]
    print("continuum r=%-6g min hat(omega)=%.3e   min_{xi>2} xi^2 hat=%.5f at xi=%.3f" % (r, h.min(), w[j], xi[xi > 2][j]))

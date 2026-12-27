# U1 / s8: J = 1, larger m, by FFT on a fine grid of theta plus the exact value at theta = pi and a refinement near the smallest grid values
import numpy as np, time
t0 = time.time(); worst = {}
def run(m, z, over=32):
    k = np.arange(m + 1.); a = np.sqrt((m - k)*(m + k)); co = (1 - k/(m + 1))*a*a/(m*z + np.sqrt(4*a*a + (z*k)**2))*(z + 2)/m
    N = 1 << int(np.ceil(np.log2(over*(m + 1)))); v = np.fft.rfft(np.concatenate([co, np.zeros(N - m - 1)])).real*2 - co[0]       # sum_{|k|<=m} co e^{ik theta}, theta = 2 pi j/N
    tot = co[0] + 2*co[1:].sum(); i = np.argsort(v)[:6]; best = v.min()
    for j in i:                                                                            # refinement by a parabola through three neighbours and direct evaluation
        for th in np.linspace(2*np.pi*(j - 1)/N, 2*np.pi*(j + 1)/N, 41): best = min(best, co[0] + 2*float((co[1:]*np.cos(k[1:]*th)).sum()))
    return best/tot*m*m
lo = (9, None)
for m in list(range(8, 121)) + [150, 200, 333, 500, 800, 1500, 3000, 6000]:
    for z in [1e-12, 1e-6, 1e-4, 1e-3, 3e-3, 1e-2, 3e-2, .1, .3, 1, 2, 4]:
        v = run(m, z)
        if v < lo[0]: lo = (v, m, z)
        assert v > 0, (m, z, v)
print('J = 1, 8 <= m <= 6000, 12 values of zeta: smallest m^2 * min/total =', lo, f'{time.time() - t0:.0f} s')
for m in (8, 9, 10, 20, 100, 1000, 6000): print('  m =', m, 'zeta -> 0: m^2 min/total =', round(run(m, 1e-12), 5))

# High precision: J=1, zeta->0 (normalised coefficients (1-k/n) sqrt(1-k^2/m^2)) and small zeta>0;
# minimum over c=cos(theta) in [-1,1] computed from all critical points of the polynomial.
from mpmath import mp, mpf, sqrt, chebyt, polyroots, polyval, cos, pi, acos
mp.dps = 60


def cheb_to_poly(w):
    # sum w_k T_k(c) -> monomial coefficients (low to high)
    N = len(w)
    T0 = [mpf(1)]; T1 = [mpf(0), mpf(1)]
    out = [mpf(0)] * N
    for k in range(N):
        T = T0 if k == 0 else T1 if k == 1 else None
        if T is None:
            T = [mpf(0)] + [2 * a for a in T1b]
            for i, a in enumerate(T0b):
                T[i] -= a
            T0b, T1b = T1b, T
        else:
            if k == 1:
                T0b, T1b = T0, T1
        for i, a in enumerate(T):
            out[i] += w[k] * a
    return out


def minimum(w):
    w = list(w)
    while len(w) > 1 and w[-1] == 0:
        w.pop()
    p = cheb_to_poly(w)
    d = [i * p[i] for i in range(1, len(p))]
    cands = [mpf(-1), mpf(1)]
    if len(d) > 1:
        for z in polyroots(d[::-1], maxsteps=500, extraprec=400):
            if abs(z.imag) < mpf(10)**(-25) and -1 <= z.real <= 1:
                cands.append(z.real)
    vals = [(polyval(p[::-1], c), c) for c in cands]
    return min(vals)


def coeff_J(m, zetas):
    n = m + 1
    w = []
    for k in range(m + 1):
        a = 1 - mpf(k) / n
        for z in zetas:
            if z == 0:
                a *= sqrt(mpf(m * m - k * k)) / m
            else:
                z = mpf(z)
                f = lambda q: mpf(m * m - q * q) / (m + sqrt(q * q + 4 / z**2 * (m * m - q * q)))
                a *= f(k) / f(0)
        w.append(a if k == 0 else 2 * a)
    return w


if __name__ == "__main__":
    for m in range(1, 13):
        v, c = minimum(coeff_J(m, [0]))
        print("J=1, zeta->0, m=%2d: min = %s at theta/pi = %s" % (m, mp.nstr(v, 20), mp.nstr(acos(c) / pi, 12)))
    print()
    print("explicit values of zeta>0 for which the J=1 sum is negative:")
    for m, z in [(2, '1'), (2, '1.9'), (3, '1'), (4, '0.5'), (5, '0.25'), (6, '0.1'), (7, '0.01'), (7, '0.04')]:
        v, c = minimum(coeff_J(m, [mpf(z)]))
        print("   m=%d zeta=%s min=%s theta/pi=%s" % (m, z, mp.nstr(v, 15), mp.nstr(acos(c) / pi, 10)))
    print()
    print("m=8, J=1, small zeta (is the minimum increasing in zeta?)")
    for z in ['1e-6', '1e-3', '0.01', '0.02', '0.05', '0.1', '0.3', '1', '2', '4']:
        v, c = minimum(coeff_J(8, [mpf(z)]))
        print("   zeta=%6s min=%s theta/pi=%s" % (z, mp.nstr(v, 15), mp.nstr(acos(c) / pi, 10)))

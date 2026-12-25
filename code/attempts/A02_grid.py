"""A02_grid.py -- V_H on grids versus V_0 at the mapped radii (Theorem C), mpmath 40 digits.

For n in NS and H in HS (H = 0 is included to test the 'mixed pair' case r > 1 > s of Theorem C at H = 0):
  radii   r = sqrt(H+1) e^u, u in UGRID (contains u = 0, i.e. r = sqrt(H+1), and pairs u, -u, i.e. r s = H+1),
          plus near-diagonal pairs (u, u + delta/m);
  angles  th_p = pi p/(4n), p = 0..4n  (V is even and 2 pi-periodic; contains all Fejer zeros 2 pi l/n).
V_H is computed from its DEFINITION  [s^{2m} K_H(r,s,th) + r^{2m} K_H(s,r,th)]/(2 (rs)^m)  with f_k obtained by
iterated convolution of (A + r w + r/w)^m (A = H+1+r^2); V_0 at the mapped radii a = e^{Y_H(r)}, b = e^{Y_H(s)} is
computed the same way with H = 0.  No use of h_k or of nrcore.py.  Reported per (n, H):
  coef   max_k relative difference between the k-th cosine coefficients of V_H(r,s,.) and of V_0(a,b,.)   (should be ~1e-38)
  resid  max |V_H - V_0 - bracket| / (cosh(m log(r/s)) + sum of |coefficients|)                             (should be ~1e-38)
  min bracket/(cosh(m log(r/s)) - 1)  over pairs r != s                                                     (>= 0; = 0 only for H = 0 same side)
  min of V_0(mapped)/(cosh(m (Y_r - Y_s)) - 1) over pairs with Y_r != Y_s and all angles   (PC(n) at the mapped radii, normalised)
  min of V_H/(cosh(m log(r/s)) - 1) over all pairs (all have r != s) and all angles
  number of grid points with V_H < V_0(mapped) (tolerance 1e-30 relative), number of grid points with V_H <= 0
"""
import sys
import mpmath as mp

mp.mp.dps = 40
mpf = mp.mpf

NS = [3, 4, 7, 12, 19, 30, 45, 60]
HS = [mpf(0), mpf('0.01'), mpf(1), mpf(100)]
UGRID = [mpf(x) for x in ('-4', '-2.5', '-1.6', '-1', '-0.6', '-0.3', '-0.1', '-0.02', '0', '0.02', '0.1', '0.3', '0.6', '1', '1.6', '2.5', '4')]
DELTAS = [mpf(x) for x in ('0.001', '0.03', '0.3', '1')]       # near-diagonal: v = u + delta/m
UNEAR = [mpf(x) for x in ('-3', '-1', '-0.2', '0', '0.2', '0.5', '1', '2', '3.5')]


def f_conv(m, H, r):
    A = H + 1 + r * r
    poly = [mpf(1)]
    for _ in range(m):
        new = [mpf(0)] * (len(poly) + 2)
        for i, c in enumerate(poly):
            new[i] += c * r
            new[i + 1] += c * A
            new[i + 2] += c * r
        poly = new
    return [poly[m + k] for k in range(m + 1)]


def coeffs(n, fr, fs, r, s):
    """cosine coefficients d_0, d_1..d_m of V(r,s,.) = d_0 + 2 sum d_k cos k th, from the definition."""
    m = n - 1
    lr, ls = mp.log(r), mp.log(s)
    d0 = (mp.exp(m * (ls - lr)) + mp.exp(m * (lr - ls))) / 2          # (s^{2m} + r^{2m}) / (2 (rs)^m)
    d = [d0]
    for k in range(1, n):
        q = mp.exp(m * (ls - lr)) * fr[k] / fs[k]                      # s^{2m} f_k(r)/f_k(s) / (rs)^m
        d.append((1 - mpf(k) / n) * (q + 1 / q) / 2)
    return d


def run(n, H):
    m = n - 1
    kap = mp.sqrt(H + 1)
    N = 4 * n
    T = [mp.cos(mp.pi * j / N) for j in range(2 * N)]
    us = list(UGRID)
    pairs = [(us[i], us[j]) for i in range(len(us)) for j in range(i)]
    pairs += [(u, u + dl / m) for u in UNEAR for dl in DELTAS]
    cache = {}

    def data(u):
        if u not in cache:
            r = kap * mp.exp(u)
            Y = mp.acosh((H + 1 + r * r) / (2 * r))
            a = mp.exp(Y)
            cache[u] = (r, Y, a, f_conv(m, H, r), f_conv(m, mpf(0), a))
        return cache[u]

    wcoef = wres = mpf(0)
    minbr = mp.inf
    minVH = minV0 = mp.inf
    argVH = argV0 = None
    nbelow = nnonpos = npts = 0
    tol = mpf(10) ** (-30)
    for (u, v) in pairs:
        r, Yr, a, fHr, f0a = data(u)
        s, Ys, b, fHs, f0b = data(v)
        dH = coeffs(n, fHr, fHs, r, s)
        d0 = coeffs(n, f0a, f0b, a, b)
        wcoef = max(wcoef, max(abs(dH[k] - d0[k]) / dH[k] for k in range(1, n)))
        chH = mp.cosh(m * (u - v))
        ch0 = mp.cosh(m * (Yr - Ys))
        br = chH - ch0
        minbr = min(minbr, br / (chH - 1))
        sameY = abs(Yr - Ys) < tol                  # mapped radii coincide (u = -v): V_0(mapped) = F_n, not covered by PC(n)
        tot = dH[0] + 2 * sum(dH[1:])
        for p in range(N + 1):
            VH = dH[0] + 2 * sum(dH[k] * T[(k * p) % (2 * N)] for k in range(1, n))
            V0 = d0[0] + 2 * sum(d0[k] * T[(k * p) % (2 * N)] for k in range(1, n))
            npts += 1
            wres = max(wres, abs(VH - V0 - br) / tot)
            if VH - V0 < -tol * tot:
                nbelow += 1
            if VH <= 0:
                nnonpos += 1
            x = VH / (chH - 1)
            if x < minVH:
                minVH, argVH = x, (round(float(u), 4), round(float(v), 4), p)
            if not sameY:
                y = V0 / (ch0 - 1)
                if y < minV0:
                    minV0, argV0 = y, (round(float(u), 4), round(float(v), 4), p)
            elif V0 < -tol * tot:
                nbelow += 1                         # would mean F_n < 0: never happens
    return len(pairs), npts, wcoef, wres, minbr, minVH, argVH, minV0, argV0, nbelow, nnonpos


if __name__ == "__main__":
    ns = [int(x) for x in sys.argv[1:]] or NS
    print("columns: n, H, #pairs (all r != s), #grid points, coef, resid, min bracket/(cosh(mD)-1),")
    print("         min V_0(mapped)/(cosh(m dY)-1) over pairs with Y_r != Y_s  [u, v, p],   min V_H/(cosh(mD)-1)  [u, v, p],")
    print("         #points with V_H < V_0(mapped),  #points with V_H <= 0          (D = log(r/s) = u - v, th = pi p/(4n))")
    for n in ns:
        for H in HS:
            npairs, npts, wcoef, wres, minbr, minVH, argVH, minV0, argV0, nbelow, nnonpos = run(n, H)
            print(f"{n:<3d} {mp.nstr(H, 4):<6s} {npairs:<4d} {npts:<6d} {mp.nstr(wcoef, 3):<9s} {mp.nstr(wres, 3):<9s} {mp.nstr(minbr, 5):<12s} "
                  f"{mp.nstr(minV0, 6):<11s}{str(argV0):<24s} {mp.nstr(minVH, 6):<11s}{str(argVH):<24s} {nbelow} {nnonpos}")
            sys.stdout.flush()

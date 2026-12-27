"""R09-topneg-falsify, part 4: sign of the determinant of the intrinsic
derivative of the section sigma_{H,rho} at regular n-gons, -1 <= H < 0, n <= 7.

usage: python3 R09-topneg-falsify_4_det.py [part]     part = chart | formula | all

"chart" (NUMERICAL, 70 digits, independent of the library): near the class of
  a labelled regular n-gon x* use the affine chart u in C^(n-1) of CP^(n-1),
  x(u) = rho (1,u)/sqrt(1+|u|^2).  There x_1 > 0, so that (E_1,...,E_m)(x(u))
  are the components of the section in the trivialisation of O(k) given by
  x_1^k/|x_1|^k.  E_k is computed from its DEFINITION (Fourier coefficients of
  sum_j (H+|z-x_j|^2)^(n-1), by a DFT that is exact for trigonometric
  polynomials of degree <= n-1).  Real Jacobian by central differences with
  step 10^-20, bases (Re u_1, Im u_1, Re u_2, ...) and (Re E_1, Im E_1, ...).
"formula" (NUMERICAL, 70 digits): the block formula.  By the proof of Lemma
  lem:nondeg, in the coordinates xihat (complex linear in the tangent vector)
     dE_k = n R^k (a_k xihat_{n-k} + b_k conj xihat_k),
     a_k = k G_k + tau G_k',  b_k = tau G_k',   tau = R^2 = rho^2/n.
  The real determinant of (z,w) -> (a w + b conj z, a' z + b' conj w) is
  (a a' - b b')^2 and that of z -> a z + b conj z is a^2 - b^2.  Hence
     sign det = sign( a_{n/2}^2 - b_{n/2}^2 )  for n even,  + for n odd,
  as long as no factor vanishes, and a_k > b_k >= 0 for H >= -1.
  The script compares the absolute value of the determinant as well.
Controls: H < -1, n even, where the sign must be -1 for some norms.
"""
import itertools
import math
import sys
import time

import mpmath as mp

mp.mp.dps = 70
t00 = time.time()


def E_def(x, H, n):
    """E_1..E_m from the definition (DFT)."""
    m = n - 1
    M = 2 * m + 1
    z = [mp.expjpi(mp.mpf(2 * q) / M) for q in range(M)]
    f = [mp.fsum((H + abs(zq - xj) ** 2) ** m for xj in x) for zq in z]
    return [(-1) ** k * mp.fsum(f[q] * z[(q * k) % M] for q in range(M)) / M for k in range(1, m + 1)]


def det_chart(xstar, H, n):
    """xstar with xstar[0] > 0.  Real (2m x 2m) Jacobian determinant in the
    affine chart, with rows divided by rho^k D^(m-k) (positive numbers)."""
    m = n - 1
    rho = mp.sqrt(mp.fsum(abs(v) ** 2 for v in xstar))
    u0 = [v / xstar[0] for v in xstar[1:]]
    D = abs(1 + H) + rho ** 2
    h = mp.mpf(10) ** -20

    def sec(u):
        nu = mp.sqrt(1 + mp.fsum(abs(v) ** 2 for v in u))
        x = [rho / nu] + [rho * v / nu for v in u]
        E = E_def(x, H, n)
        return [E[k - 1] / (rho ** k * D ** (m - k)) for k in range(1, m + 1)]

    J = mp.zeros(2 * m, 2 * m)
    for j in range(m):
        for c, d in enumerate((mp.mpc(1), mp.mpc(0, 1))):
            up = list(u0); up[j] = up[j] + h * d
            um = list(u0); um[j] = um[j] - h * d
            Fp = sec(up); Fm = sec(um)
            for k in range(m):
                g = (Fp[k] - Fm[k]) / (2 * h)
                J[2 * k, 2 * j + c] = mp.re(g)
                J[2 * k + 1, 2 * j + c] = mp.im(g)
    return mp.det(J), max(abs(v) for v in sec(u0))


def G_and_derivative(k, tau, h1, n):
    m = n - 1
    G = mp.mpf(0); Gp = mp.mpf(0)
    for l in range((m - k) // 2 + 1):
        e = m - 2 * l - k
        g = math.factorial(m) // (math.factorial(l) * math.factorial(l + k) * math.factorial(e))
        G += g * tau ** l * (h1 + tau) ** e
        if l:
            Gp += g * l * tau ** (l - 1) * (h1 + tau) ** e
        if e:
            Gp += g * e * tau ** l * (h1 + tau) ** (e - 1)
    return G, Gp


def det_formula(rho, H, n):
    """determinant of the same matrix.  Tangent vectors: xdot_j = x*_j xi_j;
    chart: xdot modulo C x*, du_j = u_j (xi_j - xi_0) (j=1..m).  The complex
    linear map (xihat_1,...,xihat_m) -> du has |det_C|^2 = |det (u_j (w^{jl}-1))|^2."""
    m = n - 1
    tau = rho ** 2 / n
    R = mp.sqrt(tau)
    h1 = 1 + H
    D = abs(1 + H) + rho ** 2
    a = {}; b = {}
    for k in range(1, m + 1):
        G, Gp = G_and_derivative(k, tau, h1, n)
        a[k] = k * G + tau * Gp
        b[k] = tau * Gp
    val = mp.mpf(1)
    for k in range(1, m + 1):
        kk = n - k
        if k < kk:
            val *= (a[k] * a[kk] - b[k] * b[kk]) ** 2
        elif k == kk:
            val *= a[k] ** 2 - b[k] ** 2
        val *= (n * R ** k / (rho ** k * D ** (m - k))) ** 2
    C = mp.matrix(m, m)
    for j in range(1, m + 1):
        for l in range(1, m + 1):
            C[j - 1, l - 1] = mp.expjpi(mp.mpf(2 * j * l) / n) - 1     # |u_j| = 1
    return val / abs(mp.det(C)) ** 2, a, b


part = sys.argv[1] if len(sys.argv) > 1 else "all"
HS = ["-1", "-0.999999", "-0.999", "-0.99", "-0.9", "-0.7", "-0.5", "-0.3", "-0.1"]
RHOS = ["0.0001", "0.01", "0.1", "0.5", "1", "R1", "3", "10", "1000"]      # R1: |x*_j| = 1

if part in ("chart", "all"):
    print("(a) NUMERICAL, 70 digits: real Jacobian determinant of the section in an affine chart of CP^(n-1),")
    print("    E_k from the definition; %d values of H in [-1,0), %d norms, labelled n-gons as stated" % (len(HS), len(RHOS)))
    for n in range(3, 8):
        t0 = time.time()
        cnt = pos = 0
        worst = mp.mpf(0); wzero = mp.mpf(0); mindet = mp.inf
        perms = [list(p) for p in itertools.permutations(range(1, n))]
        # all labellings for n = 3, 4; for n >= 5 the first, the last and a middle one at each (H,rho)
        for ih, Hs in enumerate(HS):
            for ir, rs in enumerate(RHOS):
                H = mp.mpf(Hs)
                rho = mp.sqrt(n) if rs == "R1" else mp.mpf(rs)
                if n <= 4:
                    labs = perms
                else:
                    labs = [perms[(7 * ih + 11 * ir) % len(perms)]]
                for p in labs:
                    x = [rho / mp.sqrt(n) * mp.expjpi(mp.mpf(2 * q) / n) for q in [0] + p]
                    d, zero = det_chart(x, H, n)
                    f, a, b = det_formula(rho, H, n)
                    cnt += 1
                    pos += int(d > 0)
                    worst = max(worst, abs(abs(d) / abs(f) - 1))
                    wzero = max(wzero, zero)
                    mindet = min(mindet, d)
                    if not d > 0:
                        print("   !! n=%d H=%s rho=%s perm=%s: det = %s" % (n, Hs, rs, p, mp.nstr(d, 10)))
        print("  n=%d: %d determinants, positive: %d; smallest %s; max |E| at the n-gons %s; max rel. deviation of |det| from the block formula %s  (%.1f s)"
              % (n, cnt, pos, mp.nstr(mindet, 4), mp.nstr(wzero, 3), mp.nstr(worst, 3), time.time() - t0))

if part in ("formula", "all"):
    print("(b) block formula on a grid (1+H = 0 and 51 values 10^-12..1.7, 101 norms 10^-6..10^6), 70 digits:")
    for n in range(3, 8):
        t0 = time.time()
        bad = 0; cnt = 0
        minrel = mp.inf
        hs = [mp.mpf(0)] + [mp.mpf(10) ** (-mp.mpf(12) * (1 - mp.mpf(i) / 50)) for i in range(51)]
        for h1 in hs:
            for j in range(0, 101):
                rho = mp.mpf(10) ** (-6 + mp.mpf(12) * j / 100)
                tau = rho ** 2 / n
                ab = {}
                for k in range(1, n):
                    G, Gp = G_and_derivative(k, tau, h1, n)
                    ab[k] = (k * G + tau * Gp, tau * Gp)
                for k in range(1, n):
                    ak, bk = ab[k]
                    al, bl = ab[n - k]
                    q = 1 - (bk / ak) * (bl / al)
                    cnt += 1
                    minrel = min(minrel, q)
                    if not (ak > bk >= 0 and q > 0):
                        bad += 1
        print("  n=%d: %d factors, not positive: %d; min of 1 - b_k b_(n-k)/(a_k a_(n-k)) = %s  (%.1f s)"
              % (n, cnt, bad, mp.nstr(minrel, 6), time.time() - t0))

if part in ("control", "all"):
    print("(c) controls with H = -2: sign of the determinant (chart / block formula) at |x_j|^2 = tau")
    for n in (3, 4, 5, 6):
        line = "  n=%d: " % n
        for ts in ("0.3", "0.6", "0.8", "0.95", "1.2", "3"):
            tau = mp.mpf(ts)
            rho = mp.sqrt(n * tau)
            x = [mp.sqrt(tau) * mp.expjpi(mp.mpf(2 * q) / n) for q in range(n)]
            d, zero = det_chart(x, mp.mpf(-2), n)
            f, a, b = det_formula(rho, mp.mpf(-2), n)
            line += "tau=%s: %+d/%+d  " % (ts, int(mp.sign(d)), int(mp.sign(f)))
        print(line)
print("time %.1f s" % (time.time() - t00))

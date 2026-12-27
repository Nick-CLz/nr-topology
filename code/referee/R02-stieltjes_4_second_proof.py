"""R02-stieltjes, script 4: Remark rem:second (second proof of Theorem thm:kernel).  NUMERICAL.

 A. (mpmath, 30 digits) the numbers 1/(s+k^2) are the Fourier coefficients
        (1/2pi) int_0^{2pi} K_s(theta) e^{-ik theta} dtheta,   K_s = pi cosh(sqrt(s)(pi-theta)) / (sqrt(s) sinh(pi sqrt(s))).
 B. (mpmath, 25 digits) L(nu) = (p^2-nu) G(nu), G(nu) = int_0^infty rho(s)/(s+nu) ds,
        rho(s) = int_{y2}^{y1} rho_y(s) dy, for a NON-integer p (Gauss-Legendre in y, DE rule in sqrt(s)).
 C. (numpy, double precision, integer p = 3, where psi(y; i t) is a finite sum)
    the function g(theta) = int rho(s) K_s(theta) ds is computed on a grid; its Fourier coefficients are
    compared with G(k^2) = L_k/(p^2-k^2) (L_k from the explicit h_k), and the first term of the
    convolution formula, (S_2 * g * g)(theta) with NORMALIZED convolutions, is compared with
    sum_k c_k (p^2-k^2)^2 G(k^2)^2 e^{ik theta}.
 D. (numpy) S_{2i}(theta) >= 0 on a grid for several n, real p >= n-1, i = 1..6, and the full identity
        sum_k c_k (cosh L_k - 1) e^{ik theta} = sum_i (1/(2i)!) sum_k c_k (p^2-k^2)^{2i} G(k^2)^{2i} e^{ik theta} >= 0.
"""
import os, sys, importlib.util, time, math
for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "VECLIB_MAXIMUM_THREADS"):
    os.environ.setdefault(_v, "1")
import numpy as np
from mpmath import mp, mpf, mpc, exp, sinh, cosh, sqrt, pi, quad, cos, log

here = os.path.dirname(os.path.abspath(__file__))
spec = importlib.util.spec_from_file_location("r02lib", os.path.join(here, "R02-stieltjes_lib.py"))
L = importlib.util.module_from_spec(spec); spec.loader.exec_module(L)
t0 = time.time()

# ------------------------------------------------------------------ A
mp.dps = 30
worst = 0
for s in [mpf('1e-6'), mpf('0.03'), mpf(1), mpf('7.5'), mpf(400)]:
    a = sqrt(s)
    for k in [0, 1, 2, 5, 17]:
        # stable form of the kernel: pi (e^{-a theta} + e^{-a(2pi-theta)}) / (a (1 - e^{-2 pi a}))
        K = lambda th: pi * (exp(-a * th) + exp(-a * (2 * pi - th))) / (a * (1 - exp(-2 * pi * a)))
        val = quad(lambda th: K(th) * cos(k * th), [0, pi / 2, pi, 3 * pi / 2, 2 * pi]) / (2 * pi)
        worst = max(worst, abs(val * (s + k * k) - 1))
print("A. Fourier coefficients of K_s equal 1/(s+k^2): max rel. error %s (25 cases)" % mp.nstr(worst, 3))

# ------------------------------------------------------------------ B
mp.dps = 25
p = mpf('2.7'); y1 = mpf('1.3'); y2 = mpf('0.4')

# Gauss-Legendre nodes from numpy, refined in mpmath by Newton on the Legendre polynomial
def gauss_legendre(n):
    xs0, _ = np.polynomial.legendre.leggauss(n)
    xs = []; ws = []
    for x0 in xs0:
        x = mpf(float(x0))
        for _ in range(6):
            P0, P1 = mpf(1), x
            for j in range(2, n + 1):
                P0, P1 = P1, ((2 * j - 1) * x * P1 - (j - 1) * P0) / j
            dP = n * (x * P1 - P0) / (x * x - 1)
            x = x - P1 / dP
        P0, P1 = mpf(1), x
        for j in range(2, n + 1):
            P0, P1 = P1, ((2 * j - 1) * x * P1 - (j - 1) * P0) / j
        dP = n * (x * P1 - P0) / (x * x - 1)
        xs.append(x); ws.append(2 / ((1 - x * x) * dP * dP))
    return xs, ws

def rho_bar_table(p, y1, y2, ny, h):
    xs, ws = gauss_legendre(ny)
    nodes = L.de_nodes(h)
    Dbar = [mpf(0)] * len(nodes)
    for x, wq in zip(xs, ws):
        y = (y1 + y2) / 2 + (y1 - y2) / 2 * x
        wy = (y1 - y2) / 2 * wq
        for i, (t, wt) in enumerate(nodes):
            Dbar[i] += wy * mpf(4) ** p / L.psi_abs2(p, y, t)
    return [(t, wt, Dbar[i]) for i, (t, wt) in enumerate(nodes)]

def Lnu(p, y1, y2, nu):
    # log u(y1)/u(y2) from the series
    kap = sqrt(mpf(nu))
    def logu(y):
        F = L.series_F(p, kap, exp(-2 * y), nder=0)[0]
        return (p - kap) * y + log(F)
    return logu(y1) - logu(y2)

res = {}
for ny in (14, 20):
    tab = rho_bar_table(p, y1, y2, ny, mpf(1) / 32)
    res[ny] = tab
worst = 0; worst_ny = 0
for nu in [mpf(0), mpf('1e-6'), mpf('0.3'), mpf(1), mpf(4), mpf('7.2'), p * p + 3]:
    lhs = Lnu(p, y1, y2, nu)
    rhs = L.stieltjes_rhs(p, res[20], nu)
    rhs14 = L.stieltjes_rhs(p, res[14], nu)
    worst = max(worst, abs(lhs - rhs) / abs(lhs)); worst_ny = max(worst_ny, abs(rhs - rhs14) / abs(lhs))
print("B. L(nu) = (p^2-nu) G(nu) for p = 2.7, y1 = 1.3, y2 = 0.4, nu in {0, 1e-6, 0.3, 1, 4, 7.2, p^2+3}: max rel. error %s (GL 14 vs 20 nodes in y: %s)"
      % (mp.nstr(worst, 3), mp.nstr(worst_ny, 3)))

# ------------------------------------------------------------------ C (double precision)
def D_int(p, y, t):
    """4^p/|psi(y; i t)|^2 for integer p (finite sum), numpy arrays t."""
    w = math.exp(-2 * y)
    kap = 1j * t
    F = np.ones_like(kap); term = np.ones_like(kap)
    for l in range(p):
        term = term * ((l - p) * w / (l + 1)) * ((kap - p + l) / (kap + 1 + l))
        F = F + term
    return (1 - w) ** (2 * p) / np.abs(F) ** 2

def h_int(m, k, y):
    return sum(math.comb(m, l) * math.comb(m, l + k) * math.exp((m - k - 2 * l) * y) for l in range(0, m - k + 1))

p = 3; y1 = 1.3; y2 = 0.4
gx, gw = np.polynomial.legendre.leggauss(40)
ynodes = (y1 + y2) / 2 + (y1 - y2) / 2 * gx; yw = (y1 - y2) / 2 * gw
# t-grid: [0,1] and decades up to 1e22, 30 GL nodes each
tx, tw = np.polynomial.legendre.leggauss(30)
panels = [(0.0, 1.0)] + [(10.0 ** j, 10.0 ** (j + 1)) for j in range(0, 22)]
tt = np.concatenate([(a + b) / 2 + (b - a) / 2 * tx for a, b in panels])
twt = np.concatenate([(b - a) / 2 * tw for a, b in panels])
Dbar = sum(wy * D_int(p, y, tt) for y, wy in zip(ynodes, yw))
# G(nu) directly:  G = int rho(s)/(s+nu) ds = (2/pi) int t^2 Dbar/((t^2+p^2)(t^2+nu)) dt  (tail beyond 1e22 negligible)
def G_direct(nu):
    return float(np.sum(twt * 2 / np.pi * tt ** 2 * Dbar / ((tt ** 2 + p * p) * (tt ** 2 + nu))))
# theta-grid on (0, pi]: theta = pi u^4
ux, uw = np.polynomial.legendre.leggauss(300)
u = (ux + 1) / 2; uwt = uw / 2
th = np.pi * u ** 4; thw = uwt * 4 * np.pi * u ** 3
# g(theta) = int_0^infty 2 t Dbar/(t^2+p^2) * (e^{-t th} + e^{-t(2pi-th)})/(1-e^{-2 pi t}) dt
base = twt * 2 * tt * Dbar / (tt ** 2 + p * p) / (-np.expm1(-2 * np.pi * tt))
g = np.array([np.sum(base * (np.exp(-tt * a) + np.exp(-tt * (2 * np.pi - a)))) for a in th])
assert g.min() > 0
print("C. p = 3, y1 = 1.3, y2 = 0.4 (double precision); g > 0 on the grid, min g = %.6f, g(pi) = %.6f" % (g.min(), g[-1]))
gfun = lambda a: float(np.sum(base * (np.exp(-tt * a) + np.exp(-tt * (2 * np.pi - a)))))
print("   g is unbounded at theta = 0 (logarithmic singularity, still integrable): g(theta) - 2 (y1-y2) log(1/theta) = %.6f, %.6f, %.6f at theta = 1e-4, 1e-8, 1e-12"
      % tuple(gfun(a) - 2 * (y1 - y2) * math.log(1 / a) for a in (1e-4, 1e-8, 1e-12)))
ghat = lambda k: float(np.sum(thw * g * np.cos(k * th)) / np.pi)
for k in range(0, 6):
    Gk = G_direct(k * k)
    if k < p:
        Lk = math.log(h_int(p, k, y1) / h_int(p, k, y2))
        print("   k=%d: ghat(k) = %.12f   G(k^2) from rho = %.12f   L_k/(p^2-k^2) from explicit h_k = %.12f" % (k, ghat(k), Gk, Lk / (p * p - k * k)))
    else:
        print("   k=%d: ghat(k) = %.12f   G(k^2) from rho = %.12f" % (k, ghat(k), Gk))
# normalized convolution check for n = 4 (m = 3 = p) and n = 3 (m = 2 < p)
aa = np.concatenate([th, 2 * np.pi - th]); ww = np.concatenate([thw, thw]); gg = np.concatenate([g, g])
for n in (4, 3):
    m = n - 1
    c = lambda k: 1 - abs(k) / n
    S2 = lambda x: sum(c(k) * (p * p - k * k) ** 2 * np.cos(k * x) for k in range(-m, m + 1))
    worst = 0
    for theta0 in (0.0, 0.7, 2.0, np.pi):
        conv = np.sum(ww[:, None] * ww[None, :] * gg[:, None] * gg[None, :] * S2(theta0 - aa[:, None] - aa[None, :])) / (2 * np.pi) ** 2
        direct = sum(c(k) * (p * p - k * k) ** 2 * G_direct(k * k) ** 2 * math.cos(k * theta0) for k in range(-m, m + 1))
        worst = max(worst, abs(conv - direct) / abs(direct))
    print("   n=%d: (S_2*g*g)(theta) with normalized convolutions vs sum_k c_k (p^2-k^2)^2 G(k^2)^2 e^{ik theta}: max rel. diff %.2e" % (n, worst))

# ------------------------------------------------------------------ D
mp.dps = 30
thetas = np.linspace(0, np.pi, 2001)
minS = 1e300
for n in (2, 3, 4, 6, 9, 13):
    m = n - 1
    for pp in (m, m + 0.3, m + 2.5, 3 * m + 1):
        for i in range(1, 7):
            S = sum((1 - abs(k) / n) * (pp * pp - k * k) ** (2 * i) * np.cos(k * thetas) for k in range(-m, m + 1))
            minS = min(minS, S.min() / (pp * pp) ** (2 * i))
print("D. min over theta-grid, n in {2,3,4,6,9,13}, p in {m, m+0.3, m+2.5, 3m+1}, i<=6 of S_{2i}(theta)/p^{4i}: %.3e (>= 0 up to rounding)" % minS)
worst_id = 0; minval = None
for (n, pp, ya, yb) in [(3, mpf('2.7'), mpf('1.3'), mpf('0.4')), (4, mpf(3), mpf(2), mpf('0.1')), (5, mpf('4.01'), mpf('0.9'), mpf('0.2')), (6, mpf('7.5'), mpf('3'), mpf('0.05'))]:
    m = n - 1
    Lk = [Lnu(pp, ya, yb, k * k) for k in range(0, m + 1)]
    Gk = [Lk[k] / (pp * pp - k * k) if pp * pp != k * k else mpf(0) for k in range(0, m + 1)]
    for th0 in [mpf(j) * pi / 24 for j in range(0, 25)]:
        lhs = sum((1 - mpf(abs(k)) / n) * (cosh(Lk[abs(k)]) - 1) * cos(k * th0) for k in range(-m, m + 1))
        rhs = mpf(0)
        for i in range(1, 60):
            rhs += sum((1 - mpf(abs(k)) / n) * (pp * pp - k * k) ** (2 * i) * Gk[abs(k)] ** (2 * i) * cos(k * th0) for k in range(-m, m + 1)) / mp.factorial(2 * i)
        worst_id = max(worst_id, abs(lhs - rhs) / (abs(lhs) + mpf('1e-30')))
        minval = lhs if minval is None else min(minval, lhs)
print("   expansion identity (4 cases, 25 angles): max rel. diff %s;  min of sum_k c_k (cosh L_k - 1) e^{ik theta}: %s (>= 0)" % (mp.nstr(worst_id, 3), mp.nstr(minval, 6)))
print("time %.1f s" % (time.time() - t0))

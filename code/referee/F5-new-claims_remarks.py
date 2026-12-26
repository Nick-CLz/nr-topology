#!/usr/bin/env python3
"""
F5-new-claims_remarks.py  --  referee F5-new-claims

Checks of the remarks and of the statements for real exponents.

 (1) NUMERICAL  the identity in the remark on the constants C_n, eta_n:
         (n-|J|) sum_{i in J} r_i^(2m) + sum_{pairs in J} 2 r_i^m r_j^m V(r_i,r_j,theta_i-theta_j)
             = 2 Re sum_k c_k E_k(x;H) sum_{i in J} r_i^(2m) e^{-ik theta_i} / f_k(r_i)
     for random x (some x_j = 0), H in {-1,-0.3,0,0.5,4}, n <= 9; and that the left side is > 0 for non-regular x.
 (2) EXACT      j!^2 Q_j(theta) = (d/dz1 d/dz2)^j u^2 at z1 = e^{i theta/2}, z2 = e^{-i theta/2},
                u = sum_a z1^a z2^(m-a)   (remark after the elementary proof), coefficientwise, m <= 12.
 (3) NUMERICAL  the inequality of the kernel theorem for REAL p >= n-1 (mpmath, 30 digits):
                min_theta sum_{|k|<=m} c_k (cosh L_k - 1) e^{ik theta} >= 0, L_k = log(h_k(y1)/h_k(y2)),
                h_k by quadrature of the defining integral; also y2 = 0.
 (4) NUMERICAL  Lemma on f_0 for negative shifts: f_0 increasing on the admissible set (two intervals),
                r^(-2p) f_0 decreasing, |L_0| < p |log(r/s)|; real p.
 (5) NUMERICAL  p > n-1: the Fourier coefficient of order n of a regular n-gon,
                n r^p h_n(Y(r)), is different from zero (it is positive), h_n(0) formula.
 (6) NUMERICAL  the representation used in the remark on the second proof (and for the Toeplitz matrices, C >= 2):
                b(y;nu) = (p^2-nu) * int_0^infty rho_y(s)/(s+nu) ds,
                rho_y(s) = 4^p sqrt(s) / (pi (s+p^2) |psi(y; i sqrt s)|^2);
                and 1/(s+k^2) = Fourier coefficients of pi cosh(sqrt(s)(pi-theta))/(sqrt(s) sinh(pi sqrt s)).
 (7) NUMERICAL  last sentence of the remark on Hartman: chi(y;nu) ~ p sqrt(kappa0^2 + sinh(y)^-2) for large p.
 (8) NUMERICAL  (40 digits) the divided differences in nu of b(y;nu) = d/dy log u(y; sqrt nu) of orders 1..6
                have the signs (-1)^j for real p (this is what the kernel theorem for real p rests on).

Runs in about half a minute.
"""
import os
import sys
from fractions import Fraction
from math import comb, factorial

for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS", "MKL_NUM_THREADS"):
    os.environ.setdefault(_v, "1")
import numpy as np
import mpmath as mp


# ------------------------------------------------------------------ (1)
def fk_int(m, H, r, K):
    f = [factorial(i) for i in range(m + 1)]
    out = np.zeros(K + 1)
    for k in range(0, K + 1):
        out[k] = sum(f[m] // (f[l] * f[l + k] * f[m - 2 * l - k]) * r ** (2 * l + k) * (H + 1 + r * r) ** (m - 2 * l - k)
                     for l in range((m - k) // 2 + 1))
    return out


def check_identity(rng):
    worst = 0.0
    minlhs = np.inf
    for trial in range(400):
        n = int(rng.integers(2, 10))
        m = n - 1
        H = float(rng.choice([-1.0, -0.3, 0.0, 0.5, 4.0]))
        r = np.exp(rng.normal(0, 0.7, n))
        th = rng.uniform(0, 2 * np.pi, n)
        nz = int(rng.integers(0, max(1, n - 1)))          # number of points at the origin
        if trial % 3 == 0 and nz > 0:
            r[:nz] = 0.0
        J = [j for j in range(n) if r[j] > 0]
        F = np.array([fk_int(m, H, r[j], m) if r[j] > 0 else np.zeros(m + 1) for j in range(n)])   # F[j,k]
        ks = np.arange(1, m + 1)
        c = 1 - ks / n
        E = np.array([(F[:, k] * np.exp(1j * k * th)).sum() for k in ks])
        w = r ** m
        lhs = (n - len(J)) * sum(w[i] ** 2 for i in J)
        for a in range(len(J)):
            for b in range(a + 1, len(J)):
                i, j = J[a], J[b]
                L = np.log((F[i, 1:] / w[i]) / (F[j, 1:] / w[j]))
                V = 0.5 * (w[i] / w[j] + w[j] / w[i]) + 2 * (c * np.cosh(L) * np.cos(ks * (th[i] - th[j]))).sum()
                lhs += 2 * w[i] * w[j] * V
        rhs = 2 * np.real(sum(c[k - 1] * E[k - 1] * sum(w[i] ** 2 * np.exp(-1j * k * th[i]) / F[i, k] for i in J) for k in ks))
        scale = sum(w[i] ** 2 for i in J) * n * n
        worst = max(worst, abs(lhs - rhs) / scale)
        minlhs = min(minlhs, lhs / scale)
    print("(1) identity of the remark on constants: largest |LHS-RHS|/scale = %.2e over 400 random x "
          "(with points at 0, H in {-1,-0.3,0,0.5,4}); smallest LHS/scale = %.3e (>0)" % (worst, minlhs))
    return worst < 1e-10 and minlhs > 0


# ------------------------------------------------------------------ (2)
def check_laplacian():
    ok = True
    for m in range(1, 13):
        n = m + 1
        # u^2 = sum_s N(s) z1^s z2^(2m-s), N(s) = number of (a,b) with a+b=s
        N = [0] * (2 * m + 1)
        for a in range(m + 1):
            for b in range(m + 1):
                N[a + b] += 1
        for j in range(0, m + 1):
            # (d1 d2)^j z1^s z2^(2m-s) = s!/(s-j)! * (2m-s)!/(2m-s-j)! z1^(s-j) z2^(2m-s-j); at the point: e^{i(s-m) theta}
            coef = {}
            for s in range(j, 2 * m - j + 1):
                coef[s - m] = N[s] * (factorial(s) // factorial(s - j)) * (factorial(2 * m - s) // factorial(2 * m - s - j))
            for k in range(-m, m + 1):
                q = (n - abs(k)) * comb(m - abs(k), j) * comb(m + abs(k), j) if abs(k) <= m - j else 0
                if coef.get(k, 0) != factorial(j) ** 2 * q:
                    ok = False
    print("(2) EXACT  j!^2 Q_j = (d_z1 d_z2)^j u^2 on |z1|=1, z2 = conj(z1), coefficientwise for m <= 12:", ok)
    return ok


# ------------------------------------------------------------------ (3),(4),(5)
def h_quad(p, k, y):
    f = lambda psi: (2 * mp.cosh(y) - 2 * mp.cos(psi)) ** p * mp.cos(k * psi)
    return (-1) ** k * mp.quad(f, mp.linspace(0, mp.pi, 9)) / mp.pi


def h_series(p, k, y):
    return mp.binomial(p, k) * mp.exp((p - k) * y) * mp.hyp2f1(-p, k - p, k + 1, mp.exp(-2 * y))


def check_kernel_real_p():
    mp.mp.dps = 30
    worst = mp.inf
    cmp_worst = 0
    cases = []
    for n in (2, 3, 4, 5, 7):
        m = n - 1
        for p in (mp.mpf(m), m + mp.mpf(3) / 10, m + mp.mpf(5) / 2, 3 * m + mp.mpf(1) / 7):
            for (y1, y2) in ((mp.mpf("0.9"), mp.mpf(0)), (mp.mpf("0.35"), mp.mpf("0.05")), (mp.mpf("2.5"), mp.mpf("0.6"))):
                cases.append((n, p, y1, y2))
    for (n, p, y1, y2) in cases:
        m = n - 1
        h1 = [h_quad(p, k, y1) for k in range(n)]
        h2 = [h_quad(p, k, y2) for k in range(n)]
        # series formula of the first lemma against the integral (y > 0)
        for k in range(n):
            cmp_worst = max(cmp_worst, abs(h_series(p, k, y1) / h1[k] - 1))
        if y2 == 0:
            for k in range(n):
                cmp_worst = max(cmp_worst, abs(mp.gamma(2 * p + 1) / (mp.gamma(p + k + 1) * mp.gamma(p - k + 1)) / h2[k] - 1))
        L = [mp.log(h1[k] / h2[k]) for k in range(n)]
        w = [mp.cosh(L[0]) - 1] + [2 * (1 - mp.mpf(k) / n) * (mp.cosh(L[k]) - 1) for k in range(1, n)]
        N = 64 * n
        vmin = min(mp.fsum(w[k] * mp.cos(k * mp.pi * i / N) for k in range(n)) for i in range(N + 1))
        worst = min(worst, vmin / w[0])
    print("(3) kernel theorem for real p >= n-1 (n in {2,3,4,5,7}, p in {m, m+0.3, m+2.5, 3m+1/7}, 3 pairs (y1,y2) incl. y2=0):")
    print("    min_theta sum c_k (cosh L_k - 1) e^{ik theta} / (cosh L_0 - 1) = %s (>= 0);  series/Gamma formulas vs integral: rel. err %s"
          % (mp.nstr(worst, 6), mp.nstr(cmp_worst, 3)))
    return worst > -mp.mpf(10) ** -20 and cmp_worst < mp.mpf(10) ** -15


def check_f0():
    mp.mp.dps = 20
    ok = True
    worst = mp.inf
    for H in (mp.mpf("-0.3"), mp.mpf("-0.9")):
        h = mp.sqrt(-H)
        for p in (mp.mpf(1), mp.mpf("2.5"), mp.mpf(4)):
            f0 = lambda r: mp.quad(lambda psi: (max(H + 1 + r * r - 2 * r * mp.cos(psi), 0)) ** p, mp.linspace(0, mp.pi, 9)) / mp.pi
            rs = [(1 - h) * mp.mpf(j) / 6 for j in range(1, 7)] + [(1 + h) * (1 + mp.mpf(j) / 4) for j in range(0, 6)]
            vals = [f0(r) for r in rs]
            for a in range(len(rs)):
                for b in range(a + 1, len(rs)):
                    s, r = rs[a], rs[b]
                    inc = vals[b] > vals[a]
                    dec = vals[b] / r ** (2 * p) < vals[a] / s ** (2 * p)
                    L0 = mp.log((vals[b] / r ** p) / (vals[a] / s ** p))
                    gap = p * mp.log(r / s) - abs(L0)
                    worst = min(worst, gap / (p * mp.log(r / s)))
                    ok &= bool(inc and dec and gap > 0)
    print("(4) lemma on f_0 for H in {-0.3,-0.9}, p in {1,2.5,4}, 12 admissible radii incl. 1-h and 1+h: all pairs OK: %s;"
          " min of (p log(r/s) - |L_0|)/(p log(r/s)) = %s" % (ok, mp.nstr(worst, 5)))
    return ok


def check_order_n():
    mp.mp.dps = 25
    ok = True
    smallest = mp.inf
    for n in (2, 3, 4, 6):
        for p in (n - 1 + mp.mpf(1) / 100, n - mp.mpf(1) / 2, mp.mpf(n), n + mp.mpf(7) / 3):
            for H in (mp.mpf(0), mp.mpf(1) / 2, mp.mpf(4)):
                for r in (mp.mpf("0.3"), mp.mpf(1), mp.mpf("2.2")):
                    Y = mp.acosh((H + 1 + r * r) / (2 * r))
                    hn = h_quad(p, n, Y)
                    if Y > 0:
                        ref = mp.binomial(p, n) * mp.exp((p - n) * Y) * mp.hyp2f1(-p, n - p, n + 1, mp.exp(-2 * Y))
                    else:
                        ref = mp.gamma(2 * p + 1) / (mp.gamma(p + n + 1) * mp.gamma(p - n + 1))
                    ok &= bool(hn > 0 and abs(hn / ref - 1) < mp.mpf(10) ** -12)
                    smallest = min(smallest, hn / h_quad(p, 0, Y))
    print("(5) p > n-1: h_n(Y(r)) > 0 and equal to the closed forms in all 144 cases: %s; smallest h_n/h_0 = %s"
          % (ok, mp.nstr(smallest, 4)))
    return ok


# ------------------------------------------------------------------ (6),(7)
def u_fun(p, kappa, y):
    return mp.exp((p - kappa) * y) * mp.hyp2f1(-p, kappa - p, kappa + 1, mp.exp(-2 * y))


def psi_fun(p, kappa, y):
    return u_fun(p, kappa, y) / mp.sinh(y) ** p


def b_fun(p, nu, y):
    kappa = mp.sqrt(nu)
    return mp.diff(lambda t: mp.log(u_fun(p, kappa, t)), y)


def check_herglotz():
    mp.mp.dps = 25
    worst = 0
    for (p, y, nu) in ((mp.mpf(3), mp.mpf("0.8"), mp.mpf(1)), (mp.mpf(3), mp.mpf("0.8"), mp.mpf(4)),
                       (mp.mpf("2.5"), mp.mpf("0.5"), mp.mpf("0.3")), (mp.mpf(5), mp.mpf("1.3"), mp.mpf(0))):
        def rho(s):
            sq = mp.sqrt(s)
            return 4 ** p * sq / (mp.pi * (s + p * p) * abs(psi_fun(p, 1j * sq, y)) ** 2)
        integral = mp.quad(lambda s: rho(s) / (s + nu), [0, 1, 10, 100, 1000, mp.inf])
        lhs = b_fun(p, nu, y)
        rhs = (p * p - nu) * integral
        worst = max(worst, abs(lhs / rhs - 1))
    # Fourier coefficients of the positive kernel
    w2 = 0
    for s in (mp.mpf("0.37"), mp.mpf(5)):
        a = mp.sqrt(s)
        for k in (0, 1, 4):
            val = mp.quad(lambda t: mp.pi * mp.cosh(a * (mp.pi - t)) / (a * mp.sinh(mp.pi * a)) * mp.cos(k * t),
                          mp.linspace(0, 2 * mp.pi, 9)) / (2 * mp.pi)
            w2 = max(w2, abs(val * (s + k * k) - 1))
    print("(6) b(y;nu) = (p^2-nu) int rho_y(s)/(s+nu) ds: largest relative discrepancy %s (4 cases, incl. p=2.5 and nu=0);"
          " Fourier coefficients 1/(s+k^2): %s" % (mp.nstr(worst, 3), mp.nstr(w2, 3)))
    return worst < mp.mpf(10) ** -8 and w2 < mp.mpf(10) ** -15


def check_wkb():
    mp.mp.dps = 30
    out = []
    for p in (20, 80, 320):
        p = mp.mpf(p)
        y = mp.mpf("0.7")
        k0 = mp.mpf("0.5")
        nu = (k0 * p) ** 2
        chi = p * mp.coth(y) - b_fun(p, nu, y)
        approx = p * mp.sqrt(k0 ** 2 + 1 / mp.sinh(y) ** 2)
        out.append(chi / approx - 1)
    print("(7) chi/(p sqrt(kappa0^2+sinh^-2 y)) - 1 at y=0.7, kappa0=0.5 for p = 20, 80, 320: %s  (tends to 0 like 1/p)"
          % ", ".join(mp.nstr(v, 3) for v in out))
    return abs(out[-1]) < abs(out[0]) and abs(out[-1]) < mp.mpf("0.01")


def check_cm_signs():
    """(8) divided differences of nu -> b(y;nu) of orders 1..6 have the signs (-1)^j (real p), and b(y;p^2) = 0."""
    mp.mp.dps = 40
    ok = True
    cnt = 0
    zero = 0

    def b_exact(p, nu, y):
        kap = mp.sqrt(nu)
        z = mp.exp(-2 * y)
        a, b, c = -p, kap - p, kap + 1
        Fz = mp.hyp2f1(a, b, c, z)
        dF = a * b / c * mp.hyp2f1(a + 1, b + 1, c + 1, z)
        return (p - kap) - 2 * z * dF / Fz

    for p in (mp.mpf(1), mp.mpf("2.5"), mp.mpf("6.3")):
        for y in (mp.mpf("0.2"), mp.mpf(1), mp.mpf(3)):
            zero = max(zero, abs(b_exact(p, p * p, y)))
            for (lo, hi) in ((mp.mpf("0.01"), mp.mpf("0.5")), (mp.mpf("0.3"), p * p), (p * p / 2, p * p + 7)):
                nodes = [lo + (hi - lo) * i / 12 for i in range(13)]
                col = [b_exact(p, v, y) for v in nodes]
                ok &= all(x > 0 for x, v in zip(col, nodes) if v < p * p - mp.mpf(10) ** -20)   # b > 0 below nu = p^2
                for j in range(1, 7):
                    col = [(col[i + 1] - col[i]) / (nodes[i + j] - nodes[i]) for i in range(len(col) - 1)]
                    ok &= all((-1) ** j * x > 0 for x in col)
                    cnt += len(col)
    print("(8) signs of the divided differences of b(y; .) of orders 1..6 are (-1)^j for p in {1, 2.5, 6.3} (%d differences): %s;"
          " |b(y;p^2)| <= %s" % (cnt, ok, mp.nstr(zero, 3)))
    return ok and zero < mp.mpf(10) ** -30


def main():
    rng = np.random.default_rng(11)
    ok = True
    ok &= check_identity(rng)
    ok &= check_laplacian()
    ok &= check_kernel_real_p()
    ok &= check_f0()
    ok &= check_order_n()
    ok &= check_herglotz()
    ok &= check_wkb()
    ok &= check_cm_signs()
    print("RESULT:", "all checks passed" if ok else "SOME CHECK FAILED")
    return 0 if ok else 1


if __name__ == "__main__":
    sys.exit(main())

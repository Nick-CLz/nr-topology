"""N4-assembly (c): beta_k(C) = coth(y) b(y;k^2) for C = 2 cosh y, the value at C = 2, and the positive function.

1. EXACT: h_k(y) = sum_l binom(m,l) binom(m,l+k) e^{(m-k-2l)y} equals g_k(2 cosh y) (identity of Laurent polynomials in e^y),
   and equals ((-1)^k (-m)_k / k!) u(y;k) (Lemma lem:hk, p = m), for m <= 12 (sympy) -- so h_k is a positive multiple of u(.;k).
2. EXACT: g_k(2) = binom(2m, m+k), beta_k(2) = (m^2-k^2)/(2m-1), m <= 60 (fractions).
3. 40 digits: beta_k(2 cosh y) = coth(y) b(y;k^2), all 0 <= k <= m, m in {2,3,7,29,30}, several y.
4. 30 digits: (1/2pi) int_0^{2pi} w_s(theta) e^{-ik theta} dtheta = 1/(s+k^2), w_s = pi cosh(sqrt s (pi-theta))/(sqrt s sinh(pi sqrt s)).
5. Consistency of the conclusion (independent of the integral formula): the numbers
       Khat(k) = coth(y) b(y;k^2)/(m^2-k^2)  (k != m),  Khat(m) = -coth(y) d_nu b(y;m^2),   all k >= 0,
   must form a positive definite sequence (Fourier coefficients of a positive function). The Toeplitz matrices
   [Khat(|i-j|)]_{i,j<N} for N = 3m are tested for positive definiteness (LDL pivots at 300+ digits, compared at two precisions), and the Fejer means
   sum_{|k|<N} (1-|k|/N) Khat(k) e^{ik theta} are tested for positivity on a grid.
   Negative control: the same test rejects the sequence beta_k(C)/(m^2-k^2) for C = 0.745, m = 29 (known failure, n = 30).
"""
import importlib
from fractions import Fraction
from math import comb, factorial
import mpmath as mp
import sympy as sp

L = importlib.import_module("N4-assembly_lib")


def part1():
    E = sp.symbols("E", positive=True)  # E = e^y
    ok = True
    for m in range(1, 13):
        C = E + 1 / E
        for k in range(0, m + 1):
            gk = sum(sp.Integer(L.gamma_kl(m, k, l)) * C ** (m - 2 * l - k) for l in range((m - k) // 2 + 1))
            hk = sum(sp.Integer(comb(m, l) * comb(m, l + k)) * E ** (m - k - 2 * l) for l in range(m - k + 1))
            if sp.expand(gk - hk) != 0:
                ok = False
                print("  MISMATCH g_k(2cosh y) vs h_k: m,k =", m, k)
            # Lemma lem:hk: h_k = ((-1)^k (-m)_k/k!) e^{(m-k)y} sum_l (-m)_l (k-m)_l/((k+1)_l l!) e^{-2ly}
            pref = sp.Integer((-1) ** k) * sp.rf(-m, k) / sp.factorial(k)
            ser = sum(sp.rf(-m, l) * sp.rf(k - m, l) / (sp.rf(k + 1, l) * sp.factorial(l)) * E ** (m - k - 2 * l) for l in range(m - k + 1))
            if sp.expand(pref * ser - hk) != 0 or not (pref > 0):
                ok = False
                print("  MISMATCH lem:hk: m,k =", m, k)
    print("1. h_k(y) = g_k(2 cosh y) = positive multiple of u(y;k), exact, 1 <= m <= 12, 0 <= k <= m:", "OK" if ok else "FAIL")
    return ok


def part2():
    ok = True
    for m in range(1, 61):
        for k in range(0, m + 1):
            g = L.gk(m, k, Fraction(2))
            if g != comb(2 * m, m + k):
                ok = False
            b = L.beta_k(m, k, Fraction(2))
            if b != Fraction(m * m - k * k, 2 * m - 1):
                ok = False
    print("2. g_k(2) = binom(2m,m+k), beta_k(2) = (m^2-k^2)/(2m-1), exact, m <= 60:", "OK" if ok else "FAIL")
    return ok


def part3():
    import math
    worst = mp.mpf(0)
    for m in [2, 3, 7, 29, 30]:
        for ys in ["0.001", "0.02", "0.3", "1", "2.5", "6"]:
            yf = float(ys)
            mp.mp.dps = 45 + int(m * math.log10(1.0 / (1.0 - math.exp(-2.0 * yf))) + m * 0.31 + 12)
            y = mp.mpf(ys)
            C = 2 * mp.cosh(y)
            for k in range(0, m + 1):
                lhs = L.beta_k(m, k, C)
                rhs = mp.coth(y) * L.b_y(m, k * k, y)
                d = abs(lhs - rhs) / max(abs(lhs), mp.mpf(10) ** -30)
                if k == m:
                    d = abs(lhs - rhs)
                worst = max(worst, d)
    print("3. beta_k(2 cosh y) = coth(y) b(y;k^2): max relative deviation", mp.nstr(worst, 3))
    return worst < mp.mpf(10) ** -35


def part4():
    mp.mp.dps = 40
    worst = mp.mpf(0)
    for s in ["0.001", "0.5", "7", "300"]:
        s = mp.mpf(s)
        q = mp.sqrt(s)
        for k in [0, 1, 2, 5, 29]:
            f = lambda th: mp.pi * mp.cosh(q * (mp.pi - th)) / (q * mp.sinh(mp.pi * q)) * mp.cos(k * th)
            pts = [mp.mpf(j) * mp.pi / max(k, 1) for j in range(0, 2 * max(k, 1) + 1)]
            val = mp.quad(f, pts) / (2 * mp.pi)
            worst = max(worst, abs(val - 1 / (s + k * k)) * (s + k * k))
    print("4. Fourier coefficients of w_s equal 1/(s+k^2): max relative deviation", mp.nstr(worst, 3))
    return worst < mp.mpf(10) ** -30


def khat_sequence(m, y, N):
    """Khat(k), 0 <= k < N, from the closed form of u (not from the integral)."""
    out = []
    cy = mp.coth(y)
    for k in range(N):
        if k != m:
            out.append(cy * L.b_y(m, k * k, y) / (m * m - k * k))
        else:
            # -d_nu b(y;nu) at nu = m^2, by a symmetric difference quotient of the analytic function nu -> b(y;nu)/(m^2-nu)
            h = mp.mpf(10) ** (-mp.mp.dps // 3)
            v1 = L.b_y(m, m * m + h, y) / (-h)
            v2 = L.b_y(m, m * m - h, y) / (h)
            out.append(cy * (v1 + v2) / 2)
    return out


def ldl_pivots(seq):
    """Pivots of the LDL^T factorisation (no pivoting) of the Toeplitz matrix [seq(|i-j|)]; all > 0 iff positive definite."""
    N = len(seq)
    A = [[mp.mpf(seq[abs(i - j)]) for j in range(N)] for i in range(N)]
    piv = []
    for i in range(N):
        p = A[i][i]
        piv.append(p)
        if p == 0:
            break
        for r in range(i + 1, N):
            f = A[r][i] / p
            if f != 0:
                for c in range(i, N):
                    A[r][c] -= f * A[i][c]
    return piv


def chol_ok(seq):
    return all(p > 0 for p in ldl_pivots(seq))


def fejer_min(seq, ngrid=721):
    N = len(seq)
    mn = None
    for i in range(ngrid):
        th = mp.pi * i / (ngrid - 1)
        v = seq[0] + 2 * sum((1 - mp.mpf(k) / N) * seq[k] * mp.cos(k * th) for k in range(1, N))
        mn = v if mn is None else min(mn, v)
    return mn


def part5():
    import math
    ok = True
    for m in [3, 7, 29, 30]:
        for ys in ["0.02", "0.3", "1.2"]:
            yf = float(ys)
            N = 3 * m
            res = []
            # The Toeplitz matrices are extremely ill-conditioned (the pivots decay to 1e-100 for m = 29, y = 0.02, because
            # K_C is very small near theta = pi); so the pivots are computed at two precisions and compared.
            for extra in (250, 400):
                mp.mp.dps = 60 + extra + int(m * math.log10(1.0 / (1.0 - math.exp(-2.0 * yf))) + m * 0.31 + 12)
                y = mp.mpf(ys)
                seq = khat_sequence(m, y, N)
                piv = ldl_pivots(seq)
                res.append((min(piv), seq))
            mp.mp.dps = 60
            (p1, seq), (p2, _) = res
            stable = abs(p1 - p2) <= abs(p2) * mp.mpf(10) ** -20
            pos = all(v > 0 for v in seq)
            dec = all(seq[i] > seq[i + 1] for i in range(N - 1))
            pd = p2 > 0 and p1 > 0
            fm = fejer_min(seq, 361)
            print("   m=%d y=%s (C=%s): Khat>0 %s, decreasing in k %s, Toeplitz(N=%d): min LDL pivot %s (stable under +150 digits: %s), min Fejer mean/Khat(0) = %s"
                  % (m, ys, mp.nstr(2 * mp.cosh(mp.mpf(ys)), 8), pos, dec, N, mp.nstr(p2, 5), stable, mp.nstr(fm / seq[0], 5)))
            ok = ok and pos and pd and stable and fm > 0
    # negative control: C = 0.745 < 2, m = 29: beta_k/(m^2-k^2) with diagonal 1/m (the matrix T(C) of the paper) is not positive definite
    mp.mp.dps = 200
    m = 29
    C = mp.mpf("0.745")
    seq = [L.beta_k(m, k, C) / (m * m - k * k) for k in range(m)]
    seq_T = [mp.mpf(1) / m] + seq[1:]
    pT = min(ldl_pivots(seq_T))
    p0 = min(ldl_pivots(seq))
    print("   negative control (m=29, C=0.745, order m): min LDL pivot with diagonal 1/m: %s; with diagonal beta_0/m^2: %s" % (mp.nstr(pT, 5), mp.nstr(p0, 5)))
    ok = ok and pT < 0
    print("5. positive-definiteness consistency test (and the negative control is rejected):", "OK" if ok else "FAIL")
    return ok


if __name__ == "__main__":
    r = [part1(), part2(), part3(), part4(), part5()]
    print("ALL OK" if all(r) else "SOME FAILED")

# Referee A8-rigour (f): every number recorded in Section 10 of paper/main.tex and in notes/STATUS.md that bears on the kernel,
# recomputed with independent code, and compared with the inequality of notes/PROOF-all-n.md:  V_0 >= F_n + cosh(mD) - cosh(L_0).
#   R1 n   minimum of V_0/(cosh mD - 1) and of Omega/(cosh mD -1) on the grids of Section 10, and the smallest value of
#          S/(cosh L_0 - 1), S = V_0 - F_n - cosh mD + cosh L_0 (the note claims S >= 0)
#   R2     T_n exactly for n <= 800 and the closed form;  T_n = (1/n) sum_j a_j j!^2 Q_j(pi) with a_j the (positive) Newton
#          coefficients of (m - sqrt nu)^2, exactly for n <= 40
#   R3 n   near the diagonal: W(y,2 pi l/n) and the note's consequence W >= m^2 - b_0^2; the identity for W at the Fejer zeros (STATUS sec. 6)
#   R4     re-weighting exponent omega' at n = 607 (STATUS sec. 6): exact feasible band from W, linear in omega'
#   R5     convexity thresholds e^{y*}/n^{3/2}
# NUMERICAL, double precision, except R2.  WARNING: for n >= 600, y2 = 0 and mD = 0.003 the column S/(cosh L_0-1) can come out NEGATIVE (-5e-4):
# this is cancellation in L_k = log h_k(y1) - log h_k(y2) (L_k ~ 4e-9 from logarithms ~ 836); A8-rigour_h_suspects.py recomputes exactly
# these points with 60 digits and finds +8.2e-4 = 1/(2n).   Usage: python3 A8-rigour_f_records.py R1 19 | R2 | R3 607 | R4 | R5
import sys, time
from fractions import Fraction as Fr
from math import comb, factorial
import numpy as np
from scipy.special import gammaln, logsumexp


def logh(n, ys, deriv=False):
    m = n - 1
    ys = np.atleast_1d(np.asarray(ys, float))
    j = np.arange(m + 1)
    lb = gammaln(m + 1) - gammaln(j + 1) - gammaln(m - j + 1)
    P = np.empty((len(ys), m + 1)); B = np.empty_like(P)
    for k in range(m + 1):
        b = np.arange(m - k + 1)
        e = (m - k - 2 * b).astype(float)
        T = (lb[b] + lb[b + k])[None, :] + np.outer(ys, e)
        M = T.max(1, keepdims=True)
        w = np.exp(T - M)
        s = w.sum(1)
        P[:, k] = np.log(s) + M[:, 0]
        if deriv:
            B[:, k] = (w * e[None, :]).sum(1) / s
    return (P, B) if deriv else P


def fejer(n, N):
    """F_n at theta = 2 pi p/N, p = 0..N/2, N multiple of n, exact zeros"""
    p = np.arange(N // 2 + 1)
    s1 = np.sin(np.pi * ((n * p) % (2 * N)) / N)
    s1[(n * p) % N == 0] = 0.0
    th = 2 * np.pi * p / N
    with np.errstate(divide='ignore', invalid='ignore'):
        F = (s1 / np.sin(th / 2)) ** 2 / n
    F[0] = n
    return F, th


def cosine_sums(D, N):
    """rows d_0..d_m -> d_0 + 2 sum d_k cos(2 pi p k/N), p = 0..N/2"""
    A = np.zeros((D.shape[0], N // 2 + 1))
    A[:, :D.shape[1]] = D
    return np.fft.irfft(A, n=N, axis=1)[:, :N // 2 + 1] * N


def scan(n, y2s, mDs, allpairs):
    m = n - 1
    N = 8 * n
    c = 1 - np.arange(m + 1) / n
    F, th = fejer(n, N)
    P2 = logh(n, y2s)
    pairs = []
    for t in mDs:
        P1 = logh(n, y2s + t / m)
        for i, y in enumerate(y2s):
            pairs.append((y + t / m, y, P1[i] - P2[i]))
    if allpairs:
        for i in range(len(y2s)):
            for k in range(i):
                pairs.append((y2s[i], y2s[k], P2[i] - P2[k]))
    Dl = np.array([p[0] - p[1] for p in pairs])
    L = np.array([p[2] for p in pairs])
    L[:, m] = 0.0
    tau = m * Dl
    # everything divided by (cosh tau - 1) = 2 sinh^2(tau/2), written without overflow
    lsh = lambda x: np.where(x > 0, x / 2 + np.log(-np.expm1(-np.maximum(x, 1e-300))) - np.log(2), -np.inf)   # log sinh(x/2)
    R = np.exp(2 * (lsh(np.abs(L)) - lsh(tau)[:, None]))                # (cosh L_k - 1)/(cosh tau - 1)
    S = cosine_sums(c[None, :] * R, N)
    r0 = R[:, 0]
    scaleF = np.exp(-np.log(2) - 2 * lsh(tau))
    V = scaleF[:, None] * F[None, :] + 1 - r0[:, None] + S
    Om = 1 - r0[:, None] + S
    def loc(A):
        i = np.unravel_index(np.argmin(A), A.shape)
        return A[i], pairs[i[0]][1], tau[i[0]], th[i[1]]
    R0 = np.exp(2 * (lsh(np.abs(L)) - lsh(np.abs(L[:, :1]))))            # scaled by cosh L_0 - 1 separately (r0 underflows for huge mD)
    Sr = cosine_sums(c[None, :] * R0, N)
    return len(pairs), loc(V), loc(Om), loc(Sr), (1 - r0).min()


def R1(n):
    n = int(n); m = n - 1
    g = np.concatenate([[0.0], np.geomspace(1e-3, 12, 56)])
    mD = [0.003, 0.01, 0.03, 0.1, 0.3, 1, 2, 4, 8, 16, 32, 64]
    k, V, _, S, z = scan(n, g, mD, True)
    rec = {19: '8.24e-2', 100: '1.51e-2', 606: '2.478e-3', 607: '2.474e-3', 608: '2.470e-3'}.get(n, '-')
    print(f"R1 n={n}: {k} pairs, {8*n} angles: min V_0/(cosh mD-1) = {V[0]:.4e} (recorded {rec}) at y2={V[1]:.3g}, mD={V[2]:.3g}, th={V[3]:.4f}")
    print(f"      note: min S/(cosh L_0-1) = {S[0]:.4e} at y2={S[1]:.3g}, mD={S[2]:.3g}, th={S[3]:.4f}   [1/(2n) = {1/(2*n):.4e}];  min (cosh mD - cosh L_0)/(cosh mD - 1) = {z:.2e} > 0")
    g = np.concatenate([[0.0], np.geomspace(1e-2, 10, 40)])
    mD = [0.01, 0.03, 0.1, 0.3, 1, 2, 4, 8, 16, 32]
    k, _, O, S, z = scan(n, g, mD, False)
    T = Fr(3 * n - 4, 2) + (Fr(1, 2 * n) if n % 2 else 0)
    rec = {4: '0.444', 19: '0.0819', 100: '0.0151', 607: '0.00248'}.get(n, '-')
    print(f"      Omega grid: {k} pairs: min Omega/(cosh mD-1) = {O[0]:.5e} (recorded {rec}; T_n/m^2 = {float(T)/m**2:.5e}) at y2={O[1]:.3g}, mD={O[2]:.3g}, th={O[3]:.4f}")


def R2():
    ok = True
    for n in range(3, 801):
        m = n - 1
        T = Fr(m * m) + 2 * sum(Fr((-1) ** k * (n - k) * (m - k) ** 2, n) for k in range(1, m))
        ok &= T == Fr(3 * n - 4, 2) + (Fr(1, 2 * n) if n % 2 else 0)
    print("R2 EXACT: T_n = (3n-4)/2 (+1/(2n) for odd n) for 3<=n<=800:", ok)
    ok2 = pos = True
    for n in range(3, 41):
        m = n - 1
        nodes = [Fr((m - i) ** 2) for i in range(m + 1)]
        d = [Fr(i * i) for i in range(m + 1)]            # (m-k)^2 at k = m-i
        a = [d[0]]
        for j in range(1, m + 1):
            d = [(d[i + 1] - d[i]) / (nodes[i + j] - nodes[i]) for i in range(len(d) - 1)]
            a.append((-1) ** j * d[0])
        pos &= a[0] == 0 and all(x > 0 for x in a[1:])
        tot = Fr(0)
        for j in range(m + 1):
            Qpi = sum((1 if k == 0 else 2) * (-1) ** k * (n - k) * comb(m - k, j) * comb(m + k, j) for k in range(m - j + 1))
            assert Qpi >= 0
            tot += a[j] * factorial(j) ** 2 * Qpi
        T = Fr(3 * n - 4, 2) + (Fr(1, 2 * n) if n % 2 else 0)
        ok2 &= tot / n == T
    print("R2 EXACT: for n<=40 the note's decomposition reproduces T_n = (1/n) sum a_j j!^2 Q_j(pi):", ok2, "; all a_j>0:", pos)


def R3(n):
    n = int(n); m = n - 1
    ys = np.concatenate([[1e-3, 1e-2], np.geomspace(0.03, 14, 150)])
    P, B = logh(n, ys, True)
    B[:, m] = 0
    c = 1 - np.arange(m + 1) / n
    B2 = cosine_sums(c[None, :] * B ** 2, n * 2)[:, ::2]      # at theta = 2 pi l/n, l = 0..n/2
    B1 = cosine_sums(c[None, :] * B, n * 2)[:, ::2]
    W = m * m - B[:, :1] ** 2 + B2
    l = np.arange(1, B2.shape[1])
    i = np.unravel_index(np.argmin(W[:, 1:]), W[:, 1:].shape)
    q = B2[:, 1:] / B[:, :1] ** 2
    k = np.unravel_index(np.argmin(q), q.shape)
    print(f"R3 n={n}: min over 152 radii y in [1e-3,14] and all Fejer zeros: W = {W[:,1:].min():.5g} at y={ys[i[0]]:.3g}, l={l[i[1]]}"
          f" ((3n-4)/2 = {(3*n-4)/2}); note claims sum c_k b_k^2 e^(ik th) >= 0: min ratio to b_0^2 = {q.min():.4e} at y={ys[k[0]]:.3g}, l={l[k[1]]}")
    # identity of STATUS sec. 6: W = m^2 - b_0^2 + 2 m coth(y) A - A' - n sigma/2, A = sum c_k b_k e^{ik th_l}
    e = 1e-4
    test = [0.3, 1.0, 3.0]
    Pp, Bp = logh(n, np.array(test) + e, True); Pm, Bm = logh(n, np.array(test) - e, True); P0, B0 = logh(n, test, True)
    A = lambda X: cosine_sums(c[None, :] * X, 2 * n)[:, ::2]
    sg = 1 / np.sin(np.pi * l / n) ** 2
    lhs = m * m - B0[:, :1] ** 2 + A(B0 ** 2)[:, 1:]
    rhs = m * m - B0[:, :1] ** 2 + 2 * m / np.tanh(np.array(test))[:, None] * A(B0)[:, 1:] - ((A(Bp) - A(Bm)) / (2 * e))[:, 1:] - n * sg[None, :] / 2
    print(f"      STATUS sec.6 identity for W at the Fejer zeros (there marked UNVERIFIED): max relative defect {np.abs((lhs-rhs)/lhs).max():.1e} (finite differences)")


def R4(n=607):
    n = int(n); m = n - 1
    ys = np.concatenate([[0.01, 0.05, 0.1, 0.2, 0.3, 0.5, 0.7, 1.0, 1.5, 2, 3, 4, 6, 8, 10, 12]])
    _, B = logh(n, ys, True)
    B[:, m] = 0
    c = 1 - np.arange(m + 1) / n
    b0 = B[:, 0]
    B2 = cosine_sums(c[None, :] * B ** 2, 2 * n)[:, ::2][:, 1:]
    B1 = cosine_sums(c[None, :] * B, 2 * n)[:, ::2][:, 1:]
    # weight w = r^omega: kernel cosh(omega D)+2 sum c_k cosh(L_k+(m-omega)D) cos; at a Fejer zero, with delta = m - omega,
    # W_l = (m^2-b_0^2+B2_l) - 2 delta (m+b_0-B1_l)   (linear in delta)
    num = (m * m - b0 ** 2)[:, None] + B2
    s = (m + b0)[:, None] - B1
    lo = np.where(s > 0, num / (2 * np.where(s > 0, s, 1)), np.inf).min(1)       # largest admissible delta > 0
    hi = np.where(s < 0, num / (-2 * np.where(s < 0, s, -1)), np.inf).min(1)     # largest admissible -delta > 0
    print(f"R4 n={n}: feasible band of omega'/m near the diagonal (all Fejer zeros)")
    for i, y in enumerate(ys):
        W15 = (num[i] + m * s[i]).min()                                          # omega' = 1.5 m, delta = -m/2
        print(f"      y={y:5.2f}: [{1-lo[i]/m:.4f}, {1+hi[i]/m:.4f}]   note's bound for the lower end (m+b_0)/(2m) = {(m+b0[i])/(2*m):.4f};  omega'=1.5m: min W = {W15:+.3g}"
              f"   min B1/m = {B1[i].min()/m:.3g}")


def R5():
    for n in (8, 19, 50, 100, 300):
        m = n - 1
        c = np.append(1 - np.arange(m + 1) / n, 0.0)
        def convex(y):
            for t in (0.1, 0.3, 1, 3, 10, 30):
                L = logh(n, [y + t / m])[0] - logh(n, [y])[0]; L[m] = 0
                d = np.append(np.cosh(L), 0) * c
                d[0] = np.cosh(t)
                dd = d[:-2] - 2 * d[1:-1] + d[2:]
                if dd.min() < -1e-11 * np.cosh(t):
                    return False
            return True
        lo, hi = 0.2, 1.5 * np.log(n) + 1
        assert convex(hi) and not convex(np.log(n) * 1.5 - 2.5)
        lo = np.log(n) * 1.5 - 2.5
        for _ in range(30):
            mid = (lo + hi) / 2
            lo, hi = (lo, mid) if convex(mid) else (mid, hi)
        print(f"R5 n={n}: e^(y*)/n^1.5 = {np.exp(hi)/n**1.5:.4f}   (recorded: 8->0.107, 19->0.194, 50->0.221, 100->0.228, 300->0.233; limit 1/sqrt(18) = {18**-0.5:.4f})")


if __name__ == "__main__":
    t0 = time.time()
    globals()[sys.argv[1]](*sys.argv[2:])
    print(f"   [{' '.join(sys.argv[1:])}: {time.time()-t0:.1f}s]")

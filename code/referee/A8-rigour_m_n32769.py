# Referee A8-rigour (m): the second critical size in the archive, n = 32769 at radius r = 2 (y = log 2), where the PAIRED matrix
#       M(r,s) = Toep(cosh mD, cosh L_1, ..., cosh L_m)   is recorded as indefinite (r = 2, s = 2(1+1e-12), block vector -2,3,-3,2).
#   As D -> 0:  M = J + (D^2/2) Toep(m^2, b_1^2, ..., b_m^2) + O(D^3), J = all-ones matrix, so on vectors with sum zero the sign is that of
#       T := Toep(m^2, b_1^2, ..., b_m^2).
#   The note implies for the SCALAR quantity  W(th) = m^2 + 2 sum c_k b_k^2 cos(k th) >= m^2 - b_0^2 > 0  at EVERY angle.
#   So the matrix must be able to fail here while the scalar must not.  NUMERICAL (double precision; b_k spot-checked with mpmath at 40 digits).
# Usage: python3 A8-rigour_m_n32769.py [n] [r]
import sys, time
import numpy as np
from math import lgamma, log
import mpmath as mp

n = int(sys.argv[1]) if len(sys.argv) > 1 else 32769
r = float(sys.argv[2]) if len(sys.argv) > 2 else 2.0
m = n - 1
y = log(r)
t0 = time.time()
lf = np.array([lgamma(i + 1.0) for i in range(m + 1)])
lb = lf[m] - lf - lf[::-1]                                  # log binom(m,b)


def logh_b(y):
    lh, b = np.empty(m + 1), np.empty(m + 1)
    for k in range(m + 1):
        q = np.arange(m - k + 1)
        e = 2.0 * q + k - m
        t = lb[: m - k + 1] + lb[k:] + e * y
        M = t.max(); w = np.exp(t - M); s = w.sum()
        lh[k] = M + np.log(s); b[k] = (w * e).sum() / s
    return lh, b


lh, b = logh_b(y)
mp.mp.dps = 40
def b_mp(k):
    Y = mp.log(mp.mpf(r)); X = mp.exp(2 * Y)
    # ratio recursion of the summands binom(m,q) binom(m,q+k) X^q
    t = mp.binomial(m, k); s = t; d = mp.mpf(0)
    for q in range(1, m - k + 1):
        t = t * (m - q + 1) / q * (m - q - k + 1) / (q + k) * X
        s += t; d += q * t
    return 2 * d / s + k - m
chk = max(abs(float(b_mp(k) / mp.mpf(b[k]) - 1)) for k in (0, 1, 1000 % m, m // 2))
c = 1 - np.arange(m + 1) / n


def cosine_min(coef, L=8):
    N = L * n
    A = np.zeros(N // 2 + 1); A[: m + 1] = coef
    v = np.fft.irfft(A, n=N) * N
    i = int(np.argmin(v))
    return v[i], 2 * np.pi * min(i, N - i) / N


t = c * b * b; t[0] = m * m
w, th = cosine_min(t)
print(f"n={n}, r={r}: b_k double vs 40 digits: relative error <= {chk:.1e}")
print(f"  SCALAR: min over {8*n} angles of W/m^2 = {w/m**2:.6f} at theta={th:.5f};  note's bound 1-(b_0/m)^2 = {1-(b[0]/m)**2:.6f};  bound respected: {w >= (m*m-b[0]**2)*(1-1e-9)}")
# matrix on block vectors with sum zero
T = b * b; T[0] = m * m
best = None
# the archive gives the entries but not the block lengths; antisymmetry makes the sum zero for any lengths (a,b,b,a)
def rayleigh(la, lb_):
    v = np.concatenate([np.full(la, -2.0), np.full(lb_, 3.0), np.full(lb_, -3.0), np.full(la, 2.0)])
    N = 1 << int(np.ceil(np.log2(2 * len(v))))
    ac = np.fft.irfft(np.abs(np.fft.rfft(v, N)) ** 2, N)[: len(v)]
    return (T[0] * ac[0] + 2 * np.dot(T[1: len(v)], ac[1:])) / ac[0] / m ** 2
for tot in (0.5, 0.75, 1.0):
    for fr in np.linspace(0.05, 0.95, 46):                    # fr = b/(a+b)
        half = int(tot * n / 2); lb_ = max(1, int(round(fr * half))); la = max(1, half - lb_)
        R = rayleigh(la, lb_)
        if best is None or R < best[0]:
            best = (R, la, lb_)
print(f"  MATRIX: smallest Rayleigh quotient of Toep(m^2,b_1^2,...)/m^2 on block vectors (-2,3,-3,2) with lengths (a,b,b,a): {best[0]:+.3e} at (a,b)=({best[1]},{best[2]})"
      f"  -> {'INDEFINITE (as recorded)' if best[0] < 0 else 'nonnegative on this family'}")
for mD in (0.1, 1.0, 10.0):
    lh1, _ = logh_b(y + mD / m)
    L = lh1 - lh; L[m] = 0.0
    q = c * (2 * np.sinh(L / 2) ** 2)
    zero = 2 * np.sinh(mD / 2) ** 2
    q0 = q[0]; q[0] = zero
    v, th = cosine_min(q)
    lower = zero - q0
    print(f"  mD={mD}: min Omega/(cosh mD-1) = {v/zero:.6f} at theta={th:.5f};  note's bound (cosh mD-cosh L_0)/(cosh mD-1) = {lower/zero:.6f};  respected: {v >= lower*(1-1e-7)}")
print(f"  [{time.time()-t0:.0f}s]")

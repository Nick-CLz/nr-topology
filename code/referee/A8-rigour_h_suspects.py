# Referee A8-rigour (h): points where the double-precision scan (f, R1) returned NEGATIVE values of
#     S(theta) = sum_{|k|<=m} c_|k| (cosh L_|k| - 1) e^{ik theta}      (the note claims S >= 0)
# namely y2 = 0, mD = 0.003, n = 606, 607, 608, theta = 2.8694, 2.6848, 1.9273 (S/(cosh L_0 -1) = -2.9e-4, -5.4e-4, -4.3e-5).
# Recomputed with PREC digits: L_k from the ratio of the exact finite sums; S on all 4n+1 angles 2 pi p/(8n) of [0,pi] in two ways:
#   (i) L_k rounded to double AFTER the high-precision subtraction, cosine sums by FFT (relative error ~1e-13);
#  (ii) at the suspicious angle and at the minimiser of (i): everything with PREC digits.
# Usage: python3 A8-rigour_h_suspects.py n y2 mD [PREC]
import sys, time
import numpy as np
import mpmath as mp

n = int(sys.argv[1]); m = n - 1
PREC = int(sys.argv[4]) if len(sys.argv) > 4 else 60
mp.mp.dps = PREC
y2 = mp.mpf(sys.argv[2]); D = mp.mpf(sys.argv[3]) / m
t0 = time.time()
binom = [mp.mpf(1)]
for j in range(1, m + 1):
    binom.append(binom[-1] * (m - j + 1) / j)


def h_all(y):
    X = mp.exp(-2 * y)
    pw = [mp.mpf(1)]
    for _ in range(m):
        pw.append(pw[-1] * X)
    A = [binom[b] * pw[b] for b in range(m + 1)]
    ey = mp.exp(y)
    return [mp.fsum(A[b] * binom[b + k] for b in range(m - k + 1)) * ey ** (m - k) for k in range(m + 1)]


h1, h2 = h_all(y2 + D), h_all(y2)
R = [a / b for a, b in zip(h1, h2)]
ph = [(r - 1) ** 2 / (2 * r) for r in R]             # cosh L_k - 1, no cancellation left
q = np.array([float(x / ph[0]) for x in ph])
c = 1 - np.arange(m + 1) / n
N = 8 * n
A = np.zeros(N // 2 + 1); A[:m + 1] = q * c
S = (np.fft.irfft(A, n=N) * N)[:N // 2 + 1]
i = int(np.argmin(S))
print(f"n={n} y2={sys.argv[2]} mD={sys.argv[3]} ({PREC} digits): cosh L_0-1 = {mp.nstr(ph[0],5)}; min over {N//2+1} angles of S/(cosh L_0-1) = {S[i]:.6e} at theta={2*np.pi*i/N:.4f}; 1/(2n)={1/(2*n):.4e}")
for th in {606: ['2.8694'], 607: ['2.6848'], 608: ['1.9273']}.get(n, []) + [mp.nstr(2 * mp.pi * i / N, 30)]:
    # snap to the grid angle
    p = int(mp.nint(mp.mpf(th) * N / (2 * mp.pi)))
    t = 2 * mp.pi * p / N
    v = ph[0] + 2 * mp.fsum((1 - mp.mpf(k) / n) * ph[k] * mp.cos(k * t) for k in range(1, m + 1))
    print(f"    theta = 2 pi*{p}/{N} = {mp.nstr(t,6)}: S/(cosh L_0-1) = {mp.nstr(v/ph[0],10)}   (fully {PREC} digits)")
# float reproduction of the bad value: relative error of L_k when computed as a difference of double logs
Lt = [mp.log(r) for r in R]
bad = np.array([float(mp.log(a)) - float(mp.log(b)) for a, b in zip(h1, h2)])
rel = np.abs(bad[:-1] - np.array([float(x) for x in Lt[:-1]])) / np.array([float(x) for x in Lt[:-1]])
print(f"    size of L_0 = {mp.nstr(Lt[0],3)}, log h_0 = {float(mp.log(h2[0])):.1f}: relative error of L_k as a difference of doubles: median {np.median(rel):.1e}, max {rel.max():.1e}   [{time.time()-t0:.0f}s]")

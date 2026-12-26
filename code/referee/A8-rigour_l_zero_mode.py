# Referee A8-rigour (l): the zero mode, the wording of Step 1, and the remaining recorded formulas.
#   Z1  FALSE statement that isolates the zero-mode step: points with DIFFERENT shifts H_j >= 0 (points of space above the plane, heights
#       sqrt(H_j)).  Steps 1-3 of the note are unchanged (each point only enters through Y_j >= 0), only |Y_i-Y_j| <= |log r_i/r_j| is lost.
#       Explicit n = 3 solutions of sum_j (H_j+|z-x_j|^2)^2 = const that are not triangles (closed form, verified with 50 digits and directly
#       on the circle), and n = 4, 5 solutions by Newton continuation; for them cosh(m log r_i/r_j) < cosh(L_0) for some pair.
#   Z2  the heading of Step 1 ("log h_k is a completely monotone function of k^2") is false as literally stated: m = 2, y = 0 gives
#       h = (6,4,1) and a_2 = log-divided difference < 0.  Only the difference log h_k(y1)-log h_k(y2) is completely monotone.
#   Z3  recorded formulas of STATUS sec. 6: V_inf = e^{mD}A(e^{-D})/2 + e^{-mD}A(e^{D})/2, its large-n approximation, the Legendre form
#       h_k(y) = 2^m m!/(m+k)! sinh^m(y) P_m^k(coth y), and the trivial bound cosh(mD) - 2 sum c_k cosh L_k > 0 for e^D >= 3.
# Usage: python3 A8-rigour_l_zero_mode.py Z1|Z2|Z3
import sys, time
from math import comb, factorial
import mpmath as mp
import numpy as np


def hk(m, k, y):
    return mp.fsum(comb(m, b) * comb(m, b + k) * mp.exp((2 * b + k - m) * y) for b in range(m - k + 1))


def Z1():
    mp.mp.dps = 50
    for al in ('0.95', '1.0', '1.15'):
        al = mp.mpf(al)
        r1 = mp.mpf(1); r3 = r1 * mp.sqrt(-2 * mp.cos(2 * al))
        ratio = 2 * mp.cos(al) * r1 / r3                       # C_3/C_1, C_j = H_j+1+r_j^2
        # choose the smaller shift equal to 0
        H1 = mp.mpf(0); C1 = H1 + 1 + r1 ** 2; H3 = ratio * C1 - 1 - r3 ** 2
        if H3 < 0:
            H3 = mp.mpf(0); C3 = 1 + r3 ** 2; H1 = C3 / ratio - 1 - r1 ** 2; C1 = H1 + 1 + r1 ** 2
        x = [r1 * mp.expj(al), r1 * mp.expj(-al), -r3]; H = [H1, H1, H3]
        vals = [mp.fsum((H[j] + abs(mp.expj(t) - x[j]) ** 2) ** 2 for j in range(3)) for t in [mp.mpf(i) * 2 * mp.pi / 37 for i in range(37)]]
        Y = [mp.acosh((H[j] + 1 + abs(x[j]) ** 2) / (2 * abs(x[j]))) for j in range(3)]
        L0 = mp.log(hk(2, 0, Y[2]) / hk(2, 0, Y[0]))
        print(f"Z1 n=3 angle={mp.nstr(al,4)} (pi/3 is the triangle): radii (1,1,{mp.nstr(r3,6)}), shifts H=({mp.nstr(H1,6)},{mp.nstr(H1,6)},{mp.nstr(H3,6)}): "
              f"max-min of the sum on 37 points of the circle = {mp.nstr(max(vals)-min(vals),2)}")
        print(f"      pair (1,3): m|log r1/r3| = {mp.nstr(2*abs(mp.log(r1/r3)),5)} < |L_0| = {mp.nstr(abs(L0),5)}  -> the zero-mode step cosh(mD) > cosh(L_0) fails, nothing else does")
    # n = 4, 5: prescribe random shifts, solve for the points near the polygon with Newton (rotation fixed, scale fixed by x_1 = R)
    rng = np.random.default_rng(7)
    for n in (4, 5):
        m = n - 1
        Hs = rng.uniform(0, 0.6, n)
        def fk(k, r, H):
            return sum(factorial(m) // (factorial(b) * factorial(b + k) * factorial(m - 2 * b - k)) * r ** (2 * b + k) * (H + 1 + r * r) ** (m - 2 * b - k)
                       for b in range((m - k) // 2 + 1))
        def E(v, s):
            r = np.concatenate([[1.3], v[:n - 1]]); t = np.concatenate([[0.0], v[n - 1:]])
            out = []
            for k in range(1, n):
                f = fk(k, r, s * Hs)
                e = (f * np.exp(1j * k * t)).sum() / f.sum()
                out += [e.real, e.imag]
            return np.array(out)
        v = np.concatenate([np.full(n - 1, 1.3), 2 * np.pi * np.arange(1, n) / n])
        for s in np.linspace(0.05, 1, 20):
            for _ in range(20):
                e = E(v, s)
                J = np.array([(E(v + 1e-7 * u, s) - e) / 1e-7 for u in np.eye(len(v))]).T
                v = v - np.linalg.solve(J, e)
        r = np.concatenate([[1.3], v[:n - 1]])
        print(f"Z1 n={n}: shifts {np.round(Hs,3)} -> solution with radii {np.round(r,4)}, residual {np.abs(E(v,1.0)).max():.1e} (NUMERICAL): not a regular {n}-gon")


def Z2():
    mp.mp.dps = 40
    for m, y in ((2, 0), (2, 1), (4, 0), (4, 1), (6, 2), (6, 6)):
        ph = [mp.log(hk(m, k, mp.mpf(y))) for k in range(m + 1)]
        nodes = [(m - i) ** 2 for i in range(m + 1)]
        d = [ph[m - i] for i in range(m + 1)]
        a = [d[0]]
        for j in range(1, m + 1):
            d = [(d[i + 1] - d[i]) / (nodes[i + j] - nodes[i]) for i in range(len(d) - 1)]
            a.append((-1) ** j * d[0])
        print(f"Z2 m={m}, y={y}: Newton coefficients of k^2 -> log h_k(y): {[mp.nstr(z,3) for z in a]}  {'(sign violations: log h_k itself is NOT completely monotone)' if min(a) < 0 else ''}")


def Z3():
    mp.mp.dps = 40
    w = mp.mpf(0)
    for n in (2, 5, 19, 100):
        m = n - 1
        for D in ('0.01', '0.3', '1.5'):
            D = mp.mpf(D)
            for th in ('0.2', '1', '3'):
                th = mp.mpf(th)
                V = mp.cosh(m * D) + 2 * mp.fsum((1 - mp.mpf(k) / n) * mp.cosh((m - k) * D) * mp.cos(k * th) for k in range(1, m + 1))
                def A(r):
                    z = r * mp.expj(th)
                    P = (1 - r * r) / (1 - 2 * r * mp.cos(th) + r * r)
                    return P - 2 * (z * (1 - z ** n) / (1 - z) ** 2).real / n
                V2 = mp.exp(m * D) * A(mp.exp(-D)) / 2 + mp.exp(-m * D) * A(mp.exp(D)) / 2
                w = max(w, abs(V / V2 - 1))
    print("Z3 exact formula at infinity: max relative defect", mp.nstr(w, 3))
    n = 4000; m = n - 1
    for tau, th in ((0.5, 1.0), (2.0, 2.5)):
        k = np.arange(1, m + 1)
        V = np.cosh(tau) + 2 * np.sum((1 - k / n) * np.cosh((m - k) * tau / m) * np.cos(k * th))
        s2 = np.sin(th / 2) ** 2
        print(f"Z3 n=4000, tau={tau}, theta={th}: V_inf = {V:.6e}, recorded approximation = {tau*np.sinh(tau)/(2*m*s2)+(np.cosh(tau)-np.cos(n*th))/(2*n*s2):.6e}")
    w = mp.mpf(0)
    for m in (1, 4, 9):
        for k in range(m + 1):
            for y in ('0.3', '2'):
                y = mp.mpf(y); z = mp.coth(y)
                # P_m^k(z) = (z^2-1)^{k/2} d^k/dz^k P_m(z), z > 1
                co = mp.taylor(lambda t: mp.legendre(m, t), z, k)
                P = (z * z - 1) ** (mp.mpf(k) / 2) * co[k] * mp.factorial(k)
                w = max(w, abs(hk(m, k, y) / (mp.mpf(2) ** m * mp.factorial(m) / mp.factorial(m + k) * mp.sinh(y) ** m * P) - 1))
    print("Z3 Legendre form of h_k: max relative defect", mp.nstr(w, 3))
    from scipy.special import gammaln, logsumexp
    mn = 9
    for n in (3, 8, 50, 300):
        m = n - 1
        j = np.arange(m + 1); lb = gammaln(m + 1) - gammaln(j + 1) - gammaln(m - j + 1)
        def lh(y):
            return np.array([logsumexp(lb[:m - k + 1] + lb[k:] + (2 * np.arange(m - k + 1) + k - m) * y) for k in range(m + 1)])
        for y in (0, .1, .5, 1, 2, 4, 8, 12):
            for D in (np.log(3), 1.5, 2.5):
                L = lh(y + D) - lh(y)
                mn = min(mn, 1 - 2 * np.sum((1 - j[1:] / n) * (np.exp(L[1:] - m * D) + np.exp(-L[1:] - m * D)) / (1 + np.exp(-2 * m * D))))
    print(f"Z3 NUMERICAL: min of 1 - 2 sum c_k cosh(L_k)/cosh(mD) for e^D >= 3: {mn:.4f} (recorded as positive)")


if __name__ == "__main__":
    globals()[sys.argv[1]]()

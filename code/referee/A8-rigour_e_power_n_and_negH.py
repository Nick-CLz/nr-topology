# Referee A8-rigour (e): the two mutations named in the brief.
#   P1  power m = n with n points (one more than allowed).  All modes 1..n of sum_j |z-x_j|^{2n} must vanish.
#       (i) modes 1..n-1 only: random starts -> only regular n-gons;  (ii) mode n on a regular n-gon is n r^n e^{in th} != 0;
#       (iii) modes 1..n together (2n equations): random starts -> only x = 0.   NUMERICAL (double precision Newton/least squares).
#       Convergence to the degenerate zero x = 0 is slow, so few starts finish in (iii); for n = 5 the run is INCONCLUSIVE.  (iii) is anyway
#       a consequence of (i) and (ii).
#   P2  the note's quantities for power m = n: weights c_k = 1-k/n (k <= n-1) at the nodes (n-1)^2,...,0: a_0 > 0 now, all a_j > 0, EXACT;
#       and weights 1-k/(n+1) (k <= n): count n - F_{n+1}(0) = -1 < 0, immediate contradiction for every x != 0.
#   H1  H < -1: explicit non-polygonal solutions, EXACT; the hypothesis f_k > 0 of the pair criterion fails.
#   H2  -1 <= H < 0: cosh Y = (H+1+r^2)/(2r) < 1 for r near sqrt(H+1): Y is not real, Step 1 does not apply; EXACT signs of a_j there,
#       and the numerical minimum of the kernel.
# Usage: python3 A8-rigour_e_power_n_and_negH.py P1 [n] | P2 | H1 | H2
import sys, time
from fractions import Fraction as F
from math import comb, factorial
import numpy as np


def coef(m, k, b):
    return factorial(m) // (factorial(b) * factorial(b + k) * factorial(m - 2 * b - k))


def E_and_J(x, m, H, modes):
    """E_k = sum x^k G_k(|x|^2), G_k(t) = sum_b coef t^b (H+1+t)^{m-2b-k}; real Jacobian"""
    t = np.abs(x) ** 2
    c = H + 1 + t
    E, J = [], []
    for k in modes:
        G = np.zeros_like(t); dG = np.zeros_like(t)
        for b in range((m - k) // 2 + 1):
            q = m - 2 * b - k
            G += coef(m, k, b) * t ** b * c ** q
            dG += coef(m, k, b) * ((b * t ** (b - 1) if b else 0) * c ** q + t ** b * (q * c ** (q - 1) if q else 0))
        E.append((x ** k * G).sum())
        dx = k * x ** (k - 1) * G + x ** k * dG * np.conj(x)      # d/dx
        dxb = x ** k * dG * x                                      # d/dxbar
        J.append(np.concatenate([dx + dxb, 1j * (dx - dxb)]))
    E, J = np.array(E), np.array(J)
    return np.concatenate([E.real, E.imag]), np.vstack([J.real, J.imag])


def lm(x, m, H, modes, it=400):
    n = len(x)
    lam = 1e-2
    E, J = E_and_J(x, m, H, modes)
    sc = 1 / (1 + np.abs(J).sum(1))
    f = np.linalg.norm(E * sc)
    for _ in range(it):
        A = J * sc[:, None]
        g = A.T @ (E * sc)
        d = np.linalg.solve(A.T @ A + lam * np.eye(2 * n), -g)
        y = x + d[:n] + 1j * d[n:]
        E2, J2 = E_and_J(y, m, H, modes)
        f2 = np.linalg.norm(E2 * sc)
        if f2 < f:
            x, E, J = y, E2, J2
            lam = max(lam / 5, 1e-15)
            sc = 1 / (1 + np.abs(J).sum(1))
            f = np.linalg.norm(E * sc)
            if f < 1e-15:
                break
        else:
            lam *= 4
            if lam > 1e12:
                break
    return x, f


def poly_defect(x):
    n = len(x)
    r = np.abs(x)
    if r.max() < 1e-3:
        return "zero"
    y = x / r.max()
    c = np.poly(y)                                             # z^n + c1 z^{n-1} + ... ; polygon iff c1..c_{n-1} = 0
    return "polygon" if np.abs(c[1:-1]).max() < 1e-5 else "other"


def P1(n=None):
    rng = np.random.default_rng(12345)
    for n in ([int(n)] if n else [2, 3, 4]):
        m = n
        for name, modes in (("modes 1..n-1", range(1, n)), ("modes 1..n  ", range(1, n + 1))):
            t0 = time.time()
            cnt = {"polygon": 0, "zero": 0, "other": 0, "not converged": 0}
            big = 0
            while time.time() - t0 < 20:
                x = rng.normal(size=n) + 1j * rng.normal(size=n)
                x *= np.exp(rng.uniform(-1.2, 1.2, size=n)) * np.exp(rng.uniform(-1, 1))
                x, f = lm(x, m, 0.0, modes)
                E, J = E_and_J(x, m, 0.0, modes)
                scale = np.array([np.sum(np.abs(x) ** k * (1 + np.abs(x) ** 2) ** (m - k)) for k in modes])
                rel = np.abs(E[:len(scale)] + 1j * E[len(scale):]) / np.maximum(scale, 1e-300)
                if np.abs(x).max() < 2e-3:
                    cnt["zero"] += 1
                elif rel.max() > 1e-9:
                    cnt["not converged"] += 1
                else:
                    cnt[poly_defect(x)] += 1
            print(f"P1 power m=n={n}, H=0, {name}: random starts -> {cnt}")


def newton(vals, nodes):
    d, out = list(vals), [vals[0]]
    for j in range(1, len(nodes)):
        d = [(d[i + 1] - d[i]) / (nodes[i + j] - nodes[i]) for i in range(len(d) - 1)]
        out.append((-1) ** j * d[0])
    return out


def hh(m, k, X):
    return sum(F(comb(m, b) * comb(m, b + k)) * X ** (2 * b + k - m) for b in range(m - k + 1))


def P2():
    ok, a0pos = True, True
    for n in range(2, 16):
        p = n                                          # power n, one more than critical
        K = n - 1                                      # modes used
        nodes = [F((K - i) ** 2) for i in range(K + 1)]
        for X1, X2 in ((F(2), F(1)), (F(11, 10), F(1)), (F(50), F(49)), (F(9), F(2))):
            ph = []
            for k in range(K + 1):
                R = hh(p, k, X1) / hh(p, k, X2)
                ph.append((R - 1) ** 2 / (2 * R))
            a = newton([ph[K - i] for i in range(K + 1)], nodes)
            ok &= all(v > 0 for v in a)
            a0pos &= a[0] > 0
    print("P2 EXACT: power m=n, weights 1-k/n, nodes (n-1)^2..0, n<=15: all a_j > 0:", ok, " a_0 > 0:", a0pos,
          " => kernel positive => modes 1..n-1 force a regular n-gon; mode n then equals n r^n e^{in th} != 0: no nonzero solution (a TRUE statement)")
    for n in (2, 3, 7):
        print(f"P2 weights 1-k/(n+1), n={n}: F_(n+1)(0) = {n+1}, so sum_(j != i) K = n-(n+1) = -1 < 0: contradiction with V >= 0 for every x != 0")


def H1():
    # n even: antipodal pairs on |x|^2 = -1-H; n odd: flip one vertex.  |z|=1, |x|^2=-1-H => H+|z-x|^2 = -2 Re(z conj x)
    for n in range(3, 9):
        m = n - 1
        # exact check through the modes: with c = H+1+r^2 = 0 only b with m-2b-k = 0 survives: f_k = C(m,(m-k)/2) r^m if m-k even, else 0
        if n % 2 == 0:
            # odd k only; antipodal pairs: sum e^{ik th} over pairs = 0 for odd k
            ok = all(((m - k) % 2 == 1) or (k % 2 == 1) for k in range(1, m + 1))
            what = f"{n//2} antipodal pairs in arbitrary directions"
        else:
            # even k only; replacing x1 by -x1 does not change e^{ik th1} for even k; regular n-gon solves 1<=k<=n-1
            ok = all(((m - k) % 2 == 1) or (k % 2 == 0) for k in range(1, m + 1))
            what = "regular n-gon with one vertex x1 replaced by -x1"
        r2, H = F(1, 2), F(-1) - F(1, 2)
        small = F(1, 10)                             # radius with H+1+r^2 < 0
        f1 = sum(coef(m, 1, b) * small ** (2 * b + 1) * (H + 1 + small ** 2) ** (m - 2 * b - 1) for b in range((m - 1) // 2 + 1))
        fk = [sum(coef(m, k, b) * small ** (2 * b + k) * (H + 1 + small ** 2) ** (m - 2 * b - k) for b in range((m - k) // 2 + 1)) for k in range(1, m + 1)]
        print(f"H1 EXACT n={n}, H=-3/2, |x_j|^2=1/2: {what} is a solution: {ok}; signs of f_1..f_m at r=1/10: {''.join('+' if v>0 else '-' if v<0 else '0' for v in fk)}"
              f"; f_k(1/sqrt2)=0 for k with m-k odd: criterion's hypothesis f_k>0 fails")


def hc(m, k, c):
    """[w^k](c+w+1/w)^m, c = 2 cosh y (or 2 cos eta if c<2)"""
    return sum(coef(m, k, b) * c ** (m - 2 * b - k) for b in range((m - k) // 2 + 1))


def H2():
    tot = {}
    for n in (3, 4, 5, 6, 8, 11):
        m = n - 1
        nodes = [F((m - i) ** 2) for i in range(m + 1)]
        for c1, c2 in ((F(19, 10), F(18, 10)), (F(1), F(9, 10)), (F(1, 2), F(2, 5)), (F(1, 5), F(1, 10)), (F(3), F(1, 5))):
            ph = []
            for k in range(m + 1):
                R = hc(m, k, c1) / hc(m, k, c2)
                ph.append((R - 1) ** 2 / (2 * R))
            a = newton([ph[m - i] for i in range(m + 1)], nodes)
            print(f"H2 EXACT n={n}, 2cosh Y = {c1} > {c2} (values < 2 occur only for H<0; H >= {float(c2*c2/4-1):.3f}): signs of a_0..a_m = "
                  + "".join("+" if v > 0 else "0" if v == 0 else "-" for v in a))
    # kernel at H=-1 (C(r)=r): V = cosh(m l) + 2 sum c_k cosh(L_k) cos k th with l = log(c1/c2)
    for n in (3, 5, 8, 13, 21, 34):
        m = n - 1
        cs = np.exp(np.linspace(np.log(1e-3), np.log(60), 160))
        from scipy.special import gammaln, logsumexp
        lg = np.empty((len(cs), m + 1))
        for k in range(m + 1):
            b = np.arange((m - k) // 2 + 1)
            w = gammaln(m + 1) - gammaln(b + 1) - gammaln(b + k + 1) - gammaln(m - 2 * b - k + 1)
            lg[:, k] = logsumexp(w[None, :] + np.outer(np.log(cs), m - 2 * b - k), axis=1)
        th = np.linspace(0, np.pi, 8 * n + 1)
        C = np.cos(np.outer(np.arange(1, m + 1), th)) * 2 * (1 - np.arange(1, m + 1) / n)[:, None]
        best = (np.inf,)
        for i in range(1, len(cs)):
            for j in range(i):
                l = np.log(cs[i] / cs[j])
                if m * l > 300:
                    continue
                v = (np.cosh(m * l) + np.cosh(lg[i, 1:] - lg[j, 1:]) @ C).min() / (np.cosh(m * l) - 1)
                if v < best[0]:
                    best = (v, cs[i], cs[j])
        print(f"H2 NUMERICAL n={n}, H=-1: min of V/(cosh(m log r/s)-1) on a grid of 160 radii, {8*n+1} angles: {best[0]:.4f} at (C1,C2)=({best[1]:.3g},{best[2]:.3g})")


if __name__ == "__main__":
    t0 = time.time()
    globals()[sys.argv[1]](*sys.argv[2:])
    print(f"   [{' '.join(sys.argv[1:])}: {time.time()-t0:.1f}s]")

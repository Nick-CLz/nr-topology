"""N4-assembly (c), direct test of the conclusion: the function
      K_C(theta) = coth(y) int_0^inf rho_y(s) w_s(theta) ds,   w_s(theta) = pi cosh(sqrt s (pi - theta))/(sqrt s sinh(pi sqrt s)),
is positive on (0, 2 pi), integrable (logarithmic singularity at theta = 0), and its Fourier coefficients
      (1/2pi) int_0^{2pi} K_C(theta) cos(k theta) dtheta   equal   beta_k(C)/(m^2 - k^2)   for 0 <= k < m   (C = 2 cosh y).
Double numerical integration (the Fubini step of the proof is not used).
Usage: python3 N4-assembly_c2_kernel_direct.py [part]   part 1: m = 3, y = 0.7;  part 2: m = 5, y = 0.25  (about a minute each).
"""
import importlib
import mpmath as mp

L = importlib.import_module("N4-assembly_lib")
mp.mp.dps = 18


def make_K(m, y):
    four_m = mp.mpf(4) ** m
    cy = mp.coth(y)
    cache = {}

    def dens(w):
        # rho_y(s) ds with s = w^2:  2 * 4^m w^2 /(pi (w^2+m^2) |psi(y;iw)|^2) dw
        v = cache.get(w)
        if v is None:
            v = 2 * four_m * w * w / (mp.pi * (w * w + m * m) * L.psi_abs2_on_cut(m, w, y))
            cache[w] = v
        return v

    def K(theta):
        d = min(theta, 2 * mp.pi - theta)

        def f(w):
            if w == 0:
                return mp.mpf(0)
            # pi cosh(w (pi - theta))/(w sinh(pi w)) written without overflow
            ker = mp.pi * (mp.exp(-w * theta) + mp.exp(-w * (2 * mp.pi - theta))) / (w * (1 - mp.exp(-2 * mp.pi * w)))
            return dens(w) * ker
        W = 60 / d + 40                      # the integrand decays like e^{-w d}
        pts = [0, 1, 5, 20] + [x for x in (60, 200, 1000, 5000, 20000, 100000) if x < W] + [W]
        return cy * mp.quad(f, pts)
    return K


def run(m, ys):
    y = mp.mpf(ys)
    C = 2 * mp.cosh(y)
    K = make_K(m, y)
    worst = mp.mpf(0)
    vals = [K(mp.mpf(t)) for t in ("0.01", "0.1", "1", "2", "3.1415")]
    print("m=%d, y=%s (C=%s): K_C(theta) at theta = 0.01, 0.1, 1, 2, pi: %s" % (m, ys, mp.nstr(C, 8), [mp.nstr(v, 8) for v in vals]))
    pos = all(v > 0 for v in vals)
    for k in range(0, m):
        # K is symmetric about pi; singular (logarithmically) at theta = 0
        val = mp.quad(lambda th: K(th) * mp.cos(k * th), [0, mp.mpf("0.001"), mp.mpf("0.05"), mp.mpf("0.5"), 1, 2, mp.pi]) / mp.pi
        target = L.beta_k(m, k, C) / (m * m - k * k)
        dev = abs(val - target) / target
        worst = max(worst, dev)
        print("   k=%d: (1/2pi) int K_C cos(k theta) = %s, beta_k/(m^2-k^2) = %s, relative deviation %s" % (k, mp.nstr(val, 14), mp.nstr(target, 14), mp.nstr(dev, 3)))
    return pos and worst < mp.mpf(10) ** -8


if __name__ == "__main__":
    import sys
    part = sys.argv[1] if len(sys.argv) > 1 else "1"
    r = [run(3, "0.7")] if part == "1" else [run(5, "0.25")]
    print("ALL OK" if all(r) else "SOME FAILED")

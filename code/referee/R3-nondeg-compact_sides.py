"""Referee R3-nondeg-compact -- script 4: supporting checks for the three added sides of the rectangle.

Theorem thm:compact uses, on the sides of Q, results that are refereed elsewhere (Theorems thm:A, thm:B) and
Newton's identities.  This script only collects cheap supporting evidence; everything here is float64.

PART V  pair kernels of the two side systems, n = 2..12:
        V_inf(tau, theta) = cosh(m tau) + 2 sum_k c_k cosh((m-k) tau) cos(k theta)      (side delta = 0)
        V_alpha(u, v, theta) = [cosh m(u-v) - cosh m sigma] + V_inf(sigma, theta),  sigma = log(cosh u/cosh v)  (side eps = 0)
        checked directly from the definition eq:V of the paper (with phi_k = r^(2m-k), resp. r^k (alpha+r^2)^(m-k)):
        (i) the closed forms above agree with eq:V;  (ii) min over a grid of V_inf / D_1 >= 1 (the bound of Theorem thm:A),
        (iii) V_alpha > 0 off the diagonal.
PART J  direct SVD of the row-normalised real Jacobian of the compactified family at the unit-sphere polygon for
        larger n (12, 16, 24, 32, 48), at corners, sides and interior points of Q: full row rank 2n-2 and J x* = J i x* = 0.
PART Z2 random-start zero search on the three sides and the four corners only, n = 6 and 7 (the interior for
        n = 3,4,5 is in script 3): every converged zero must be a regular n-gon.
Run time: about 1.5 minutes.
"""
import importlib.util
import os
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, '..'))
sys.dont_write_bytecode = True          # keep the repository free of __pycache__ files

_spec = importlib.util.spec_from_file_location('r3rect', os.path.join(HERE, 'R3-nondeg-compact_rectangle.py'))
r3 = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(r3)


def V_from_definition(phi, n, r, s, th):
    """eq:V of the paper for a radial system phi(k, r)."""
    m = n - 1
    k = np.arange(1, m + 1)
    c = 1 - k / n
    pr = np.array([phi(kk, r) for kk in k]); ps = np.array([phi(kk, s) for kk in k])
    K_rs = 1 + 2 * (c * pr / ps * np.cos(k * th)).sum()      # K(r, s, th)
    K_sr = 1 + 2 * (c * ps / pr * np.cos(k * th)).sum()      # K(s, r, th)
    pm_r, pm_s = phi(m, r), phi(m, s)
    return (pm_s ** 2 * K_rs + pm_r ** 2 * K_sr) / (2 * pm_r * pm_s)


def V_inf(n, tau, th):
    m = n - 1
    k = np.arange(1, m + 1)
    return np.cosh(m * tau) + 2 * ((1 - k / n) * np.cosh((m - k) * tau) * np.cos(k * th)).sum()


def D1_inf(n, tau):
    m = n - 1
    d = lambda k: (1 - k / n) * np.cosh((m - k) * tau) if k <= n else 0.0
    return d(0) - 2 * d(1) + d(2)


def part_V():
    print("== PART V: pair kernels of the side systems (float64) ==")
    rng = np.random.default_rng(3)
    ok = True
    for n in range(2, 13):
        m = n - 1
        # (i) closed forms vs definition
        w_i = 0.0
        for _ in range(200):
            r, s = np.exp(rng.uniform(-1, 1, 2)); th = rng.uniform(0, 2 * np.pi); al = np.exp(rng.uniform(-2, 2))
            v_def = V_from_definition(lambda k, x: x ** (2 * m - k), n, r, s, th)
            w_i = max(w_i, abs(v_def - V_inf(n, np.log(r / s), th)) / (abs(v_def) + 1))
            v_def = V_from_definition(lambda k, x: x ** k * (al + x * x) ** (m - k), n, r, s, th)
            u, v = np.log(r / np.sqrt(al)), np.log(s / np.sqrt(al))
            sg = np.log(np.cosh(u) / np.cosh(v))
            v_cl = (np.cosh(m * (u - v)) - np.cosh(m * sg)) + V_inf(n, sg, th)
            w_i = max(w_i, abs(v_def - v_cl) / (abs(v_def) + 1))
        # (ii) V_inf >= D_1 > 0
        ths = np.concatenate([np.linspace(0, 2 * np.pi, 1441), 2 * np.pi * np.arange(1, n) / n])
        worst = np.inf
        for tau in np.concatenate([np.logspace(-4, np.log10(30.0 / max(m, 1)), 60)]):
            D1 = D1_inf(n, tau)
            vals = np.array([V_inf(n, tau, t) for t in ths])
            worst = min(worst, vals.min() / D1)
            ok &= D1 > 0
        # (iii) V_alpha > 0 for u != v
        worst_al = np.inf
        for _ in range(4000):
            u, v = rng.uniform(-4, 4, 2)
            if abs(u - v) < 1e-3:
                continue
            sg = np.log(np.cosh(u) / np.cosh(v)); th = rng.choice(ths)
            val = (np.cosh(m * (u - v)) - np.cosh(m * sg)) + V_inf(n, sg, th)
            worst_al = min(worst_al, val / np.cosh(m * (u - v)))
        ok &= w_i < 1e-9 and worst > 1 - 1e-7 and worst_al > 0
        print(f"   n={n:2d}: closed forms vs eq:V rel.err {w_i:.1e} | min V_inf/D_1 = {worst:.6f} (>= 1 expected) | "
              f"min V_alpha/cosh(m(u-v)) = {worst_al:.3e} (> 0 expected)")
    print("   RESULT PART V:", "consistent with Theorems thm:A, thm:B" if ok else "FAILURE")
    return ok


def part_J():
    print("== PART J: direct SVD at the unit-sphere polygon for larger n (float64) ==")
    ok = True
    pts = {'(0,0)': (0.0, 0.0), '(1,0)': (1.0, 0.0), '(0,inf)': (0.0, np.inf), '(1,inf)': (1.0, np.inf),
           '(0,1)': (0.0, 1.0), '(1,1)': (1.0, 1.0), '(1,1e-2)': (1.0, 1e-2), '(.3,1e2)': (0.3, 1e2), '(1e-4,1)': (1e-4, 1.0)}
    for n in (12, 16, 24, 32, 48):
        a_star = np.exp(2j * np.pi * np.arange(n) / n) / np.sqrt(n)
        v1 = np.empty(2 * n); v1[0::2] = a_star.real; v1[1::2] = a_star.imag
        v2 = np.empty(2 * n); v2[0::2] = (1j * a_star).real; v2[1::2] = (1j * a_star).imag
        out = []
        for name, (eps, dl) in pts.items():
            ch, p1, p2 = r3.chart_of(eps, dl)
            J = r3.jac_real(a_star, ch, p1, p2)
            J = J / np.linalg.norm(J, axis=1, keepdims=True)
            sv = np.linalg.svd(J, compute_uv=False)
            ratio = sv[-1] / sv[0]
            kerr = max(np.abs(J @ v1).max(), np.abs(J @ v2).max())
            ok &= ratio > 1e-3 and kerr < 1e-10 and len(sv) == 2 * n - 2
            out.append(f"{name}:{ratio:.3f}")
        print(f"   n={n}: sigma_min/sigma_max  " + "  ".join(out))
    print("   RESULT PART J:", "full row rank 2n-2 with kernel C x* at all tested points" if ok else "FAILURE")
    return ok


def part_Z2():
    print("== PART Z2: zero search on the sides and corners, n = 6, 7 (float64; evidence only) ==")
    rng = np.random.default_rng(17)
    params = [('side delta=0, eps=0.4', 0.4, 0.0), ('side eps=0, delta=0.3', 0.0, 0.3), ('side eps=0, delta=4', 0.0, 4.0),
              ('side delta=inf, eps=0.6', 0.6, np.inf), ('corner (0,0)', 0.0, 0.0), ('corner (1,0)', 1.0, 0.0),
              ('corner (0,inf)', 0.0, np.inf), ('corner (1,inf)', 1.0, np.inf)]
    ok = True
    for n in (6, 7):
        conv = poly = 0
        bad = []
        for name, eps, dl in params:
            ch, p1, p2 = r3.chart_of(eps, dl)
            for _ in range(12):
                a0 = rng.normal(size=n) + 1j * rng.normal(size=n)
                a0 /= np.linalg.norm(a0)
                gauge = rng.normal(size=n) + 1j * rng.normal(size=n)
                a, res = r3.solve_from(a0, ch, p1, p2, gauge)
                if res < 1e-10 and abs(np.linalg.norm(a) - 1) < 1e-9:
                    conv += 1
                    if r3.is_polygon(a):
                        poly += 1
                    else:
                        bad.append((name, np.round(np.abs(a), 5), res))
        print(f"   n={n}: {len(params)} side/corner parameter points x 12 starts: converged zeros {conv}, regular n-gons {poly}")
        for b in bad[:5]:
            print("      NON-POLYGON:", b)
        ok &= conv > 0 and conv == poly
    print("   RESULT PART Z2:", "every converged zero on the sides is a regular n-gon" if ok else "see above")
    return ok


if __name__ == '__main__':
    a = part_V()
    b = part_J()
    c = part_Z2()
    sys.exit(0 if (a and b and c) else 1)

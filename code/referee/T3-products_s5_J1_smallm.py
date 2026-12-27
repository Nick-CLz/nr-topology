# What happens for J=1 and for m<8 ?
import numpy as np, sys
import sys as _s; _s.path.insert(0, "code/referee/T3-products_*")
from s4_proposition import coeffs, minval, kappa, cosmat
rng = np.random.default_rng(77)

print("---- J=1: scan zeta in (0,4], all m")
for m in list(range(1, 31)) + [40, 60, 100, 200, 400]:
    zs = np.concatenate([[1e-12, 1e-9, 1e-6, 1e-4], np.geomspace(1e-3, 4, 400)])
    vals = [minval(m, [z]) for z in zs]
    v = np.array([a for a, b in vals])
    i = v.argmin()
    neg = zs[v < 0]
    s = "negative for zeta in [%.3g, %.4g]" % (neg.min(), neg.max()) if len(neg) else "never negative"
    print("m=%3d: min normalised value %.6f (x 2m: %.4f) at zeta=%.4g theta/pi=%.4f ; %s" % (m, v[i], 2 * m * v[i], zs[i], vals[i][1] / np.pi, s))

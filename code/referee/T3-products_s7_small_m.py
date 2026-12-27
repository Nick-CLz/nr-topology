# J>=2 and m<8 (outside the hypothesis of the proposition): does the statement survive?
import numpy as np, sys
sys.path.insert(0, "code/referee/T3-products_*")
from s4_proposition import coeffs, minval, draw
from scipy.optimize import minimize
rng = np.random.default_rng(5)
import s4_proposition
s4_proposition.rng = np.random.default_rng(99)

for m in range(1, 9):
    for J in (2, 3, 4, 5, 6):
        best = (np.inf, None, None)
        for _ in range(1500):
            z = np.clip(draw(J), 1e-13, 4)
            v, th = minval(m, z)
            if v < best[0]:
                best = (v, th, z)
        # polish
        f = lambda p: minval(m, np.clip(4 / (1 + np.exp(-p)), 1e-13, 4))[0]
        p0 = -np.log(4 / np.clip(best[2], 1e-9, 3.999999) - 1)
        res = minimize(f, p0, method='Nelder-Mead', options=dict(maxiter=400, xatol=1e-6, fatol=1e-12))
        if res.fun < best[0]:
            z = np.clip(4 / (1 + np.exp(-res.x)), 1e-13, 4)
            v, th = minval(m, z)
            best = (v, th, z)
        print("m=%d J=%d min=%.8f theta/pi=%.4f zeta=%s" % (m, J, best[0], best[1] / np.pi, np.array2string(np.sort(best[2]), precision=3)))

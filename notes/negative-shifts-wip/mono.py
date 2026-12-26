import os, sys; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import mpmath as mp
from ing import bN
mp.mp.dps = 30
# where is bN not monotone in C, and how large is max_C bN(C;nu) * (2m-1)/v ?
for m in (5, 6, 29, 30):
    worst = (0, None); nonmono = []
    for nu_frac in [0, 0.01, 0.1, 0.3, 0.5, 0.7, 0.9, 0.97, 0.995, 0.9995]:
        nu = mp.mpf(m * m) * nu_frac; v = m * m - nu
        prev = None; dec = False; mx = 0
        for i in range(1, 400):
            C = mp.mpf(2) * i / 400; b = bN(C, m, nu)
            if prev is not None and b < prev: dec = True
            prev = b; r = b * (2 * m - 1) / v
            if r > mx: mx, argC = r, C
        if dec: nonmono.append(nu_frac)
        if mx > worst[0]: worst = (mx, (nu_frac, float(argC)))
    print(f'm={m}: max_C,nu of bN(2m-1)/v = {mp.nstr(worst[0], 8)} at (nu/m^2, C) = {worst[1]};  nu/m^2 with non-monotone bN: {nonmono}')

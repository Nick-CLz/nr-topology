#!/usr/bin/env python3
"""R12-cold-reader: numerical checks (30-40 digits, or double precision where stated) of statements in Sections 6-10 of paper/main.tex."""
import mpmath as mp, numpy as np, random
from math import factorial
random.seed(12)
mp.mp.dps = 40
def gam(m, k, l): return factorial(m)//(factorial(l)*factorial(l+k)*factorial(m-2*l-k))
def beta(m, k, C):                      # beta_k(C) = C g_k'/g_k
    num = den = mp.mpf(0)
    for l in range((m-k)//2+1):
        e = m-2*l-k; t = gam(m, k, l)*mp.mpf(C)**e; den += t; num += e*t
    return num/den
def ge(C, m, nu, par=0):                # (g, C g') for the even (0) / odd (1) solution of (40), |C|<2
    z = mp.mpf(C)**2/4; t = mp.mpf(1) if par == 0 else mp.mpf(C); g = t; dg = par*t; s = 0
    while True:
        t *= z*((m-par-2*s)**2-nu)/((2*s+1+par)*(2*s+2+par)); s += 1
        g += t; dg += (2*s+par)*t
        if abs(t) < mp.mpf(10)**(-38)*abs(g) and 2*s > m+5: return g, dg
def b(C, m, nu, par=0): g, d = ge(C, m, nu, par); return d/g
# --- Lemma 7.2 (Stieltjes representation), p real
def psi(y, kap, p): return mp.exp((p-kap)*y)*mp.hyp2f1(-p, kap-p, kap+1, mp.exp(-2*y))/mp.sinh(y)**p
def by(y, nu, p): return mp.diff(lambda t: mp.log(psi(t, mp.sqrt(nu), p)*mp.sinh(t)**p), y)
mp.mp.dps = 25; e = 0
for p, y, nu in ((mp.mpf(2), mp.mpf('0.5'), mp.mpf('1.5')), (mp.mpf('2.5'), mp.mpf(1), mp.mpf(0)), (mp.mpf(3), mp.mpf('0.8'), mp.mpf(4))):
    # |psi(y;i sqrt s)|^2 -> 4^p as s -> infinity, so the integrand (s = x^2) behaves like x^{-2}: substitute x = tan(phi)
    rho = lambda s: 4**p*mp.sqrt(s)/(mp.pi*(s+p*p)*abs(psi(y, mp.mpc(0, mp.sqrt(s)), p))**2)
    f = lambda q: (lambda x: rho(x*x)/(x*x+nu)*2*x/mp.cos(q)**2)(mp.tan(q))
    I = mp.quad(f, [mp.mpf(10)**(-20)]+[mp.pi/2*(1-mp.mpf(1)/2**j) for j in range(1, 13)]); tail = 2*4**p/mp.pi/4**p*(mp.pi/2/2**12)   # integrand -> 2/pi
    lhs, rhs = (p*p-nu)*(I+tail), by(y, nu, p); assert mp.isfinite(lhs) and mp.isfinite(rhs)
    print(f'Lemma 7.2: p={mp.nstr(p,3)} y={mp.nstr(y,3)} nu={mp.nstr(nu,3)}: integral {mp.nstr(lhs, 12)}, b {mp.nstr(rhs, 12)}'); e = max(e, abs(lhs-rhs))
assert e < 1e-3
print('Lemma 7.2: max error', mp.nstr(e, 3))
# --- closing sentence of Remark 6.3
for p in (10, 40, 160):
    y, k0 = mp.mpf('0.7'), mp.mpf('0.4'); chi = p*mp.coth(y)-by(y, (k0*p)**2, mp.mpf(p))
    print(f'Remark 6.3: p={p}: chi/(p sqrt(k0^2+1/sinh^2 y)) =', mp.nstr(chi/(p*mp.sqrt(k0**2+1/mp.sinh(y)**2)), 8))
mp.mp.dps = 40
# --- Lemma 9.5 and 9.6 at random points
worst = {}; disc = mp.mpf(0)
for _ in range(400):
    m = random.choice([2, 3, 5, 8, 14, 29, 50]); C = mp.mpf(random.uniform(0.02, 1.98)); nu = mp.mpf(random.choice([random.uniform(0, m*m*0.999), random.uniform(-3*m*m, 0)]))
    v = m*m-nu; r = 4/C**2-1; B = b(C, m, nu); h = mp.mpf(10)**(-12)
    db = mp.diff(lambda t: b(C, m, t), nu, h=mp.mpf(10)**(-10)); sig = -v*db/B
    dsig = mp.diff(lambda t: -(m*m-t)*mp.diff(lambda q: b(C, m, q), t, h=mp.mpf(10)**(-10))/b(C, m, t), nu, h=mp.mpf(10)**(-8))
    G0, G1 = ge(C, m, nu)[0], ge(C, m, nu, 1)[0]; diff = C*(1-C**2/4)**(mp.mpf(m)-0.5)/(G0*G1)      # b_o-b_e by Lemma 9.4(iv); direct subtraction loses all digits near C=2
    disc = max(disc, abs(b(C, m, nu, 1)-B-diff))
    T = {'(i)a': B, '(i)b': (v/(r+mp.mpf(2*m+1)/3)-B)/B, '(i)c': 1-r*B*B/v, '(ii)a': sig-0.5, '(ii)b': 1-sig, '(iii)': 3*v/(8*m+4)-(1/sig-1), '(iv)a': dsig, '(iv)b': sig*(1-sig)/v-dsig, '9.6a': diff, '9.6b': 1-diff}
    for k, x in T.items(): worst[k] = min(worst.get(k, mp.inf), x)
print('b_o-b_e directly and by Lemma 9.4(iv): largest discrepancy', mp.nstr(disc, 3)); assert disc < 1e-20
print('Lemma 9.5/9.6, smallest margins (all must be >0):', {k: mp.nstr(x, 3) for k, x in worst.items()})
# --- Section 9.2: smallest eigenvalue of T(C)
from scipy.linalg import toeplitz
def lam_min(n, C):
    m = n-1; mp.mp.dps = 20
    row = [1/m]+[float(beta(m, k, C)/(m*m-k*k)) for k in range(1, m)]
    return np.linalg.eigvalsh(toeplitz(row))[0]
print('n=30, C=0.745: smallest eigenvalue of T(C) =', lam_min(30, 0.745))
for n in (28, 29, 30):
    v = [(lam_min(n, C), C) for C in np.linspace(0.6, 0.9, 61)]; print(f'n={n}: min over 0.6<=C<=0.9:', min(v))
print('n=3..29: min over C in (0,2]:', min((lam_min(n, C), n, C) for n in range(3, 30) for C in np.linspace(0.02, 2, 60)))

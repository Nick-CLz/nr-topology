# The barrier functions used in the proof of Lemma 9.3(i): signs of R(b) on the intervals where they are used,
# limits of f at C->0, c*, and the identity T = m - kappa - k^2/W.
import numpy as np, sympy as sp
m, k, C = sp.symbols('m k C', positive=True)
rho = 4/C**2-1; W = sp.sqrt(k**2+4/C**2*(m**2-k**2)); K = (m**2-k**2)/(m+W)
# identity T = m-kappa-k^2/W, using (46): Delta = rho kappa^2+2 m kappa
R, X = sp.symbols('R X', positive=True)
T = m*(X+R*X)/(m+R*X); k2 = m**2-(R*X**2+2*m*X)
print("T - (m-kappa-k^2/W) =", sp.simplify(T-(m-X-k2/(m+R*X))))
# consequence for the barrier 4/3 kappa
print("(7/9)(4m-4)-(8/9)m x-(4/3)(m-x) at x=1:", sp.factor(sp.Rational(7,9)*(4*m-4)-sp.Rational(8,9)*m-sp.Rational(4,3)*(m-1)),
      " coefficient of x:", sp.factor(-sp.Rational(8,9)*m+sp.Rational(4,3)))
worst = {}
def upd(key, val, info):
    if key not in worst or val < worst[key][0]: worst[key] = (val, info)
grid = np.exp(np.linspace(np.log(1e-5), np.log(2-1e-9), 6000))
for mm in range(1, 121):
    for kk in range(mm):
        D = mm*mm-kk*kk; r = 4/grid**2-1; WW = np.sqrt(kk*kk+4/grid**2*D); x = D/(mm+WW)
        xd = (1+r)*x**2/(mm+r*x)
        assert np.all(xd <= x*(1+1e-12)) and np.all(x <= mm/2+1e-9) and np.all(x <= np.sqrt(D)*grid/2*(1+1e-12))
        TT = (1+r)*x-r*xd
        tag = '' if mm >= 4 else ' (m=%d)' % mm
        def Rc(b, bd): return r*bd-D+r*b*b+(2*mm-1-r)*b
        if (mm-kk) % 2:
            upd('odd : -R(kappa)/m'+tag, (-Rc(x, xd)/mm).min(), (mm, kk))
            upd('odd :  R(kappa+1)/m'+tag, (Rc(x+1, xd)/mm).min(), (mm, kk))
        else:
            b = x*np.tanh(x); bd = xd*(np.tanh(x)+x-x*np.tanh(x)**2)
            upd('even: -R(k tanh k)/(m*b)'+tag, (-Rc(b, bd)/(mm*b)).min(), (mm, kk))
            s = x <= 1
            upd('even:  R(4k/3)/m for kappa<=1'+tag, (Rc(4*x/3, 4*xd/3)[s]/mm).min(), (mm, kk))
            upd('even:  R(4k/3)/m - (4/9)(2m-7)/m'+tag, (Rc(4*x/3, 4*xd/3)[s]/mm).min()-4/9*(2*mm-7)/mm, (mm, kk))
            s = x >= 1
            if s.any(): upd('even:  R(k+1/3)/m for kappa>=1'+tag, (Rc(x+1/3, xd)[s]/mm).min(), (mm, kk))
            if s.any(): upd('even:  [R(k+1/3)-(m/6-1/3)]/m'+tag, ((Rc(x+1/3, xd)[s]-(mm/6-1/3))/mm).min(), (mm, kk))
            upd('even: kappa(2)-1 = Delta/(2m)-1'+tag, D/(2*mm)-1, (mm, kk))
        upd('min(m,(1+rho)kappa)-T, scaled'+tag, (np.minimum(mm, (1+r)*x)-TT).min()/mm, (mm, kk))
        upd('(m-kappa-T)/m'+tag, ((mm-x-TT)/mm).min(), (mm, kk))
for key in sorted(worst): print("%-50s min = % .6e at (m,k)=%s" % (key, *worst[key]))

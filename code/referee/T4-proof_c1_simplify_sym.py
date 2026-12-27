# symbolic verification of the proposed simpler barrier: e=2/(C+2)=1-kappa_0/m, b=kappa+-e, 0<C<2
import sympy as sp
C,m,x=sp.symbols('C m x',positive=True)
rho=4/C**2-1
kap=sp.Symbol('kappa',positive=True)
Delta=rho*kap**2+2*m*kap                    # eq:kappaeq defines Delta
kapdot=(1+rho)*kap**2/(m+rho*kap)           # eq:kappadot
# check kapdot from implicit differentiation: rhodot k^2+2 rho k kdot+2m kdot=0
rhodot=C*sp.diff(rho,C)
print('rhodot=-2(1+rho):',sp.simplify(rhodot+2*(1+rho)), ' kapdot ok:',sp.simplify(rhodot*kap**2+(2*rho*kap+2*m)*kapdot))
e=2/(C+2); edot=sp.simplify(C*sp.diff(e,C))
R=lambda b,bdot: rho*bdot-Delta+rho*b**2+(2*m-1-rho)*b
T=m*(1+rho)*kap/(m+rho*kap)
z=C/(C+2)                                    # kappa_0/m
print('R(kappa)+T =',sp.simplify(R(kap,kapdot)+T))
print('R(k+e) - [-T+(2m-1)e+2 rho e(k-z)] =',sp.simplify(R(kap+e,kapdot+edot)-(-T+(2*m-1)*e+2*rho*e*(kap-z))))
print('R(k-e) - [-T-(2m-1)e-2 rho e(k-1)] =',sp.simplify(R(kap-e,kapdot-edot)-(-T-(2*m-1)*e-2*rho*e*(kap-1))))
print('T at kappa=kappa_0=mz minus m e =',sp.simplify(T.subs(kap,m*z)-m*e))
print('dT/dkappa =',sp.factor(sp.diff(T,kap)))
print('rho*z-(1/z-2)=',sp.simplify(rho*z-(1/z-2)),'  1-e-z=',sp.simplify(1-e-z))
# kappa_0 = m C/(C+2): eq:kappaeq with x=0
print('kappa_0 eq:',sp.simplify(rho*(m*z)**2+2*m*(m*z)-m**2))
# final algebra: a+E=tau ; m^2a^2 + m E(2 m a+E) = m^2 tau^2-(m^2-m)E^2
a,E=sp.symbols('a E',positive=True)
print(sp.simplify(m**2*a**2+m*E*(2*m*a+E)-(m**2*(a+E)**2-(m**2-m)*E**2)))

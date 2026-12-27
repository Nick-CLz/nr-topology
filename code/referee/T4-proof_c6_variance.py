# checks of: 0<=betadot<=2 beta (variance of exponent <= 2 mean), of the identity (***), and of the two-line proof of |beta-kappa|<=2/(C+2) for C<=2
from fractions import Fraction as F
from math import factorial
import mpmath as mp
mp.mp.dps=40
def coeffs(m,k): # list of (exponent j, coefficient)
    return [(m-2*l-k,factorial(m)//(factorial(l)*factorial(l+k)*factorial(m-2*l-k))) for l in range((m-k)//2+1)]
worstlo=9;worsthi=-9;okid=True;okex=True
for m in list(range(1,16))+[20,30,45]:
    for k in range(0,m+1):
        co=coeffs(m,k)
        d=dict(co)
        # recursion used: (j+2) q_{j+2} = a_j q_j, a_j=((m-j)^2-k^2)/(4(j+1)) nonincreasing
        a=[]
        for j,q in sorted(co):
            aj=F((m-j)**2-k*k,4*(j+1)); a.append(aj)
            assert F(j+2)*d.get(j+2,0)==aj*q
        assert all(a[i]>=a[i+1] for i in range(len(a)-1))
        for num in (F(1,1000),F(1,50),F(1,7),F(1,2),F(1),F(3,2),F(19,10),F(2),F(5,2),F(4),F(10),F(200)):
            C=num
            w=[(j,q*C**j) for j,q in co]; s=sum(x for _,x in w)
            mu=sum(j*x for j,x in w)/s; v=sum(j*j*x for j,x in w)/s-mu*mu
            if not (0<=v<=2*mu): okex=False
            rho=4/C**2-1; Delta=m*m-k*k
            # Riccati identity: rho beta^2+2m beta-Delta=(1+rho)beta-rho betadot (exact rationals)
            if rho*mu*mu+2*m*mu-Delta!=(1+rho)*mu-rho*v: okid=False
            if C<=2 and k<m:
                Cf=mp.mpf(C.numerator)/C.denominator; muf=mp.mpf(mu.numerator)/mu.denominator
                W=mp.sqrt(k*k+4/Cf**2*Delta); kap=Delta/(m+W); z=Cf/(Cf+2); r=4/Cf**2-1
                assert kap>=z*mp.mpf(Delta)/m*(1-mp.mpf(10)**-30)
                assert z*(2*m+r*kap)>=mp.mpf(Delta)/m*(1-mp.mpf(10)**-30)>= muf*(1-mp.mpf(10)**-30)
                worstlo=min(worstlo,muf-kap); worsthi=max(worsthi,(muf-kap)-2/(Cf+2))
print('0<=betadot<=2beta exact:',okex,'  Riccati exact:',okid)
print('min beta-kappa on (0,2] =',mp.nstr(worstlo,8),'(>=-1/2)  max (beta-kappa)-2/(C+2) =',mp.nstr(worsthi,8),'(<=0; equality only for m=1,k=0)')

# ingredients for negative shifts, C in (0,2), zeta = 4/C^2-1, v = m^2-nu; betaN, betaD = log-derivatives (C d/dC) of the even / odd solution of
# (C^2-4)g'' + (1-2m)C g' + (m^2-nu) g = 0
import mpmath as mp, random
mp.mp.dps=40; random.seed(1)
def gN(C,m,nu):
    k=mp.sqrt(nu); return mp.hyp2f1(-(m+k)/2,-(m-k)/2,mp.mpf(1)/2,C*C/4)
def gD(C,m,nu):
    k=mp.sqrt(nu); return C*mp.hyp2f1((1-m-k)/2,(1-m+k)/2,mp.mpf(3)/2,C*C/4)
def bN(C,m,nu):
    k=mp.sqrt(nu); a,b=-(m+k)/2,-(m-k)/2; z=C*C/4
    return 2*z*a*b*2*mp.hyp2f1(a+1,b+1,mp.mpf(3)/2,z)/mp.hyp2f1(a,b,mp.mpf(1)/2,z)
def bD(C,m,nu):
    k=mp.sqrt(nu); a,b=(1-m-k)/2,(1-m+k)/2; z=C*C/4
    return 1+2*z*a*b*mp.mpf(2)/3*mp.hyp2f1(a+1,b+1,mp.mpf(5)/2,z)/mp.hyp2f1(a,b,mp.mpf(3)/2,z)
def coef(m,k): return [mp.mpf(mp.factorial(m))/(mp.factorial(l)*mp.factorial(l+k)*mp.factorial(m-2*l-k)) for l in range((m-k)//2+1)]
def beta(C,m,k):
    c=coef(m,k); return mp.fsum((m-2*l-k)*x*C**(m-2*l-k) for l,x in enumerate(c))/mp.fsum(x*C**(m-2*l-k) for l,x in enumerate(c))
if __name__=='__main__':
    e=0
    for m in (2,3,6,11,20):
        for k in range(m+1):
            for C in (mp.mpf('.03'),mp.mpf('.7'),mp.mpf('1.9')):
                f=bN if (m-k)%2==0 else bD; e=max(e,abs(f(C,m,k*k)-beta(C,m,k)))
    print('interpolation at integers, max error',mp.nstr(e,3))
    st=dict(a=mp.inf,emin=mp.inf,emax=-mp.inf,c=mp.inf,d=mp.inf,dl0=mp.inf,dl1=-mp.inf,ub=mp.inf)
    for t in range(500):
        m=random.choice([2,3,4,5,8,13,29,60,150]); C=2*mp.mpf(random.choice([random.random(),random.random()/m,1-random.random()/m])); nu=m*m*mp.mpf(random.choice([random.random(),random.random()**4,1-random.random()**3/m]))
        v=m*m-nu; z=4/C**2-1; b=bN(C,m,nu); lb=lambda n_: mp.log(bN(C,m,n_)); h=-mp.diff(lb,nu); hn=-mp.diff(lb,nu,2); e=v*h
        st['a']=min(st['a'],(v-z*b*b-m*b)/v); st['emin']=min(st['emin'],e); st['emax']=max(st['emax'],e)
        st['c']=min(st['c'],(hn-h/v)*v*v); st['d']=min(st['d'],(h*(2/v-h)-hn)*v*v); st['ub']=min(st['ub'],v/(z+mp.mpf(2*m+1)/3)/b-1)
        if nu<=(m-1)**2: dl=bD(C,m,nu)-b; st['dl0']=min(st['dl0'],dl); st['dl1']=max(st['dl1'],dl)
    for k,s in dict(a='(v - zeta b^2 - m b)/v > 0, min',emin='e = -v d_nu log b, min (claim >= 1/2)',emax='e max (claim <= 1)',c='v^2 (h_nu - h/v) >= 0, min',d='v^2 (h(2/v-h) - h_nu) >= 0, min',ub='v/(zeta+(2m+1)/3)/b - 1 >= 0, min',dl0='bD-bN min (claim > 0)',dl1='bD-bN max (claim <= 1)').items(): print(f'{s}: {mp.nstr(st[k],6)}')

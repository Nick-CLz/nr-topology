# Lemma 9.3, Cor 9.4, Prop 9.7 (numerically), with exact integers for g_k
import mpmath as mp, random, itertools
from math import factorial
mp.mp.dps=30
random.seed(7)
def beta(m,k,C):
    a=[(factorial(m)//(factorial(l)*factorial(l+k)*factorial(m-2*l-k)),m-2*l-k) for l in range((m-k)//2+1)]
    g=sum(c*C**e for c,e in a); d=sum(c*e*C**e for c,e in a)
    return d/g
def kap(m,k,C):
    W=mp.sqrt(k*k+4/C**2*(m*m-k*k)); return (m*m-k*k)/(m+W)
mn=[9,9,9,9,9,9]
for m in list(range(3,30))+[60,100]:
    for k in range(m):
        for C in [mp.mpf(x) for x in ('0.001','0.01','0.1','0.3','0.7','1','1.3','1.7','1.9','2')]:
            b=beta(m,k,C);kk=kap(m,k,C)
            if m>=4:
                if (m-k)%2: mn[0]=min(mn[0],b-kk); mn[1]=min(mn[1],kk+1-b)
                else: mn[2]=min(mn[2],mp.mpf(1)/3-abs(b-kk))
        for C in [mp.mpf(x) for x in ('2','2.01','2.2','2.5','3','3.5','4')]:
            b=beta(m,k,C);kk=kap(m,k,C)
            mn[3]=min(mn[3],(b-kk)/kk); mn[4]=min(mn[4],((1+mp.mpf(1)/(2*m-3))*kk-b)/kk)
print('Lemma 9.3 margins',[mp.nstr(x,6) for x in mn])
# Prop 9.7 for m from 4 (information) 
def S(m,zs,th):
    n=m+1
    p=[mp.mpf(1)]*(m+1)
    for z in zs: p=[p[k]*kap(m,k,z) for k in range(m+1)]
    return (p[0]+2*sum((1-mp.mpf(k)/n)*p[k]*mp.cos(k*th) for k in range(1,m+1)))/p[0]
for m in [2,3,4,5,6,7,8,9,12,20]:
    w=(9,)
    for zs in [(1e-4,1e-4),(1e-4,4),(4,4),(1,1),(2,2),(0.5,3),(1e-4,1e-4,1e-4),(4,4,4),(0.3,0.3),(1e-3,2)]:
        for i in range(0,61):
            v=S(m,[mp.mpf(z) for z in zs],mp.pi*i/60)
            if v<w[0]: w=(v,zs,i)
    print('m',m,mp.nstr(w[0],6),w[1],w[2])
# J=1 for information
for m in [4,8,9,12,20,41]:
    w=(9,)
    for z in [1e-4,1e-2,0.1,0.5,1,2,4]:
        for i in range(0,121):
            v=S(m,[mp.mpf(z)],mp.pi*i/120)
            if v<w[0]: w=(v,z,i)
    print('J=1 m',m,mp.nstr(w[0],6),w[1],w[2])

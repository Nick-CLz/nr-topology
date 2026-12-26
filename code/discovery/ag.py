exec(open('beta.py').read().split("for typ,sv in (('A',solveA)")[0])
# Jacobi P_k^{(a,0)}(cos theta) as polynomial in t=(1-cos theta)/2=1-z : (a+1)_k/k! 2F1(-k,k+a+1;a+1;t)
def P(k,a):
    a=F(a); c=rf(a+1,k)/fact(k)
    return [c*rf(F(-k),s)*rf(k+a+1,s)/(rf(a+1,s)*fact(s)) for s in range(k+1)]
def toT(p):  # polynomial in z -> polynomial in t=1-z
    r=[F(0)]
    q=[F(1)]
    for c in p:
        r=padd(r,q,c); q=pmul(q,[F(1),F(-1)])
    return r
def expand(t,basis):
    t=t[:]; N=len(t)-1; b=[F(0)]*(N+1)
    for i in range(N,-1,-1):
        g=basis(i); b[i]=t[i]/g[i]
        for s,v in enumerate(g): t[s]-=b[i]*v
    return b
def AG(a):
    def f(i):
        r=[F(0)]*(i+1)
        for k in range(i+1): r=padd(r,P(k,a))
        return r
    return f
if __name__=='__main__':
    print("T_N in powers of t=sin^2(theta/2):")
    for lam in (1,2,3):
        for N in (1,2,3,4,5): print(lam,N,[fac(v) for v in toT(T(N,lam))])
    for name,al in (('lam',lambda l:F(l)),('lam-1',lambda l:F(l)-1),('lam+1',lambda l:F(l)+1),('2lam',lambda l:F(2*l)),('2lam-1',lambda l:F(2*l-1)),('2lam-2',lambda l:F(2*l-2)),('lam-1/2',lambda l:F(2*l-1,2))):
        print('=== expansion of T_N in Jacobi P_k^{(a,0)}, a=',name)
        for lam in (2,3,4):
            for N in (2,3,4,5):
                print(lam,N,'P:',[fac(v) for v in expand(toT(T(N,lam)),lambda i:P(i,al(lam)))],' AG:',[fac(v) for v in expand(toT(T(N,lam)),AG(al(lam)))])

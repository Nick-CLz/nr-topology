import sympy as sp, sys
L=sp.symbols('L')  # lambda
z=sp.symbols('z')
def rf(a,n):
    r=sp.Integer(1)
    for i in range(n): r*=(a+i)
    return r
def T(N):
    # cos(k theta), cos theta=2z-1
    ch=[sp.Integer(1),2*z-1]
    for k in range(2,N+1): ch.append(sp.expand(2*(2*z-1)*ch[-1]-ch[-2]))
    r=0
    for k in range(N+1):
        c=rf(L+1,N-k)*rf(L,N+k)/(sp.factorial(N-k)*sp.factorial(N+k))*(1 if k==0 else 2)
        r+=c*ch[k]
    return [sp.together(sp.expand(sp.Poly(sp.expand(r),z).coeff_monomial(z**i))) for i in range(N+1)]
def geg2(i,l):
    x=sp.symbols('x'); c=0
    for s in range(i//2+1): c+=(-1)**s*rf(l,i-s)/(sp.factorial(s)*sp.factorial(i-2*s))*(2*x)**(i-2*s)
    p=sp.Poly(sp.expand(c**2),x)
    return [p.coeff_monomial(x**(2*s)) for s in range(i+1)]
mu=(L+1)/2
Nmax=int(sys.argv[1])
for N in range(1,Nmax+1):
    t=T(N); b=[0]*(N+1)
    for i in range(N,-1,-1):
        g=geg2(i,mu); b[i]=sp.factor(sp.cancel(sp.together(t[i]/g[i])))
        for s,v in enumerate(g): t[s]=sp.cancel(sp.together(t[s]-b[i]*v))
    print("N=",N)
    for p in range(N+1): print("   beta_{N-%d} ="%p, b[N-p])
    sys.stdout.flush()

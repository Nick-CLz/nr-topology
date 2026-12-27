# explore: A(1-cos)q + B sin q' - E(1-cos) q'' = sum b_k (1-cos (k+1)t); at a minimum q'=0,q''>=0
import sympy as sp
A,B,E,k,N,m=sp.symbols('A B E k N m')
r1=(N-k)*(m+k+1)/((m+1-k)*(N+k+1)); r2=r1.subs(k,k+1)
b=(A-B*k+E*k**2)-2*(A+E*(k+1)**2)*r1+(A+B*(k+2)+E*(k+2)**2)*r1*r2
den=(m-k)*(m+1-k)*(N+k+1)*(N+k+2)
num=sp.factor(sp.simplify(b*den))
num=sp.expand(num)
c0=sp.factor(num.subs(k,0)); print("k=0:",c0)
solA=sp.solve(c0,A)[0]; print("A from b_0=0:",sp.factor(solA))
n1=sp.factor(num.subs(A,solA)); print("num:",n1)
for e in [0,1,sp.Rational(1,2),-1]:
    print("E=",e,"B=m-N:",sp.factor(n1.subs({E:e,B:m-N})))
# find E/B s.t. extra factor (k+1) or (2k+1)... appears
p=sp.Poly(sp.expand(sp.cancel(n1/k)),k)
for root in (-1,-2,sp.Rational(-1,2),sp.Rational(-3,2)):
    v=sp.factor(p.eval(root)); print("root",root,":",v)

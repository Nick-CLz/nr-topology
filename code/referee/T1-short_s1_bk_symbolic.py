# Lemma 7.5(iv): symbolic verification of the ratios, of b_k and of R (my own derivation)
import sympy as sp
j,k,l,D=sp.symbols('j k l D')
m=j+k+l
# general ratio q_{k+1}/q_k derived by hand from q_k=(m+1-k)*(m-k)!/(m-k-j)!*(m+k)!/(m+k-j)!
rho=lambda K:(m-K-j)*(m+K+1)/((m+1-K)*(m+K+1-j))
r1=sp.factor(rho(k)); r2=sp.factor(rho(k+1))
r1p=l*(l+j+2*k+1)/((l+j+1)*(l+2*k+1))
r2p=(l-1)*(l+j+2*k+2)/((l+j)*(l+2*k+2))
print("ratio1 ok",sp.simplify(r1-r1p)==0,"ratio2 ok",sp.simplify(r2-r2p)==0)
DD=(m-j)*(m+2)
print("D ok",sp.expand(DD-(k+l)*(j+k+l+2))==0)
b=(DD-j*k)-2*DD*r1p+(DD+j*(k+2))*r1p*r2p
R=j*(2*k**3+7*k**2+k*l+7*k+l**2+2)+2*k**3+7*k**2+k*l**2+7*k+l**3+2
bp=2*j*k*R/((l+j)*(l+j+1)*(l+2*k+1)*(l+2*k+2))
num=sp.numer(sp.together(b-bp))
print("b_k formula ok:",sp.expand(num)==0)
print("factor b/q_k:",sp.factor(sp.together(b)))
# minimality/uniqueness of D : which D makes b_0=0 ?
b0=(D)-2*D*r1p.subs(k,0)+(D+2*j)*(r1p*r2p).subs(k,0)
print("D from b_0=0:",sp.factor(sp.solve(sp.numer(sp.together(b0)),D)[0]), " = l*(l+j+2):",sp.simplify(sp.solve(sp.numer(sp.together(b0)),D)[0]-l*(l+j+2))==0)

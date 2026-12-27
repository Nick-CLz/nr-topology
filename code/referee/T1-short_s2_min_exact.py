# Lemma 7.5(iv): exact integer check of (eq:minimum) coefficient by coefficient, and of b_k>=0, for all m<=60, 0<=j<=m, 0<=k<=m
from fractions import Fraction as F
def P(m,j,k):
    r=1
    for i in range(j): r*=((m-i)**2-k*k)
    return r
bad=0; cnt=0; special=0
for m in range(1,61):
    for j in range(0,m+1):
        q=[(m+1-k)*P(m,j,k) for k in range(m+1)]+[0,0]
        for k in range(m+1):
            if k<=m-j: assert q[k]>0
            else: assert q[k]==0
        if j==m:
            assert q[0]>0 and all(x==0 for x in q[1:]); continue
        D=(m-j)*(m+2)
        b=[(D-j*k)*q[k]-2*D*q[k+1]+(D+j*(k+2))*q[k+2] for k in range(m+1)]
        # Fourier coefficients of lhs, computed from scratch by multiplying Laurent polynomials (dict)
        Q={k:q[abs(k)] for k in range(-m,m+1)}
        # 2*(1-cos)=2-e-e^-1 ; sin*q' : sin=(e-e^-1)/(2i), q'=sum i k q_k e^{ik}
        L={}
        for k,v in Q.items():
            L[k]=L.get(k,0)+2*D*v
            L[k+1]=L.get(k+1,0)-D*v
            L[k-1]=L.get(k-1,0)-D*v
            # 2*j*sin*q' : j*(e-e^-1)*k*v
            L[k+1]=L.get(k+1,0)+j*k*v
            L[k-1]=L.get(k-1,0)-j*k*v
        Rr={0:0}
        for k in range(m+1):
            Rr[0]+=2*b[k]
            for s in (k+1,-(k+1)): Rr[s]=Rr.get(s,0)-b[k]
        keys=set(L)|set(Rr)
        if any(L.get(s,0)!=Rr.get(s,0) for s in keys): bad+=1; print("identity fails",m,j)
        for k in range(m+1):
            cnt+=1
            if b[k]<0: bad+=1; print("neg b",m,j,k)
            if k>m-j: assert b[k]==0; special+=1
            elif j==0 and k==m: assert b[k]==D*q[m]>0; special+=1
            else:
                l=m-j-k; assert l>=0 and l+j>=1
                assert F(q[k+1])==F(l*(l+j+2*k+1),(l+j+1)*(l+2*k+1))*q[k]
                assert F(q[k+2])==F((l-1)*(l+j+2*k+2),(l+j)*(l+2*k+2))*q[k+1]
                R=j*(2*k**3+7*k**2+k*l+7*k+l**2+2)+2*k**3+7*k**2+k*l**2+7*k+l**3+2
                assert D==(k+l)*(j+k+l+2)
                assert F(2*j*k*R*q[k],(l+j)*(l+j+1)*(l+2*k+1)*(l+2*k+2))==b[k]
                assert (b[k]==0)==(j*k==0)
print("triples",cnt,"special",special,"bad",bad)

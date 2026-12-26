# coefficients of L(nu)=log h(y1;nu)-log h(y2;nu) in powers of u=m^2-nu by truncated power series (60 digits)
from mpmath import mp, mpf, exp, log, binomial, nstr
mp.dps=80
J=24
def mul(a,b):
    r=[mpf(0)]*(J+1)
    for i,x in enumerate(a):
        if x:
            for k in range(J+1-i): r[i+k]+=x*b[k]
    return r
def inv(a):
    r=[1/a[0]]
    for i in range(1,J+1): r.append(-sum(a[k]*r[i-k] for k in range(1,i+1))/a[0])
    return r
def logs(a):
    # log of series with a[0]>0
    d=[(i+1)*a[i+1] for i in range(J)]+[mpf(0)]
    q=mul(d,inv(a)); return [log(a[0])]+[q[i]/(i+1) for i in range(J)]
def musr(m):
    # sqrt(m^2-u)
    r=[mpf(m)]
    for i in range(1,J+1): r.append(r[-1]*(mpf(1)/2-(i-1))/i*(-1)/mpf(m*m))
    return r
def logh(m,y):
    mu=musr(m); x=exp(-2*y)
    term=[mpf(1)]+[mpf(0)]*J; tot=term[:]
    for b in range(m):
        num=mu[:]; num[0]+=b-m
        den=mu[:]; den[0]+=b+1
        term=mul(mul(term,num),inv(den)); term=[t*mpf(b-m)/(b+1)*x for t in term]
        tot=[p+q for p,q in zip(tot,term)]
    l=logs(tot)
    l=[l[i]-mu[i]*y for i in range(J+1)]; l[0]+=m*y
    return l
worst=None
for m in (2,3,4,5,8,13,20,30):
    for (y1,y2) in ((1,0),('0.3','0.1'),(3,1),(2,'1.9'),(5,'0.01'),('0.05','0.0')):
        a=logh(m,mpf(y1)); b=logh(m,mpf(y2))
        c=[(p-q)*mpf(m*m)**i for i,(p,q) in enumerate(zip(a,b))]
        mn=min(c[1:]); r=min(c[i]/c[1] for i in range(1,J+1))
        if mn<=0: print("NONPOSITIVE",m,y1,y2,[nstr(v,5) for v in c[:8]])
        worst=min(worst,mn) if worst is not None else mn
    print("m=%d last pair: "%m,[nstr(v,5) for v in c[:7]])
print("smallest coefficient (scaled) over all cases:",nstr(worst,5))

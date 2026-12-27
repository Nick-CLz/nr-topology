# compares the vectors of NRConjecture/ExamplesData.lean with code/degree_examples.json, and re-evaluates the check of the Lean file with Python integers
import json, re
from fractions import Fraction as Q
P=''
d=json.load(open(P+'code/degree_examples.json')); U=d['unit']; ex={(e['N'],e['order']):e for e in d['examples']}
s=open(P+'lean/NRConjecture/ExamplesData.lean').read()
th=re.findall(r'theorem examples_good_(\d+)_(\d+) : ExamplesGood (\d+) (\d+) := ⟨(\d+), (\d+), \[([^\]]*)\],\s*\[(.*?)\],\s*\[([^\]]*)\],\s*by decide \+kernel⟩', s, flags=re.S)
print('theorems parsed', len(th), 'examples in json', len(ex))
S=2**20
mxdiff=0; adiff=0; bad=[]; freeidx=set(); bits=0
orders={}
for a,b,m,N,mu,lo,neg,pairs,ps in th:
    assert a==m and b==N
    m=int(m);N=int(N);mu=int(mu);lo=int(lo)
    neg=[int(t) for t in neg.replace('\n',' ').split(',') if t.strip()]
    pairs=[tuple(int(t) for t in q.split(',')) for q in re.findall(r'\(([^)]*)\)',pairs)]
    ps=[int(t) for t in ps.replace('\n',' ').split(',') if t.strip()]
    e=ex[(N,m)]; orders[(N,m)]=m
    ok = e['order']==m and e['positive'][0]==mu and len(pairs)==len(e['pairs']) and len(ps)==m and (len(neg)==(0 if e['negative'] is None else 1)) and mu+len(neg)+2*len(pairs)==N
    if not ok: bad.append((N,'shape'))
    adiff=max(adiff, abs(lo/S - e['positive'][1]/U))
    if neg: mxdiff=max(mxdiff, abs(neg[0]-S*e['negative']/U))
    # pairs of the paper: -r (U +- iT)^2/(U^2+T^2), r=R/U
    ref=[]
    for R,T in e['pairs']:
        r=Q(R,U); den=U*U+T*T
        ref.append((float(-r*(U*U-T*T)/den*S), float(abs(r*2*U*T/den)*S)))
    lst=list(ref)
    for (u,v) in pairs:
        j=min(range(len(lst)),key=lambda i:(lst[i][0]-u)**2+(lst[i][1]-v)**2)
        dist=max(abs(lst[j][0]-u),abs(lst[j][1]-v)); mxdiff=max(mxdiff,dist); lst.pop(j)
    # the check itself, with exact integers: S(m,0)<=0 at lo, >=0 at lo+1 ; the sign conditions for 1<=k<=m-1
    def powsum(k,p,A):
        # contribution of all coordinates except a, exact integers
        t=0
        for r in neg: t+= (-r)**k * r**(2*p)
        for i,(u,v) in enumerate(pairs):
            t+= tr[i][k]*(u*u+v*v)**p
        return t
    tr=[]
    for u,v in pairs:
        q=u*u+v*v; x=[2,2*u]
        for k in range(2,m+1): x.append(2*u*x[-1]-q*x[-2])
        tr.append(x)
    base=powsum(m,0,0)
    if not (base+mu*lo**m<=0<=base+mu*(lo+1)**m): bad.append((N,'a'))
    for k in range(1,m):
        p=ps[k-1]
        if k+p>m: bad.append((N,k,'deg')); continue
        s0=powsum(k,0,0); sp=powsum(k,p,0)
        bits=max(bits,abs(sp).bit_length())
        c1 = s0+mu*lo**k>0 and sp+mu*(lo+1)**(k+2*p)<0
        c2 = s0+mu*(lo+1)**k<0 and sp+mu*lo**(k+2*p)>0
        if not(c1 or c2): bad.append((N,k,'sign'))
A=sorted(N for (N,m) in orders if m==N-1); B=sorted(N for (N,m) in orders if m==N)
print('order N-1: N =',A[0],'..',A[-1],'count',len(A),A==list(range(A[0],A[-1]+1)),'| order N: N =',B[0],'..',B[-1],'count',len(B),B==list(range(B[0],B[-1]+1)),'| total',len(orders))
print('max difference of the coordinates (without a), in units of 2^-20:',mxdiff,'; max |a - a_paper|:',adiff)
print('largest number of bits:',bits)
print('problems:',bad[:20])

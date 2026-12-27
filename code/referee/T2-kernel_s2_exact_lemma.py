# Exact certification of Lemma 9.3 for given m and all k, independent of the proof in the paper.
# With y=C^2, g_k = C^eps G(y), eps=(m-k) mod 2, beta = eps + 2 y G'/G.
# q(t) = rho t^2 + 2 m t - Delta, rho=(4-y)/y; kappa = the root with q increasing there.
#  0<y<=4 (rho>=0): for t>=0:  kappa<=t  <=> q(t)>=0.
#  4<=y<=16 (rho in [-3/4,0]): for 0<=t<=m (< m/|rho|):  kappa<=t <=> q(t)>=0.
# All claims become sign conditions for integer polynomials in y; they are certified by Bernstein coefficients
# with subdivision (exact integers), or a rational point with the wrong sign is reported.
import sys
from fractions import Fraction as F
from math import factorial, comb, lcm

def padd(a, b):
    n = max(len(a), len(b)); return [(a[i] if i < len(a) else 0)+(b[i] if i < len(b) else 0) for i in range(n)]
def pmul(a, b):
    r = [0]*(len(a)+len(b)-1)
    for i, x in enumerate(a):
        if x:
            for j, z in enumerate(b): r[i+j] += x*z
    return r
def pscal(c, a): return [c*x for x in a]
def pev(a, y):
    s = F(0)
    for c in reversed(a): s = s*y + c
    return s

def Gpoly(m, k):
    N = (m-k)//2
    # g_k = sum_l gamma C^{m-2l-k};  exponent = eps + 2 i, i = N-l
    return [factorial(m)//(factorial(N-i)*factorial(N-i+k)*factorial(m-2*(N-i)-k)) for i in range(N+1)]

def bern(p, a, b):
    """Bernstein coefficients (scaled to integers, common positive factor) of p on [a,b]"""
    d = len(p)-1
    # q(t)=p(a+(b-a)t)
    q = [F(0)]
    for c in reversed(p):
        q = padd([x*a for x in q]+[0], [F(0)]+[x*(b-a) for x in q])
        q[0] += c
    q = q[:d+1]
    B = [sum(F(comb(j, i), comb(d, i))*q[i] for i in range(j+1)) for j in range(d+1)]
    L = 1
    for x in B: L = lcm(L, x.denominator)
    return [int(x*L) for x in B]

def split(B):
    d = len(B)-1
    row = B[:]; left = [row[0] << d]; right = [row[-1] << d]
    for s in range(1, d+1):
        row = [row[i]+row[i+1] for i in range(len(row)-1)]
        left.append(row[0] << (d-s)); right.append(row[-1] << (d-s))
    right.reverse()
    return left, right

def nonneg(p, a, b, depth=40):
    """True if p>=0 on [a,b] is certified; otherwise a rational witness with p<0, or None"""
    while len(p) > 1 and p[-1] == 0: p = p[:-1]
    if a == 0:
        while p and p[0] == 0: p = p[1:]
        if not p: return True
    st = [(bern(p, F(a), F(b)), F(a), F(b), 0)]
    while st:
        B, l, r, dep = st.pop()
        if min(B) >= 0: continue
        if B[0] < 0: return l
        if B[-1] < 0: return r
        if dep > depth: return None
        L, R = split(B); mid = (l+r)/2
        st.append((L, l, mid, dep+1)); st.append((R, mid, r, dep+1))
    return True

def q_poly(m, k, G, shift, lam=F(1)):
    """integer multiple (positive) of y*G^2*q((beta+shift)/lam)"""
    eps = (m-k) % 2; D = m*m-k*k
    dG = [i*G[i] for i in range(1, len(G))] or [0]
    s = F(shift)
    # (beta+shift) G = (eps+shift) G + 2 y G'
    N = padd([ (eps+s)*x for x in G ], [0]+[2*x for x in dG])
    p = padd(padd(pmul([4, -1], pmul(N, N)), pscal(2*m*lam, [0]+pmul(N, G))), pscal(-D*lam*lam, [0]+pmul(G, G)))
    L = 1
    for x in p: L = lcm(L, F(x).denominator)
    return [int(x*L) for x in p], N

def neg(p): return [-x for x in p]

def test(m, k, verbose=False):
    """returns dict claim -> result"""
    res = {}
    G = Gpoly(m, k); eps = (m-k) % 2
    if k == m: return {'trivial': True}
    A0, _ = q_poly(m, k, G, 0)
    if eps == 1:
        res['i: kappa<=beta'] = nonneg(A0, 0, 4)
        B1, _ = q_poly(m, k, G, -1)                 # beta-1 >= 0 always
        res['i: beta<=kappa+1'] = nonneg(neg(B1), 0, 4)
    else:
        E1, _ = q_poly(m, k, G, F(1, 3))
        res['i: kappa-1/3<=beta'] = nonneg(E1, 0, 4)
        E2, N = q_poly(m, k, G, -F(1, 3))
        # beta is nondecreasing in y; bracket the point where beta=1/3 from below
        lo, hi = F(0), F(4)
        assert pev(N, F(4)) > 0
        for _ in range(40):
            mid = (lo+hi)/2
            if pev(N, mid) > 0: hi = mid
            else: lo = mid
        # on (0,lo] beta<=1/3<=kappa+1/3; on [lo,4] it is enough that E2<=0
        res['i: beta<=kappa+1/3'] = nonneg(neg(E2), lo, 4)
    res['ii: kappa<=beta'] = nonneg(A0, 4, 16)
    if m >= 2:
        lam = F(2*m-2, 2*m-3)
        U, _ = q_poly(m, k, G, 0, lam)
        res['ii: beta<=(1+1/(2m-3))kappa'] = nonneg(neg(U), 4, 16)
    return res

if __name__ == '__main__':
    m0, m1 = int(sys.argv[1]), int(sys.argv[2])
    tot = 0; bad = []
    for m in range(m0, m1+1):
        for k in range(m+1):
            for name, v in test(m, k).items():
                tot += 1
                if v is not True: bad.append((m, k, name, v))
    print("m=%d..%d: %d inequalities tested, not certified: %d" % (m0, m1, tot, len(bad)))
    for b in bad[:20]: print("   ", b)

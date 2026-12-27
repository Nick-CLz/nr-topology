# L6-sceptic, script 5: for n = 60 part (ii) of Theorem thm:limits REMAINS TRUE with the degree bound
# deg g_k <= n-1-k.  Certificate in interval arithmetic (mpmath.iv).
#
# Configuration, symmetric about the real axis: 24 coordinates equal to R_0, and 18 pairs R_j e^{+-i PHI_j}.
# For exponents e = k, k+2, ..., 2m-k (m = 59) let  M_k(e) = sum_i |x_i|^e cos(k arg x_i)  (the sums are real).
# E_k(x) = sum_l c_{k,l} M_k(k+2l) for g_k(tau) = sum_l c_{k,l} tau^l, 0 <= l <= m-k.
#  (a) for k = 1,...,58 there are exponents with M_k > 0 and with M_k < 0, for every value of one parameter
#      p = R_10 in a small interval  =>  positive coefficients c_{k,l} (all l) with E_k(x) = 0;
#  (b) M_59(59) changes sign on this interval  =>  E_59(x) = 0 for some p in it, with g_59 = 1.
# By the lifting x_i -> all d-th roots of x_i the statement follows for every multiple of 60.
import mpmath as mp
from mpmath import iv
mp.mp.dps = 50; iv.dps = 40
n, m = 60, 59
R = "0.81612582 0.94908117 0.97054033 0.98014509 0.98470661 0.98784758 0.99104739 0.99315604 0.99349431 0.99389653 0.99470593 0.99511546 0.99560867 0.99616008 0.99652489 0.99719727 0.99881350 0.99983756 1.00000000".split()
PHI = "0 82.294739 87.139871 92.128253 97.381580 102.860060 108.398483 113.924162 119.521080 125.239738 130.956527 136.697055 142.469390 148.244798 154.030392 159.866595 165.663834 171.383465 177.123278".split()   # degrees
MU = [24] + [2]*18
assert sum(MU) == n
J0 = 10; DEL = "0.000004"
def M(k, e, r, cosk): return sum(mu*(ri**e)*c for mu, ri, c in zip(MU, r, cosk))
ivR = [iv.mpf(a) for a in R]; ivc = {k: [iv.cos(iv.pi*k*iv.mpf(p)/180) for p in PHI] for k in range(1, n)}
lo, hi = iv.mpf(R[J0])-iv.mpf(DEL), iv.mpf(R[J0])+iv.mpf(DEL)
rl, rh = list(ivR), list(ivR); rl[J0] = lo; rh[J0] = hi
Fl, Fh = M(m, m, rl, ivc[m]), M(m, m, rh, ivc[m])
sgn = lambda I: 1 if I.a > 0 else (-1 if I.b < 0 else 0)
print("(b) M_59(59) at the two ends of the interval:", mp.nstr(mp.mpf(Fl.a), 6), mp.nstr(mp.mpf(Fh.a), 6), " signs", sgn(Fl), sgn(Fh))
assert sgn(Fl)*sgn(Fh) == -1
ra = list(ivR); ra[J0] = iv.mpf([lo.a, hi.b])
worst = None; choice = {}
for k in range(1, m):
    pos = neg = None
    for e in range(k, 2*m-k+1, 2):
        I = M(k, e, ra, ivc[k]); W = sum(mu*mp.mpf(r)**e for mu, r in zip(MU, R))
        if I.a > 0 and (pos is None or mp.mpf(I.a)/W > pos[0]): pos = (mp.mpf(I.a)/W, e)
        if I.b < 0 and (neg is None or -mp.mpf(I.b)/W > neg[0]): neg = (-mp.mpf(I.b)/W, e)
    assert pos and neg, k
    choice[k] = (pos[1], neg[1]); w = min(pos[0], neg[0]); worst = w if worst is None else min(worst, w)
print("(a) strict sign changes for all k=1..58 on the whole interval; smallest normalised margin:", mp.nstr(worst, 4))
print("    exponents used (k: e+, e-):", {k: choice[k] for k in (1, 2, 3, 10, 30, 50, 56, 57, 58)})

# direct check: solve for p, build polynomials with positive coefficients, evaluate E_k on the 60 complex numbers
f = lambda p: sum(mu*(p if j == J0 else mp.mpf(r))**m*mp.cos(mp.pi*m*mp.mpf(a)/180) for j, (mu, r, a) in enumerate(zip(MU, R, PHI)))
a, b = mp.mpf(R[J0])-mp.mpf(DEL), mp.mpf(R[J0])+mp.mpf(DEL)
for _ in range(180):
    c = (a+b)/2
    if f(a)*f(c) <= 0: b = c
    else: a = c
p = (a+b)/2; r = [mp.mpf(z) for z in R]; r[J0] = p
xs = [r[0]]*24 + [r[j]*mp.expj(s*mp.pi*mp.mpf(PHI[j])/180) for j in range(1, 19) for s in (1, -1)]
assert len(xs) == n
maxres = 0; mincoef = mp.inf; ratio = 0
for k in range(1, n):
    if k == m: c = [mp.mpf(1)]
    else:
        ex = list(range(k, 2*m-k+1, 2)); V = [M(k, e, r, [mp.cos(mp.pi*k*mp.mpf(q)/180) for q in PHI]) for e in ex]
        eta = mp.mpf(1)/1000; c = [eta]*len(ex); S = eta*sum(V)
        ip, im_ = ex.index(choice[k][0]), ex.index(choice[k][1])
        c[ip] += 1; c[im_] += 1; S += V[ip]+V[im_]
        if S > 0: c[im_] += -S/V[im_]
        else: c[ip] += -S/V[ip]
        assert len(c)-1 == n-1-k and min(c) > 0
        mincoef = min(mincoef, min(c)/max(c))
    val = mp.fsum(x**k*mp.polyval(c[::-1], abs(x)**2) for x in xs)
    size = mp.fsum(abs(x)**k*mp.polyval(c[::-1], abs(x)**2) for x in xs)
    maxres = max(maxres, abs(val)/size)
print("direct evaluation: deg g_k = n-1-k, all coefficients positive, max_k |E_k(x)|/sum|terms| =", mp.nstr(maxres, 3))
print("moduli of the coordinates range from", mp.nstr(min(r), 6), "to", mp.nstr(max(r), 6), "=> x is not a regular 60-gon")
# lifting to n = 60 d (check for d = 2): x_i -> all square roots, G_{2k'}(tau) = g_{k'}(tau^2), degree 2(n'-1-k') <= n-1-2k'
d = 2; print("lifting d=2: degree bound holds:", all(d*(n-1-kk) <= d*n-1-d*kk for kk in range(1, n)))

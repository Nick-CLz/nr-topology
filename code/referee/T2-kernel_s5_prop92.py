# Proposition 9.2: (i) explicit non-regular solutions for H<-1; (ii) Fourier coefficients, V = [cosh ml - cosh m tau] + calV, tau<=l.
from mpmath import mp, mpf, mpc, cosh, cos, log, exp, pi, sqrt, factorial, matrix
import random
mp.dps = 40; random.seed(5)
gam = lambda m, k, l: factorial(m)/(factorial(l)*factorial(l+k)*factorial(m-2*l-k))
g = lambda m, k, C: sum(gam(m, k, l)*C**(m-2*l-k) for l in range((m-k)//2+1))
fk = lambda m, k, r, H: sum(gam(m, k, l)*r**(2*l+k)*(H+1+r*r)**(m-2*l-k) for l in range((m-k)//2+1))
def S(x, H, t):
    z = exp(1j*t); return sum((H+abs(z-xj)**2)**(len(x)-1) for xj in x)
def coeff(x, H, k, N=64):          # coefficient of e^{-ik t}
    return sum(S(x, H, 2*pi*j/N)*exp(1j*k*2*pi*j/N) for j in range(N))/N
print("(i) spread of the sum on |z|=1 for the constructed points, H=-1-R^2:")
for n in range(3, 12):
    R2 = mpf(random.randint(1, 60))/10; H = -1-R2; R = sqrt(R2); u = exp(1j*mpf(random.random())*2*pi)
    if n % 2 == 0: x = [R*u, -R*u]*(n//2)
    else:
        x = [R*u*exp(2j*pi*j/n) for j in range(n)]
        base = [S(x, H, mpf(j)/7) for j in range(50)]
        x[0] = -x[0]
    v = [S(x, H, mpf(j)/7) for j in range(50)]
    # regular n-gon?  all x_j^n equal and distinct
    p = [xj**n for xj in x]; reg = max(abs(a-p[0]) for a in p) < 1e-25 and min(abs(x[i]-x[j]) for i in range(n) for j in range(i)) > 1e-20
    print("  n=%2d H=%s spread=%s  regular n-gon: %s  (value %s)" % (n, mp.nstr(H, 4), mp.nstr(max(v)-min(v), 3), reg, mp.nstr(v[0], 8)))
print("(ii) Fourier coefficients: max |coefficient of e^{-ikt} - (-1)^k sum f_k(r_j) e^{ik theta_j}|, any real H")
err = mpf(0)
for _ in range(12):
    n = random.randint(3, 8); m = n-1; H = mpf(random.uniform(-3, 2))
    r = [mpf(random.uniform(0, 2)) for _ in range(n)]; th = [mpf(random.uniform(0, 6.283)) for _ in range(n)]
    if random.random() < .5: r[0] = mpf(0)
    x = [a*exp(1j*b) for a, b in zip(r, th)]
    for k in range(1, m+1):
        E = sum(fk(m, k, a, H)*exp(1j*k*b) for a, b in zip(r, th))
        err = max(err, abs(coeff(x, H, k)-(-1)**k*E)/(1+abs(E)))
print("   ", mp.nstr(err, 5))
print("(ii) V-decomposition and tau<=l for H>=-1:")
err = mpf(0); worst = mpf(9)
for it in range(400):
    n = random.randint(3, 12); m = n-1; H = mpf(-1) if it % 4 == 0 else mpf(random.uniform(-1, 1.5))
    r, s = mpf(exp(random.uniform(-2, 2))), mpf(exp(random.uniform(-2, 2))); th = mpf(random.uniform(0, 6.3))
    c = lambda k: 1-mpf(k)/n
    L = [log(fk(m, k, r, H)/r**m/(fk(m, k, s, H)/s**m)) for k in range(m+1)]
    V = (r**m/s**m+s**m/r**m)/2+2*sum(c(k)*cosh(L[k])*cos(k*th) for k in range(1, m+1))
    C = lambda r: (H+1+r*r)/r
    C1, C2 = max(C(r), C(s)), min(C(r), C(s)); tau = log(C1/C2); l = abs(log(r/s))
    LL = [log(g(m, k, C1)/g(m, k, C2)) for k in range(m+1)]
    calV = cosh(m*tau)+2*sum(c(k)*cosh(LL[k])*cos(k*th) for k in range(1, m+1))
    err = max(err, abs(V-(cosh(m*l)-cosh(m*tau)+calV))/cosh(m*l)); worst = min(worst, l-tau)
    if H == -1: assert abs(l-tau) < mpf(10)**-35
    assert LL[0] >= 0 and LL[0] < m*tau or tau == 0
print("    max rel. error of the identity:", mp.nstr(err, 5), "  min(l-tau):", mp.nstr(worst, 5))
# for H<-1 tau can exceed l
r, s, H = mpf(1), mpf(1.1), mpf(-1.5); C = lambda r: (H+1+r*r)/r
print("    for H=-1.5, r=1, s=1.1: l=%s tau=%s (tau>l, as expected outside the hypothesis)" % (mp.nstr(abs(log(r/s)), 5), mp.nstr(abs(log(C(r)/C(s))), 5)))
# g_k(2cosh y) = h_k(y)
m = 7; y = mpf('0.83'); N = 64
print("    h_k(y)=g_k(2cosh y):", mp.nstr(max(abs((-1)**k*sum((2*cosh(y)-2*cos(2*pi*j/N))**m*cos(k*2*pi*j/N) for j in range(N))/N - g(m, k, 2*cosh(y))) for k in range(m+1)), 5))

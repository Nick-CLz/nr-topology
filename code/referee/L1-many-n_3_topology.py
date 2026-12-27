"""Checker L1-many-n, script 3: the paragraph before the proof of Theorem thm:limits(ii) and the degree statement.

1  index of the regular n-gons: for random systems of the class (polynomials and other C^1 functions) the real
   determinant of dE(x*) on (C x*)^perp is computed from finite differences of E itself and compared with
       prod_{k=1}^{n-1} n R^(2k-2) * prod_{k<n/2} (a_k a_{n-k} - b_k b_{n-k})^2 * [a_{n/2}^2 - b_{n/2}^2 if n even],
   a_k = k g_k + tau g_k',  b_k = tau g_k',  tau = R^2.  This is > 0, so the index is +1 (no homotopy needed).
2  number of labelled regular n-gons of given norm modulo rotation = (n-1)! = Euler number prod_k k
3  the polynomials belonging to E_k(.;H): nonnegative coefficients, degree <= n-1-k, g_k(0) > 0 for H > -1
4  a concrete system of the class for n = 5 with extra zeros: all zeros found on one sphere, modulo rotation, with
   indices (multistart in C, compiled in a temporary directory; skipped if there is no C compiler)
"""
import itertools
import math
import os
import shutil
import subprocess
import tempfile
os.environ.setdefault("OMP_NUM_THREADS", "1")
os.environ.setdefault("VECLIB_MAXIMUM_THREADS", "1")
import numpy as np
import sympy as sp

ok = True


def check(name, cond):
    global ok
    print(("ok    " if cond else "FAIL  ") + name, flush=True)
    ok = ok and bool(cond)


rng = np.random.default_rng(20261227)


# ---------------------------------------------------------------- 1
def random_g():
    """(g, g') on (0,inf): nondecreasing, C^1 on [0,inf), positive on (0,inf)"""
    c = rng.exponential(1.0, 6) * (rng.random(6) < 0.6)
    typ = rng.integers(0, 5)
    if typ == 0:                                   # polynomial with nonnegative coefficients
        c[0] += 0.1
        return (lambda t: sum(ci * t ** i for i, ci in enumerate(c)),
                lambda t: sum(i * ci * t ** (i - 1) for i, ci in enumerate(c) if i))
    if typ == 1:                                   # g(0) = 0 is allowed
        return (lambda t: math.log1p(t) + c[1] * t ** 1.5, lambda t: 1 / (1 + t) + 1.5 * c[1] * t ** 0.5)
    if typ == 2:
        s = 10 ** rng.uniform(0, 2)
        return (lambda t: 1.01 + c[1] + math.tanh(s * (t - 1)), lambda t: s / math.cosh(s * (t - 1)) ** 2)
    if typ == 3:                                   # constant
        return (lambda t: 1.0, lambda t: 0.0)
    p = int(rng.integers(5, 40))                   # high power plus small constant
    return (lambda t: 1e-3 + t ** p, lambda t: p * t ** (p - 1))


def E(x, gs):
    return np.array([np.sum(x ** k * np.array([gs[k - 1][0](abs(z) ** 2) for z in x])) for k in range(1, len(x))])


worst = 0.0
allpos = True
for n in range(2, 10):
    for rep in range(40):
        gs = [random_g() for _ in range(n - 1)]
        R = rng.uniform(0.7, 1.2)
        lab = rng.permutation(n)
        x = R * np.exp(2j * np.pi * lab / n + 1j * rng.uniform(0, 2 * np.pi))
        # complex orthonormal basis of the complement of C x
        A = np.column_stack([x, rng.normal(size=(n, n - 1)) + 1j * rng.normal(size=(n, n - 1))])
        V = np.linalg.qr(A)[0][:, 1:]
        cols = []
        for i in range(n - 1):
            for u in (1, 1j):
                h = 1e-5
                v = V[:, i] * u
                # fourth-order central difference
                d = (8 * (E(x + h * v, gs) - E(x - h * v, gs)) - (E(x + 2 * h * v, gs) - E(x - 2 * h * v, gs))) / (12 * h)
                cols.append(np.column_stack([d.real, d.imag]).ravel())
        D = np.linalg.det(np.array(cols).T)
        t = R * R
        a = [None] + [k * gs[k - 1][0](t) + t * gs[k - 1][1](t) for k in range(1, n)]
        b = [None] + [t * gs[k - 1][1](t) for k in range(1, n)]
        F = np.prod([n * R ** (2 * k - 2) for k in range(1, n)])
        for k in range(1, n):
            if 2 * k < n:
                F *= (a[k] * a[n - k] - b[k] * b[n - k]) ** 2
            elif 2 * k == n:
                F *= a[k] ** 2 - b[k] ** 2
        allpos &= D > 0 and F > 0
        worst = max(worst, abs(D / F - 1))
check("1  index +1 of the regular n-gons, 320 random systems, 2 <= n <= 9; largest relative error of the determinant formula %.1e" % worst,
      allpos and worst < 1e-4)

# the homotopy (1-t) g + t stays in the class: a_k > b_k >= 0 is preserved, so the determinant never vanishes
allpos = True
for rep in range(2000):
    k, g, dg, t = rng.integers(1, 9), rng.exponential(), rng.exponential() * 10 ** rng.uniform(-2, 2), rng.random()
    a, b = k * ((1 - t) * g + t) + (1 - t) * dg, (1 - t) * dg
    allpos &= a > b >= 0
check("1  a_k > b_k >= 0 along the homotopy (1-t)g_k + t", allpos)

# ---------------------------------------------------------------- 2
good = True
for n in range(2, 9):
    # labelled regular n-gon = bijection j -> position; rotation adds a constant to all positions
    classes = set()
    for s in itertools.permutations(range(n)):
        classes.add(tuple((v - s[0]) % n for v in s))
    good &= len(classes) == math.factorial(n - 1) == math.prod(range(1, n))
check("2  labelled regular n-gons of given norm modulo rotation: (n-1)! = c_(n-1)(O(1)+...+O(n-1)), 2 <= n <= 8", good)

# ---------------------------------------------------------------- 3
tau, s = sp.symbols("tau s")          # s = H + 1 >= 0
good = True
for n in range(2, 10):
    m = n - 1
    for k in range(1, n):
        g = sum(sp.Rational(math.factorial(m), math.factorial(l) * math.factorial(l + k) * math.factorial(m - 2 * l - k))
                * tau ** l * (s + tau) ** (m - 2 * l - k) for l in range((m - k) // 2 + 1))
        P = sp.Poly(sp.expand(g), tau, s)
        good &= all(c > 0 for c in P.coeffs())
        good &= sp.Poly(sp.expand(g), tau).degree() == m - k
        g0 = sp.expand(g.subs(tau, 0))
        good &= sp.simplify(g0 - sp.binomial(m, k) * s ** (m - k)) == 0
check("3  g_k(tau;H): nonnegative coefficients in tau and H+1, degree exactly n-1-k, g_k(0) = binom(n-1,k)(H+1)^(n-1-k), 2 <= n <= 9", good)
err = 0.0
for rep in range(50):
    n = int(rng.integers(2, 9))
    m = n - 1
    H = rng.uniform(-1, 2)
    x = rng.normal(size=n) + 1j * rng.normal(size=n)
    K = 64
    z = np.exp(2j * np.pi * np.arange(K) / K)
    vals = sum((H + abs(z - xj) ** 2) ** m for xj in x)
    for k in range(1, n):
        four = np.mean(vals * z ** k)                # coefficient of e^{-ik theta}
        gk = lambda t: sum(math.factorial(m) / (math.factorial(l) * math.factorial(l + k) * math.factorial(m - 2 * l - k))
                           * t ** l * (H + 1 + t) ** (m - 2 * l - k) for l in range((m - k) // 2 + 1))
        Ek = sum(xj ** k * gk(abs(xj) ** 2) for xj in x)
        err = max(err, abs(four - (-1) ** k * Ek) / sum(abs(xj) ** k * gk(abs(xj) ** 2) for xj in x))
check("3  these g_k reproduce the Fourier coefficients of sum_j (H+|z-x_j|^2)^(n-1); largest relative error %.1e" % err, err < 1e-9)

# ---------------------------------------------------------------- 4
CODE = r"""
#include <stdio.h>
#include <math.h>
#include <complex.h>
#include <string.h>
typedef double complex cd;
#define n 5
#define m 4
#define N 10
static double C[m][3],W[2][2],rho2;
static unsigned long long s0=88172645463325252ULL;
static double rnd(void){s0^=s0<<13;s0^=s0>>7;s0^=s0<<17;return (s0>>11)*(1.0/9007199254740992.0);}
static double nrm(void){double u=rnd()+1e-300,v=rnd();return sqrt(-2*log(u))*cos(2*M_PI*v);}
static void gg(int k,double t,double*G,double*dG){double g=C[k][2],d=0;
  for(int s=0;s<2;s++){double w=W[s][1]-W[s][0],u=(t-W[s][0])/w;
    if(u>=1)g+=C[k][s];else if(u>0){g+=C[k][s]*u*u*(3-2*u);d+=C[k][s]*6*u*(1-u)/w;}}
  *G=g;*dG=d;}
/* E_k divided by its positive total weight, and its derivative for xdot_j = x_j (a_j + i b_j) at fixed weight */
static double FJ(const cd*x,double*F,double*J){double tot=0;
  for(int k=1;k<=m;k++){cd E=0,P[n],Q[n];double sc=0;
    for(int j=0;j<n;j++){double t=creal(x[j]*conj(x[j])),G,dG;gg(k-1,t,&G,&dG);cd xk=1;for(int i=0;i<k;i++)xk*=x[j];
      E+=xk*G;sc+=cabs(xk)*G;cd A=xk*(k*G+t*dG),B=xk*t*dG;P[j]=A+B;Q[j]=I*(A-B);}
    F[2*k-2]=creal(E)/sc;F[2*k-1]=cimag(E)/sc;tot+=F[2*k-2]*F[2*k-2]+F[2*k-1]*F[2*k-1];
    if(J)for(int j=0;j<n;j++){J[(2*k-2)*N+j]=creal(P[j])/sc;J[(2*k-2)*N+n+j]=creal(Q[j])/sc;J[(2*k-1)*N+j]=cimag(P[j])/sc;J[(2*k-1)*N+n+j]=cimag(Q[j])/sc;}}
  return tot;}
static int solve(double*A,double*b){
  for(int c=0;c<N;c++){int p=c;for(int r=c+1;r<N;r++)if(fabs(A[r*N+c])>fabs(A[p*N+c]))p=r;if(fabs(A[p*N+c])<1e-300)return 0;
    if(p!=c){for(int q=0;q<N;q++){double t=A[c*N+q];A[c*N+q]=A[p*N+q];A[p*N+q]=t;}double t=b[c];b[c]=b[p];b[p]=t;}
    for(int r=c+1;r<N;r++){double f=A[r*N+c]/A[c*N+c];for(int q=c;q<N;q++)A[r*N+q]-=f*A[c*N+q];b[r]-=f*b[c];}}
  for(int c=N-1;c>=0;c--){double s=b[c];for(int q=c+1;q<N;q++)s-=A[c*N+q]*b[q];b[c]=s/A[c*N+c];}return 1;}
static void renorm(cd*x){double s=0;for(int j=0;j<n;j++)s+=creal(x[j]*conj(x[j]));s=sqrt(rho2/s);for(int j=0;j<n;j++)x[j]*=s;}
static int newton(cd*x){double F[2*m],J[2*m*N],M[N*N],b[N];double f0=FJ(x,F,J),mu=1e-3;
  for(int it=0;it<200;it++){if(f0<1e-26)return 1;int done=0;
    for(int tr=0;tr<8;tr++){
      for(int a=0;a<N;a++){for(int c=0;c<N;c++){double s=0;for(int r=0;r<2*m;r++)s+=J[r*N+a]*J[r*N+c];M[a*N+c]=s;}double s=0;for(int r=0;r<2*m;r++)s-=J[r*N+a]*F[r];b[a]=s;}
      double w[n];for(int j=0;j<n;j++)w[j]=creal(x[j]*conj(x[j]))/rho2;
      for(int a=0;a<n;a++)for(int c=0;c<n;c++){M[a*N+c]+=w[a]*w[c];M[(n+a)*N+n+c]+=w[a]*w[c];}
      for(int a=0;a<N;a++)M[a*N+a]+=mu*f0+1e-13;
      if(!solve(M,b)){mu=mu*10+1e-6;continue;}
      double ma=0,mb=0,lim=1;for(int j=0;j<n;j++){ma=fmax(ma,fabs(b[j]));mb=fmax(mb,fabs(b[n+j]));}
      if(ma>0.02)lim=0.02/ma;if(mb*lim>0.6)lim=0.6/mb;
      cd y[n];double F2[2*m];for(int j=0;j<n;j++)y[j]=x[j]*cexp(lim*(b[j]+I*b[n+j]));renorm(y);double f=FJ(y,F2,0);
      if(f<f0){memcpy(x,y,sizeof y);double old=f0;f0=FJ(x,F,J);mu*=0.2;done=1;if(f0>0.9999999*old&&f0>1e-20)done=2;break;}
      mu=mu*8+1e-6;}
    if(done!=1)return f0<1e-24;}
  return f0<1e-24;}
static int same(const cd*x,const cd*y,double tol){for(int l=0;l<n;l++){if(fabs(cabs(x[0])-cabs(y[l]))>tol)continue;cd u=y[l]/x[0];u/=cabs(u);int used=0,good=1;
    for(int i=0;i<n&&good;i++){int f=-1;for(int q=0;q<n;q++)if(!(used>>q&1)&&cabs(x[i]*u-y[q])<tol){f=q;break;}if(f<0)good=0;else used|=1<<f;}
    if(good)return 1;}return 0;}
static double det(const cd*x){double F[2*m],J[2*m*N];FJ(x,F,J);cd B[n][n];for(int j=0;j<n;j++)B[0][j]=x[j]/sqrt(rho2);int nb=1;
  for(int i=0;i<n&&nb<n;i++){cd e[n];for(int j=0;j<n;j++)e[j]=(i==j);
    for(int rep=0;rep<2;rep++)for(int b=0;b<nb;b++){cd ip=0;for(int j=0;j<n;j++)ip+=conj(B[b][j])*e[j];for(int j=0;j<n;j++)e[j]-=ip*B[b][j];}
    double nn=0;for(int j=0;j<n;j++)nn+=creal(e[j]*conj(e[j]));if(nn<0.05)continue;for(int j=0;j<n;j++)B[nb][j]=e[j]/sqrt(nn);nb++;}
  double M[4*m*m],D=1;int K=2*m;
  for(int b=1;b<n;b++)for(int c=0;c<2;c++){double d[N];for(int j=0;j<n;j++){cd xi=B[b][j]*(c?I:1)/x[j];d[j]=creal(xi);d[n+j]=cimag(xi);}
    for(int r=0;r<K;r++){double t=0;for(int q=0;q<N;q++)t+=J[r*N+q]*d[q];M[r*K+2*(b-1)+c]=t;}}
  for(int c=0;c<K;c++){int p=c;for(int r=c+1;r<K;r++)if(fabs(M[r*K+c])>fabs(M[p*K+c]))p=r;
    if(p!=c){D=-D;for(int q=0;q<K;q++){double t=M[c*K+q];M[c*K+q]=M[p*K+q];M[p*K+q]=t;}}
    D*=M[c*K+c];for(int r=c+1;r<K;r++){double f=M[r*K+c]/M[c*K+c];for(int q=c;q<K;q++)M[r*K+q]-=f*M[c*K+q];}}
  return D;}
int main(void){long starts;cd x0[n],cls[500][n];long cn[500];int nc=0;long conv=0;
  for(int k=0;k<m;k++)for(int s=0;s<3;s++)if(scanf("%lf",&C[k][s])!=1)return 1;
  for(int s=0;s<2;s++)if(scanf("%lf %lf",&W[s][0],&W[s][1])!=2)return 1;
  for(int j=0;j<n;j++){double a,b;if(scanf("%lf %lf",&a,&b)!=2)return 1;x0[j]=a+I*b;}
  if(scanf("%ld",&starts)!=1)return 1;rho2=0;for(int j=0;j<n;j++)rho2+=creal(x0[j]*conj(x0[j]));
  for(long t=0;t<starts;t++){cd x[n];
    if(t==0)memcpy(x,x0,sizeof x);
    else if(t<200)for(int j=0;j<n;j++)x[j]=cexp(2*M_PI*I*j/n+pow(10,-4-2*rnd())*(nrm()+I*nrm()));   /* near the regular pentagon */
    else{double sp=pow(10,-3.5+1.5*rnd());for(int j=0;j<n;j++)x[j]=cexp(sp*nrm()+2*M_PI*I*rnd());}     /* random phases */
    renorm(x);if(!newton(x))continue;conv++;int f=-1;for(int c=0;c<nc;c++)if(same(x,cls[c],1e-6)){f=c;break;}
    if(f>=0)cn[f]++;else if(nc<500){memcpy(cls[nc],x,sizeof x);cn[nc++]=1;}}
  printf("%ld %ld %d\n",starts,conv,nc);
  for(int c=0;c<nc;c++){cd*x=cls[c];int sym=0;
    for(int l=0;l<n;l++){cd u=x[l]/x[0];if(fabs(cabs(u)-1)>1e-6)continue;int good=1;for(int i=0;i<n&&good;i++){int g=0;for(int q=0;q<n;q++)if(cabs(x[i]*u-x[q])<1e-6)g=1;good=g;}sym+=good;}
    printf("%ld %.6e %d",cn[c],det(x),sym);for(int j=0;j<n;j++)printf(" %.12f %.12f",creal(x[j]),cimag(x[j]));printf("\n");}
  return 0;}
"""


def concrete_system():
    n, m = 5, 4
    r = [1.0, 0.995, 0.99]
    t1, t2 = math.radians(43.0), math.radians(104.6)
    x0 = np.array([r[0] * np.exp(1j * t1), r[0] * np.exp(-1j * t1), r[1] * np.exp(1j * t2), r[1] * np.exp(-1j * t2), -r[2]])
    s_ = lambda l, k: [2 * math.cos(k * t1), 2 * math.cos(k * t2), (-1.0) ** k][l]
    T = np.array([[sum(r[l] ** k * s_(l, k) for l in range(j + 1)) for j in range(3)] for k in range(1, n)])
    C = np.ones((m, 3))
    for i in range(m):
        assert T[i].max() > 0 > T[i].min()
        S = T[i].sum()
        j = int(np.argmin(T[i])) if S > 0 else int(np.argmax(T[i]))
        C[i, j] = 1 + abs(S) / abs(T[i, j])
    q = [v * v for v in r]
    W = [(q[1] + 0.15 * (q[0] - q[1]), q[0] - 0.15 * (q[0] - q[1])), (q[2] + 0.15 * (q[1] - q[2]), q[1] - 0.15 * (q[1] - q[2]))]
    return x0, C, W


cc = shutil.which("cc") or shutil.which("gcc") or shutil.which("clang")
if cc is None:
    print("--    4  skipped (no C compiler)")
else:
    x0, C, W = concrete_system()
    print("      n=5, g_k(tau) = c3 + c2 S2(tau) + c1 S1(tau), S1, S2 = C^1 steps u^2(3-2u) between the radii 1 > 0.995 > 0.99;")
    print("      angles +-43, +-104.6, 180 degrees; rows (c1,c2,c3) for k=1..4:", np.round(C, 4).tolist())
    inp = "\n".join(" ".join(repr(float(v)) for v in row) for row in C) + "\n"
    inp += "\n".join("%r %r" % (float(a), float(b)) for a, b in W) + "\n"
    inp += "\n".join("%r %r" % (float(z.real), float(z.imag)) for z in x0) + "\n120000\n"
    with tempfile.TemporaryDirectory() as d:
        src, exe = os.path.join(d, "z.c"), os.path.join(d, "z")
        with open(src, "w") as f:
            f.write(CODE)
        subprocess.run([cc, "-O2", "-o", exe, src, "-lm"], check=True)
        out = subprocess.run([exe], input=inp, capture_output=True, text=True, check=True).stdout.split("\n")
    starts, conv, nc = map(int, out[0].split())
    total = extra = zeros = 0
    nreg = 0
    for line in out[1:1 + nc]:
        v = line.split()
        hits, D, sym = int(v[0]), float(v[1]), int(v[2])
        z = np.array([float(v[3 + 2 * j]) + 1j * float(v[4 + 2 * j]) for j in range(5)])
        orb = 120 // sym
        ind = 1 if D > 0 else -1
        regular = np.ptp(abs(z)) < 1e-6 and sym == 5
        nreg += orb if regular else 0
        total += ind * orb
        zeros += orb
        extra += 0 if regular else ind * orb
        ph = np.sort(np.degrees(np.angle(z)) % 360)
        print("      class: hits %5d  index %+d  number of labelled zeros mod rotation %3d  %s  |x_j| = %s"
              % (hits, ind, orb, "regular" if regular else "not regular", np.round(np.sort(abs(z))[::-1], 5)))
    print("      starts %d, converged %d; zeros found %d, sum of all indices %d, sum over the zeros which are not regular %d"
          % (starts, conv, zeros, total, extra))
    check("4  n=5: 24 regular pentagons of index +1, further zeros exist and their indices add up to 0", nreg == 24 and total == 24 and extra == 0 and zeros > 24)

print("\nALL CHECKS PASSED" if ok else "\nSOME CHECK FAILED")

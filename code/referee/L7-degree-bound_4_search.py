# Checker L7: numerical search, mirror-symmetric configurations (x_j in complex conjugate pairs or real).
# Part 1 (n = 5..12): how large must the degrees be? x is a zero of a system with deg g_k <= D-k iff for every k some mean of the numbers
#   S_k(s) = sum_j e^{ik arg x_j} |x_j|^{D s}, |s-1| <= 1-k/D, vanishes. The program minimises D over x. A counterexample with the bound n-1-k needs D = n-1.
# Part 2 (n = 48): search with D = n-1 from random structured starts; it finds a zero that is not a regular n-gon within seconds.
# The C program does the optimisation (sequential linear programming); the best points are checked again in Python.
# All searches are local optimisations with random starts: they give upper bounds for the smallest D, not proofs.
import math, os, subprocess, sys, tempfile, time
SRC = r'''
/* Mirror-symmetric configurations: mu[i] points at angle +-th[i] (fr=1, mu=2) or mu[i] points at angle 0 or pi (fr=0); log|x_i| = A[i]/D.
   mode "min":   minimise D such that for k=1..m (m=n-1) the function  s -> S_k(s) = sum mu cos(k th) exp(s A),  |s-1| <= 1-k/D,  has a zero.
                 (exponents sigma = D s in [k, 2D-k]; the degree bound n-1-k is D = n-1, the ratio (n-1)/D is printed)
   mode "typed": D = n-1 and exponents k, k+2, ..., 2m-k: maximise min_{k<=n-2} min(max_p S, -min_p S)/sum(weights) subject to S = 0 for k = n-1.
   Optional last argument z: z further coordinates are equal to 0 (then only n-z points are used, but still k = 1..n-1).
   Method: sequential linear programming (dense simplex) with a trust region, random starts, perturbation of the best points. */
#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include <string.h>
#include <stdint.h>
#include <time.h>
static uint64_t st[4];
static uint64_t rotl(uint64_t x,int k){return (x<<k)|(x>>(64-k));}
static uint64_t nxt(void){uint64_t r=rotl(st[1]*5,7)*9,t=st[1]<<17;st[2]^=st[0];st[3]^=st[1];st[1]^=st[2];st[0]^=st[3];st[2]^=t;st[3]=rotl(st[3],45);return r;}
static double U(void){return (nxt()>>11)*(1.0/9007199254740992.0);}
static double G(void){double u=U()+1e-300,v=U();return sqrt(-2*log(u))*cos(2*M_PI*v);}
static void seed(uint64_t z){for(int i=0;i<4;i++){z+=0x9e3779b97f4a7c15ULL;uint64_t x=z;x=(x^(x>>30))*0xbf58476d1ce4e5b9ULL;x=(x^(x>>27))*0x94d049bb133111ebULL;st[i]=x^(x>>31);}}
#define MM 40
#define RW 420
#define CL 260
#define NG 48
static int n,m,M,fr[MM];static double mu[MM];
/* linear program: maximise -a[R][j] x_j subject to a x <= b (b in column C), x >= 0; condensed tableau */
static double a[RW][CL],xx[RW+CL];static int nb[CL],bs[RW];
static void piv(int l,int e,int R,int C){double pv=1/a[l][e];for(int j=0;j<=C;j++)if(j!=e)a[l][j]*=pv;a[l][e]=pv;
  for(int i=0;i<=R;i++)if(i!=l&&a[i][e]!=0){double f=a[i][e],*p=a[i],*q=a[l];for(int j=0;j<=C;j++)if(j!=e)p[j]-=f*q[j];a[i][e]=-f*pv;}
  int t=nb[e];nb[e]=bs[l];bs[l]=t;}
static void lpstart(int R,int C){for(int j=0;j<C;j++)nb[j]=j;for(int i=0;i<R;i++)bs[i]=C+i;}
static int lp(int R,int C){for(int p=0;p<4000;p++){int e=-1;double best=-1e-10;
    if(p<1500){for(int j=0;j<C;j++)if(a[R][j]<best){best=a[R][j];e=j;}}else{int bi=1<<30;for(int j=0;j<C;j++)if(a[R][j]<-1e-10&&nb[j]<bi){bi=nb[j];e=j;}}
    if(e<0){for(int j=0;j<C+R;j++)xx[j]=0;for(int i=0;i<R;i++)xx[bs[i]]=a[i][C];return 0;}
    int l=-1;double rm=1e300;for(int i=0;i<R;i++)if(a[i][e]>1e-10){double r=a[i][C]/a[i][e];if(r<0)r=0;if(r<rm-1e-14||(r<rm+1e-14&&bs[i]<bs[l])){rm=r;l=i;}}
    if(l<0)return 1;piv(l,e,R,C);}
  return 2;}
/* normalised value and gradient of S_k at s = 1+t */
static double Sv(int k,const double*th,const double*A,double t,double*g,double*dt){double W[MM],c[MM],N=0,S=0;
  for(int i=0;i<M;i++){W[i]=mu[i]*exp((1+t)*A[i]);c[i]=cos(k*th[i]);N+=W[i];S+=W[i]*c[i];}S/=N;
  if(g){double d=0;for(int i=0;i<M;i++){g[i]=-k*sin(k*th[i])*W[i]/N;g[M+i]=(1+t)*W[i]*(c[i]-S)/N;d+=W[i]*A[i]*(c[i]-S)/N;}*dt=d;}return S;}
/* extrema of S_k on |t| <= h: grid and one parabolic step (disc=0), or exponents k+2p, 0<=p<=m-k (disc=1) */
static void ext(int k,const double*th,const double*A,double h,int disc,double*tp,double*tm,double*Sp,double*Sm){
  int N=disc?m-k:NG;double s0=disc?(double)k/m:1-h,ds=disc?2.0/m:2*h/NG,v[200],c[MM],W[MM],q[MM];int ip=0,im=0;
  for(int i=0;i<M;i++){c[i]=cos(k*th[i]);W[i]=mu[i]*exp(s0*A[i]);q[i]=exp(ds*A[i]);}
  for(int g=0;g<=N;g++){double S=0,T=0;for(int i=0;i<M;i++){S+=c[i]*W[i];T+=W[i];W[i]*=q[i];}v[g]=S/T;if(v[g]>v[ip])ip=g;if(v[g]<v[im])im=g;}
  *tp=s0-1+ip*ds;*Sp=v[ip];*tm=s0-1+im*ds;*Sm=v[im];if(disc)return;
  for(int w=0;w<2;w++){int i=w?im:ip;double sg=w?-1:1;if(i>0&&i<N){double A0=v[i-1],B=v[i],C=v[i+1],den=A0-2*B+C,x=den*sg<0?0.5*(A0-C)/den:0;if(x>1)x=1;if(x<-1)x=-1;
      double t=s0-1+(i+x)*ds,y=Sv(k,th,A,t,0,0);if(sg*y>=sg*B){if(w){*tm=t;*Sm=y;}else{*tp=t;*Sp=y;}}}}}
static void norm(double*A){double x=-1e300;for(int i=0;i<M;i++)if(A[i]>x)x=A[i];for(int i=0;i<M;i++)A[i]-=x;}
/* merit: mode 0: m q - 30 * violation;  mode 1: margin - 50 |S_m| */
static double merit(const double*th,const double*A,int disc,double q,double*mar,double*eq){double v=0,mm=1e9;*eq=0;
  for(int k=1;k<=m;k++){double h=1-k*q,x,y,u,w;if(!disc&&h<0){v-=10*h;h=0;}ext(k,th,A,h,disc,&x,&y,&u,&w);
    if(disc){if(k==m)*eq=fabs(u);else{double z=u<-w?u:-w;if(z<mm)mm=z;}}else{if(u<0)v-=u;if(w>0)v+=w;}}
  if(disc){*mar=mm;return mm-50**eq;}*mar=v;return m*q-30*v;}
/* sequential linear programming; returns q (mode 0, *err = violation) or the margin (mode 1, *err = |S_m|) */
static double slp(double*th,double*A,int disc,double q,int iters,double Delta,double*err){
  double mar,eq;norm(A);double f=merit(th,A,disc,q,&mar,&eq);int nf=0,id[MM],small=0;for(int i=0;i<M;i++)if(fr[i])id[nf++]=i;
  for(int it=0;it<iters&&Delta>1e-11;it++){int nd=2*nf+2*M,C=disc?nd+2:nd+2+m,r=0;memset(a,0,sizeof(a));double g[2*MM],dt=0;
    for(int k=1;k<=m;k++){double h=1-k*q,t[2],S[2];if(h<0)h=0;ext(k,th,A,h,disc,&t[0],&t[1],&S[0],&S[1]);
      for(int w=0;w<2;w++){double sg=w?1:-1,V=Sv(k,th,A,t[w],g,&dt);
        for(int j=0;j<nf;j++){a[r][2*j]=sg*g[id[j]];a[r][2*j+1]=-sg*g[id[j]];}for(int j=0;j<M;j++){a[r][2*nf+2*j]=sg*g[M+j];a[r][2*nf+2*j+1]=-sg*g[M+j];}
        if(disc){a[r][nd]=k==m?0:1;a[r][nd+1]=k==m?-1:0;a[r][C]=k==m?-sg*V:-sg*V-mar;if(k<m&&a[r][C]<0)a[r][C]=0;}
        else{double dq=t[w]>=h-1e-12?-k*dt:(t[w]<=-h+1e-12?k*dt:0);a[r][nd]=sg*dq;a[r][nd+1]=-sg*dq;a[r][nd+1+k]=-1;a[r][C]=-sg*V;}
        r++;}}
    for(int j=0;j<nd;j++){double lim=j<2*nf?Delta:3*Delta;if(j>=2*nf&&((j-2*nf)&1)){double room=A[(j-2*nf)/2]+16;if(room<lim)lim=room>0?room:0;}a[r][j]=1;a[r++][C]=lim;}
    if(!disc){double ub=1.0/m-q;if(ub>0.3/m)ub=0.3/m;if(ub<0)ub=0;a[r][nd]=1;a[r++][C]=ub;a[r][nd+1]=1;a[r++][C]=1.0/m;}
    int R=r;if(disc){a[R][nd]=-1;a[R][nd+1]=50;}else{a[R][nd]=-m;a[R][nd+1]=m;for(int k=1;k<=m;k++)a[R][nd+1+k]=30;}
    lpstart(R,C);for(int k=disc?m:1;k<=m;k++){int r1=2*k-2,l=a[r1][C]<a[r1+1][C]?r1:r1+1;if(a[l][C]<0)piv(l,disc?nd+1:nd+1+k,R,C);}
    if(lp(R,C)){Delta*=0.3;continue;}
    double t2[MM],A2[MM],q2=q,pen=0;memcpy(t2,th,sizeof t2);for(int j=0;j<nf;j++)t2[id[j]]+=xx[2*j]-xx[2*j+1];for(int j=0;j<M;j++)A2[j]=A[j]+xx[2*nf+2*j]-xx[2*nf+2*j+1];
    double pred;if(disc)pred=mar+xx[nd]-50*xx[nd+1]-f;else{q2=q+xx[nd]-xx[nd+1];for(int k=1;k<=m;k++)pen+=xx[nd+1+k];pred=m*q2-30*pen-f;}
    norm(A2);double ma2,eq2,f2=merit(t2,A2,disc,q2,&ma2,&eq2);
    if(f2>f&&f2>f+0.03*pred){double gain=f2-f;memcpy(th,t2,sizeof t2);memcpy(A,A2,sizeof A2);f=f2;q=q2;mar=ma2;eq=eq2;if(gain>0.45*pred){Delta*=1.8;if(Delta>0.4)Delta=0.4;}if(gain<1e-9)small++;else small=0;if(small>6)break;}
    else Delta*=0.37;
    if(pred<1e-12)break;}
  if(disc){*err=eq;return mar;}*err=mar;return q;}
static double low(const double*A){double x=1e300;for(int i=0;i<M;i++)if(A[i]<x)x=A[i];return x;}
static void show(const char*tag,double val,double D,const double*th,const double*A){printf("%s %d %.10g %.10g %d",tag,m+1,val,D,M);for(int i=0;i<M;i++)printf(" %d %.12g %.12g",(int)mu[i],th[i],A[i]);printf("\n");fflush(stdout);}
int main(int argc,char**argv){int nn=atoi(argv[2]),zz=argc>5?atoi(argv[5]):0;m=nn-1;n=nn-zz;double tl=atof(argv[3]);seed(7919ULL*nn+atoi(argv[4])+104729ULL*zz);clock_t t0=clock();
#define TIME ((double)(clock()-t0)/CLOCKS_PER_SEC)
  if(argv[1][0]=='m'){double bq=-9,bt[MM],bA[MM],bm[MM];int bf[MM],bM=0,runs=0,reg=0,inf=0,non=0;
    while(TIME<tl){runs++;int pos=0,neg=0;do{pos=(int)(6*U()*U());neg=(int)(3*U());}while(pos+neg>n-2||((n-pos-neg)&1));int c=(n-pos-neg)/2;M=0;double th[MM],A[MM];
      double ep=0.6*U(),off=pos>0?1:0.5,spA=1+2*U();int lat=U()<0.5;
      for(int i=0;i<c;i++){mu[M]=2;fr[M]=1;th[M++]=lat?(i+off+(pos-1)/2.0*(pos>1)+ep*G())*2*M_PI/n:M_PI*U();}for(int i=0;i<pos+neg;i++){mu[M]=1;fr[M]=0;th[M++]=i<pos?0:M_PI;}
      double cl=-6*U();for(int i=0;i<M;i++){A[i]=spA*(0.2+U())*G()-spA*0.5*U();if(i>=c&&i<c+pos&&pos>1)A[i]=cl;}
      double e,q=slp(th,A,0,-0.3/m,150,0.15,&e);if(e>1e-7){inf++;continue;}if(low(A)>-1e-2&&zz==0){reg++;continue;}non++;if(q>bq){bq=q;bM=M;memcpy(bt,th,sizeof th);memcpy(bA,A,sizeof A);memcpy(bm,mu,sizeof mu);memcpy(bf,fr,sizeof fr);}}
    M=bM;memcpy(mu,bm,sizeof mu);memcpy(fr,bf,sizeof fr);printf("COUNT %d %d %d %d %d\n",nn,runs,reg,inf,non);if(non)show("MIN",bq*m,1/bq,bt,bA);return 0;}
  double gb=-1e9,gt[MM],gA[MM],gm[MM];int gf[MM],gM=0,runs=0,hop=0;
  while(TIME<tl){double th[MM],A[MM],e,v;
    if(gb<-1e8||TIME<0.6*tl){ /* start: a cluster of smaller radius near angle 0, a gap, an outer arc */
      int s1=U()<0.5,no=(int)((n*(0.60+0.08*U())-s1)/2+0.5),c=n-s1-2*no;if(c<3||no<3)continue;int nc=(int)(c*0.5*U()),c0=c-2*nc;M=0;runs++;
      double hw=n*(0.19+0.03*U()),wi=n*(0.06+0.04*U()),Ac=-(4.5+3.5*U()),last=s1?n/2.0-1:n/2.0-0.5;
      if(c0>0){mu[M]=c0;fr[M]=0;th[M]=0;A[M++]=Ac;}
      for(int i=0;i<nc;i++){double u=wi*(i+0.5+0.6*(U()-0.5))/nc;mu[M]=2;fr[M]=1;th[M]=u;A[M++]=Ac+3*U()*(u/wi>0.15?1:0.2);}
      for(int i=0;i<no;i++){double u=hw+(last-hw)*i/(no-1)+0.05*G(),d=u-hw;mu[M]=2;fr[M]=1;th[M]=u;A[M++]=-(2*exp(-1.2*d)+0.6*exp(-d/6))*(0.7+0.6*U())+0.05*G();}
      if(s1){mu[M]=1;fr[M]=0;th[M]=n/2.0;A[M++]=0.05*G();}
      for(int i=0;i<M;i++)th[i]*=2*M_PI/n;
      slp(th,A,0,0.6/m,60,0.15,&e);v=slp(th,A,1,1.0/m,120,0.08,&e);}
    else{hop++;M=gM;memcpy(mu,gm,sizeof mu);memcpy(fr,gf,sizeof fr);memcpy(th,gt,sizeof th);memcpy(A,gA,sizeof A);double s=0.3*pow(10,-2*U());int one=U()<0.4?(int)(M*U()):-1;
      for(int i=0;i<M;i++)if(one<0||i==one){if(fr[i])th[i]+=s*G()*(one<0?1:4)*2*M_PI/n;A[i]+=s*G()*(one<0?3:6);}
      v=slp(th,A,1,1.0/m,150,0.05,&e);}
    if(e<1e-9&&low(A)<-0.05&&v>gb){gb=v;gM=M;memcpy(gt,th,sizeof th);memcpy(gA,A,sizeof A);memcpy(gm,mu,sizeof mu);memcpy(gf,fr,sizeof fr);}}
  M=gM;memcpy(mu,gm,sizeof mu);memcpy(fr,gf,sizeof fr);printf("COUNT %d %d %d\n",nn,runs,hop);show("TYPED",gb,m,gt,gA);return 0;}
'''

def check_min(line, zeros=0):
    v = line.split(); n = int(v[1]); D = float(v[3]); M = int(v[4]); e = v[5:]
    pts = [(int(e[3 * i]), float(e[3 * i + 1]), float(e[3 * i + 2])) for i in range(M)]
    assert sum(p[0] for p in pts) == n - zeros
    bad = 0.0
    for k in range(1, n):
        h = 1 - k / D; vals = []
        for g in range(4001):
            s = 1 - h + 2 * h * g / 4000
            w = [p[0] * math.exp(s * p[2]) for p in pts]
            vals.append(sum(a * math.cos(k * p[1]) for a, p in zip(w, pts)) / sum(w))
        bad = max(bad, -max(vals), min(vals))
    return n, D, bad, min(p[2] for p in pts)

def check_typed(line):
    v = line.split(); n = int(v[1]); m = n - 1; M = int(v[4]); e = v[5:]
    pts = [(int(e[3 * i]), float(e[3 * i + 1]), float(e[3 * i + 2]) / m) for i in range(M)]
    assert sum(p[0] for p in pts) == n
    marg, eq = 9.0, None
    for k in range(1, n):
        vals = []
        for p in range(m - k + 1):
            w = [q[0] * math.exp((k + 2 * p) * q[2]) for q in pts]
            vals.append(sum(a * math.cos(k * q[1]) for a, q in zip(w, pts)) / sum(w))
        if k == m: eq = vals[0]
        else: marg = min(marg, max(vals), -min(vals))
    return n, marg, eq, math.exp(min(q[2] for q in pts))

if __name__ == '__main__':
    t0 = time.time()
    with tempfile.TemporaryDirectory() as tmp:
        c, exe = os.path.join(tmp, 's.c'), os.path.join(tmp, 's')
        open(c, 'w').write(SRC)
        subprocess.run(['cc', '-O3', '-o', exe, c, '-lm'], check=True)
        print('smallest D found (exponents k..2D-k, i.e. deg g_k <= D-k); needed for a counterexample with the degree bound: D = n-1')
        for n in range(5, 13):
            for z, sec in ((0, '2.8'), (1, '1.1')):
                out = subprocess.run([exe, 'min', str(n), sec, '1', str(z)], capture_output=True, text=True, check=True).stdout.splitlines()
                cnt = [int(t) for t in out[0].split()[1:]]
                head = '  n = %2d, %s: %5d starts (%d regular n-gon, %d without solution, %d other): ' % (n, 'one x_j = 0' if z else 'all x_j != 0', *cnt[1:])
                if len(out) == 1 or float(out[1].split()[2]) <= 0: print(head + 'no zero found for any D'); continue
                _, D, bad, lo = check_min(out[1], z)
                print(head + 'D = %8.2f, (n-1)/D = %.4f, defect in the check %.0e' % (D, (n - 1) / D, max(bad, 0)))
        out = subprocess.run([exe, 'typed', '48', '21', '1'], capture_output=True, text=True, check=True).stdout.splitlines()
        cnt = [int(t) for t in out[0].split()[1:]]
        n, marg, eq, ratio = check_typed(out[1])
        print('n = 48, D = n-1: %d starts, %d perturbations: smallest two-sided margin for k <= n-2: %.3e, |S| for k = n-1: %.0e, min|x_j|/max|x_j| = %.3f' % (cnt[1], cnt[2], marg, abs(eq), ratio))
    print('time %.0f s' % (time.time() - t0))

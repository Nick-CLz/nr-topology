# Checker L7: numerical search without mirror symmetry, n = 5..10 (coinciding points and x_j -> 0 are allowed).
# x is a zero of a system with deg g_k <= D-k (real exponents) iff for every k the number 0 lies in the convex hull of the numbers
#   S_k(s) = sum_j e^{ik arg x_j} |x_j|^{D s}, |s-1| <= 1-k/D. The program minimises D over x; a counterexample with the bound n-1-k needs D = n-1.
# Local optimisation from random starts: this gives upper bounds for the smallest D, not proofs. The best point is checked again in Python.
import cmath, math, os, subprocess, tempfile, time
SRC = r'''
/* General configurations x_j, log|x_j| = A[j]/D, arg x_j = th[j] (no symmetry). Minimise D such that for every k = 1..m, m = n-1,
   0 lies in the convex hull of the curve S_k(s) = sum_j e^{ik th_j} e^{s A_j}, |s-1| <= 1-k/D.
   Optional last argument z: z further coordinates are equal to 0 (n-z points, still k = 1..n-1).
   Sequential linear programming: for directions phi (the separating one and a coarse grid) min_s Re e^{-i phi} S_k(s) <= 0 is linearised. */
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
#define MN 40
#define NG 32
#define ND 12
#define RW 900
#define CL 260
static int n,m;static double ck[MN][MN],sk[MN][MN],SR[MN][NG+1],SI[MN][NG+1];
static void curves(const double*th,const double*A,double q){for(int k=1;k<=m;k++){double h=1-k*q;if(h<0)h=0;double W[MN],w[MN];
  for(int j=0;j<n;j++){ck[k][j]=cos(k*th[j]);sk[k][j]=sin(k*th[j]);W[j]=exp((1-h)*A[j]);w[j]=exp(2*h/NG*A[j]);}
  for(int g=0;g<=NG;g++){double a=0,b=0,N=0;for(int j=0;j<n;j++){a+=W[j]*ck[k][j];b+=W[j]*sk[k][j];N+=W[j];W[j]*=w[j];}SR[k][g]=a/N;SI[k][g]=b/N;}}}
static double lowest(int k,double p,int*gm){double c=cos(p),s=sin(p),mn=1e9;for(int g=0;g<=NG;g++){double v=c*SR[k][g]+s*SI[k][g];if(v<mn){mn=v;if(gm)*gm=g;}}return mn;}
static double sep(int k,double*ph){double best=-1e9,bp=0,res=-1e9;for(int f=0;f<48;f++){double v=lowest(k,f*2*M_PI/48,0);if(v>best){best=v;bp=f*2*M_PI/48;}}
  for(int w=0;w<2;w++){double p=bp+w*M_PI,b=lowest(k,p,0),d=2*M_PI/48; /* also the opposite direction: the hull may be very flat */
    for(int it=0;it<18;it++){d*=0.6;for(int z=-1;z<=1;z+=2){double v=lowest(k,p+z*d,0);if(v>b){b=v;p+=z*d;}}}if(b>res){res=b;*ph=p;}}return res;}
static double viol(const double*th,const double*A,double q){curves(th,A,q);double v=0,p;for(int k=1;k<=m;k++){double s=sep(k,&p);if(s>0)v+=s;if(1-k*q<0)v+=10*(k*q-1);}return v;}
static double a[RW][CL],xx[RW+CL];static int nb[CL],bs[RW];
static void piv(int l,int e,int R,int C){double pv=1/a[l][e];for(int j=0;j<=C;j++)if(j!=e)a[l][j]*=pv;a[l][e]=pv;
  for(int i=0;i<=R;i++)if(i!=l&&a[i][e]!=0){double f=a[i][e],*p=a[i],*q=a[l];for(int j=0;j<=C;j++)if(j!=e)p[j]-=f*q[j];a[i][e]=-f*pv;}
  int t=nb[e];nb[e]=bs[l];bs[l]=t;}
static int lp(int R,int C){for(int p=0;p<4000;p++){int e=-1;double best=-1e-10;
    if(p<1500){for(int j=0;j<C;j++)if(a[R][j]<best){best=a[R][j];e=j;}}else{int bi=1<<30;for(int j=0;j<C;j++)if(a[R][j]<-1e-10&&nb[j]<bi){bi=nb[j];e=j;}}
    if(e<0){for(int j=0;j<C+R;j++)xx[j]=0;for(int i=0;i<R;i++)xx[bs[i]]=a[i][C];return 0;}
    int l=-1;double rm=1e300;for(int i=0;i<R;i++)if(a[i][e]>1e-10){double r=a[i][C]/a[i][e];if(r<0)r=0;if(r<rm-1e-14||(r<rm+1e-14&&bs[i]<bs[l])){rm=r;l=i;}}
    if(l<0)return 1;piv(l,e,R,C);}
  return 2;}
static void norm(double*A){double x=-1e300;for(int j=0;j<n;j++)if(A[j]>x)x=A[j];for(int j=0;j<n;j++)A[j]-=x;}
static double slp(double*th,double*A,double q,int iters,double Delta,double*verr){norm(A);double v=viol(th,A,q),f=m*q-30*v;int small=0;static int rowk[RW];
  for(int it=0;it<iters&&Delta>1e-10;it++){curves(th,A,q);int nd=4*n,C=nd+2+m,r=0;memset(a,0,sizeof(a));
    for(int k=1;k<=m;k++){double p0;sep(k,&p0);double h=1-k*q;if(h<0)h=0;
      for(int z=0;z<ND+3;z++){double p=p0+(z==0?0:z==1?0.12:z==2?-0.12:2*M_PI*(z-2.5)/ND);int gm=0;double mn=lowest(k,p,&gm);if(z>2&&mn<-0.25)continue;
        double c=cos(p),s=sin(p),t=-h+gm*2*h/NG,W[MN],N=0,dt=0;for(int j=0;j<n;j++){W[j]=exp((1+t)*A[j]);N+=W[j];}
        for(int j=0;j<n;j++){double pr=c*ck[k][j]+s*sk[k][j],pi=s*ck[k][j]-c*sk[k][j],gt=k*pi*W[j]/N,ga=(1+t)*W[j]*(pr-mn)/N;dt+=W[j]*A[j]*(pr-mn)/N;a[r][4*j]=gt;a[r][4*j+1]=-gt;a[r][4*j+2]=ga;a[r][4*j+3]=-ga;}
        double dq=gm==NG?-k*dt:(gm==0?k*dt:0);a[r][nd]=dq;a[r][nd+1]=-dq;a[r][nd+1+k]=-1;a[r][C]=-mn;rowk[r++]=k;}}
    int rc=r;for(int j=0;j<nd;j++){double lim=(j&2)?3*Delta:Delta;if((j&3)==3){double room=A[j/4]+16;if(room<lim)lim=room>0?room:0;}a[r][j]=1;a[r++][C]=lim;}
    double ub=1.0/m-q;if(ub>0.3/m)ub=0.3/m;if(ub<0)ub=0;a[r][nd]=1;a[r++][C]=ub;a[r][nd+1]=1;a[r++][C]=1.0/m;int R=r;
    a[R][nd]=-m;a[R][nd+1]=m;for(int k=1;k<=m;k++)a[R][nd+1+k]=30;for(int j=0;j<C;j++)nb[j]=j;for(int i=0;i<R;i++)bs[i]=C+i;
    for(int k=1;k<=m;k++){int l=-1;for(int i=0;i<rc;i++)if(rowk[i]==k&&(l<0||a[i][C]<a[l][C]))l=i;if(l>=0&&a[l][C]<0)piv(l,nd+1+k,R,C);}
    if(lp(R,C)){Delta*=0.3;continue;}
    double t2[MN],A2[MN];for(int j=0;j<n;j++){t2[j]=th[j]+xx[4*j]-xx[4*j+1];A2[j]=A[j]+xx[4*j+2]-xx[4*j+3];}norm(A2);
    double q2=q+xx[nd]-xx[nd+1],se=0;for(int k=1;k<=m;k++)se+=xx[nd+1+k];double pred=m*q2-30*se-f,v2=viol(t2,A2,q2),f2=m*q2-30*v2;
    if(f2>f+0.05*pred&&f2>f+1e-13){double gain=f2-f;memcpy(th,t2,sizeof t2);memcpy(A,A2,sizeof A2);q=q2;f=f2;v=v2;if(gain>0.5*pred){Delta*=1.8;if(Delta>0.4)Delta=0.4;}if(gain<1e-7)small++;else small=0;if(small>6)break;}
    else Delta*=0.35;
    if(pred<1e-10)break;}
  *verr=v;return q;}
int main(int argc,char**argv){int nn=atoi(argv[1]),zz=argc>4?atoi(argv[4]):0;m=nn-1;n=nn-zz;double tl=atof(argv[2]);seed(1000003ULL*atoi(argv[3])+nn+7001ULL*zz);clock_t t0=clock();
  int runs=0,reg=0,inf=0,non=0;double bq=-9,bt[MN],bA[MN];
  while((double)(clock()-t0)/CLOCKS_PER_SEC<tl){runs++;double th[MN],A[MN],sp=0.5+3*U(),e;int mode=(int)(3*U());
    for(int j=0;j<n;j++){th[j]=2*M_PI*U();A[j]=sp*G();}
    if(mode==1){double ep=0.5*U();for(int j=0;j<n;j++)th[j]=(j+ep*G())*2*M_PI/n;}
    if(mode==2){int c=(int)(n*(0.2+0.3*U()))+1;double hw=c/2.0+0.5*U();for(int j=0;j<c;j++){th[j]=(U()-0.5)*hw*2*M_PI/n;A[j]=-3-4*U();}
      for(int j=c;j<n;j++){double u=hw+(n-2*hw)*(j-c+0.5)/(n-c),d=fmin(u-hw,n-hw-u);th[j]=(u+0.1*G())*2*M_PI/n;A[j]=-2*U()*exp(-d/2);}}
    double q=slp(th,A,-0.3/m,150,0.15,&e),lo=0;for(int j=0;j<n;j++)if(A[j]<lo)lo=A[j];
    if(e>1e-7){inf++;continue;}if(lo>-1e-2&&zz==0){reg++;continue;}non++;if(q>bq){bq=q;memcpy(bt,th,sizeof th);memcpy(bA,A,sizeof A);}}
  printf("COUNT %d %d %d %d %d\n",nn,runs,reg,inf,non);if(!non)return 0;printf("BEST %.12g",1/bq);for(int j=0;j<n;j++)printf(" %.12g %.12g",bt[j],bA[j]);printf("\n");return 0;}
'''

def check(n, D, th, A):
    worst = 0.0                                    # distance of 0 from the convex hull (0 if inside), relative to the sum of the weights
    for k in range(1, n):
        h = 1 - k / D; pts = []
        for g in range(1001):
            s = 1 - h + 2 * h * g / 1000
            w = [math.exp(s * a) for a in A]
            pts.append(sum(b * cmath.exp(1j * k * t) for b, t in zip(w, th)) / sum(w))
        ang = sorted(cmath.phase(z) for z in pts if abs(z) > 1e-9)
        if len(ang) < 2: continue
        gaps = [(ang[(i + 1) % len(ang)] - ang[i]) % (2 * math.pi) for i in range(len(ang))]
        gap, i = max((g, i) for i, g in enumerate(gaps))
        if gap > math.pi:                          # separated: distance in the direction of the bisector of the opposite sector
            p = ang[i] + gap / 2 + math.pi
            worst = max(worst, max(min((z * cmath.exp(-1j * (p + d))).real for z in pts) for d in [j * .01 for j in range(-60, 61)]))
    return worst

if __name__ == '__main__':
    t0 = time.time()
    with tempfile.TemporaryDirectory() as tmp:
        c, exe = os.path.join(tmp, 's.c'), os.path.join(tmp, 's')
        open(c, 'w').write(SRC)
        subprocess.run(['cc', '-O3', '-o', exe, c, '-lm'], check=True)
        print('smallest D found without symmetry; needed for a counterexample with the degree bound: D = n-1')
        for n in range(5, 11):
            for z, sec in ((0, '6.5'), (1, '1.5')):
                out = subprocess.run([exe, str(n), sec, '1', str(z)], capture_output=True, text=True, check=True).stdout.splitlines()
                cnt = [int(t) for t in out[0].split()[1:]]
                head = '  n = %2d, %s: %5d starts (%d regular n-gon, %d without solution, %d other): ' % (n, 'one x_j = 0' if z else 'all x_j != 0', *cnt[1:])
                if len(out) == 1 or float(out[1].split()[1]) <= 0: print(head + 'no zero found for any D'); continue
                v = [float(t) for t in out[1].split()[1:]]
                print(head + 'D = %9.2f, (n-1)/D = %.4f, defect in the check %.0e' % (v[0], (n - 1) / v[0], check(n, v[0], v[1::2], v[2::2])))
    print('time %.0f s' % (time.time() - t0))

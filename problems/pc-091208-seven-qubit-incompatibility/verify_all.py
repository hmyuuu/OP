#!/usr/bin/env python3
"""verify_all.py -- certified verifier for OP-0035:  gamma(2,7) = 3/(4+sqrt 3).

Usage:   python3 verify_all.py              full proof check (single-threaded, about 5-8 minutes)
         python3 verify_all.py --part k/n   same exact checks, but only every n-th root of the search tree
                                            (k = 0..n-1; the n parts together are the full search)

Needs only the Python 3 standard library and a C compiler (cc, clang or gcc).

What is trusted.  Steps 1, 2 and 5 use exact rational arithmetic (fractions.Fraction).
Step 3 runs the C program SEARCH below in IEEE-754 double precision without fast-math.  Each closed cell is
closed by an inequality with margin > 1e-8, while the rounding error is < 1e-12 (proof.md, section 5).
The program SOLVER only proposes certificates.  It is never trusted.
Exit status 0 means that every check passed.
"""
import itertools, math, os, random, shutil, subprocess, sys, tempfile
from fractions import Fraction as F

SOLVER = r'''/* solver.c : heuristic interior-point solver.  Its output is NEVER trusted: search.c re-checks it.
   maximise sum_k w_k al_k  s.t.  x_i = sum_{k in block i} al_k a_k, al>=0, |sum_i s_i x_i|<=1 for all signs s. */
#include <math.h>
#include <string.h>
#define N 7
#define NS 64
#ifndef MU0
#define MU0 0.02
#endif
#ifndef MUF
#define MUF 0.1
#endif
#ifndef DECT
#define DECT 2
#endif
typedef struct{int nv; int blk[21]; double a[21][3]; double w[21]; int cone;} Prob;
static const int MASK[N]={0,1,2,4,8,16,32};
void init_sg(void){}
/* Walsh-Hadamard transform on 64 points, nc components at once */
static inline __attribute__((always_inline)) void wht(double (*restrict f)[10],int nc){
  for(int h=1;h<64;h*=2)for(int i=0;i<64;i+=2*h)for(int j=i;j<i+h;j++){double*restrict p=f[j],*restrict q=f[j+h];
    for(int c=0;c<nc;c++){double a=p[c],b=q[c];p[c]=a+b;q[c]=a-b;}}}
static inline __attribute__((always_inline)) void wht4(double (*restrict f)[4]){
  for(int h=1;h<64;h*=2)for(int i=0;i<64;i+=2*h)for(int j=i;j<i+h;j++){double*restrict p=f[j],*restrict q=f[j+h];
    for(int c=0;c<4;c++){double a=p[c],b=q[c];p[c]=a+b;q[c]=a-b;}}}
static void sums(const double x[N][3],double v[NS][4]){memset(v,0,sizeof(double)*4*NS);
  for(int i=0;i<N;i++)for(int c=0;c<3;c++)v[MASK[i]][c]=x[i][c];wht4(v);}
static int chol(int n,double A[21][21],double*b){double id[21];
  for(int j=0;j<n;j++){double*restrict Aj=A[j];
    for(int i=0;i<j;i++){double*restrict Ai=A[i];double t=Aj[i];for(int k=0;k<i;k++)t-=Aj[k]*Ai[k];Aj[i]=t*id[i];}
    double d=Aj[j];for(int k=0;k<j;k++)d-=Aj[k]*Aj[k];if(!(d>0))return 0;d=sqrt(d);Aj[j]=d;id[j]=1/d;}
  for(int i=0;i<n;i++){double t=b[i];for(int k=0;k<i;k++)t-=A[i][k]*b[k];b[i]=t*id[i];}
  for(int i=n-1;i>=0;i--){double t=b[i]*id[i];b[i]=t;for(int k=0;k<i;k++)b[k]-=A[i][k]*t;}
  return 1;}
static void vecs(const Prob*P,const double*al,double x[N][3]){memset(x,0,sizeof(double)*3*N);
  for(int k=0;k<P->nv;k++)for(int c=0;c<3;c++)x[P->blk[k]][c]+=al[k]*P->a[k][c];}
int solve(const Prob*P,double lo,double hi,double*al,double g[NS][3],double*lb,double*ub,double tol,int*iters){
  int n=P->nv,it;double x[N][3],v[NS][4],q[NS],mu=MU0;*ub=1e9;*lb=0;
  for(int k=0;k<n;k++)al[k]=0.02;
  vecs(P,al,x);sums(x,v);double M=0;for(int s=0;s<NS;s++){double r=v[s][0]*v[s][0]+v[s][1]*v[s][1]+v[s][2]*v[s][2];if(r>M)M=r;}
  {double f=0.6/sqrt(M);for(int k=0;k<n;k++)al[k]*=f;for(int s=0;s<NS;s++){for(int c=0;c<3;c++)v[s][c]*=f;q[s]=1-M*0;}}
  for(it=0;it<80;it++){
    double mx=0,ob=0;for(int s=0;s<NS;s++){double r=v[s][0]*v[s][0]+v[s][1]*v[s][1]+v[s][2]*v[s][2];q[s]=1-r;if(r>mx)mx=r;}
    for(int k=0;k<n;k++)ob+=al[k]*P->w[k];ob/=sqrt(mx);if(ob>*lb)*lb=ob;
    if(*lb>hi){*iters=it;return 2;}
    double f[NS][10],gr[21],st[21],H[21][21];
    for(int s=0;s<NS;s++){double iq=1/q[s],a=2*iq,b=a*a,*w=v[s];f[s][0]=a+b*w[0]*w[0];f[s][1]=b*w[0]*w[1];f[s][2]=b*w[0]*w[2];f[s][3]=a+b*w[1]*w[1];f[s][4]=b*w[1]*w[2];f[s][5]=a+b*w[2]*w[2];
      f[s][6]=a*w[0];f[s][7]=a*w[1];f[s][8]=a*w[2];f[s][9]=0;}
    wht(f,10);
    for(int k=0;k<n;k++){int i=P->blk[k];const double*a=P->a[k];double*G=f[MASK[i]];gr[k]=P->w[k]/mu-(G[6]*a[0]+G[7]*a[1]+G[8]*a[2])+1/al[k];
      for(int l=0;l<=k;){int j=P->blk[l];const double*B=f[MASK[i]^MASK[j]];
        double e0=B[0]*a[0]+B[1]*a[1]+B[2]*a[2],e1=B[1]*a[0]+B[3]*a[1]+B[4]*a[2],e2=B[2]*a[0]+B[4]*a[1]+B[5]*a[2];
        for(;l<=k&&P->blk[l]==j;l++){const double*b=P->a[l];H[k][l]=e0*b[0]+e1*b[1]+e2*b[2];}}
      H[k][k]+=1/(al[k]*al[k]);}
    memcpy(st,gr,sizeof st);if(!chol(n,H,st))break;
    double dec=0;for(int k=0;k<n;k++)dec+=st[k]*gr[k];
    double dx[N][3],dv[NS][4],gg[NS][4],D[NS][4],S=0,m=1e9;vecs(P,st,dx);sums(dx,dv);
    for(int s=0;s<NS;s++){double iq=1/q[s],vd=v[s][0]*dv[s][0]+v[s][1]*dv[s][1]+v[s][2]*dv[s][2],p=2*mu*iq,r=p*(1+2*iq*vd),nn=0;
      for(int c=0;c<3;c++){double t=p*dv[s][c]+r*v[s][c];gg[s][c]=t;nn+=t*t;}gg[s][3]=0;S+=sqrt(nn);}
    memcpy(D,gg,sizeof D);wht4(D);
    for(int k=0;k<n;k++){double*d=D[MASK[P->blk[k]]];double t=(d[0]*P->a[k][0]+d[1]*P->a[k][1]+d[2]*P->a[k][2])/P->w[k];if(t<m)m=t;}
    if(m>0&&S/m<*ub){*ub=S/m;for(int s=0;s<NS;s++)for(int c=0;c<3;c++)g[s][c]=gg[s][c]/m;}
    if(*ub<lo){*iters=it+1;return 1;}
    if(*ub-*lb<tol)break;
    double t=1;for(int k=0;k<n;k++)if(st[k]<0){double r=-0.95*al[k]/st[k];if(r<t)t=r;}
    for(int s=0;s<NS;s++){double A=dv[s][0]*dv[s][0]+dv[s][1]*dv[s][1]+dv[s][2]*dv[s][2],B=v[s][0]*dv[s][0]+v[s][1]*dv[s][1]+v[s][2]*dv[s][2];
      if(t*t*A+2*t*B>=0.98*q[s]){double r=(-B+sqrt(B*B+A*q[s]))/A*0.95;if(r<t)t=r;}}
    for(int k=0;k<n;k++)al[k]+=t*st[k];for(int s=0;s<NS;s++)for(int c=0;c<3;c++)v[s][c]+=t*dv[s][c];
    if(dec<DECT||t==1)mu*=MUF;else if(t>0.5)mu*=0.5;
    if(mu<1e-13)break;}
  *iters=it;return 0;}
'''

SEARCH = r'''/* search.c : exhaustive certified search.  Compile WITHOUT -ffast-math. */
#include <math.h>
#include <string.h>
#include <stdio.h>
#include <stdlib.h>
#define N 7
#define NS 64
#if defined(__FAST_MATH__)
#error search.c must not be compiled with fast-math
#endif
#include <float.h>
#if FLT_EVAL_METHOD != 0
#error need plain double evaluation
#endif
typedef struct{int nv; int blk[21]; double a[21][3]; double w[21]; int cone;} Prob;
int solve(const Prob*P,double lo,double hi,double*al,double g[NS][3],double*lb,double*ub,double tol,int*iters);
void init_sg(void);
static double SG[NS][N];
static void init_signs(void){for(int s=0;s<NS;s++){SG[s][0]=1;for(int i=1;i<N;i++)SG[s][i]=(s>>(i-1)&1)?-1:1;}}
#define KAP 1.9106836025229590
static double TARGET=KAP-1e-7, EPS0=0.00058;
typedef struct{double a[3][3];double n[3];double r2;int ch[2];int nvert;} Cell;
static Cell*C;static int nc=0,cap=0;
static int newcell(int nv,double v[3][3]){if(nc==cap){cap=cap?2*cap:1<<16;C=realloc(C,cap*sizeof(Cell));}
  Cell*c=&C[nc];c->nvert=nv;c->ch[0]=c->ch[1]=-1;double m=0;
  for(int k=0;k<nv;k++){double s=0;for(int j=0;j<3;j++){c->a[k][j]=v[k][j];s+=v[k][j]*v[k][j];}c->n[k]=sqrt(s);}
  for(int k=0;k<nv;k++)for(int l=0;l<k;l++){double d=0;for(int j=0;j<3;j++)d+=v[k][j]*v[l][j];d/=c->n[k]*c->n[l];double e=2-2*d;if(e>m)m=e;}
  c->r2=m/4;return nc++;}
// triangle vertices ordered: v0 = right angle, v1-v2 hypotenuse. (newest vertex bisection)
static void kids(int id,int out[2]){
  if(C[id].ch[0]<0){double v[3][3],w[3][3],m[3];memcpy(v,C[id].a,sizeof v);int x,y;
    if(C[id].nvert==3){for(int j=0;j<3;j++)m[j]=(v[1][j]+v[2][j])/2;
      memcpy(w[0],m,24);memcpy(w[1],v[0],24);memcpy(w[2],v[1],24);x=newcell(3,w);
      memcpy(w[0],m,24);memcpy(w[1],v[2],24);memcpy(w[2],v[0],24);y=newcell(3,w);}
    else{for(int j=0;j<3;j++)m[j]=(v[0][j]+v[1][j])/2;memset(w,0,sizeof w);
      memcpy(w[0],v[0],24);memcpy(w[1],m,24);x=newcell(2,w);memcpy(w[0],m,24);memcpy(w[1],v[1],24);y=newcell(2,w);}
    C[id].ch[0]=x;C[id].ch[1]=y;}
  out[0]=C[id].ch[0];out[1]=C[id].ch[1];}
typedef struct{int c[6];int has;double x[7][3];}Node; /* c[0]=arc, c[1..5]=triangles (multiset); x = optional hint */
static double mincos(const Cell*A,const Cell*B){double lo=1e9,hi=-1e9;for(int k=0;k<A->nvert;k++)for(int l=0;l<B->nvert;l++){double d=(A->a[k][0]*B->a[l][0]+A->a[k][1]*B->a[l][1]+A->a[k][2]*B->a[l][2])/(A->n[k]*B->n[l]);if(d<lo)lo=d;if(d>hi)hi=d;}
  if(lo>0)return lo;if(hi<0)return -hi;return 0;}
static Cell POLE;
static int angprune(const Node*nd){const Cell*A=&C[nd->c[0]];double cm=0;for(int k=0;k<2;k++){double c=A->a[k][2]/A->n[k];if(c>cm)cm=c;}cm+=1e-12;
  for(int i=1;i<6;i++){if(mincos(&POLE,&C[nd->c[i]])>cm)return 1;if(mincos(A,&C[nd->c[i]])>cm)return 1;for(int j=1;j<i;j++)if(mincos(&C[nd->c[j]],&C[nd->c[i]])>cm)return 1;}
  return 0;}
// cube frames
static double FR[2][7][3],FT[2][7];
static void init_frames(){double r2=sqrt(2.),r3=sqrt(3.),r6=sqrt(6.);double cu[7][3]={{1,0,0},{0,1,0},{0,0,1},{1,1,1},{1,-1,-1},{-1,1,-1},{-1,-1,1}};
  // rotation 1: e3->e3, (1,1,1)->xz plane ; rows: (1,1,0)/r2, (-1,1,0)/r2, e3
  double R1[3][3]={{1/r2,1/r2,0},{-1/r2,1/r2,0},{0,0,1}};
  // rotation 2: (1,1,1)->e3, e3 -> xz with x>0: rows x=( -1,-1,2)/r6, y = z cross x =(1,-1,0)/r2, z=(1,1,1)/r3
  double R2[3][3]={{-1/r6,-1/r6,2/r6},{1/r2,-1/r2,0},{1/r3,1/r3,1/r3}};
  int o1[7]={2,3,0,1,4,5,6},o2[7]={3,2,0,1,4,5,6};
  for(int i=0;i<7;i++){for(int c=0;c<3;c++){double a=0,b=0;for(int j=0;j<3;j++){a+=R1[c][j]*cu[o1[i]][j];b+=R2[c][j]*cu[o2[i]][j];}
     FR[0][i][c]=o1[i]>=3?a/r3:a;FR[1][i][c]=o2[i]>=3?b/r3:b;}
     FT[0][i]=o1[i]>=3?1/3.:1/(3*r3);FT[1][i]=o2[i]>=3?1/3.:1/(3*r3);}}
static int chol(int n,double*A,double*b){
  for(int j=0;j<n;j++){double d=A[j*n+j];for(int k=0;k<j;k++)d-=A[j*n+k]*A[j*n+k];if(d<=0)return 0;d=sqrt(d);A[j*n+j]=d;
    for(int i=j+1;i<n;i++){double t=A[i*n+j];for(int k=0;k<j;k++)t-=A[i*n+k]*A[j*n+k];A[i*n+j]=t/d;}}
  for(int i=0;i<n;i++){double t=b[i];for(int k=0;k<i;k++)t-=A[i*n+k]*b[k];b[i]=t/A[i*n+i];}
  for(int i=n-1;i>=0;i--){double t=b[i];for(int k=i+1;k<n;k++)t-=A[k*n+i]*b[k];b[i]=t/A[i*n+i];}
  return 1;}
static double local_E(const Node*nd){double best=1e9;
  for(int f=0;f<2;f++){int asg[7]={0,1,-1,-1,-1,-1,-1};int used=0,ok=1;double sg[7];
    const Cell*cc[7];cc[0]=&POLE;cc[1]=&C[nd->c[0]];for(int i=1;i<6;i++)cc[i+1]=&C[nd->c[i]];
    double ce[7][3];for(int i=0;i<7;i++){double n=0;for(int c=0;c<3;c++){ce[i][c]=0;for(int k=0;k<cc[i]->nvert;k++)ce[i][c]+=cc[i]->a[k][c]/cc[i]->n[k];n+=ce[i][c]*ce[i][c];}n=sqrt(n);for(int c=0;c<3;c++)ce[i][c]/=n;}
    for(int i=0;i<7;i++){int bj=-1;double bd=0;for(int j=0;j<7;j++){if(i<2&&j!=i)continue;double d=ce[i][0]*FR[f][j][0]+ce[i][1]*FR[f][j][1]+ce[i][2]*FR[f][j][2];if(fabs(d)>fabs(bd)){bd=d;bj=j;}}
      if(bj<0||fabs(bd)<0.9||(used>>bj&1)){ok=0;break;}used|=1<<bj;asg[i]=bj;sg[i]=bd>0?1:-1;}
    if(!ok)continue;
    // rotation minimizing sum t|R c - u|^2 : iterate small rotations (cayley)
    double R[3][3]={{1,0,0},{0,1,0},{0,0,1}};
    for(int it=0;it<3;it++){double g[3]={0,0,0},H[9]={0};
      for(int i=0;i<7;i++){double*u=FR[f][asg[i]],t=FT[f][asg[i]],w[3];for(int r=0;r<3;r++)w[r]=sg[i]*(R[r][0]*ce[i][0]+R[r][1]*ce[i][1]+R[r][2]*ce[i][2]);
        g[0]+=t*(w[1]*u[2]-w[2]*u[1]);g[1]+=t*(w[2]*u[0]-w[0]*u[2]);g[2]+=t*(w[0]*u[1]-w[1]*u[0]);
        double d=w[0]*u[0]+w[1]*u[1]+w[2]*u[2];for(int r=0;r<3;r++)for(int q=0;q<3;q++)H[3*r+q]+=t*((r==q)*d-0.5*(w[r]*u[q]+w[q]*u[r]));}
      if(!chol(3,H,g))break; double x=g[0]/2,y=g[1]/2,z=g[2]/2,n=1+x*x+y*y+z*z; // quaternion (1,x,y,z)
      double Q[3][3]={{(1+x*x-y*y-z*z)/n,2*(x*y-z)/n,2*(x*z+y)/n},{2*(x*y+z)/n,(1-x*x+y*y-z*z)/n,2*(y*z-x)/n},{2*(x*z-y)/n,2*(y*z+x)/n,(1-x*x-y*y+z*z)/n}};
      double T[3][3];for(int r=0;r<3;r++)for(int q=0;q<3;q++)T[r][q]=Q[r][0]*R[0][q]+Q[r][1]*R[1][q]+Q[r][2]*R[2][q];memcpy(R,T,sizeof R);}
    double E=0;for(int i=0;i<7;i++){double*u=FR[f][asg[i]];double lo=1;for(int k=0;k<cc[i]->nvert;k++){double d=0;for(int r=0;r<3;r++)d+=u[r]*(R[r][0]*cc[i]->a[k][0]+R[r][1]*cc[i]->a[k][1]+R[r][2]*cc[i]->a[k][2]);d*=sg[i]/cc[i]->n[k];if(!(d>-2&&d<2))d=-1;if(d<lo)lo=d;}E+=2*FT[f][asg[i]]*(1-lo);if(lo<=0)E=1e9;}
    if(E<best)best=E;}
  return best;}

/* RIGOROUS TEST. g is any array of doubles. D_i = sum_s s_i g_s, S = sum_s |g_s|,
   m = min <D_i, a>/|a| over all cell vertices a.  Accept iff m>0 and S < TARGET*m. */
static int certify(const Node*nd,double g[NS][3]){
  double D[N][3]={{0}},S=0,m=1e9;
  for(int s=0;s<NS;s++){S+=sqrt(g[s][0]*g[s][0]+g[s][1]*g[s][1]+g[s][2]*g[s][2]);for(int i=0;i<N;i++)for(int c=0;c<3;c++)D[i][c]+=SG[s][i]*g[s][c];}
  if(D[0][2]<m)m=D[0][2];
  for(int i=0;i<6;i++){const Cell*c=&C[nd->c[i]];for(int k=0;k<c->nvert;k++){double t=(D[i+1][0]*c->a[k][0]+D[i+1][1]*c->a[k][1]+D[i+1][2]*c->a[k][2])/c->n[k];if(t<m)m=t;}}
  return S<100&&m>0.5&&S<(TARGET+2e-8)*m;}
/* value of the hint x in a cell: sum alpha_k |a_k|; -1 if x is not in the cone */
static double hintval(const Node*nd){double tot=0;tot+=fabs(nd->x[0][2]);
  for(int i=0;i<6;i++){const Cell*c=&C[nd->c[i]];const double*x=nd->x[i+1];double al[3]={0,0,0};
    if(c->nvert==2){double d=c->a[0][0]*c->a[1][2]-c->a[0][2]*c->a[1][0];al[0]=(x[0]*c->a[1][2]-x[2]*c->a[1][0])/d;al[1]=(c->a[0][0]*x[2]-c->a[0][2]*x[0])/d;}
    else{const double*a=c->a[0],*b=c->a[1],*e=c->a[2];
      #define DET(p,q,r) (p[0]*(q[1]*r[2]-q[2]*r[1])-p[1]*(q[0]*r[2]-q[2]*r[0])+p[2]*(q[0]*r[1]-q[1]*r[0]))
      double d=DET(a,b,e);al[0]=DET(x,b,e)/d;al[1]=DET(a,x,e)/d;al[2]=DET(a,b,x)/d;}
    for(int k=0;k<c->nvert;k++){if(al[k]<-1e-9)return -1;tot+=al[k]*c->n[k];}}
  return tot;}
static long nsolve=0,nang=0,ndual=0,nloc=0,nsplit=0,nhint=0,nodes=0;static double minr2=1;
static FILE*SAMPLE=0;static long SMOD=0;
static int pickblock(const Node*nd,const double*x){double sx=0,wst=0;int bi=0;for(int i=0;i<7;i++)sx+=x[i];
  for(int i=0;i<6;i++){double e=(x[i+1]+0.03*sx)*C[nd->c[i]].r2;if(e>wst){wst=e;bi=i;}}return bi;}
/* returns 0 if the node is a closed leaf, 1 if it must be split (block in *bi) */
static int process(Node*nd,int*bi){
  if(angprune(nd)){nang++;return 0;}
  double rm=0;for(int i=0;i<6;i++)if(C[nd->c[i]].r2>rm)rm=C[nd->c[i]].r2;if(rm<minr2)minr2=rm;
  if(rm<0.003&&local_E(nd)<EPS0){nloc++;return 0;}
  double t[7];
  if(rm>=0.35){nd->has=0;double w=0;*bi=0;for(int i=0;i<6;i++)if(C[nd->c[i]].r2>w){w=C[nd->c[i]].r2;*bi=i;}return 1;}
  if(nd->has&&hintval(nd)>KAP+1e-9){nhint++;for(int i=0;i<7;i++)t[i]=sqrt(nd->x[i][0]*nd->x[i][0]+nd->x[i][1]*nd->x[i][1]+nd->x[i][2]*nd->x[i][2]);*bi=pickblock(nd,t);return 1;}
  Prob P;P.cone=1;int n=1;P.blk[0]=0;P.a[0][0]=P.a[0][1]=0;P.a[0][2]=1;P.w[0]=1;
  for(int i=0;i<6;i++){Cell*c=&C[nd->c[i]];for(int k=0;k<c->nvert;k++){P.blk[n]=i+1;for(int q=0;q<3;q++)P.a[n][q]=c->a[k][q]/c->n[k];P.w[n]=1;n++;}}
  P.nv=n;double al[21],g[NS][3],lb,ub;int it;nsolve++;
  int st=solve(&P,TARGET,KAP,al,g,&lb,&ub,1e-10,&it);
  if(st==1&&certify(nd,g)){ndual++;
    if(SAMPLE&&ndual%SMOD==1){for(int i=0;i<6;i++){Cell*c=&C[nd->c[i]];for(int k=0;k<c->nvert;k++)fprintf(SAMPLE,"%a %a %a ",c->a[k][0],c->a[k][1],c->a[k][2]);}
      for(int s=0;s<NS;s++)fprintf(SAMPLE,"%a %a %a ",g[s][0],g[s][1],g[s][2]);fprintf(SAMPLE,"\n");}
    return 0;}
  memset(t,0,sizeof t);memset(nd->x,0,sizeof nd->x);for(int k=0;k<n;k++){t[P.blk[k]]+=al[k];for(int q=0;q<3;q++)nd->x[P.blk[k]][q]+=al[k]*P.a[k][q];}
  double M=0;for(int s=0;s<NS;s++){double r=0;for(int c=0;c<3;c++){double v=0;for(int i=0;i<7;i++)v+=SG[s][i]*nd->x[i][c];r+=v*v;}if(r>M)M=r;}M=1/sqrt(M);for(int i=0;i<7;i++)for(int c=0;c<3;c++)nd->x[i][c]*=M;
  nd->has=1;*bi=pickblock(nd,t);return 1;}
/* the children cover the node: a block (or all m equal blocks) is bisected; m+1 multisets */
static int children(const Node*nd,int bi,Node*out){int k[2];kids(nd->c[bi],k);
  if(bi==0){for(int e=0;e<2;e++){out[e]=*nd;out[e].c[0]=k[e];}return 2;}
  int id=nd->c[bi],m=0,pos[5];for(int i=1;i<6;i++)if(nd->c[i]==id)pos[m++]=i;
  /* put copies whose hint lies in child 0 first (heuristic only) */
  if(nd->has&&m>1){const Cell*c=&C[id];double nn[3],dd[5];for(int q=0;q<3;q++){int a=(q+1)%3,b=(q+2)%3;double mm[3];for(int z=0;z<3;z++)mm[z]=c->a[1][z]+c->a[2][z];nn[q]=c->a[0][a]*mm[b]-c->a[0][b]*mm[a];}
    double sg=nn[0]*c->a[1][0]+nn[1]*c->a[1][1]+nn[2]*c->a[1][2];for(int i=0;i<m;i++){const double*x=nd->x[pos[i]+1];dd[i]=(nn[0]*x[0]+nn[1]*x[1]+nn[2]*x[2])*(sg>0?1:-1);}
    for(int i=1;i<m;i++)for(int j=i;j>0&&dd[j]>dd[j-1];j--){double d=dd[j];dd[j]=dd[j-1];dd[j-1]=d;int p=pos[j];pos[j]=pos[j-1];pos[j-1]=p;}}
  for(int e=0;e<=m;e++){out[e]=*nd;for(int i=0;i<m;i++)out[e].c[pos[i]]=i<e?k[0]:k[1];}
  return m+1;}
static int base[12],mir[12],arcs[2];
static void setup(void){init_sg();init_signs();init_frames();memset(&POLE,0,sizeof POLE);POLE.nvert=1;POLE.a[0][2]=1;POLE.n[0]=1;
  /* 12 triangles: the faces x=1, y=1, z=1 of the cube, each cut along both diagonals */
  int q=0;for(int f=0;f<3;f++){double p[4][2]={{-1,-1},{1,-1},{1,1},{-1,1}};double v[5][3];
    for(int k=0;k<4;k++){v[k][(f+1)%3]=p[k][0];v[k][(f+2)%3]=p[k][1];v[k][f]=1;}for(int c=0;c<3;c++)v[4][c]=(c==f);
    for(int k=0;k<4;k++){double w[3][3];memcpy(w[0],v[4],24);memcpy(w[1],v[k],24);memcpy(w[2],v[(k+1)%4],24);base[q++]=newcell(3,w);}}
  /* mirror y -> -y as a permutation of the 12 triangles (as sets of lines) */
  for(int i=0;i<12;i++){mir[i]=-1;for(int j=0;j<12;j++){int hit=0;for(int k=0;k<3;k++)for(int l=0;l<3;l++){double*a=C[base[i]].a[k],*b=C[base[j]].a[l];
      int p=(a[0]==b[0]&&-a[1]==b[1]&&a[2]==b[2]),m=(a[0]==-b[0]&&-a[1]==-b[1]&&a[2]==-b[2]);if(p||m)hit++;}
      if(hit==3)mir[i]=j;}if(mir[i]<0){fprintf(stderr,"mirror failure\n");exit(3);}}
  double w[3][3]={{0,0,1},{1,0,1},{0,0,0}};arcs[0]=newcell(2,w);double w2[3][3]={{1,0,1},{1,0,0.5},{0,0,0}};arcs[1]=newcell(2,w2);}

/* ---- coverage probe: random (and cube) configurations are followed through the tree ---- */
static unsigned long long rs=88172645463325252ULL;static double rnd(void){rs^=rs<<13;rs^=rs>>7;rs^=rs<<17;return (rs>>11)*0x1p-53;}
static double gs(void){double u=rnd()+1e-300,v=rnd();return sqrt(-2*log(u))*cos(6.283185307179586*v);}
static int inside(const Cell*c,const double*x){double tol=1e-12;
  if(c->nvert==2){double d=c->a[0][0]*c->a[1][2]-c->a[0][2]*c->a[1][0],p=(x[0]*c->a[1][2]-x[2]*c->a[1][0])/d,q=(c->a[0][0]*x[2]-c->a[0][2]*x[0])/d;return (p>-tol&&q>-tol)||(p<tol&&q<tol);}
  const double*a=c->a[0],*b=c->a[1],*e=c->a[2];double d=DET(a,b,e),p=DET(x,b,e)/d,q=DET(a,x,e)/d,r=DET(a,b,x)/d;
  return (p>-tol&&q>-tol&&r>-tol)||(p<tol&&q<tol&&r<tol);}
static int match(const Node*nd,double u[7][3],int i,int used){if(i==6)return 1;if(i==0){return inside(&C[nd->c[0]],u[1])&&match(nd,u,1,0);}
  for(int j=0;j<5;j++)if(!(used>>j&1)&&inside(&C[nd->c[i]],u[j+2])&&match(nd,u,i+1,used|1<<j))return 1;return 0;}
static int keepable(const int*t){int u[5];for(int z=0;z<5;z++)u[z]=mir[t[z]];for(int z=1;z<5;z++)for(int y=z;y>0&&u[y]<u[y-1];y--){int h=u[y];u[y]=u[y-1];u[y-1]=h;}
  for(int z=0;z<5;z++){if(u[z]<t[z])return 0;if(u[z]>t[z])return 1;}return 1;}
static int probe(long cnt){long fail=0,la=0,ld=0,ll=0;
  for(long c=0;c<cnt;c++){double w[7][3],u[7][3];
    if(c<200){double sc=c==0?0:pow(2,-(double)(c%14));for(int i=0;i<7;i++)for(int k=0;k<3;k++)w[i][k]=FR[c&1][i][k]+sc*gs();}
    else if(c%4==1){for(int i=0;i<7;i++)for(int k=0;k<3;k++)w[i][k]=(i>4&&k==0?w[i-2][k]:gs());}
    else for(int i=0;i<7;i++)for(int k=0;k<3;k++)w[i][k]=gs();
    for(int i=0;i<7;i++){double n=sqrt(w[i][0]*w[i][0]+w[i][1]*w[i][1]+w[i][2]*w[i][2]);for(int k=0;k<3;k++)w[i][k]/=n;}
    int p=0,q=1;double bd=-1;for(int i=0;i<7;i++)for(int j=0;j<i;j++){double d=fabs(w[i][0]*w[j][0]+w[i][1]*w[j][1]+w[i][2]*w[j][2]);if(d>bd){bd=d;p=j;q=i;}}
    double z[3],x[3],y[3],d=w[p][0]*w[q][0]+w[p][1]*w[q][1]+w[p][2]*w[q][2],sg=d<0?-1:1,n=0;
    for(int k=0;k<3;k++){z[k]=w[p][k];x[k]=sg*w[q][k]-fabs(d)*w[p][k];n+=x[k]*x[k];}n=sqrt(n);for(int k=0;k<3;k++)x[k]/=n;
    y[0]=z[1]*x[2]-z[2]*x[1];y[1]=z[2]*x[0]-z[0]*x[2];y[2]=z[0]*x[1]-z[1]*x[0];
    int o=0;double v[7][3];memcpy(v[0],w[p],24);memcpy(v[1],w[q],24);for(int i=0;i<7;i++)if(i!=p&&i!=q)memcpy(v[2+o++],w[i],24);
    for(int i=0;i<7;i++){u[i][0]=v[i][0]*x[0]+v[i][1]*x[1]+v[i][2]*x[2];u[i][1]=v[i][0]*y[0]+v[i][1]*y[1]+v[i][2]*y[2];u[i][2]=v[i][0]*z[0]+v[i][1]*z[1]+v[i][2]*z[2];}
    u[0][0]=u[0][1]=0;u[0][2]=1;u[1][1]=0;
    Node nd;memset(&nd,0,sizeof nd);int t[5],ok=0;
    for(int pass=0;pass<2&&!ok;pass++){if(pass)for(int i=0;i<7;i++)u[i][1]=-u[i][1];
      ok=1;for(int i=0;i<5;i++){t[i]=-1;for(int j=0;j<12;j++)if(inside(&C[base[j]],u[i+2])){t[i]=j;break;}if(t[i]<0)ok=0;}
      for(int a=1;a<5;a++)for(int b=a;b>0&&t[b]<t[b-1];b--){int h=t[b];t[b]=t[b-1];t[b-1]=h;}if(ok)ok=keepable(t);}
    if(!ok){fail++;continue;}
    nd.c[0]=inside(&C[arcs[0]],u[1])?arcs[0]:arcs[1];for(int i=0;i<5;i++)nd.c[i+1]=base[t[i]];
    if(!match(&nd,u,0,0)){fail++;continue;}
    int depth=0;for(;;){int bi;long a0=nang,d0=ndual;
      if(!process(&nd,&bi)){if(nang>a0)la++;else if(ndual>d0)ld++;else ll++;break;}
      Node ch[6];int nn=children(&nd,bi,ch),f=-1;for(int i=0;i<nn;i++)if(match(&ch[i],u,0,0)){f=i;break;}
      if(f<0||++depth>150){fail++;break;}nd=ch[f];}}
  printf("probes %ld lost %ld end_angle %ld end_dual %ld end_local %ld\n",cnt,fail,la,ld,ll);return fail!=0;}
/* usage: search part nparts maxnodes samplefile samplemod target eps0 */
int main(int ac,char**av){setup();long part=atol(av[1]),np=atol(av[2]),maxn=atol(av[3]);if(av[4][0]!='-')SAMPLE=fopen(av[4],"w");SMOD=atol(av[5]);TARGET=atof(av[6]);EPS0=atof(av[7]);if(part<0)return probe(maxn);
  static Node st[20000];int sp=0;long idx=0,kept=0;
  for(int a=0;a<2;a++)for(int i=0;i<12;i++)for(int j=i;j<12;j++)for(int k=j;k<12;k++)for(int l=k;l<12;l++)for(int m=l;m<12;m++){
    int t[5]={i,j,k,l,m},u[5];for(int z=0;z<5;z++)u[z]=mir[t[z]];
    for(int z=1;z<5;z++)for(int y=z;y>0&&u[y]<u[y-1];y--){int h=u[y];u[y]=u[y-1];u[y-1]=h;}
    int cmp=0;for(int z=0;z<5&&!cmp;z++)cmp=u[z]-t[z];if(cmp<0)continue; /* mirror image is kept instead */
    kept++;if((idx++)%np!=part)continue;
    Node x;memset(&x,0,sizeof x);x.c[0]=arcs[a];for(int z=0;z<5;z++)x.c[z+1]=base[t[z]];st[sp++]=x;}
  long roots=sp;
  while(sp){Node nd=st[--sp];nodes++;if(maxn&&nodes>maxn)break;int bi;if(process(&nd,&bi)){nsplit++;if(sp>19990){fprintf(stderr,"stack\n");return 4;}sp+=children(&nd,bi,st+sp);}}
  int complete=(sp==0&&(!maxn||nodes<=maxn));if(SAMPLE)fclose(SAMPLE);
  printf("complete %d roots_total %ld roots %ld nodes %ld split %ld angle %ld dual %ld local %ld solves %ld hints %ld cells %d minr2 %.3e\n",complete,kept,roots,nodes,nsplit,nang,ndual,nloc,nsolve,nhint,nc,minr2);
  return complete?0:1;}
'''

FAILED = []
def check(name, ok):
    print(("PASS  " if ok else "FAIL  ") + name, flush=True)
    if not ok:
        FAILED.append(name)

# ------------------------------------------------------------------ exact helpers
def sqrt_lo(q, d=10**18):            # rational lower bound of sqrt(q), error < 1/d
    q = F(q)
    return F(math.isqrt(q.numerator * d * d // q.denominator), d)
def sqrt_hi(q, d=10**18):
    return sqrt_lo(q, d) + F(1, d)
R3LO, R3HI = sqrt_lo(3), sqrt_hi(3)

class Q3:                            # a + b sqrt(3), exact
    def __init__(s, a, b=0): s.a, s.b = F(a), F(b)
    def __add__(s, o): o = o if isinstance(o, Q3) else Q3(o); return Q3(s.a + o.a, s.b + o.b)
    __radd__ = __add__
    def __mul__(s, o): o = o if isinstance(o, Q3) else Q3(o); return Q3(s.a*o.a + 3*s.b*o.b, s.a*o.b + s.b*o.a)
    __rmul__ = __mul__
    def __eq__(s, o): o = o if isinstance(o, Q3) else Q3(o); return s.a == o.a and s.b == o.b
    def lo(s): return s.a + s.b * (R3LO if s.b >= 0 else R3HI)
    def hi(s): return s.a + s.b * (R3HI if s.b >= 0 else R3LO)
def qsum(it):
    t = Q3(0)
    for x in it: t = t + x
    return t

def inverse(A):
    n = len(A)
    M = [list(A[i]) + [F(int(i == j)) for j in range(n)] for i in range(n)]
    for c in range(n):
        p = next(i for i in range(c, n) if M[i][c] != 0)
        M[c], M[p] = M[p], M[c]
        iv = 1 / M[c][c]
        M[c] = [x * iv for x in M[c]]
        for i in range(n):
            if i != c and M[i][c] != 0:
                f = M[i][c]
                M[i] = [x - f * y for x, y in zip(M[i], M[c])]
    return [r[n:] for r in M]

def nullspace(R, n):
    R = [list(r) for r in R]; piv = []; r = 0
    for c in range(n):
        p = next((i for i in range(r, len(R)) if R[i][c] != 0), None)
        if p is None: continue
        R[r], R[p] = R[p], R[r]
        iv = 1 / R[r][c]; R[r] = [x * iv for x in R[r]]
        for i in range(len(R)):
            if i != r and R[i][c] != 0:
                f = R[i][c]; R[i] = [x - f * y for x, y in zip(R[i], R[r])]
        piv.append(c); r += 1
    out = []
    for f in range(n):
        if f in piv: continue
        v = [F(0)] * n; v[f] = F(1)
        for i, c in enumerate(piv): v[c] = -R[i][f]
        out.append(v)
    return out

def posdef(M):                       # exact LDL^T test, True iff positive definite
    M = [list(r) for r in M]; n = len(M)
    for c in range(n):
        if M[c][c] <= 0: return False
        for i in range(c + 1, n):
            f = M[i][c] / M[c][c]
            if f: M[i] = [x - f * y for x, y in zip(M[i], M[c])]
    return True

def form(rows, B):                   # matrix of sum_k w_k <r_k, y>^2 in the basis B
    n = len(B); M = [[F(0)] * n for _ in range(n)]
    for w, r in rows:
        q = [sum((x * y for x, y in zip(r, b) if x and y), F(0)) for b in B]
        for i in range(n):
            if q[i]:
                for k in range(n): M[i][k] += w * q[i] * q[k]
    return M
def pencil(a, M, K): return [[a * x - y for x, y in zip(r, q)] for r, q in zip(M, K)]

# ------------------------------------------------------------------ the cube
Y = [(1,0,0), (0,1,0), (0,0,1), (1,1,1), (1,-1,-1), (-1,1,-1), (-1,-1,1)]      # x_i = Y_i / sqrt 27
SIGNS = [(1,) + s for s in itertools.product((1, -1), repeat=6)]
SUMS = [tuple(sum(s[i] * Y[i][c] for i in range(7)) for c in range(3)) for s in SIGNS]
ACT = [j for j in range(64) if sum(z * z for z in SUMS[j]) == 27]
KAPPA = Q3(F(4, 3), F(1, 3))                                                   # (4 + sqrt 3)/3
def weight(v): return Q3(F(1, 2), F(-1, 4)) if max(map(abs, v)) == 5 else Q3(F(-7, 6), F(5, 6))
I27 = Q3(0, F(1, 9))                                                           # 1/sqrt 27
UDIR = [[(Q3(1) if i < 3 else Q3(0, F(1, 3))) * Y[i][c] for c in range(3)] for i in range(7)]
T = [I27] * 3 + [Q3(F(1, 3))] * 4                                              # t_i = |x_i|

def joint_ok(w):                     # sum_s p_s = kappa and sum_s s_i p_s v_s = u_i, p_s > 0
    if not all(p.lo() > 0 for p in w) or not qsum(w) == KAPPA: return False
    return all(qsum(w[k] * I27 * (SIGNS[j][i] * SUMS[j][c]) for k, j in enumerate(ACT)) == UDIR[i][c]
               for i in range(7) for c in range(3))

def step1():
    print("\n[1] The cube: exact value and exact joint measurement")
    n2 = [sum(z * z for z in v) for v in SUMS]
    check("max over signs of |sum s_i Y_i|^2 is 27, attained by 16 antipodal pairs", max(n2) == 27 and len(ACT) == 16)
    check("L/M = (3 + 4 sqrt3)/sqrt27 = (4 + sqrt3)/3", qsum(T) == KAPPA and
          Q3(3, 4) * I27 == KAPPA)
    check("3/(4+sqrt3) * (4+sqrt3)/3 = 1", Q3(F(12, 13), F(-3, 13)) * KAPPA == 1)
    w = [weight(SUMS[j]) for j in ACT]
    check("weights p_s > 0, sum p_s = kappa, sum s_i p_s v_s = u_i  (joint measurement at 3/(4+sqrt3))", joint_ok(w))
    check("the 16 active sign vectors span R^7", len(nullspace([[F(x) for x in SIGNS[j]] for j in ACT], 7)) == 0)
    bad = list(w); bad[0] = bad[0] + F(1, 10**6)
    check("negative control: a weight changed by 1e-6 is rejected", not joint_ok(bad))

# ------------------------------------------------------------------ the local theorem
LAM, BIG, BETA, NORM, EPS = F(52, 100), F(604, 100), F(15), F(13, 10), F(1, 2000)

def step2():
    print("\n[2] Local theorem: E <= 1/2000 implies L/M <= (4+sqrt3)/3")
    plo = [weight(SUMS[j]).lo() for j in ACT]
    tlo = [t.lo() for t in T]
    pr = [F(round(p * 4096), 4096) for p in plo]
    V = [SUMS[j] for j in ACT]; S = [SIGNS[j] for j in ACT]
    # W_j^{-1} = p (I + 15 v v^T), a rational choice;  A = W^{-1} B^T (B W^{-1} B^T)^{-1}
    Wi = [[[pr[j] * (int(a == b) + 15 * F(V[j][a] * V[j][b], 27)) for b in range(3)] for a in range(3)] for j in range(16)]
    G = [[sum(S[j][i] * S[j][k] * Wi[j][a][b] for j in range(16)) for k in range(7) for b in range(3)]
         for i in range(7) for a in range(3)]
    Gi = inverse(G)
    SG = [[[sum(S[j][i] * Gi[3*i + b][c] for i in range(7)) for c in range(21)] for b in range(3)] for j in range(16)]
    A = [[[sum(Wi[j][a][b] * SG[j][b][c] for b in range(3)) for c in range(21)] for a in range(3)] for j in range(16)]
    check("linear response is exact: sum_s s_i A_s y = y_i for all y in R^21",
          all(sum(S[j][i] * A[j][a][c] for j in range(16)) == int(3*i + a == c)
              for i in range(7) for a in range(3) for c in range(21)))
    gauge = []
    for c in range(3):
        a, b = (c + 1) % 3, (c + 2) % 3; r = [F(0)] * 21
        for i in range(7): r[3*i + b] += Y[i][a]; r[3*i + a] -= Y[i][b]
        gauge.append(r)
    tang = [[F(Y[i][c]) if k == i else F(0) for k in range(7) for c in range(3)] for i in range(7)]
    B18, B11 = nullspace(gauge, 21), nullspace(gauge + tang, 21)
    check("gauge space has dimension 18, tangent gauge space has dimension 11", (len(B18), len(B11)) == (18, 11))
    Trows = [(tlo[k // 3], [F(int(k == l)) for l in range(21)]) for k in range(21)]
    T18, T11 = form(Trows, B18), form(Trows, B11)
    par = [[sum(V[j][a] * A[j][a][c] for a in range(3)) for c in range(21)] for j in range(16)]   # sqrt27 <v_s, A_s y>
    rows = [(1 / plo[j], A[j][a]) for j in range(16) for a in range(3)] + [(-F(1, 27) / plo[j], par[j]) for j in range(16)]
    Q18, Q11 = form(rows, B18), form(rows, B11)
    check("sum |P_s A_s y|^2 / p_s <= 0.52 |y|_T^2 on the tangent gauge space", posdef(pencil(LAM, T11, Q11)))
    check("sum |P_s A_s y|^2 / p_s <= 6.04 |y|_T^2 on the gauge space", posdef(pencil(BIG, T18, Q18)))
    check("|<v_s, A_s y>| <= 15 p_s |y|_T on the gauge space, all 16 s",
          all(posdef(pencil(BETA**2, T18, form([(F(1, 27) / plo[j]**2, par[j])], B18))) for j in range(16)))
    check("1/(4 t_min) <= 1.3", 1 / (4 * min(tlo)) <= NORM)
    lhs = (sqrt_hi(LAM) + sqrt_hi(BIG * NORM * EPS))**2
    check("final inequality (sqrt .52 + sqrt(6.04*1.3*eps))^2 < 1 - 15 sqrt(eps)", lhs < 1 - BETA * sqrt_hi(EPS))
    check("negative control: the constant 0.50 instead of 0.52 is rejected", not posdef(pencil(F(1, 2), T11, Q11)))
    check("negative control: eps = 1/1000 is rejected by the final inequality",
          not (sqrt_hi(LAM) + sqrt_hi(BIG * NORM / 1000))**2 < 1 - BETA * sqrt_hi(F(1, 1000)))

# ------------------------------------------------------------------ exact re-check of a dual certificate
def exact_cert(cells, g, bound):
    """cells: 7 lists of integer/rational vectors a.  True iff  (sum|g_s|) |a| < bound * <sum s_i g_s, a>  for all a."""
    Sup = sum((sqrt_hi(sum(z * z for z in v), 10**15) for v in g), F(0))
    for i in range(7):
        D = [sum((SIGN_C[s][i] * g[s][c] for s in range(64)), F(0)) for c in range(3)]
        for a in cells[i]:
            ip = sum(x * y for x, y in zip(D, a))
            if ip <= 0 or not Sup * Sup * sum(z * z for z in a) < (bound * ip)**2: return False
    return True
SIGN_C = [[1] + [-1 if s >> i & 1 else 1 for i in range(6)] for s in range(64)]          # sign order of the C code

def parse(line):
    z = [F(float.fromhex(t)) for t in line.split()]
    vec = [z[k:k+3] for k in range(0, len(z), 3)]
    cells = [[[F(0), F(0), F(1)]], vec[0:2]] + [vec[2 + 3*i: 5 + 3*i] for i in range(5)]
    return cells, vec[17:]

def exact_primal(cells, rng):        # exact lower bound on L/M for one random configuration inside the cells
    x = []
    for c in cells:
        w = [F(rng.randint(1, 50)) for _ in c]
        x.append([sum(w[k] * c[k][j] for k in range(len(c))) for j in range(3)])
    L = sum(sqrt_lo(sum(z * z for z in v), 10**9) for v in x)
    M2 = max(sum(sum(SIGN_C[s][i] * x[i][c] for i in range(7))**2 for c in range(3)) for s in range(64))
    return L / sqrt_hi(M2, 10**9)

TARGET = "1.91068350252"             # float(TARGET) + 2e-8 is the largest bound the C code accepts
def step3(part, nparts):
    print("\n[3] Exhaustive search over all direction 7-tuples")
    check("target + 1e-7 <= (4+sqrt3)/3", F(TARGET) + F(1, 10**7) <= KAPPA.lo())
    check("packing bound: two of 7 lines have angle theta with cos(theta) >= 23/49 > 1/sqrt5",
          2 * F(6, 7)**2 - 1 == F(23, 49) and F(23, 49)**2 > F(1, 5))
    cc = next((c for c in ("cc", "clang", "gcc") if shutil.which(c)), None)
    if cc is None: check("C compiler present", False); return
    d = tempfile.mkdtemp(prefix="op0035_")
    try:
        for n, t in (("solver.c", SOLVER), ("search.c", SEARCH)):
            with open(os.path.join(d, n), "w") as f: f.write(t)
        run = lambda *a: subprocess.run(a, cwd=d, capture_output=True, text=True)
        r = run(cc, "-O3", "-march=native", "-ffast-math", "-c", "solver.c", "-o", "solver.o")
        if r.returncode: r = run(cc, "-O2", "-c", "solver.c", "-o", "solver.o")
        r2 = run(cc, "-O2", "-ffp-contract=off", "-c", "search.c", "-o", "search.o")
        r3 = run(cc, "solver.o", "search.o", "-o", "search", "-lm")
        check("C programs compile", r.returncode == r2.returncode == r3.returncode == 0)
        exe = os.path.join(d, "search")
        def go(part, np, mx, target=TARGET, eps="0.00048", sample="-", mod=1):
            r = run(exe, str(part), str(np), str(mx), sample, str(mod), target, eps)
            w = r.stdout.split(); return {w[i]: w[i+1] for i in range(0, len(w) - 1, 2)}, r.stdout.strip()
        p, txt = go(-1, 1, 5000); print("      " + txt)
        check("coverage probe: 5000 configurations each reach a closed leaf that contains them", p["lost"] == "0" and p["end_angle"] == "0")
        p, txt = go(part, nparts, 0, sample="sample.txt", mod=20000 if nparts == 1 else 20000 // min(nparts, 20))
        print("      " + txt)
        check("all 4544 root cells listed" if nparts == 1 else "part %d of %d of the 4544 root cells listed" % (part, nparts),
              p["roots_total"] == "4544" and int(p["roots"]) == len(range(part, 4544, nparts)))
        check("SEARCH TREE CLOSED: every leaf is certified", p["complete"] == "1")
        check("every visited node is either split or a closed leaf (counts add up)",
              int(p["nodes"]) == int(p["split"]) + int(p["angle"]) + int(p["dual"]) + int(p["local"]))
        print("\n[4] Negative controls for the search")
        q, _ = go(-1, 1, 1, eps="0"); check("without the local theorem the cube cell never closes", q["lost"] == "1")
        q, _ = go(-1, 1, 1, target="1.9087", eps="0"); check("the false bound L/M <= 1.9087 is not certified at the cube", q["lost"] == "1")
        q, _ = go(-1, 1, 1, target="1.9117", eps="0"); check("positive control: the weaker bound 1.9117 is certified at the cube", q["lost"] == "0" and q["end_dual"] == "1")
        print("\n[5] Exact rational re-check of sampled leaf certificates")
        with open(os.path.join(d, "sample.txt")) as f: lines = f.read().split("\n")[:-1]
        bound = F(TARGET) + F(3, 10**8); ok = True; low = True; rng = random.Random(1); neg = True
        for k, ln in enumerate(lines):
            cells, g = parse(ln); ok &= exact_cert(cells, g, bound)
            if k % 10 == 0:
                low &= exact_primal(cells, rng) < KAPPA.lo()
                h = [list(v) for v in g]; j = max(range(64), key=lambda s: sum(z * z for z in h[s])); h[j] = [-z for z in h[j]]
                neg &= not exact_cert(cells, h, bound)
        print("      certificates re-checked: %d" % len(lines))
        check("every sampled certificate holds in exact arithmetic", ok and len(lines) > 0)
        check("exact L/M of random configurations in these cells is below (4+sqrt3)/3", low)
        check("negative control: certificates with one reversed vector g_s are rejected", neg)
    finally:
        shutil.rmtree(d, ignore_errors=True)

def main():
    part, nparts = 0, 1
    if len(sys.argv) == 3 and sys.argv[1] == "--part": part, nparts = map(int, sys.argv[2].split("/"))
    elif len(sys.argv) != 1: sys.exit("usage: verify_all.py [--part k/n]")
    print("OP-0035: gamma(2,7) = 3/(4+sqrt3), certified verification")
    print("Huai-Ming Yu | Independent researcher | https://github.com/hmyuuu | hmyuuu | solver")
    step1(); step2(); step3(part, nparts)
    print()
    if FAILED: print("FAILED CHECKS: %d" % len(FAILED)); sys.exit(1)
    if nparts == 1: print("ALL CHECKS PASSED.  gamma(2,7) = 3/(4+sqrt3) = 0.52337289...")
    else: print("ALL CHECKS OF PART %d/%d PASSED (partial run: the theorem needs all %d parts)" % (part, nparts, nparts))

if __name__ == "__main__":
    main()

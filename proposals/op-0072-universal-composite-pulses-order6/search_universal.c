#include <stdio.h>
#include <stdlib.h>
#include <complex.h>
#include <math.h>
#include <string.h>
#include <time.h>
typedef double complex C;
#define MD 12
#define MN 64
int D,N,sym,nv; 
typedef struct{C a[MD][MD],b[MD][MD];} R;
static void step(R*r,C z){R n;memset(&n,0,sizeof n);for(int i=0;i<D;i++)for(int j=0;i+j<D;j++){
 C x=-conj(z)*r->b[i][j]; if(i)x+=r->a[i-1][j]; n.a[i][j]=x; C y=z*r->a[i][j]; if(j)y+=r->b[i][j-1]; n.b[i][j]=y;}*r=n;}
int nr;
static int vi(int k){return sym?(k<N-1-k?k:N-1-k):k;}
static double eval(double*x,double*res,double*J){static R pre[MN+1];C z[MN];memset(&pre[0],0,sizeof(R));pre[0].a[0][0]=1;
 for(int k=0;k<N;k++){z[k]=cexp(I*x[vi(k)]);pre[k+1]=pre[k];step(&pre[k+1],z[k]);}
 int c=0;double s=0;for(int i=0;i<D;i++)for(int j=0;i+j<D;j++)if((i+j)&1){C v=pre[N].a[i][j];res[c++]=creal(v);res[c++]=cimag(v);s+=creal(v*conj(v));}
 nr=c; if(J){memset(J,0,sizeof(double)*nr*nv);for(int k=0;k<N;k++){R d;for(int i=0;i<D;i++)for(int j=0;i+j<D;j++){d.a[i][j]=I*conj(z[k])*pre[k].b[i][j];d.b[i][j]=I*z[k]*pre[k].a[i][j];}
  for(int l=k+1;l<N;l++)step(&d,z[l]);c=0;int q=vi(k);for(int i=0;i<D;i++)for(int j=0;i+j<D;j++)if((i+j)&1){J[c++*nv+q]+=creal(d.a[i][j]);J[c++*nv+q]+=cimag(d.a[i][j]);}}}
 return s;}
static void solve(double*A,double*b,int n){for(int i=0;i<n;i++){for(int j=0;j<=i;j++){double s=A[i*n+j];for(int k=0;k<j;k++)s-=A[i*n+k]*A[j*n+k];if(i==j)A[i*n+i]=sqrt(s>1e-300?s:1e-300);else A[i*n+j]=s/A[j*n+j];}}
 for(int i=0;i<n;i++){double s=b[i];for(int k=0;k<i;k++)s-=A[i*n+k]*b[k];b[i]=s/A[i*n+i];}
 for(int i=n-1;i>=0;i--){double s=b[i];for(int k=i+1;k<n;k++)s-=A[k*n+i]*b[k];b[i]=s/A[i*n+i];}}
int main(int c,char**v){D=atoi(v[1]);N=atoi(v[2]);sym=atoi(v[3]);double T=atof(v[4]);srand48(atoi(v[5]));nv=sym?(N+1)/2:N;
 static double r[400],r2[400],J[400*64],A[64*64],g[64];double x[64],y[64],best=1e9,bx[64];long tr=0,hit=0;clock_t t0=clock();double top[8];int nt=0;
 while((double)(clock()-t0)/CLOCKS_PER_SEC<T){for(int i=0;i<nv;i++)x[i]=2*M_PI*drand48();double lam=1e-2,f=eval(x,r,J);
  for(int it=0;it<400;it++){for(int i=0;i<nv;i++){g[i]=0;for(int k=0;k<nr;k++)g[i]-=J[k*nv+i]*r[k];for(int j=0;j<=i;j++){double s=0;for(int k=0;k<nr;k++)s+=J[k*nv+i]*J[k*nv+j];A[i*nv+j]=s;}A[i*nv+i]+=lam;}
   solve(A,g,nv);double m=0;for(int i=0;i<nv;i++){y[i]=x[i]+g[i];if(fabs(g[i])>m)m=fabs(g[i]);}double f2=eval(y,r2,NULL);
   if(f2<f){double df=(f-f2)/f;memcpy(x,y,sizeof x);f=eval(x,r,J);lam*=.2;if(lam<1e-13)lam=1e-13;if(f<1e-26||df<1e-9&&it>60)break;}else{lam*=5;if(lam>1e8||m<1e-13)break;}}
  tr++;if(f<1e-22)hit++;if(f<best*0.999999){best=f;memcpy(bx,x,sizeof x);}}
 printf("j0=%d N=%d sym=%d tries=%ld hits=%ld best=%.4e phases/pi:",D-1,N,sym,tr,hit,best);double c0=bx[0];for(int i=0;i<nv;i++){double p=fmod((bx[i]-c0)/M_PI+4000,2);printf(" %.5f",p);}puts("");}

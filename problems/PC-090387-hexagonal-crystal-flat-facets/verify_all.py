"""Certificate for PC-90387. Standalone driver, no input files.
Requires Python 3, python-flint 0.9.0, and an IEEE binary64 C++17 compiler.
The single-threaded native loop is embedded below. Run without -O for clarity."""
import os
for key in ('OMP_NUM_THREADS','OPENBLAS_NUM_THREADS','RAYON_NUM_THREADS'):
    os.environ[key]='1'
from flint import ctx, arb as R, acb as C
from fractions import Fraction as Q
from functools import lru_cache
ctx.threads=1
ctx.prec=105
def ball(x):
    return R(str(x))
def check(test):
    if not test:
        raise ArithmeticError("enclosure failed")
def initial(c):
    z=(1-c)/2
    def moment(k):
        a=R(k)+R(1)/2
        b=R(4)/3
        return (z.sqrt()*(4*z).root(3)*(a.gamma()*b.gamma()/(a+b).gamma())
                *z.hypgeom_2f1(R(1)/2,a,a+b))
    u=moment(0)
    return u,u-2*z*moment(1)
def moments(x,M,beta_cos=Q(-13,25)):
    with ctx.workprec(2*M+180):
        c=ball(x)
        S=list(initial(c))
        L=list(initial(-c))
        L[1]=-L[1]
        y=ball(beta_cos)
        angle=(-y).acos()
        # Central arc in the reflected coordinate t = pi - phi
        def integ(z,analytic):
            return (2*(c+z.cos())).pow(R(1)/3,analytic=analytic)
        J=[C.integral(integ,0,angle).real,
           -C.integral(lambda z,a: z.cos()*integ(z,a),0,angle).real]
        boundary=6*(c-y)*(2*(c-y)).root(3)
        t0=R(0)
        t1=(1-y*y).sqrt()
        for m in range(1,M):
            for I in (S,L,J):
                source=boundary*t1 if I is J else 0
                I.append((source+6*m*c*I[m]-(3*m-4)*I[m-1])/(3*m+4))
            t0,t1=t1,2*y*t1-t0
    return tuple([+v for v in I] for I in (S,L,J))
def calc(x,M,y=Q(-13,25)):
    S,L,J=moments(x,M,y)
    s,l,j=S[0],L[0],J[0]
    a=(2*(1-ball(x))).root(3)
    h=(2*(1+ball(x))).root(3)
    A=(2*l+s)*a+(l+2*s)*h
    B=(l+j)*a+(j+s)*h+(l-s)*2*h
    val=sum((((2*l+s)*S[k]+(l+2*s)*L[k])*
          ((l+j)*S[k]-(j+s)*L[k]+(l-s)*J[k]))/k for k in range(1,M+1))
    return (l-s)/(l+s),val,R(0,(A*B/(2*M*M)).upper()),(S,L,J)

@lru_cache(None)
def masses(x):
    if x==1:
        return R(0),R(4).root(3)*R('1/2').gamma()*R('5/6').gamma()/R('4/3').gamma()
    c=ball(x)
    return initial(c)[0],initial(-c)[0]

def slab(x,z,M):
    # Enclose all moments for x <= c <= z, by monotonicity of the two weights
    S,L,J=moments((x+z)/2,M)
    sx,lx=masses(x)
    sz,lz=masses(z)
    def expand(V,d):
        e=R(0,d.upper())
        return [v+e for v in V]
    S=expand(S,(sx-S[0]).max(S[0]-sz))
    dl=(L[0]-lx).max(lz-L[0])
    L=expand(L,dl)
    J=expand(J,dl)
    s,l,j=S[0],L[0],J[0]
    a=(2*(1-ball(x))).root(3)
    h=(2*(1+ball(z))).root(3)
    A=(2*l+s)*a+(l+2*s)*h
    B=(l+j)*a+(j+s)*h+(l-s)*2*h
    val=sum((((2*l+s)*S[k]+(l+2*s)*L[k])*
          ((l+j)*S[k]-(j+s)*L[k]+(l-s)*J[k]))/k for k in range(1,M+1))
    return val-A*B/(2*M*M)

def cover(x0):
    bins={}
    def visit(x,z):
        m=32
        while m*m*(x-Q('.78494'))<13:
            m*=2
        q=slab(x,z,m)
        if q>0:
            bins[m]=bins.get(m,0)+1
            return q.lower()
        check(z-x>Q(1,10**10))
        t=(x+z)/2
        return visit(x,t).min(visit(t,z))
    margin=visit(x0,Q(1))
    print('Symmetric cover by mode count',bins,'minimum lower endpoint',margin)

def example(x,M,N,b=R('1e-8'),y=Q(-13,25)):
    T,v,e,(S,L,J)=calc(x,M,y)
    s,l,j=S[0],L[0],J[0]
    t=(2*l+s)/(l+2*s)
    pi=R.pi()
    c=ball(x)
    B=[R(0)]+[-2*(t*S[k]+L[k])/(3*pi*k) for k in range(1,M+1)]
    a=(2*(1-c)).root(3)
    h=(2*(1+c)).root(3)
    D=2*(t*a+h)/(3*pi)
    def integ(I,K):
        return sum(p*q for p,q in zip(I,B))+R(0,(D*K/(2*M*M)).upper())
    us=integ(S,a)/s
    ul=integ(L,h)/l
    G=(us-ul-b*(t-1))*2*s*l/(3*(l-s))
    d=b+G*3/(2*l)-ul
    q=G/2+(integ(J,2*h)+(d-b)*j)/3
    print('T',T,'G',G,'shift',d,'central balance',q)
    err=D/M+pi/(2*N)*sum(k*abs(v) for k,v in enumerate(B))
    vals=C.dft([C(v)*C(0,pi*k/(2*N)).exp() for k,v in enumerate(B)]+[C(0)]*(2*N-M-1))
    beta=ball(y).acos()
    # midpoint DFT using negative exponent convention, need to use k in [-N,0]
    loss=R(0)
    pos=R(0)
    check(b>0 and t>1 and l>s and s>0 and G>0 and c.acos()<pi*9/16<beta)
    for k in range(N):
        v=vals[-k].real+d-b+R(0,err.upper())
        if k<N*9//16:
            check(v-b*(t-1)>0)
            continue
        pos+=v.max(R(0)).upper()
        if not pi*(k+1)/N<=beta:
            loss+=v.max(R(0)).upper()
        if not pi*k/N>=beta:
            loss+=(-v).max(R(0)).upper()
    loss*=pi*h/(3*N)
    pos*=pi*h/(3*N)
    print('err',err,'loss',loss,'central positive',pos,'final',q-loss)

    check(T>R('.75079472') and q-loss>0 and pos<G/2)
    print('PASS positive resistance and all partial integrals')

def symmetric():
    check(C.dft([0,1,0,0])[1]==C(0,-1))
    example(Q('.78492'),2048,65536)
    # An inadmissible polygon with feasible averages at b=0
    T,v,e,(S,L,J)=calc(Q(4,5),256)
    c=R(4)/5
    s,l=S[0],L[0]
    t=(2*l+s)/(l+2*s)
    a=(2*(1-c)).root(3)
    h=(2*(1+c)).root(3)
    gap=sum(-2*(t*S[k]+L[k])*(S[k]/s-L[k]/l)/(3*R.pi()*k) for k in range(1,len(S)))
    gap+=R(0,(2*(t*a+h)*(a/s+h/l)/(3*R.pi()*2*256**2)).upper())
    check(gap>0 and v+e>0)
    print('EXPECTED FAIL c=4/5, mean gap',gap,'obstruction',v+e)
    x=Q('.78495')
    T,v,e,_=calc(x,1024)
    check(T<R('.75082520') and v+e>0)
    print('Symmetric cutoff T',T)
    cover(x)
    print('PASS threefold upper bound')

NATIVE = r'''
#include <cfenv>
#include <limits>
#include <algorithm>
#include <array>
#include <cmath>
#include <complex>
#include <cstdio>
#include <cstdlib>
#include <vector>
using namespace std;
using D=double;
using Z=complex<D>;
constexpr D pi=3.141592653589793, fuzz=1e-12;
struct I{
 D l,u;
 I(D a=0):l(a),u(a){}
 I(D a,D b):l(a),u(b){}
 D mid()const{return (u+l)/2;}
 D rad()const{return (u-l)/2+fuzz;}
 D mag()const{return max(abs(l),abs(u));}
};
I pad(D a,D b){return {a-fuzz*(1+abs(a)),b+fuzz*(1+abs(b))};}
I operator+(I a,I b){return pad(a.l+b.l,a.u+b.u);}
I operator-(I a,I b){return pad(a.l-b.u,a.u-b.l);}
I operator-(I a){return {-a.u,-a.l};}
I operator*(I a,I b){
 D x=a.l*b.l,y=a.l*b.u,z=a.u*b.l,t=a.u*b.u;
 return pad(min(min(x,y),min(z,t)),max(max(x,y),max(z,t)));
}
I operator/(I a,I b){if(!(b.l>0))abort();return a*pad(1/b.u,1/b.l);}
I sq(I x){return pad(x.l>0?x.l*x.l:x.u<0?x.u*x.u:0,x.mag()*x.mag());}
D sqr(D x){return x*x;}
D root(D x){return sqrt(max(x,0.));}
I rt(I x){return pad(root(x.l),root(x.u));}
D cube(D x){
 if(x<=0)return 0.; if(x>=8)return 2.;
 D y=cbrt(x);
 if(!(y<4 && y>0 && (y+1e-10)*(y+1e-10)*(y+1e-10)>x*(1+1e-13)
      && (y-1e-10)*(y-1e-10)*(y-1e-10)<x*(1-1e-13))) abort();
 return y;
}
D sin_t(D x){ // called on [-pi/2,pi/2]
 D s=1;
 for(int k=15;k>0;k--) s=1-s*x*x/((2*k)*(2*k+1));
 return s*x;
}
D sine(D x){if(x>pi)x-=2*pi;if(x>pi/2)x=pi-x;if(x< -pi/2)x=-pi-x;return sin_t(x);}
constexpr int MAX=4096;
int N;
constexpr int RES=8;
D h,cs[2*MAX*RES+1],sn[2*MAX*RES+1],mm[13][MAX],*mul,km;
int step;
void angles(){
 for(int i=0;i<=2*MAX*RES;i++){
   sn[i]=sine(pi*i/(MAX*RES));cs[i]=sine(pi/2+pi*i/(MAX*RES));
 }
}
int perm[MAX];
Z tw[MAX];
void setup(int n){
 if(n==N)return;
 if(n>MAX || n<64 || (n&(n-1)))abort();
 N=n; h=2*pi/N;
 step=MAX*RES/N;
 mul=mm[__builtin_ctz(N)];
 bool fresh=mul[1]==0;
 km=0;
 for(int i=0;i<N;i++){
    tw[i]=Z(cs[2*i*step],sn[2*i*step]);
    int b=0; for(int j=1;j<N;j*=2)b=b*2+((i&j)>0);
    perm[i]=b;
    if(fresh){D x=D(i)/N,t=0;
    if(i)for(int j=-64;j<=64;j++){D a=abs(x+j);t+=1/(a*a*a);}
    mul[i]=-sqr(sn[i*step]/pi)*t/N;}
    km-=mul[i]/(2*pi);
 }
 km+=.001;
}
void fft(Z *z){
 for(int i=0;i<N;i++)if(i<perm[i])swap(z[i],z[perm[i]]);
 for(int len=1;len<N;len*=2)for(int i=0;i<N;i+=len*2)
   for(int k=0;k<len;k++){
     Z a=z[i+k],b=z[i+k+len]*tw[k*(N/(2*len))];
     z[i+k]=a+b; z[i+k+len]=a-b;
   }
}
struct Func{
 D a[MAX],e[MAX],pot[MAX];
 D mass,radius,energy,var,errpot;
 I total()const{return pad(max(0.,mass-radius),mass+radius);}
 void init(){mass=radius=var=energy=0;}
 void add(int i,D mid,D rad,D range){
    a[i]=mid;e[i]=rad;
    mass+=mid;radius+=rad;energy+=sqr(abs(mid)+rad);var+=sqr(range);
 }
 void done(){
    mass*=h;radius=radius*h+1e-9;
    var=root(var*h)*.5+1e-9;
    energy=root(energy*h+sqr(var)-sqr(max(0.,abs(mass)-radius))/(2*pi)+1e-8);
 }
} f[10]; // 0..2 tips, 3..5 broads, 6 central window, 7..9 translations
Func field;
void potentials(Func &a,Func &b){
 Z z[MAX];
 for(int i=0;i<N;i++) z[i]=Z(a.a[i],b.a[i]);
 fft(z);
 for(int i=0;i<N;i++) z[i]=conj(z[i])*mul[i]/D(N);
 fft(z);
 for(int i=0;i<N;i++){a.pot[i]=z[i].real();b.pot[i]=-z[i].imag();}
 // Cauchy-Schwarz on omitted Fourier multipliers
 for(auto p:{&a,&b})p->errpot=1e-7+0.000027/N*root(N/(2*pi))*p->energy;
}
struct Geo {
 I c[3],co[3],si[3];
 D center[2],height[2],ratio[2],rem[2];
 I eval(int i,int k)const{
   if(k==2)return I(cs[i])-c[2];
   if(co[k].mag()>.85)return I(cs[i])*co[k]+I(sn[i])*si[k]-c[k];
   D m=cs[i]*center[k]+sn[i]*height[k]-c[k].mid();
   D r=abs(cs[i]-sn[i]*ratio[k])*co[k].rad()+rem[k]+c[k].rad()+1e-10;
   return {m-r,m+r};
 }
};
using Box=array<I,3>;
long long calls,tally[20];
D target;
int boundN;

int test(Box q,int n){
 setup(n);
 ++calls; ++tally[__builtin_ctz(n)];
 Geo g;
 for(int k=0;k<3;k++)g.c[k]=1-q[k];
 for(int k=0;k<2;k++){
    I a=g.c[k],b=g.c[2],cc=g.c[1-k];
    g.co[k]=(sq(cc)-sq(a)-sq(b))/(2*a*b);
    if(max({q[0].u,q[1].u,q[2].u})<.25){
        auto d=[](D x,D y,D z){return (z*z-x*x-y*y)/(2*x*y);};
        g.co[k]=pad(d(a.u,b.u,cc.l),d(a.l,b.l,cc.u));
    }
    if(g.co[k].l>1 || g.co[k].u< -1)return 1;
    g.co[k]={max(-1.,g.co[k].l),min(1.,g.co[k].u)};
    g.si[k]=rt(1-sq(g.co[k]))*(k?-1:1);
    if(g.co[k].mag()<=.85){
        g.center[k]=g.co[k].mid();
        g.height[k]=root(1-sqr(g.center[k]))*(k?-1:1);
        g.ratio[k]=g.center[k]/g.height[k];
        g.rem[k]=4*sqr(g.co[k].rad());
    }
 }
 for(int k=0;k<7;k++)f[k].init();
 int half=int(.34/h+.5);
 I left[3];for(int i=0;i<3;i++)left[i]=g.eval(0,i);
 for(int i=0;i<N;i++){
    D lowerarea[7]={},upperarea[7]={},low[7],high[7]={};
    int pieces=1;
    if(N>=128)for(int k=0;k<3;k++){
        if(min(abs(left[k].l),abs(left[k].u))<h*(.8+2*root(q[k].u)) || (left[k].l<=0 && left[k].u>=0))pieces=RES;
    }
    int ds=step/pieces;
    D hz=h/pieces;
    for(int sub=0;sub<pieces;sub++){
    int b0=2*i*step+2*sub*ds;
    I mid[3],end[3],span[3];
    D hi=8,lo=8,mx=8,leftmin=8,rightmin=8;
    int mask=0,force=-1;
    for(int k=0;k<3;k++){
        mid[k]=g.eval(b0+ds,k);end[k]=g.eval(b0+2*ds,k);
        span[k]=I(min(left[k].l,end[k].l)-hz*hz/8-1e-10,max(left[k].u,end[k].u)+hz*hz/8+1e-10);
        if(span[k].u>=0)mask|=1<<k;
        if(span[k].l>0)force=k;
        hi*=span[k].mag();lo*=max(0.,max(span[k].l,-span[k].u));mx*=mid[k].mag();
        leftmin*=max(0.,max(left[k].l,-left[k].u));
        rightmin*=max(0.,max(end[k].l,-end[k].u));
        left[k]=end[k];
    }
    if(force>=0)mask=1<<force;
    else{
        int k=i<N/2?0:1;
        D upper=max(cs[b0],cs[b0+2*ds]),lower=min(cs[b0],cs[b0+2*ds]);
        if(upper+1e-10>=g.co[k].l)mask|=1<<(4-k);
        if(lower-1e-10<=g.co[k].u)mask|=1<<5;
    }
    bool unique=!(mask&(mask-1));
    if(i>=N/2-half && i<N/2+half){
        if(mask!=32)half=-1;
        if(half>0)mask|=64;
    }
    D top=min(2.,cube(hi)+2e-9);
    D v=unique?max(0.,cube(lo)-2e-9):0;
    D u=unique?min(top,cube(mx)+2e-9):top;
    D l=unique?max(0.,(cube(leftmin)+cube(rightmin))*.5-2e-9):0;
    if(!(l<=u))abort();
    for(int k=0;k<7;k++){
        bool on=(mask>>k)&1;
        low[k]=sub?min(low[k],on?v:0):(on?v:0);
        high[k]=max(high[k],on?top:0);
        if(on){lowerarea[k]+=l;upperarea[k]+=u;}
    }
    }
    for(int k=0;k<7;k++){
        D u=upperarea[k]/pieces,l=lowerarea[k]/pieces;
        f[k].add(i,(l+u)*.5,(u-l)*.5+fuzz,high[k]-low[k]+fuzz);
    }
 }
 for(int k=0;k<7;k++)f[k].done();
 I S=0,B=0,L[7];
 for(int k=0;k<7;k++){
    L[k]=f[k].total();
    if(k<3)S=S+L[k];else if(k<6)B=B+L[k];
 }
 if(((1-target)*B-(1+target)*S).u<0)return 1;
 if(S.l>2*pi*(1-target)+1e-10)return 1;
 if(half<0)return 0; if(min(min(L[3].l,L[4].l),L[5].l)<.6 || L[0].u>.8 || L[6].l<.3)return 0;
 I H=(B+2*S)/(6*rt(3)), t[3];
 for(int k=0;k<3;k++)t[k]=2-rt(3)*L[k]/(2*H);
 for(int k=0;k<3;k++)if(!(t[k].mag()<9))abort();
 field.init();
 for(int k=7;k<10;k++)f[k].init();
 for(int i=0;i<N;i++){
    D a=0,r=0;
    for(int k=0;k<3;k++){
        a+=t[k].mid()*f[k].a[i]+f[k+3].a[i];
        r+=t[k].mag()*f[k].e[i]+t[k].rad()*f[k].a[i]+f[k+3].e[i];
        int j=(k+1)%3;
        f[7+k].add(i,f[k+3].a[i]-f[k].a[i]-f[j+3].a[i]+f[j].a[i],
        f[k+3].e[i]+f[k].e[i]+f[j+3].e[i]+f[j].e[i]+1e-10,0);
    }
    if(!(abs(a)<9 && abs(a)+r<30))abort();
    for(int k=7;k<10;k++) if(!(abs(f[k].a[i])<9 && abs(f[k].a[i])+f[k].e[i]<30))abort();
    field.add(i,a,r+1e-10,0);
 }
 // within-cell deviations of the summed densities
 D eps=0;
 for(int k=0;k<3;k++){
    eps+=sqr(t[k].mag()*f[k].var)+sqr(f[k+3].var);
    int j=(k+1)%3;
    f[7+k].var=8*((sqr(f[k].var)+sqr(f[k+3].var)+sqr(f[j].var)+sqr(f[j+3].var))/h);
    f[7+k].done();
 }
 field.var=4*eps/h;field.done();
 potentials(f[0],f[3]);potentials(f[4],f[5]);potentials(f[6],field);potentials(f[7],f[8]);potentials(f[9],f[0]);
 I A[4][7];
 for(int k=0;k<4;k++){
    Func &Y=k?f[k+6]:field;
    for(int j:{0,3,4,5,6}){
        Func &X=f[j];
        D est=0;
        for(int i=0;i<N;i++)est+=X.a[i]*Y.pot[i];
        D val=j==0?0:h*est/X.mass;
        D res=0;
        for(int i=0;i<N;i++)res+=X.e[i]*abs(Y.pot[i]-val)+Y.e[i]*abs(X.pot[i]);
        D err=h*res+km*X.radius*Y.radius
               +Y.errpot*(X.mass+X.radius)+X.errpot*Y.radius
               +h/pi*(X.var*Y.energy+X.energy*Y.var)+2e-8;
        A[k][j]=j==0?I(h*est-err,h*est+err):I(val-err/L[j].l,val+err/L[j].l);
    }
 }
 I avg[4];
 D lam=10,D0=0,E=0,M=0,V=0;
 I avgInv=(1/L[3]+1/L[4]+1/L[5])/3;
 for(int k=0;k<4;k++){
    auto &a=A[k];
    avg[k]=(a[3]+a[4]+a[5])/3;
    if(!k){
        for(int i=0;i<3;i++){
           D0=max(D0,((2*a[3+i]-a[3+(i+1)%3]-a[3+(i+2)%3])/3).mag());
           E=max(E,((2/L[3+i]-1/L[3+(i+1)%3]-1/L[3+(i+2)%3])/3).mag());
        }
    }else{
        for(int i:{k-1,k%3}){
           I y=(2*a[3+i]-a[3+(i+1)%3]-a[3+(i+2)%3])/3;
           lam=min(lam,i==k-1?-y.u:y.l);
        }
        M=max(M,(a[0]-L[0]*avg[k]).mag());
        V=max(V,(a[6]-a[5]).mag());
    }
 }
 if(lam<=0)return 0;
 D F=max(M/lam,L[0].u);
 D den=(1-L[0]*avgInv).l-F*E;
 if(den<.01||t[0].l<1)return 0;
 D upper=((A[0][0]-L[0]*avg[0]).u+F*D0)/den+1e-8;
 D lower=((A[0][5]-A[0][6]).l-V*D0/lam)/((1/L[6]+1/L[5]).u+V*E/lam)-1e-8;
 return upper<0 || upper<lower;
}
int leaves=0;
bool visit(Box a,int dep){
 for(int k=1;k<3;k++)a[k].l=max(a[k].l,a[k-1].l);
 for(int k=1;k>=0;k--)a[k].u=min(a[k].u,a[k+1].u);
 int i=0;
 for(int k=0;k<3;k++){
    if(a[k].u<=a[k].l)return true;
    if(a[k].rad()>a[i].rad())i=k;
 }
 D r=a[i].rad();
 int n=r>.002?64:r>.0005?128:r>.00012?256:r>.00003?512:r>.000007?1024:2048;
 if(test(a,min(n,boundN))){leaves++;return true;}
 if(dep>=48){
   printf("unresolved %g %g %g\n",a[0].mid(),a[1].mid(),a[2].mid());
   return false;
 }
 Box b=a;a[i].u=b[i].l=a[i].mid();
 return visit(a,dep+1)&&visit(b,dep+1);
}
int main(){
 static_assert(sizeof(double)==8 && std::numeric_limits<double>::is_iec559);
 if(std::fegetround()!=FE_TONEAREST)abort();
 angles(); target=.75575; boundN=2048;
 I A(0,.5);
 bool ok=visit({A,A,A},0);
 printf("target %.8g %s boxes %lld leaves %d\n",target,ok?"PASS":"FAIL",calls,leaves);
 for(int i=6;i<=12;i++)printf("  N=%d tests=%lld\n",1<<i,tally[i]);
 return ok?0:1;
}
'''

def universal():
    from pathlib import Path
    import tempfile
    import subprocess
    with tempfile.TemporaryDirectory(dir='.') as folder:
        d=Path(folder).resolve()
        src=d/'angular.cpp'
        src.write_text(NATIVE, encoding='utf-8')
        exe=d/'angular'
        subprocess.run(['c++','-std=c++17','-O3','-fno-fast-math','-ffp-contract=off',
                        str(src),'-o',str(exe)],check=True)
        subprocess.run([str(exe)],check=True)

def finish():
    lo,hi=Q('.75079472'),Q('.75575')
    check(hi-lo<Q(1,200))
    print('PASS PC-90387',lo,hi,'width',hi-lo)

if __name__=='__main__':
    import sys
    symmetric()
    sys.stdout.flush()
    universal()
    finish()

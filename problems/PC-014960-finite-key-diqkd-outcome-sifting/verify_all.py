"""Reconstruct and check the certificate for PC-14960 using only Python 3."""
import math
from fractions import Fraction as Q
from functools import lru_cache



def check(condition, message):
    if not condition:
        raise ValueError(message)

if not __debug__:
    raise SystemExit("Run the verifier without -O or -OO.")

# First basis vector denotes outcome 1. Matrix dimensions here are 2 or 4.
R4 = range(4)
IJ = [(i, j) for i in R4 for j in R4]
Z = (1, 1, -1, -1)
scale = 10**9
unit = 10**6
penalty = [0,0,0,0,4950,0,111100]
shift = 1
weight = 184500
unum = 447
uden = 1000


def kron(x,y):
    return [[a*b for a in r for b in s] for r in x for s in y]


def transpose(x):
    return list(zip(*x))


def dot(x,y):
    return x[0]*y[0]+x[1]*y[1]+x[2]*y[2]+x[3]*y[3]


def mul(x,y):
    z=transpose(y)
    return [[dot(r,c) for c in z] for r in x]


def eye(n):
    return [[int(i==j) for j in range(n)] for i in range(n)]


def mat(x):
    return [x[i:i+4] for i in range(0,16,4)]


def plus(x,y,w=1):
    return [[a+w*b for a,b in zip(r,s)] for r,s in zip(x,y)]


def times(x,w):
    return [[w*a for a in r] for r in x]


def projector(chart,a,b,d):
    # polar form of (t,1)^t (t,1), t in [0,1], or interchange basis
    s=2*a*b
    v=(a+b)*d
    t=2*d*d
    if chart:
        s,t=t,s
    return [[s,v],[v,t]],[[t,-v],[-v,s]],s+t


def witness(c,e):
    C,U,m=c
    D,V,n=e
    A=[[0,0],[0,m]]
    X=[[m,0],[0,0]]
    B=[[0,0],[0,n]]
    Y=[[n,0],[0,0]]
    events = [kron(A,Y),kron(X,B),kron(A,V),kron(X,D),kron(C,Y),kron(U,B),kron(C,D)]
    w=plus(times(kron(A,B),unit),eye(4),-shift*m*n)
    for i,h in enumerate(events):
        w=plus(w,h,-penalty[i]-(unit if i in (2,5,6) else 0))
    return w,m*n

# A numerical search for witness matrices. No floating-point result here
# is trusted. A failure to locate a certificate is a hard error below.


def chol(a):
    n=len(a)
    l=[[0.]*n for i in range(n)]
    for i in range(n):
        p=l[i]
        for j in range(i+1):
            q=l[j]
            s=a[i][j]
            for k in range(j):
                s-=p[k]*q[k]
            if i!=j:
                p[j]=s/q[j]
            elif s>0:
                p[i]=math.sqrt(s)
            else:
                return None
    return l


def solve(l,b):
    x=b[:]
    for i,r in enumerate(l):
        for j in range(i):
            x[i]-=r[j]*x[j]
        x[i]/=r[i]
    for i in reversed(range(len(x))):
        x[i]/=l[i][i]
        for j in range(i):
            x[j]-=l[i][j]*x[i]
    return x


def logdet(l):
    return 2*sum(math.log(l[i][i]) for i in R4)
u=unum/uden


def residual(t,m):
    v=transpose(t)
    return [[(Z[i]-Z[j])*(t[i][j]-t[j][i])/2-m[i][j]
             -(1+u)*dot(t[i],t[j])/2-(1-u)*dot(v[i],v[j])/2 for j in R4] for i in R4]


def direction(t,l):
    # Newton ascent for log det(residual + lambda I).
    r=[solve(l,b) for b in eye(4)]
    at=[[-(1-u)*t[i][j]+(Z[i] if i==j else 0) for j in R4] for i in R4]
    b=[[ -(1+u)*t[j][i]-(Z[i] if i==j else 0) for j in R4] for i in R4]
    ar=mul(at,r)
    br=mul(b,r)
    aa=mul(ar,transpose(at))
    bb=mul(br,transpose(b))
    ab=mul(ar,transpose(b))
    h=[]
    for ij,(i,j) in enumerate(IJ):
        h.append([((aa[i][k]*r[j][v]+ar[i][v]*ar[k][j])+
                   (bb[j][v]*r[i][k]+br[j][k]*br[v][i])+
                   (ar[i][k]*br[v][j]+ab[i][v]*r[j][k])+
                   (ar[k][i]*br[j][v]+ab[k][j]*r[i][v]))/2+
                  ((1+u)*r[i][k] if j==v else 0)+((1-u)*r[j][v] if i==k else 0)
                  for k,v in IJ[:ij+1]])
    g=[ar[i][j]+br[j][i] for i,j in IJ]
    d=solve(chol(h),g)
    return mat(d),sum(x*y for x,y in zip(g,d))


def search(m,t):
    Id=eye(4)
    offset=2.
    for it in range(160):
        res=residual(t,m)
        l=chol(res)
        if l and it==0:
            offset=0.
        else:
            while not chol(plus(res,Id,offset)):
                offset=2*offset+1e-8
            # Try reducing the barrier shift.
            for k in range(40 if it==0 else 0):
                if chol(plus(res,Id,offset*.6)):
                    offset*=.6
                else:
                    break
            l=chol(plus(res,Id,offset))
        d,dec=direction(t,l)
        if dec<.01 and not offset:
            return t

        f=logdet(l)
        a=1.
        for k in range(40):
            x=plus(t,d,a)
            ll=chol(plus(residual(x,m),Id,offset))
            if ll and logdet(ll)>=f+.01*a*dec:
                t=x
                break
            a*=.5
        if dec<.3 and offset:
            if chol(residual(t,m)):
                offset=0.
                continue
            low=0.
            high=offset
            for k in range(10):
                mid=(low+high)*.5
                if chol(plus(residual(t,m),Id,mid)):
                    high=mid
                else:
                    low=mid
            offset=high+.25*(offset-high)
    raise ArithmeticError(('search failed',offset,m))



def polar_F(x,y):
    # 4 * uden * scale**2 times the symmetric polarization
    xt,yt=transpose(x),transpose(y)
    return [[uden*scale*(Z[i]-Z[j])*(x[i][j]-x[j][i]+y[i][j]-y[j][i])
             -(uden+unum)*(dot(x[i],y[j])+dot(y[i],x[j]))
             -(uden-unum)*(dot(xt[i],yt[j])+dot(yt[i],xt[j]))
             for j in R4] for i in R4]


def positive(a):
    # Symmetric, fraction-free Schur complements.
    check(all(type(a[i][j]) is int and a[i][j]==a[j][i] for i,j in IJ),"bad matrix")
    for n in (4,3,2,1):
        h=a[0][0]
        if h<=0:
            return False
        a=[[h*a[i][j]-a[i][0]*a[0][j] for j in range(1,n)] for i in range(1,n)]
    return True


@lru_cache(None)
def vertex(i,j,x,y):
    a,b=x.numerator,x.denominator
    c,d=y.numerator,y.denominator
    w,n=witness(projector(i,a,a,b),projector(j,c,c,d))
    t=search(times(w,1/(weight*n)),times(eye(4),0))
    return [[round(z*scale) for z in r] for r in t]


def verify_box(i,j,x,y,d,candidate=vertex):
    # Unnormalized Bernstein coefficients in both coordinates.
    ts=[[candidate(i,j,Q(a,d),Q(b,d)) for b in (y,y+1)] for a in (x,x+1)]
    sums=[[(0,0)],[(0,1),(1,0)],[(1,1)]]
    coeff=[[None]*3 for k in range(3)]
    for k in range(3):
        for h in range(3):
            a,b=sums[k][0]
            c,e=sums[h][0]
            w,n=witness(projector(i,x+a,x+b,d),projector(j,y+c,y+e,d))
            f=times(eye(4),0)
            for r,s in sums[k]:
                for u1,v in sums[h]:
                    f=plus(f,polar_F(ts[r][u1],ts[s][v]))
            coeff[k][h]=(times(w,-4*uden*scale**2*len(sums[k])*len(sums[h])),
                          weight*n*len(sums[k])*len(sums[h]),f)
    # Degree (2,2) times degree (2,2), so all 25 indices must pass.
    for r in [2,1,3,0,4]:
        for s in [2,1,3,0,4]:
            m=times(eye(4),0)
            for k in range(max(0,r-2),min(2,r)+1):
                for h in range(max(0,s-2),min(2,s)+1):
                    w,n,_=coeff[k][h]
                    l,z=r-k,s-h
                    m=plus(plus(m,w,len(sums[l])*len(sums[z])),coeff[l][z][2],n)
            if not positive(m):
                return False
    return True


def cover(i,j,x=0,y=0,d=1):
    if verify_box(i,j,x,y,d):
        return 1,d
    check(d<2048,('subdivision failed',i,j,x,y,d))
    sub=[cover(i,j,2*x+a,2*y+b,2*d) for a in (0,1) for b in (0,1)]
    return sum(n for n,_ in sub),max(t for _,t in sub)

# Source data in (11,10,01,00) order. No external data files.
printed = """0.9939848305625 0.0016772430375 0.0008783402625 0.0034595861375
0.9907551763625 0.0049068972375 0.0008862111125 0.0034517152875
0.9949539201500 0.0007081534400 0.0006388507000 0.0036990757000
0.9848486222042 0.0008729597292 0.0100145486208 0.0042638694458
0.9775156493042 0.0082059326292 0.0141257381708 0.0001526798958
0.9835762722167 0.0021453097167 0.0120164986333 0.0022619194333
0.9948356614583 0.0014838718733 0.0007367281267 0.0029437385417
0.9921373177096 0.0041822156221 0.0007705468779 0.0029099197904
0.9957109010408 0.0006086322908 0.0005504093742 0.0031300572942
0.9871206246575 0.0007904517325 0.0084517649275 0.0036371586825
0.9809551559062 0.0069559204838 0.0119527086813 0.0001362149287
0.9860772142350 0.0018338621550 0.0101840961800 0.0019048274300
0.9938998979150 0.0017579270850 0.0009256770850 0.0034164979150
0.9906931322925 0.0049646927075 0.0009851406225 0.0033570343775
0.9949693281250 0.0006884968750 0.0006980406250 0.0036441343750
0.9849438305550 0.0009706680550 0.0098817444450 0.0042037569450
0.9779142690975 0.0080002295125 0.0137640038175 0.0003214975725
0.9837356045150 0.0021788940950 0.0119317642350 0.0021537371550"""
raw = [list(map(Q,line.split())) for line in printed.splitlines()]



def row(a,b,c):
    return [1-a-b+c,b-c,a-c,c]



def optical(params,eta=Q(1),mu=Q(1)):
    r,a,c,b,d,e=map(Q,params)
    out=[]
    for s in (a,c):
        for t in (b,d,e):
            pa=(s*s+r*r)/((1+r*r)*(1+s*s))
            pb=(t*t+r*r)/((1+r*r)*(1+t*t))
            z=(s*t+r)**2/((1+r*r)*(1+s*s)*(1+t*t))
            out.append(row(mu*eta*pa,mu*eta*pb,mu*eta*eta*z))
    return out



def table(index):
    # Make the printed numbers normalized and exactly nonsignalling.
    t=raw[index:index+6]
    tab=[row(sum(t[i-i%3][2:]),t[i%3][1]+t[i%3][3],t[i][3]) for i in range(6)]
    drift=max(abs(x-y) for r,s in zip(t,tab) for x,y in zip(r,s))
    check(drift<=Q(2,10**11),'source mismatch')
    if index==12:
        return tab
    # Decompose off one two-qubit behavior, then glue the local residual.
    q=optical(['-.25','0','.68','-.2','.37','0'])
    v=Q(33,1000)
    res=[[x-v*y for x,y in zip(r,s)] for r,s in zip(tab,q)]
    check(min(map(min,res))>0,'negative residual')
    bounds=[]
    for j in range(3):
        l,u=0,0
        for b in (0,1):
            a,c=res[j][3-b],res[j+3][3-b]
            m=res[j][1-b]+a
            check(m==res[j+3][1-b]+c,'Bob marginal')
            l+=max(0,a+c-m)
            u+=min(a,c)
        bounds.append((l,u))
    check(max(a for a,b in bounds)<min(b for a,b in bounds),'gluing failed')
    return tab

D=10**18


def floor18(x):
    return Q(x*D//1,D)


def ln_est(x):
    z=(x-1)/(x+1)
    check(0<=z<=Q(1,3),'log domain')
    total=Q(0)
    power=z
    for k in range(24):
        total+=2*power/(2*k+1)
        power*=z*z
    return total,total+2*power/(49*(1-z*z))
ln2lo,ln2hi=ln_est(Q(2))
check(ln2lo>Q(2,3) and ln2hi<Q(7,10),'ln 2 range')
check(Q(7,5)*(Q(1,2)+Q(14,3*86)) < Q(4,5),'log tilt coefficient')


@lru_cache(None)
def loglo(x):
    x=Q(x)
    check(0<x<=1,'probability')
    n=0
    while x<1:
        n+=1
        x*=2
    lo,hi=ln_est(x)
    b=floor18(lo/ln2hi-n)
    check(hi/ln2lo-n-b<=Q(2,D),'log width')
    return b


def entropy(x):
    return floor18(-x*loglo(x)-(1-x)*loglo(1-x)-Q(2,D))



def inputs(g,mode):
    if mode=='B':
        return [40*g,20*g,1-77*g,12*g,4*g,g]
    if mode=='J':
        return [g,g,1-5*g,g,g,g]
    check(mode=='I','input schedule')
    return [a*b for a in (1-g,g) for b in (g,g,1-2*g)]



def laws(t,p,q):
    i,j,k,m=t[2]
    keep=i*p*p+(j+k)*p+m
    flags=[i*(1-p)**2,(i*p+j)*(1-p),(i*p+k)*(1-p),keep]
    public=t[:]
    public[2]=flags
    # Loss distribution for decoding (including zero on unused positions).
    losses=[(1-keep,Q(0))]
    for a,b in ((i*p*p,k*p),(j*p,m)):
        for mass in (a*(1-q)+b*q,b*(1-q)+a*q):
            losses.append((mass,-loglo(mass/(a+b))))
    return public,losses



def moments(dist):
    check(sum(x for x,y in dist)==1 and min(x for x,y in dist)>=0,'distribution')
    mu=sum(x*y for x,y in dist)
    var=sum(x*(y-mu)**2 for x,y in dist)
    bound=max(abs(y-mu) for x,y in dist)
    return mu,var,bound



def witness_values():
    # Bell numerator from the same coefficients as in the polynomial proof.
    check(penalty[:4]==[0]*4 and penalty[5]==0,'Bell terms')
    return [[0,0,0,1],[0,0,-1,0],None,
            [0,-1,-Q(penalty[4],unit),0],[0,0,0,-1-Q(penalty[6],unit)],[0]*4]



def score_law(t,p,q,pi,beta):
    public,losses=laws(t,p,q)
    hp,hq=entropy(p),entropy(q)
    check(0<=hp<=1 and 0<=hq<=1 and 0<p<1 and 0<q<Q(1,2),'parameters')
    check(0<beta<=Q(1,100) and sum(pi)==1 and min(pi)>0,'experiment')
    kap=p*p*(1-hq)*Q(2*unit,3*weight)
    w=witness_values()
    dist=[]
    for j,r in enumerate(public):
        check(sum(r)==1 and min(r)>0,'reference')
        for y,prob in enumerate(r):
            if j==2:
                g=[2*hp/(1-p),hp/(1-p),hp/(1-p),hq][y]-kap*Q(shift,unit)
                check(g>=0,'negative key increment')
            else:
                g=kap*pi[2]*w[j][y]/pi[j]
            check(abs(beta*g)<=Q(1,10),'tilt range')
            score=floor18(g-Q(4,5)*beta*g*g+loglo(prob)-9*beta)
            dist.append((pi[j]*prob,score))
    return dist,[(pi[2]*x,y) for x,y in losses]+[(1-pi[2],0)]



def bernstein(stats,delta,n):
    mu,v,b=stats
    check(delta>0,'no concentration gap')
    exponent=n*delta**2/(2*(v+b*delta/3))
    check(exponent>=32,('inadequate concentration',float(exponent)))
    return int(exponent)

cases=[
# target, schedule, g, p, q, n, beta, m/n, ell/n
('20m','I','3e-5','.998','.25',10**19,'3e-12','.80894008','2e-6'),
('80m','I','1e-6','.99995','.39',10**24,'2e-15','.964850642','1e-7'),
('pair','I','.0017','.96','.13',10**13,'3e-8','.54028','.001'),
('weak','I','.0006','.96','.13',10**15,'4e-9','.514285','.00008'),
('20m','J','1e-5','.998','.25',10**16,'5e-9','.8089726','5e-6'),
('80m','J','4e-7','.99995','.39',10**19,'2e-10','.96485161','1e-7'),
('pair','B','.00006','.99','.1',1440000000,'1e-5','.4922','.0025'),
('pair','J','.0005','.96','.13',10**11,'1e-6','.54175','.002'),
('weak','J','.0003','.96','.13',10**13,'4e-7','.51445','.00005')]



def threshold(n,m,ell,beta):
    return (m+65+ell+Q(65)/beta)/n



def finite(t,case):
    name,mode,g,p,q,n,beta,r,k=case
    g,p,q,beta,r,k=map(Q,(g,p,q,beta,r,k))
    pi=inputs(g,mode)
    m,ell=int(n*r),int(n*k)
    check(m==n*r and ell==n*k and ell>0,'bit counts')
    scores,losses=score_law(t,p,q,pi,beta)
    sm,lm=moments(scores),moments(losses)
    cut=threshold(n,m,ell,beta)
    a=bernstein(sm,sm[0]-cut,n)
    b=bernstein(lm,Q(m-64,n)-lm[0],n)
    print('%4s %s n=%d ell=%d mean=%.12f cut=%.12f EC=%.12f exponents>=%d,%d'%
          (name,mode,n,ell,float(sm[0]),float(cut),float(lm[0]),a,b))



def limiting(t,p,q):
    public,losses=laws(t,p,q)
    w=witness_values()
    v=sum(sum(x*y for x,y in zip(r,s)) for r,s in zip(t,w) if s)-Q(shift,unit)
    bound=v*Q(2*unit,3*weight)
    check(bound<1,'entropy coefficient')
    hp,hq=entropy(p),entropy(q)
    f=public[2]
    h=(2*f[0]+f[1]+f[2])*hp/(1-p)+f[3]*hq+p*p*(1-hq)*bound
    rate=h+sum(x*loglo(x) for x in f)-moments(losses)[0]
    check(0<p<1 and 1-p>=Q(1,1000000),'comparison parameters')
    # Absolute total rounding here < 1e-15 (the hp multiplier is <=2).
    return rate



def run():
    params=['-.27','-.02','.66','-.13','.36','.01']
    data={'20m':table(0),'80m':table(6),'220m':table(12),
          'pair':optical(params,Q(7,8)),'weak':optical(params,Q(7,8),Q(1,20))}
    print('Exact quantum realizability checks passed for corrected 20m and 80m tables.')
    for key,p,q in [('20m','.96','.13'),('80m','.94','.17'),('220m','.99','.49')]:
        r=limiting(data[key],Q(p),Q(q))
        check(r<-Q(1,10**10),'unexpected comparison')
        print('%4s published p=%s q=%s limiting expression %.12f'%(key,p,q,float(r)))
    for key,p,q in [('20m','.998','.25'),('80m','.99995','.39'),('weak','.96','.13')]:
        t,p,q=data[key],Q(p),Q(q)
        rate=limiting(t,p,q)
        w=witness_values()
        v=sum(sum(x*y for x,y in zip(r,s)) for r,s in zip(t,w) if s)-Q(shift,unit)
        gain=v*Q(2*unit,3*weight)
        hq=entropy(q)
        keep=laws(t,p,q)[0][2][3]
        cost=moments(laws(t,Q(1),q)[1])[0]
        independent=keep*(hq+(1-hq)*gain-cost)
        check(independent>rate>0,'unexpected ordering of limiting bounds')
        print('%4s limiting RPS %.12f independent %.12f gap %.12f'%
              (key,float(rate),float(independent),float(independent-rate)))
    for case in cases:
        finite(data[case[0]],case)
    bad=list(cases[0])
    bad[-1]='.001'
    try:
        finite(data['20m'],bad)
    except ValueError as err:
        check(str(err)=='no concentration gap','wrong rejection')
        print('Negative control: excessive 20m output rejected.')
    else:
        raise ValueError('failed to reject excessive output')


if __name__=="__main__":
    check(5*unum**2<=uden**2 and 0<unum<uden,'quadrature parameter')
    check(weight>0 and shift>0,'certificate parameters')
    check(not verify_box(0,0,0,0,1,lambda *args: times(eye(4),0)),
          'accepted zero certificate')
    print('Negative control: zero matrix witness on the first chart rejected.')
    count=0
    for i in (0,1):
        for j in (0,1):
            n,d=cover(i,j)
            count+=n
            print('chart %d%d: %d certified boxes, minimum side 1/%d'%(i,j,n,d))
    print('%d boxes, %d exact positive definite coefficient checks.'%(count,25*count))
    run()
    print('All certificate checks passed.')

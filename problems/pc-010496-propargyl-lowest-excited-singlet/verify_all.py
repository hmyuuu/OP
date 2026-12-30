"""PC-010496. Replay from decimal electronic-structure observations, Python stdlib."""
from fractions import Fraction as F
from math import isqrt, factorial, prod, lcm
from itertools import combinations
from functools import lru_cache
from copy import deepcopy

def require(test, why):
    if not test:
        raise ValueError(why)

D = 10**48
class I:
    """Closed interval with endpoints in units of 10^-48. Round outwards."""
    __slots__ = ('l', 'h')
    def __init__(self, a, b=None):
        if b is not None:
            self.l, self.h = a, b
        elif isinstance(a, int):
            self.l = self.h = D*a
        elif isinstance(a,I):
            self.l, self.h = a.l, a.h
        else:
            x = D*F(a)
            self.l, self.h = x//1, -((-x)//1)
    def __add__(self,x):
        if not isinstance(x,I): x=I(x)
        return I(self.l+x.l,self.h+x.h)
    __radd__=__add__
    def __neg__(self): return I(-self.h,-self.l)
    def __sub__(self,x): return self+(-x)
    def __rsub__(self,x): return -self+x
    def __mul__(self,x):
        if not isinstance(x,I): x=I(x)
        p=(self.l*x.l,self.l*x.h,self.h*x.l,self.h*x.h)
        return I(min(p)//D,-(-max(p)//D))
    __rmul__=__mul__
    def __truediv__(self,x):
        x=I(x)
        require(x.l*x.h>0,'zero in denominator')
        return self*I(D*D//x.h,-(-D*D//x.l))
    def __rtruediv__(self,x): return I(x)/self
    def sqrt(self):
        require(self.l>=0,'negative radicand')
        return I(isqrt(D*self.l),isqrt(D*self.h)+1)
    def within(self,lo,hi):
        return F(lo)*D<=self.l<=self.h<=F(hi)*D
    def show(self,k=6):
        u=10**k
        def fmt(m):
            return ('-' if m<0 else '')+str(abs(m)//u)+'.'+str(abs(m)%u).zfill(k)
        return '['+fmt(self.l*u//D)+','+fmt(-(-self.h*u//D))+']'

def expminus(x):
    require(x.within(0,10),'exponential range')
    term=I(1)
    s=term
    for n in range(1,81):
        term=-term*x/n
        s=s+term
    return I((s-term*x/81).l,s.h) # decreasing alternating tail

def tr(A): return list(map(list,zip(*A)))
def dot(x,y): return sum(a*b for a,b in zip(x,y))
def mv(A,x): return [dot(r,x) for r in A]
def mm(A,B): return [[dot(r,c) for c in tr(B)] for r in A]
def plus(A,B,k=1): return [[a+k*b for a,b in zip(r,s)] for r,s in zip(A,B)]
def diff(x,y): return [a-b for a,b in zip(x,y)]
def minor(A,i,j): return [r[:j]+r[j+1:] for k,r in enumerate(A) if k!=i]
def det(A):
    if len(A)==1: return A[0][0]
    return sum((-1)**j*x*det(minor(A,0,j)) for j,x in enumerate(A[0]))
def cof(A,i): return [(-1)**(i+j)*det(minor(A,i,j)) for j in range(len(A))]
def inv(A):
    v=det(A)
    return tr([[x/v for x in cof(A,i)] for i in range(len(A))])
def positive(A):
    for k in range(1,len(A)+1):
        require(det([r[:k] for r in A[:k]])>0,'positive definiteness')

K=F('0.5291772109')**2/F('1822.888486')
EV=F('27.211386')
WN=F('219474.631')
H=F('.008')
MASS=[F(12)]*3+[F('1.007825')]*3

def modes(A,M):
    # Polynomial det(A-z M) by exact interpolation on 0,...,n.
    n=len(A)
    positive(M)
    positive(A)
    c=[F(0)]*(n+1)
    for j in range(n+1):
        b=[det(plus(A,M,-j))]
        for k in range(n+1):
            if j!=k:
                b=[(y-k*x)/(j-k) for x,y in zip(b+[0],[0]+b)]
        c=[x+y for x,y in zip(c,b)]
    mult=lcm(*(z.denominator for z in c))
    p=[int(z*mult) for z in c]
    def sign(w):
        z=F(w*w,D*D)/(K*WN*WN)
        a,b=z.numerator,z.denominator
        u=p[-1]
        v=1
        for y in p[-2::-1]:
            v*=b
            u=u*a+y*v
        require(u!=0,'root on grid')
        return u>0
    brackets=[]
    last=sign(0)
    for j in range(2,5001,2):
        right=sign(j*D)
        if right!=last:
            a,b=(j-2)*D,j*D
            while b-a>1:
                m=(a+b)//2
                if sign(m)==last: a=m
                else: b=m
            brackets.append(I(a,b))
        last=right
    require(len(brackets)==n,'all normal modes isolated')
    U=[]
    for w in brackets:
        L=plus(A,M,-w*w/(K*WN*WN))
        r=max((cof(L,j) for j in range(n)),key=lambda x:sum(abs(t.h) for t in x))
        y=mv(M,r)
        scale=(w/(K*WN*dot(y,r))).sqrt()
        U.append([scale*v for v in y])
    P=mm(tr(U),U)
    for r in plus(mm(mm(P,inv(M)),P),A,-1/K):
        require(all(z.within('-1e-17','1e-17') for z in r),'Riccati residual')
    return brackets,U,P

def franck(initial,final,d,amplitude=False):
    A=initial[2]
    w,U,B=final
    C=plus(A,B)
    R=inv(C)
    mu=mv(R,mv(A,d))
    p0=2**len(d)*(det(A)*det(B)).sqrt()/det(C)*expminus(dot(mv(A,d),diff(d,mu)))
    b=[I(2).sqrt()*x for x in mv(U,mu)]
    T=[[2*x-int(i==j) for j,x in enumerate(r)] for i,r in enumerate(mm(mm(U,R),tr(U)))]
    def lower(m,j): return m[:j]+(m[j]-1,)+m[j+1:]
    @lru_cache(None)
    def der(m):
        if not any(m): return I(1)
        i=next(i for i,x in enumerate(m) if x)
        r=lower(m,i)
        return b[i]*der(r)+sum(n*T[i][j]*der(lower(r,j)) for j,n in enumerate(r) if n)
    if amplitude: return p0.sqrt(),der
    def stick(m):
        z=der(m)
        p=p0*z*z/prod(factorial(x) for x in m)
        return dot(m,w)*EV/WN,I(max(0,p.l),p.h)
    return stick

Q={'i':('1.36','1.29','1.07','.94','-.55'),
   'n':('1.38','1.23','1.065','.935','-.55')}

def parse(src):
    return [list(map(F,line.split())) for line in src.strip().splitlines()]

def surface(data,key):
    x=list(map(F,Q[key]))
    c=data[0]
    p=data[1:11:2]
    m=data[2:11:2]
    g=[(a-b)/(2*H) for a,b in zip(p,m)]
    A=[[F(0)]*5 for _ in x]
    for i in range(5): A[i][i]=(p[i]+m[i]-2*c)/(H*H)
    for (i,j),z in zip(combinations(range(5),2),data[11:]):
        A[i][j]=A[j][i]=(z+c-p[i]-p[j])/(H*H)
    positive(A)
    dx=mv(inv(A),g)
    return diff(x,dx),c-dot(g,dx)/2,A

def mass(m):
    # Atom derivatives of Y and Z. Remove center of mass.
    y=[[0,0,0,0,0]]*4+[[0,0,0,1,0],[0,0,0,-1,0]]
    z=[[0,0,0,0,0],[1,0,0,0,0],[1,1,0,0,0],[1,1,1,0,0]]+[[0,0,0,0,1]]*2
    def cov(a,b):
        return dot(m,[u*v for u,v in zip(a,b)])-dot(m,a)*dot(m,b)/sum(m)
    return [[cov(a,b)+cov(c,d) for b,d in zip(tr(y),tr(z))] for a,c in zip(tr(y),tr(z))]

def quanta(n,k):
    # all configurations up to k total quanta
    if n==0:
        yield ()
    else:
        for i in range(k+1):
            for row in quanta(n-1,k-i):
                yield (i,)+row


GRID="""
-115.31531354630971 -115.2322786415391 -115.24768712582278 -115.6211231756076 -115.23274104623668 -115.24892649087752 -115.22474085960826
-115.31509268464463 -115.23210448908844 -115.2471659656554 -115.62116711013236 -115.2326937962675 -115.24893867475829 -115.22463269175333
-115.31541152628951 -115.23234898623267 -115.24810821557875 -115.62097770483024 -115.23267865151028 -115.24878493931533 -115.22475445199933
-115.3140057604753 -115.23190048122174 -115.2476243363031 -115.6210280236642 -115.23266996050963 -115.2488530026814 -115.22511730641929
-115.31646391702995 -115.23249553999739 -115.24759502015115 -115.62100045910323 -115.23263613871488 -115.24885215124726 -115.22414211673753
-115.31539441429634 -115.23236652946474 -115.24777619325161 -115.62111683172554 -115.23270033224743 -115.24889071157608 -115.22475808776468
-115.31513704458752 -115.23209521835985 -115.24750280292807 -115.62103208876525 -115.23269215925531 -115.2488736441369 -115.22463115269979
-115.31528983285332 -115.23232067398574 -115.2477336314956 -115.62105460908535 -115.23267880166837 -115.24887197263828 -115.2246937652344
-115.31519956322865 -115.23210162659204 -115.24750546315208 -115.62105205280227 -115.23267352195883 -115.24885308115527 -115.22464927591433
-115.31523868308386 -115.23217644444982 -115.24759554263821 -115.62104196255304 -115.2327068050194 -115.24889065557348 -115.22481668968
-115.31532159391118 -115.23231880650938 -115.24771707073727 -115.62113718063975 -115.23271422265373 -115.2489018784976 -115.22459899605666
-115.31377575981855 -115.23170730402558 -115.24708029709521 -115.62105188409528 -115.23260359858006 -115.24884154370196 -115.22500624861878
-115.31517318323826 -115.23219292422468 -115.24725546226176 -115.62116094935006 -115.23265362121865 -115.24890336944472 -115.22465051622655
-115.31507105149014 -115.23214679273194 -115.24721300047386 -115.6210997752125 -115.23263173200489 -115.248883944656 -115.22458852500613
-115.31502582793452 -115.23201361851416 -115.24708503704791 -115.6210942942283 -115.23267091935507 -115.24891349319851 -115.22471949981922
-115.3140890848955 -115.23199042410509 -115.24771534272585 -115.62102279210417 -115.23263127886042 -115.24881910813285 -115.22513634169512
-115.31398249785353 -115.23194225480735 -115.24767111435756 -115.62096049571316 -115.23260734979873 -115.24879804870787 -115.22507137649478
-115.31393208544785 -115.23180064047052 -115.24753541158694 -115.62094761486448 -115.23263820763485 -115.24881984246292 -115.22519262341736
-115.31537056431603 -115.23240836307794 -115.24782249028016 -115.62104827248339 -115.23263788807962 -115.2488359887257 -115.22471085609646
-115.31531956910194 -115.23226441936539 -115.24768473968612 -115.62103561312243 -115.2326661852035 -115.24885502061873 -115.22483389511235
-115.31527186407223 -115.23227618330752 -115.24770059816535 -115.6210306039204 -115.23269961272015 -115.24889246920559 -115.22482534600218
"""
BEND="""
-115.23274104623668 -115.24892649087752 -115.22548359645552 -115.62119396032058
-115.23273715650373 -115.24892324587762 -115.22547960198584 -115.62119017391936
-115.23273917681914 -115.24892574341186 -115.22547991543763 -115.62119179843589
-115.23274026145288 -115.2489280729663 -115.22548209960871 -115.62119293870742
-115.23273921148116 -115.2489256720985 -115.22548178384277 -115.62119245736353
-115.23273897087805 -115.24892649070075 -115.22547984044833 -115.62119202177387
-115.23273696603097 -115.24892326769624 -115.22547874988133 -115.62118923755571
-115.23272847670482 -115.24891345626332 -115.22547019251422 -115.62117949001644
-115.23273456741659 -115.24892111237122 -115.22548046364344 -115.62119059430198
-115.23273656066145 -115.24892361852646 -115.22548047983092 -115.62119131835371
-115.23252498963923 -115.24871141236537 -115.22525643636179 -115.62096974080931
-115.23273116439749 -115.24891851525794 -115.22547181002312 -115.62118261382341
-115.23272511963826 -115.24891233382216 -115.22547062340082 -115.62118052928668
-115.23252258089362 -115.24870897817958 -115.22524722416657 -115.62096262381242
-115.23273662882076 -115.2489215161463 -115.22547955273035 -115.62118919759493
-115.23251908347635 -115.24870585704257 -115.22525370749044 -115.62096606581478
-115.23251999903145 -115.24870817382596 -115.225253258761 -115.62096676554945
"""


SCAN="""
-115.24895152103369 -115.27074924525385
-115.24904129413773 -115.27078179690713
-115.24926193415823 -115.27086627514014
-115.24949770607876 -115.27095182512183
-115.24959899226492 -115.27093116283129
-115.24937029165723 -115.27062541018694
-115.2485294807883 -115.26975982655117
"""
XGRID="""
-115.31957400608799
-115.31950990960866
-115.31950944154951
-115.31972404063882
-115.3191946282612
-115.31953381328925
-115.31952355613005
-115.31951342545091
-115.31949919234297
-115.3195354848568
-115.31954538829055
-115.31965050835427
-115.31946929547753
-115.3194515091068
-115.3194791079029
-115.31968629202069
-115.31966385513184
-115.31968670278371
-115.31947310582913
-115.31949530650239
-115.31953082194846
"""
XBEND="""
-115.31957400608799
-115.3195691805279
-115.31956849359788
-115.31956864915702
-115.31956632718156
-115.31956483565985
-115.31957188782367
-115.31955942953759
-115.31957103291688
-115.31957112635358
-115.31935033034723
-115.31956177647868
-115.31956009855223
-115.31934136850663
-115.31957005188171
-115.31934715728448
-115.31934730725698
"""


Q.update(s=('1.352','1.276','1.081','.943','-.558'),
         t=('1.319','1.297','1.081','.940','-.564'),
         u=('1.435','1.25','1.075','.94','-.55'))

# RHF-CCSD X, EE S, EE T. Rows at s,t,x for each basis.
POINTS="""
-115.31738483545199 -115.23274104623668 -115.2479495256394
-115.31343665137489 -115.23141623733147 -115.24892649087752
-115.31957400608799 -115.22914493957057 -115.2425701480956
-115.33945213870216 -115.25461483889747 -115.26970692927425
-115.3354380561942 -115.25337288315174 -115.27062534013322
-115.34004691084496 -115.24925952037577 -115.2627360179833
"""

def potentials(raw,local):
    require(len(raw)==21 and all(len(row)==7 for row in raw),'sampling dimensions')
    tags='iiinstu'
    v=[surface(col,tag) for col,tag in zip(tr(raw),tags)]
    return dict(zip('XSTNU',[v[0],v[4] if local else v[1],v[5] if local else v[2],v[3],v[6]]))

class Model:
    def __init__(self,pot,m):
        self.pot=pot
        self.R={s:modes(v[2],mass(m)) for s,v in pot.items()}
        self.z={s:sum(r[0])*EV/WN/2 for s,r in self.R.items()}
        self.delta={s:(pot[s][1]-pot['T'][1])*EV+(self.z[s]-self.z['T']) for s in 'XSUT'}
        self.delta['T']=I(0)
        self.nu={s:[v*EV/WN for v in self.R[s][0]] for s in self.R}
        self.lines={}
        self.tail={}
        for s in 'STU':
            stick=franck(self.R['N'],self.R[s],diff(pot['N'][0],pot[s][0]))
            self.lines[s]={n:stick(n) for n in quanta(5,8)}
            self.tail[s]=1-sum(p for e,p in self.lines[s].values())


def bend_mass(m,k):
    # Fixed reference for the two bend blocks. k=3 out of plane, 4 in plane.
    a,b,c,y,z=map(F,('1.387','1.230','1.068','.932','-.557'))
    zero=[F(0)]*6
    rot=[0,a,a+b,a+b+c,z,z]
    tilt=zero if k==3 else [0,0,0,0,-y,y]
    cols=[([0,1,1,1,0,0],zero),([0,0,1,1,0,0],zero),([0,0,0,1,0,0],zero)]
    if k==4: cols.append(([0,0,0,0,y,y],[0,0,0,0,z,-z]))
    def inner(u,v):
        return sum(dot(m,[x*y for x,y in zip(a,b)])-dot(m,a)*dot(m,b)/sum(m)
                   for a,b in zip(u,v))
    r=rot,tilt
    return [[inner(u,v)-inner(u,r)*inner(v,r)/inner(r,r) for u in cols] for v in cols]

def bend_force(vals,n):
    h=F('.012')
    A=[[F(0)]*n for _ in range(n)]
    y=vals[1:7] if n==3 else vals[7:]
    for j in range(n):
        A[j][j]=2*(y[j]-vals[0])/h**2
    for (i,j),p in zip(combinations(range(n),2),y[n:]):
        A[i][j]=A[j][i]=(p+vals[0]-y[i]-y[j])/h**2
    return A

def bends(raw,m):
    require(len(raw)==17 and all(len(row)==4 for row in raw),'bend sampling dimensions')
    return {s:[None if s=="T" and n==3 else modes(bend_force(v,n),bend_mass(m,n)) for n in (3,4)]
            for s,v in zip('STUN',tr(raw))}


WINDOWS=[('-.060','.060'),('.360','.525'),('.565','.852'),('.855','.905')]
def exposure(model,s,w,slack=F('.018'),high=False):
    left,right=map(F,w)
    lo=0
    hi=model.tail[s].h
    a=I(F('.874')) if high else model.delta[s]
    if a.l>D*(right+slack): return I(0)
    for e,p in model.lines[s].values():
        v=e+a
        if v.within(left+slack,right-slack): lo+=p.l
        if v.l<=D*(right+slack) and v.h>=D*(left-slack): hi+=p.h
    return I(lo,min(D,hi))

def table(model):
    return {s:[exposure(model,'S' if s=='H' else s,w,high=s=='H') for w in WINDOWS] for s in 'TUSH'}


def full_model(model,R):
    """Augment the five-mode calculation, retaining a certified missing-mass bound."""
    from copy import copy
    obj=copy(model)
    obj.delta=dict(model.delta)
    obj.lines={}
    obj.tail={}
    obj.b0={}
    for s in 'STU':
        spec={n:(e,p) for n,(e,p) in model.lines[s].items() if p.h*10**9>D}
        for k,init,end in zip((3,4),R['N'],R[s]):
            if end is None: continue
            stick=franck(init,end,[F(0)]*k)
            vib={n:stick(n) for n in quanta(k,8) if sum(n)%2==0}
            spec={n+m:(e+u,p*q) for n,(e,p) in spec.items() for m,(u,q) in vib.items()
                  if p.h*q.h*10**9>D*D}
        obj.lines[s]=spec
        obj.tail[s]=1-sum(p for e,p in spec.values())
        obj.b0[s]=spec[(0,)*(9 if s=='T' else 12)][1]/model.lines[s][(0,)*5][1]
    return obj


def anchors(m):
    gap=m.delta['S']
    vs=m.nu['S'][2]
    vt=m.nu['T'][2]
    vu=m.nu['U'][0]
    return [gap, 2*vt, gap+vs, 3*vt, m.delta['U'], gap+2*vs, 4*vt,
            m.delta['U']+vu,m.delta['U']+2*vu,m.delta['U']+m.nu['U'][1],m.delta['U']+m.nu['U'][2]]

def full_report(m):
    print('anchors',*(e.show() for e in anchors(m)))
    for s in 'STU':
        print(s,len(m.lines[s]),m.tail[s].show(9))
        for n,(v,p) in sorted(m.lines[s].items(),key=lambda x:-x[1][1].l)[:6]:
            print(' ',''.join(map(str,n)),(v+m.delta[s]).show(6),p.show(7))
    print('window bounds A B C D')
    for s,c in table(m).items(): print(s,*(p.show(5) for p in c))


def diagnostic(bdat,emit):
    # Inertia of the out-of-plane triplet Hessian via exact generalized
    # characteristic determinant sign changes (one negative, two positive).
    A=bend_force(tr(bdat)[1],3)
    M=bend_mass(MASS,3)
    positive(M)
    def poly(w):
        return det(plus(A,M,-F(w*abs(w))/(K*WN**2)))
    for a,b in ((-497,-496),(329,330),(809,810)):
        require(poly(a)*poly(b)<0,'triplet bend inertia')
    require(A[2][2]<F('-.021'),'terminal bend sign')
    if emit:
        print('T B1 signed wavenumbers in (-497,-496) (329,330) (809,810)')
        print('T terminal transverse curvature',I(A[2][2]).show(8))

def references(p,emit):
    require(len(p)==6 and all(len(r)==3 for r in p),'point dimensions')
    vals=[]
    for rows in (p[:3],p[3:]):
        s,t,x=rows
        g=(s[1]-t[2])*EV
        vals.append(g)
        require(all(F('.36')<(r[1]-r[2])*EV<F('.48') for r in rows),'vertical splitting')
        require(F('.435')<g<F('.441') and F('.874')-g>F('.433'),'adiabatic check')
        if emit:
            print('vertical gaps',*(I((r[1]-r[2])*EV).show() for r in rows))
            print('electronic S-T, S-X, T-X',I(g).show(),I((s[1]-x[0])*EV).show(),I((t[2]-x[0])*EV).show())
    require(abs(vals[0]-vals[1])<F('.005'),'basis difference')

def print_mins(p):
    for s,(x,e,A) in p.items():
        print(s,'minimum',*(I(v).show(5) for v in x),I(e).show(9))

def bz(r):
    return sum(w for b in r if b is not None for w in b[0])*EV/WN/2


def solve(A,b):
    # Exact finite linear solve used only to construct trial functions.
    r=[list(row)+[x] for row,x in zip(A,b)]
    for i,row in enumerate(r):
        v=row[i]
        require(v!=0,'trial pivot')
        r[i]=[x/v for x in row]
        for j,t in enumerate(r):
            if j!=i and t[i]:
                r[j]=[x-t[i]*y for x,y in zip(t,r[i])]
    return [row[-1] for row in r]

def quartic(scan,mass0,emit):
    x=[[F(i,10)**k for k in (2,4)] for i in range(7)]
    y=[EV*(v-scan[0]) for v in scan]
    a,b=solve(mm(tr(x),x),mv(tr(x),y))
    error=max(map(abs,diff(y,mv(x,[a,b]))))
    require(a<0<b and error<F('.00073'),'bend fit')
    if emit: print('quartic',I(a).show(),I(b).show(),'max residual',I(error).show(8))
    alpha=18
    h=K*EV/mass0
    N=18
    # Use phi_n = sqrt(n!) times the normalized oscillator of width alpha.
    # Only even n=2j. X2 is multiplication by q^2.
    def X2(v):
        r=[F(0)]*(len(v)+1)
        for j,c in enumerate(v):
            n=2*j
            r[j+1]+=c
            r[j]+=(2*n+1)*c
            if j:r[j-1]+=n*(n-1)*c
        return [x/(2*alpha) for x in r]
    def action(v):
        w=X2(v)
        u=X2(w)
        return [h*alpha*(2*j+F(1,2))*k+(a-h*alpha**2/2)*l+b*r
                for j,(k,l,r) in enumerate(zip(v+[0,0],w+[0],u))]
    def inner(v,w):return sum(x*y*factorial(2*j) for j,(x,y) in enumerate(zip(v,w)))
    matrix=tr([action([F(k==i) for k in range(N)])[:N] for i in range(N)])
    bounds=[]
    trials=[]
    for j,shift in enumerate((F('.006'),F('.08'))):
        shifted=[list(row) for row in matrix]
        for i in range(N): shifted[i][i]-=shift
        v=[F(i==j) for i in range(N)]
        for _ in range(9):
            u=solve(shifted,v)
            v=[F(round(10**42*t/u[0]),10**42) for t in u]
        w=action(v)
        norm=inner(v,v)
        e=inner(v,w)/norm
        residual=I(inner(w,w)/norm-e*e).sqrt()
        # A tangent in q^2 gives a lower bound for the NEXT even eigenvalue.
        r=F('.30')
        lower=I(2*h*(a+2*b*r)).sqrt()*(2*j+F(5,2))-b*r*r
        band=I(e)+I(-residual.h,residual.h)
        require(band.h<lower.l and (j==0 or bounds[0].h<band.l),'even level isolation')
        require(residual.h<D//100000,'eigen residual')
        if emit: print('even',j,'energy',band.show(8),'residual',residual.show(9),'next >=',lower.show())
        gap=lower.l-I(e).h
        if j: gap=min(gap,I(e).l-bounds[0].h)
        angle=I(2).sqrt()*residual/I(gap,gap)
        trials.append((v,I(norm).sqrt(),angle))
        bounds.append(band)
    return bounds,trials

def bend_levels(B,R,m,scan,emit=True):
    M=bend_mass(m,3)
    A=bend_force(tr(B)[1],3)
    v=[F('.19'),F('-.08'),F(1)]
    r=mv(M,v)
    mass0=dot(r,v)
    V=[[1,0,-r[0]/r[2]],[0,1,-r[1]/r[2]]]
    def restrict(A):return mm(mm(V,A),tr(V))
    w,U,P=modes(restrict(A),restrict(M))
    Kinv=inv(tr([v]+V))
    U0=[[I(18).sqrt()*t for t in Kinv[0]]]+mm(U,Kinv[1:])
    root,der=franck(R['N'][0],(None,U0,mm(tr(U0),U0)),[F(0)]*3,True)
    if emit:print('bend effective mass',I(mass0).show(),'complement',*(t.show(3) for t in w))
    result=[]
    for curve in tr(scan):
        e,trial=quartic(curve,mass0,emit)
        z=e[0]+sum(w)*EV/WN/2
        lines={}
        for j,(vec,norm,angle) in enumerate(trial):
            for n in quanta(2,4):
                if sum(n)%2:continue
                amp=root*sum(c*der((2*i,)+n) for i,c in enumerate(vec))/norm/I(prod(factorial(k) for k in n)).sqrt()
                amp+=I(-angle.h,angle.h)
                p=amp*amp
                lines[(j,)+n]=((e[1]-e[0] if j else I(0))+dot(n,w)*EV/WN,I(max(p.l,0),p.h))
        if emit: print('T B1 ZPE',z.show(),'even spacing',(e[1]-e[0]).show(),'origin',lines[0,0,0][1].show(),
                       'next even',lines[1,0,0][1].show(),'unresolved',(1-sum(p for _,p in lines.values())).show())
        result.append((z,lines))
    return result

Q['x']=('1.354','1.228','1.079','.939','-.557')
def Xdata(m,R,pot):
    pot['X']=surface(tr(parse(XGRID))[0],'x')
    R['X']=[modes(bend_force(tr(parse(XBEND))[0],n),bend_mass(m,n)) for n in (3,4)]

def assembled(base,R,level):
    from copy import copy
    model=copy(base)
    z,lines=level
    model.delta={s:base.delta[s]+(bz(R[s])-bz(R['T'])-z) for s in 'XSU'}
    model.delta['T']=I(0)
    model.lines=dict(base.lines)
    model.tail=dict(base.tail)
    model.lines['T']={n[:5]+b+n[5:]:(e+u,p*q) for n,(e,p) in base.lines['T'].items()
                      for b,(u,q) in lines.items() if p.h*q.h*10**9>D*D}
    model.tail['T']=1-sum(p for e,p in model.lines['T'].values())
    return model


def check_table(tab,local,cap=F('.63')):
    for s in 'TUH':
        a,b,c,d=tab[s]
        require(b.h<=cap*a.l,'high-origin inequality')
    for s in 'TUS':
        a,b,c,d=tab[s]
        require(d.h<=F('.10')*a.l+F('.21')*c.l,'low-origin inequality')
        if local:
            require(d.h<=F('.10')*a.l+F('.055')*c.l,'local low-origin inequality')
    require(tab['S'][1].l>F('.61')*D and tab['H'][3].l>F('.61')*D,'test power')

def gapcheck(model):
    d=model.delta
    require((d['S']-d['X']).within('2.267','2.271'),'absolute excitation')
    require((-d['X']).within('1.798','1.807'),'triplet reference')
    require((d['U']-d['X']).within('2.502','2.504'),'other triplet')
    require(d['S'].within('.463','.471'),'relative excitation')
    require((F('.874')-d['S']).within('.403','.411'),'missing energy')

def bounds(model):
    for s,b in zip('STU',('.000002','.025','.000004')):
        require(model.tail[s].within(0,b),'missing intensity')
    p=model.lines['S'][12*(0,)][1]
    q=model.lines['S'][0,0,1,0,0,0,0,0,0,0,0,0][1]
    require(p.within('.61','.63') and q.within('.27','.28'),'singlet ladder')
    require(((1-p-q)/p).h<F('.182')*D,'all other lines / origin')
    require((p/q).within('2.20','2.26'),'origin to fundamental')
    require((model.delta['U']-model.delta['S']-model.nu['S'][2]).within('.001','.009'),'S satellite and U origin')

def isotopecheck(a,b):
    require((a[4]-a[2]).within('.0012','.0013'),'light overlap')
    require((b[4]-b[2]).within('.0094','.0095'),'heavy overlap')
    require(((b[4]-b[2])-(a[4]-a[2])).within('.0081','.0083'),'isotope separation')
    require(((b[0]-b[1])-(a[0]-a[1])).within('.0167','.0169'),'triplet overtone shift')

def negatives(P,B,G,M,tab,light):
    from copy import copy
    def reject(name,fn):
        try: fn()
        except ValueError as e:
            print('REJECT',name,'--',e)
            return
        raise RuntimeError('mutation survived: '+name)
    p=deepcopy(P)
    p[0][1],p[0][2]=p[0][2],p[0][1]
    reject('exchange electronic roots',lambda:references(p,False))
    b=deepcopy(B)
    b[3][1]=2*b[0][1]-b[3][1]
    reject('reverse T terminal bend energy change',lambda:diagnostic(b,False))
    g=deepcopy(G)
    g[1][4]-=F('.001')
    reject('lower S positive displacement by 1 mEh',lambda:potentials(g,True))
    m=copy(M)
    m.delta=dict(M.delta)
    m.delta['S']=I('.874')
    reject('translate S to old origin',lambda:gapcheck(m))
    m=copy(M)
    m.tail=dict(M.tail)
    m.tail['T']=I('.03')
    reject('lose 3 percent T weight',lambda:bounds(m))
    reject('overclaim high-origin bound of 0.40',lambda:check_table(tab,True,F('.40')))
    t=deepcopy(tab)
    t['U'][3]=I('.25')
    reject('inject U weight near disputed band',lambda:check_table(t,True))
    reject('reuse light spectrum for carbon-13',lambda:isotopecheck(light,light))
    x=tr(parse(SCAN))[0]
    x[3]+=F('.001')
    reject('change off-axis scan by 1 mEh',lambda:quartic(x,F(1),False))

def main():
    print('PC-010496 | Partial Result | decimal inputs held fixed')
    print('eV unless indicated; endpoints rounded outwards')
    print('Minima: coordinates (angstrom), energy (hartree). Quartic in eV, angstrom.')
    print('Anchors relative to T: S0 T(2) S(1) T(3) U0 S(2) T(4) U1 U11 U2 U3')
    print('Channel rows: state, retained sticks, omitted weight. Then index, offset from T, probability.')
    print('T out-of-plane labels use even level index then the two transverse oscillators.')
    P=parse(POINTS)
    G=parse(GRID)
    B=parse(BEND)
    ref=F('70174.5')*EV/WN
    T0=ref+F('1.809')
    require(F('2.683')-F('1.809')==F('.874'),'input ledger')
    print('X, T and disputed labels',*(I(x).show() for x in (ref,T0,ref+F('2.683'))))
    references(P,True)
    diagnostic(B,True)
    require(len(parse(SCAN))==7 and all(len(row)==2 for row in parse(SCAN)), 'scan dimensions')
    for curve in tr(parse(SCAN)):
        print('T scan shifts',*(I((y-curve[0])*EV).show(7) for y in curve))
    light=[]
    for isotope,m in ((12,MASS),(13,[F('13.003355')]*3+MASS[3:])):
        print('ALL CARBONS',isotope)
        R=bends(B,m)
        levels=bend_levels(B,R,m,parse(SCAN))
        for local in ((True,False) if isotope==12 else (True,)):
            print('local grids' if local else 'common grid')
            v=potentials(G,local)
            Xdata(m,R,v)
            base=full_model(Model(v,m),R)
            if isotope==12:print_mins(v)
            for s in 'XNSTU':
                freq=base.R[s][0]+[a for block in R[s] if block is not None for a in block[0]]
                print(s,'harmonic cm^-1',*(w.show(1) for w in freq))
            print('5-mode S-T and U-T',base.delta['S'].show(),base.delta['U'].show())
            for k,entry in enumerate(levels):
                print('bend fit',('6-31G*','cc-pVDZ')[k])
                model=assembled(base,R,entry)
                d=model.delta
                print('S-X, T-X, U-X',*((d[s]-d['X']).show() for s in 'STU'))
                if isotope==12: print('T-anchored binding S, S fundamental', (T0+d['S']).show(),(T0+anchors(model)[2]).show())
                print('U origin minus S fundamental',(anchors(model)[4]-anchors(model)[2]).show())
                print('S origin minus T overtone',(anchors(model)[0]-anchors(model)[1]).show())
                if isotope==12:
                    gapcheck(model)
                    bounds(model)
                    check_table(table(model),local)
                    full_report(model)
                    if local:
                        light.append(anchors(model))
                        if k==0:
                            main_model=model
                            main_table=table(model)
                else:
                    print('anchors',*(e.show() for e in anchors(model)))
                    isotopecheck(light[k],anchors(model))
    print('PASS positions, overlaps, intensities, window inequalities, isotope shifts')
    negatives(P,B,G,main_model,main_table,light[0])
    print('PASS 9 negative controls')
    print('Scope: reduced vibrational models; electronic samples and assignments are external inputs.')

if __name__=='__main__': main()

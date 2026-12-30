"""PC-009423. Deterministic rational and outward integer checks. No data files."""
from fractions import Fraction as F
from math import factorial, isqrt

class Failed(Exception):
    pass

def need(condition, label):
    if not condition:
        raise Failed(label)

def down(x):
    return x.numerator // x.denominator

def root(x, scale=10**15):
    z = isqrt(down(x * scale**2))
    return F(z, scale), F(z+1, scale)

def interval(lo, hi, places=6):
    need(lo <= hi, 'interval order')
    k = 10**places
    def fixed(i):
        a, b = divmod(abs(i), k)
        return ('-' if i < 0 else '') + str(a) + '.' + str(b).zfill(places)
    return '[' + fixed(down(lo*k)) + ',' + fixed(-down(-hi*k)) + ']'

def atan_small(x):
    # 24 terms finish negative. The next positive term bounds the tail.
    a = sum((-1)**i*x**(2*i+1)/(2*i+1) for i in range(24))
    return a, a + x**49/49

l5, u5 = atan_small(F(1,5))
l239, u239 = atan_small(F(1,239))
PL, PU = 16*l5-4*u239, 16*u5-4*l239
need(F('3.14159') < PL < PU < F('3.14160'), 'pi')
B, C = F(2), F(2,5)
BASE, D0 = F(3,2), F(4,25)
M0, M1 = F(13,20), F(29,25)

def band(A, lo, hi, D, defect=''):
    # Uniform hypotheses for lo <= M <= hi. All energies in units of t.
    h = D**2/(2*B)
    z0, z1 = (A-hi-h)/B, (A-lo-h)/B
    minE2, maxE2 = 2*h*(A-hi)-h*h, 2*h*(A-lo)-h*h
    need(0 < lo <= hi and 0 < z0 <= z1 < 1 and
         (z1 < F(1,2) or z0 > F(1,2)), 'saddle separation')
    need(8**2 > C*C*(hi*hi+16) and h < A-hi and A-hi > 0, 'monotonicity')
    need(A+lo > B and (A+lo)**2 > maxE2, 'upper pocket')
    need(B>A and (D*F(3,4))**2 > maxE2 and
         (B-A+(B-C)/16)**2 > maxE2, 'chart edge')
    T = min(z0, 1-z1) if defect!='arcs' else F(1,100)
    # e(T,0)<-E via a rational upper enclosure for E.
    need((A+C*T+root(maxE2)[1])**2 < lo**2+16*T, 'arc exclusion')
    need((A+C/4)**2 < lo**2+4, 'pocket cutoff')
    # At c=0, Y=d^2. Match Taylor coefficients, not just the root.
    for M in (lo, (lo+hi)/2, hi):
        m = A-M
        z = (m-h)/B
        e2 = 2*h*m-h*h if defect!='tip' else 2*h*m
        need((m*m, D**2-2*B*m, B**2) ==
             (e2+B**2*z*z, -2*B**2*z, B**2), 'completed square')
        need(D**2*m/B == e2+h*h and 0 < h*h < e2, 'FS split')
        # Partial derivatives of E^2 in c^2, d^2 and transformation to u,v.
        dc = 2*(m-B*z)*(C-8/M)
        b_times_E = h*(8/M-C)*(1-z)/(1 if defect=='metric' else 2)
        need(b_times_E == -dc*(1-z)/4 > 0 and B*B*z*(1-z)>0,
             'saddle metric')

def angles(z):
    # alpha = atan(sqrt(z/(1-z))). Reduce about pi/4 before alternating.
    l, u = root(z/(1-z))
    need(l > F(1,3) and u < 2, 'angle range')
    def shift(x):
        a = (x-1)/(x+1)
        p, q = atan_small(abs(a))
        return (p,q) if a>=0 else (-q,-p)
    return F(1,2)+2*shift(l)[0]/(PL if l<1 else PU), F(1,2)+2*shift(u)[1]/(PU if u<1 else PL)

def spectral(A,M,D):
    h = D*D/(2*B)
    m = A-M
    z, e2 = (m-h)/B, 2*h*m-h*h
    l,u = root(e2)
    fl,fu = root(D*D*m/B)
    ab = B**2*z*(1-z)**2*h*(8/M-C)/(2*e2)
    a,b = root(ab)
    cl,cu = 1/(4*PU**2*b), 1/(4*PL**2*a)
    if D == F('0.60'):
        need(cu < F('0.01971') and 8*PU*cu*4/10 < F(1,5)
             and sum(F(4**j,factorial(j)) for j in range(8))>50,
             'reference logarithmic scale')
    return ('Es='+interval(l,u,7)+'  EF-Es='+interval(fl-u,fu-l,7)+
            '  r='+interval(h/u,h/l)+'  2alpha/pi='+interval(*angles(z))+
            '  Cstar='+interval(cl,cu))

def pockets(A,M,N=1024,J=256,defect=''):
    # c=i/(2N). Bound dmax from both sides in units 1/S.
    S = 2**32
    need(S % (2*N)==0, 'grid divisibility')
    def bounds(i):
        c=F(i,2*N)
        l,u=root(M*M+16*c*c,S)
        y=A+C*c*c
        a=down(max(F(0),(y-u)/B)*S*S)
        b=down(max(F(0),(y-l)/B)*S*S)
        return isqrt(a), isqrt(b)+1 if y>l else 0
    def line(c,d,upper):
        # 1/sqrt((1-(c+d)^2)(1-(c-d)^2)) increases in c,d >=0.
        if not d:
            return 0
        need(c+d < S, 'pocket inside chart')
        n=0
        for j in range(J):
            y = ((j+1)*d+J-1)//J if upper else j*d//J
            g=isqrt((S*S-(c+y)**2)*(S*S-(c-y)**2))
            n += (S**3+g-1)//g if upper else S**3//(g+1)
        return n*d
    lo=hi=0
    last=bounds(0)
    for i in range(N):
        cur=bounds(i+1)
        lo+=line(i*S//(2*N),cur[0],False)
        hi+=line((i+1)*S//(2*N),last[1],True)
        last=cur
    factor=4 if defect=='degeneracy' else 8
    norm=2*N*J*S*S
    low,high=F(factor*lo,norm)/PU**2, F(factor*hi,norm)/PL**2
    need(0<low<high and high-low<F(1,1000), 'area precision')
    return low,high

def od_area(N=8192):
    # Outward interval cos(i*pi/N) via 14 terms and signed alternating tail.
    S=10**19
    def cos_interval(i):
        l=down(i*PL*S/N)
        u=-down(-i*PU*S/N)
        a=b=p=q=S
        for j in range(1,15):
            den=(2*j-1)*2*j*S*S
            p=p*l*l//den
            q=(q*u*u+den-1)//den
            if j==14:
                b+=q
            elif j%2:
                a-=q
                b-=p
            else:
                a+=p
                b+=q
        return a,b
    grid=[cos_interval(i) for i in range(N//2+1)]
    grid += [(-b,-a) for a,b in reversed(grid[:-1])]
    grid=[(max(-S,l),min(S,u)) for l,u in grid]
    def occupied(x,index):
        # index 0 uses smallest y, hence largest f. Return first f>=0.
        lo,hi=0,N+1
        while lo<hi:
            m=(lo+hi)//2
            y=grid[m][index]
            val=8*S*S-10*(x+y)*S-2*(x*x+y*y)+6*x*y
            if val>=0:
                hi=m
            else:
                lo=m+1
        return lo
    small=sum(max(0,occupied(x,0)-1) for x,_ in grid[1:])
    large=sum(min(N,occupied(y,1)) for _,y in grid[:-1])
    return 1-F(2*large,N*N), 1-F(2*small,N*N)

def overdoped():
    A=F(8,5)
    h=D0**2/(2*B)
    limit=D0**2*A/B
    need((B-A)**2>limit and (F(9,10)*D0)**2>limit and
         (A-B+F(8,10)-F(16,1000))**2>limit, 'OD edges')
    need(4>2*C and 0<h<A<B, 'OD transversality')
    # Even the stronger comparison to the FS gap holds.
    lo,hi=od_area()
    need(F('0.226')<lo<hi<F('0.228'), 'OD area')
    return interval(lo,hi)

def pairs(defect=''):
    # Coordinates are pi/2 times a and alpha times b, separately per axis.
    stars=[]
    for i in (1,-1):
        for j in (1,-1):
            for u in (1,-1):
                stars.append((i,j,i*u,-j*u,u))
    for q,parity in [(0,-1),(2,1)]:
        found=[]
        for a in stars:
            for b in stars:
                if tuple((a[i]-b[i])%4 for i in (0,1))==(q,q) and (a[2]-b[2],a[3]-b[3])==(2,-2):
                    found.append(a[4]*b[4])
                    need(a[0]*a[1]==b[0]*b[1]==1, 'Hessian orientation')
        need(found==[parity]*(1 if defect=='fold' else 2), 'channel count')

def mul(A,B):
    return [[sum(x*y for x,y in zip(row,col)) for col in zip(*B)] for row in A]

def outer(v):
    return [[x*y for y in v] for x in v]

def scale(A,c):
    return [[x*c for x in row] for row in A]

def add(A,B):
    return [[x+y for x,y in zip(row,col)] for row,col in zip(A,B)]

def projector_test(defect=''):
    # Exact four-component Hamiltonian at a saddle, E=1, R=M=2.
    for k in (F(1,4),F(1,2),F(2,3),F(5,6)):
        r=(1-k*k)/(1+k*k)
        g=2*k/(1+k*k)
        for s in (1,-1):
            w=(1+s*r)/2
            for sig in (1,-1):
                def proj(d):
                    h=r+2
                    m=2*sig
                    H=[[h,m,d,0],[m,h,0,-d],[d,0,-h,m],[0,-d,m,-h]]
                    e=[1,-sig,0,0]
                    f=[0,0,1,sig]
                    cross=add(outer([a+b for a,b in zip(e,f)]),scale(add(outer(e),outer(f)),-1))
                    P=add(add(scale(outer(e),w/2),scale(outer(f),(1-w)/2)),scale(cross,s*d/4))
                    need(mul(H,P)==scale(P,s) and mul(P,P)==P, 'BdG eigenprojector')
                    return P
                P=proj(g)
                for sign in (1,-1):
                    R=proj(sign*g)
                    for h,v in enumerate(([1,1,0,0],[0,0,1,1])):
                        V=outer(v)
                        val=mul(mul(P,V),R)
                        tr=val[0][0]+val[1][1]
                        target=2*w*w*(sig==-1) if h==0 else 2*w*(1-w)*sign*(sig==1)
                        if defect=='gap' and sign==-1:
                            target=abs(target)
                        need(tr==target,'on-site residue')
                        local=mul(P,V)
                        need(sum(local[i][i] for i in range(4))==
                             (2*w*(sig==-1) if h==0 else 2*(1-w)*(sig==1)), 'site pole')

def cmul(z,w):
    return (z[0]*w[0]-z[1]*w[1],z[0]*w[1]+z[1]*w[0])
def csum(z,w,sign=1):
    return z[0]+sign*w[0], z[1]+sign*w[1]
def sq(z):
    return z[0]**2+z[1]**2

def amplitudes(defect=''):
    # Cross-multiplied rational identities, including negative real potentials.
    # Clearing |den|^4 in the power curve leaves bidegree at most (8,8)
    # in w,b. The full rectangular grid suffices by interpolation.
    for j in range(1,16):
        w=F(j,16)
        u=1-w
        r=w-u
        for i in range(-8,9):
            b=F(i,3)
            de=(1,b*w)
            dh=(1,-b*u if defect!='hole' else b*u)
            den=cmul(de,dh)
            ne=cmul((b*w,0),dh)
            nh=cmul((-b*u,0),de)
            n7=csum(ne,nh,-1)
            n4=csum(ne,nh)
            need(n7==(b,0) and n4==(b*r,-2*b*b*w*u),'T numerators')
            x=sq(n7)/sq(den)
            y=sq(n4)/sq(den)
            neg_im=(n4[0]*den[1]-n4[1]*den[0])/sq(den)
            need(2*neg_im==x+y,'signed area')
            need(0<=x<=1 and 0<=y<=4 and
                 (x+y)**2-4*r*r*x*x==4*(y-r*r*x), 'power curve')
            need(1-x==(1-b*b*w*u)**2/sq(den), 'power maximum')
        b2=1/(w*u)
        need(b2==(1+b2*w*w)*(1+b2*u*u), 'attainability')

def heterogeneous(defect=''):
    # Three patches, correlated shifts and scattering parameters. Store
    # the two real projections per transfer as (f weight, g weight).
    vals=[]
    w=F(3,5)
    u=1-w
    gamma=F(4,5)
    for x,prob,b in [(-2,F(1,2),F(2)),(1,F(1,3),F(-1)),(3,F(1,6),F(0))]:
        def amp(v):
            return v/(1+v*v), -v*v/(1+v*v)
        e,h=amp(w*b),amp(-u*b)
        vals.append((x,prob,(csum(e,h,-1),csum(e,h))))
    individual=coherent=loss=area=0
    for x,p,A in vals:
        area-=p*A[1][1]
        for y,q,Bpair in vals:
            diff=x-y
            den=4*gamma*gamma+diff*diff
            for a,b in zip(A,Bpair):
                cross=(2*gamma*(a[0]*b[0]+a[1]*b[1])+
                       diff*(a[1]*b[0]-a[0]*b[1]))/den
                individual+=p*q*sq(a)/(2*gamma)
                coherent+=p*q*cross
                loss+=p*q*((sq(a)+sq(b))/(2*gamma)-2*cross)/2
    if defect=='signed':
        individual=coherent
    need(individual==area/gamma and 0<coherent<individual and
         loss==individual-coherent,'mixture area')

def sumrule(defect=''):
    # Exact rational coefficients in units of pi. A'' by differentiating
    # the pair primitive. Power from cross terms of shifted Cauchy kernels.
    cases=[[(0,F(1))],[(-1,F(1,2)),(1,F(1,2))],
           [(-3,F(1,3)),(0,F(1,6)),(2,F(1,2))]]
    for gamma in (F(1),F(2,5),F(9,4)):
        for law in cases:
            dd=power=var=0
            for x,p in law:
                for y,q in law:
                    d=x-y
                    dd+=p*q*(2/gamma-8*gamma/(4*gamma**2+d*d))
                    if defect=='incoherent':
                        power+=p*q/(2*gamma)
                    else:
                        power+=p*q*2*gamma/(4*gamma**2+d*d)
                    var+=p*q*d*d/2
            need(dd+4*power==2/gamma,'variance curvature')
            need(1/(1+var/(2*gamma**2))<=2*gamma*power<=1,'dephasing bound')
            if len(law)==2 and gamma==1:
                need(power==F(3,8) and dd==F(1,2),'binary patches')
    return 'binary shifts +/-1, gamma=1: P/pi=3/8, A_second/pi=1/2'

def ridge(xs=(16,), y=64):
    # Midpoint rule and |d/du f_1(x-y/4+y*u^2/4)|<=32. t -> u=|2t-1|.
    N=4096
    n=0
    need(y in (60,64),'ridge bound')
    for x in xs:
        for i in range(N):
            den=(2*N)**2
            t=(x-y//4)*den+(y//4)*(2*i+1)**2
            n+=10**12*t*den//(t*t+den*den)
    count=N*len(xs)
    l=F(n,count*10**12)-F(8,N)
    u=F(n+count,count*10**12)+F(8,N)
    center=sum(F(x,x*x+1) for x in xs)/len(xs)
    need(l>3*center and u<F(22,100), 'dispersing side lobe')
    return interval(l,u)

def main():
    print('PC-009423 | exact rational and outward-integer checks')
    band(BASE,M0,M1,D0)
    pairs()
    projector_test()
    amplitudes()
    heterogeneous()
    print('PASS saddle isolation, geometry, arc exclusion, multiplicities')
    print('PASS BdG site residues, T numerators, two-channel power curve')
    print('PASS signed area and correlated impurity mixture')
    print('PASS '+sumrule())
    print('PASS F(16,64) in '+ridge()+' > 3 F(16,0)')
    print('PASS binary mean F(16-X,60) in '+ridge((15,17),60)+' > 3 times center')
    print('t=1, A=1.50, D=0.16 | normal-state holes per site')
    prev=F(0)
    for tag in ['1.16','1.10','1.00','0.90','0.80','0.70','0.65']:
        m=F(tag)
        l,u=pockets(BASE,m)
        need(prev<l<u,'doping order')
        if m==M1:
            need(F('0.067')<l<u<F('0.069'),'first doping')
        if m==M0:
            need(F('0.160')<l<u<F('0.162'),'last doping')
        prev=u
        print('M='+tag+'  p='+interval(l,u)+'  '+spectral(BASE,m,D0))
    print('unfolded A=1.60, M=0, D=0.16  p='+overdoped()+'  regular crossing')
    print('reference band A=1.65, D=0.60')
    for tag in ('1.00','0.50'):
        m=F(tag)
        band(F('1.65'),m,m,F('0.60'))
        print('M='+tag+'  '+spectral(F('1.65'),m,F('0.60')))
    print('PASS reference beta*log(50)*0.1 < 0.2 for both bands')
    def broken_area():
        l,u=pockets(BASE,M1,defect='degeneracy')
        need(F('.067')<l<u<F('.069'),'first doping')
    controls=[
        ('replace contact by FS value',lambda:band(BASE,M0,M1,D0,'tip'),'completed square'),
        ('double normal curvature',lambda:band(BASE,M0,M1,D0,'metric'),'saddle metric'),
        ('use inadequate separation',lambda:band(BASE,M0,M1,D0,'arcs'),'arc exclusion'),
        ('omit folded partner',lambda:pairs('fold'),'channel count'),
        ('erase sign change',lambda:projector_test('gap'),'on-site residue'),
        ('reverse hole denominator',lambda:amplitudes('hole'),'T numerators'),
        ('average powers before amplitudes',lambda:sumrule('incoherent'),'variance curvature'),
        ('replace individual power by coherent power',lambda:heterogeneous('signed'),'mixture area'),
        ('halve pocket multiplicity',broken_area,'first doping')]
    for name,fn,expected in controls:
        try:
            fn()
        except Failed as err:
            need(str(err)==expected,'wrong rejection: '+name)
            print('REJECT '+name+' | '+expected)
        else:
            raise Failed('undetected mutation: '+name)
    print('PASS all finite checks and '+str(len(controls))+' negative controls')

if __name__=='__main__':
    main()

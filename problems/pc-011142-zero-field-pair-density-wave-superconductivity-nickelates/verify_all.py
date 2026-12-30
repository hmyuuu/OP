"""PC-011142. Integer and rational bounds, no numeric or network dependencies."""
from fractions import Fraction as F
from functools import lru_cache

S = 10**42
PI = 3141592653589793238462643383279502884197169
T = F(1, 50)
V = 12*S//100
J = -5*S//1000
K = 635*S//1000

def require(ok, tag):
    if not ok:
        raise ValueError(tag)

def check_constants():
    def atan(m):
        a = sum(F((-1)**i, m**(2*i+1)*(2*i+1)) for i in range(40))
        return a, a+F(1,81*m**81)
    a,b = atan(5)
    c,d = atan(239)
    require(PI < S*(16*a-4*d) < S*(16*b-4*c) < PI+1, "pi")

@lru_cache(None)
def cosines(N):
    require(N%4 == 0,"cosine grid")
    def val(i):
        i = min(i,N-i)
        sign = 1
        if i>N//4:
            sign,i = -1,N//2-i
        x = (2*PI*i//N)**2
        u = s = S
        for k in range(1,31):
            u = -(u*x//(S*S*(2*k)*(2*k-1)))
            s += u
        return sign*s
    return [val(i) for i in range(N)]

def green(x,y,w,r,swap=False):
    # r in percent, all other inputs and the six outputs in units of 1/S.
    a = (-776*S+966*(x+y)-276*x*y//S)//1000
    b = (-409*S+220*(x+y)+68*x*y//S)//1000
    u = -478*r*(x-y)//100000
    v = 68*r*(x-y)//100000
    J0,K0 = J,K
    if swap:
        a,b,J0,K0 = b,a,K,J
    p,q = u*u+v*v,2*u*v
    d,e = b*b-w*w-V*V-K0*K0,2*b*w
    A,B = a*d-w*e-p*b+q*K0,a*e+w*d-p*w
    C,D = V*(d+u*u-v*v),V*e
    E,H = J0*d-q*b+p*K0,J0*e-q*w
    m,z = A*A-B*B-C*C+D*D-E*E+H*H,2*(A*B-C*D-E*H)
    h = m*m+z*z
    f,g = (d*m+e*z)*S*S,(e*m-d*z)*S*S
    return ((f*(A+C)-g*(B+D))//h,(g*(A+C)+f*(B+D))//h,
            (f*(A-C)-g*(B-D))//h,(g*(A-C)+f*(B-D))//h,
            (g*H-f*E)//h,(-g*E-f*H)//h)

def grid(N,n,r):
    cs = cosines(N)
    w = (2*n+1)*PI//50
    rows = []
    for j in range(N//2+1):
        rows.append([green(cs[i], cs[j], w, r) for i in range(j+1)])
    for j,row in enumerate(rows):
        row.extend(rows[i][j] for i in range(j+1,len(rows)))
    return rows

def dct(a):
    # Unnormalized DFT of an even real sequence, given on 0..N/2.
    m = len(a)-1
    if m == 2:
        x,y,z = a
        return [x+z+2*y,x-z,x+z-2*y]
    if m == 3:
        x,y,z,t = a
        return [x+2*(y+z)+t,x+y-z-t,x-y-z+t,x-2*y+2*z-t]
    require(m%2 == 0, "transform size")
    c = cosines(2*m)
    h = m//2
    e = dct([a[i]+a[m-i] for i in range(h+1)])
    b = dct([2*c[i]*(a[i]-a[m-i])//S for i in range(h+1)])
    out = [0]*(m+1)
    out[::2] = e
    out[1] = b[0]//2
    for i in range(1,h):
        out[2*i+1] = b[i]-out[2*i-1]
    return out

def transforms(rows,N):
    for k in range(6):
        half = [dct([p[k] for p in row]) for row in rows]
        yield [[v//(N*N) for v in dct(col)] for col in zip(*half)]

def weights(rows,N):
    A,B,C,D,E,H = transforms(rows,N)
    for i in range(N//2+1):
        for j in range(N//2+1):
            factor = (1 if i in (0,N//2) else 2)*(1 if j in (0,N//2) else 2)
            yield i,j,factor*(A[i][j]*C[i][j]+B[i][j]*D[i][j]+E[i][j]**2+H[i][j]**2)

# Scalar bounds and positive-frequency tails.
L = F(3,2)
BAND = F(17,4)
BIAS = F(3,25)
PILO = F(31415926,10**7)
PIHI = F(31415927,10**7)
P = 10**18

def ceil(x):
    return -(-x.numerator//x.denominator)

def up(x):
    return F(ceil(P*x),P)

def exp_under(x):
    t = total = F(1)
    for k in range(1,81):
        t = t*x/k
        total += t
    return total

@lru_cache(None)
def strip(n,N,reduced=False):
    # Returns a rational lower bound d for distance and upper bound s for exp(-aN).
    a = min(F(3*(2*n+1),80),F(3,4))
    speed = L
    if reduced:
        speed = F(129,100)
        a = min(F(9*(2*n+1),200),F(3,4))
    if n>=16:
        a = F(1) if n<24 else F(5,4) if n<40 else F(3,2)
    t = total = a
    for j in range(1,10):
        t = t*a*a/((2*j)*(2*j+1))
        total += t
    d = (2*n+1)*PILO*T-speed*(total+t/100)
    require(d>0 and a*N>2,"strip")
    return -up(-d),up(1/exp_under(a*N))

def tail(k,p,lower=False):
    omega = (PIHI if lower else PILO)*2*T
    x = F(2*k+1,2) if lower else F(k)
    return 1/((p-1)*omega**p*x**(p-1))

def bilinear(g,h):
    return (g[0]*h[2]+g[1]*h[3]+g[2]*h[0]+g[3]*h[1]
            +2*(g[4]*h[4]+g[5]*h[5]))

def coefficients(g):
    a,b,c,d,e,f = g
    u = (a*c+b*d+e*e+f*f)*P//(S*S)
    v = ((a*c-b*d-e*e+f*f)**2+(a*d+b*c-2*e*f)**2)*P//S**4
    return u,v

# Square gap in millionths. Include all finite intervals and a half-line.
CUTS = [i*i for i in (0,40,70,90,100,110,120,130,140,150,160,180,200,220,250,300,400)]
M = 10**6
def bound_slopes(u,v,points=CUTS):
    def bound(x,y):
        num = 2*(u+2)*M+(v+2)*(x+y)
        den = P*M*M+(u-2)*(x+y)*M+(v-2)*x*y
        if den<=0:
            raise ValueError("Bernstein denominator")
        if num<0:
            den += 4*((x+y)*M+x*y)
        return 1+num*(P*M)//den
    left = bound(0,0)
    out = []
    for x,y in zip(points,points[1:]):
        right = bound(y,y)
        out.append(max(left,bound(x,y),right))
        left = right
    den = (u-2)*M+(v-2)*points[-1]
    require(den>0,"last interval")
    out.append(max(left,1+(v+2)*(M*P)//den,0))
    return out

def positive():
    count = 128
    upper = [F(0)]*len(CUTS)
    qval = uniform = density = curvature = F(0)
    eq = en = ec = F(0)
    for n in range(count):
        N = (20*((29+2*n)//(2*n+1)) if n<16 else 20)
        d,s = strip(n,N,True)
        trap = 4*s/(1-s)
        eq += up(2*T*trap/d**2)
        en += up(8*T*trap/d)
        if n<16:
            ec += up(2*T*(2*L)**2*trap/d**4)
        cs = cosines(N)
        mid = N//2
        w = (2*n+1)*PI//50
        slopes = [0]*len(upper)
        q = normal = trace = stiffness = 0
        rows = grid(N,n,35)
        for j,row in enumerate(rows):
            mj = 1 if j in (0,mid) else 2
            for i,g in enumerate(row):
                mi = 1 if i in (0,mid) else 2
                t1,t2 = abs(i-N//20),i+N//20
                q += mj*mi*(bilinear(g,row[t1])+bilinear(g,row[min(t2,N-t2)]))
                if i>j:
                    continue
                wt = mi*mj*(1 if i==j else 2)
                u,v = coefficients(g)
                normal += wt*bilinear(g,g)
                z = green(cs[i],cs[j],w,35,True)
                trace += wt*(g[0]+g[2]+z[0]+z[2])
                for h,b in enumerate(bound_slopes(u,v)):
                    slopes[h] += wt*b
                if n<16:
                    # Symmetrize the x derivative using x-y interchange.
                    for x,y in ((cs[i],cs[j]),(cs[j],cs[i])):
                        step = S//10**8
                        left = green(x-step,y,w,35)
                        right = green(x+step,y,w,35)
                        diff = tuple(a-b for a,b in zip(right,left))
                        stiffness += wt*(S*S-x*x)*bilinear(diff,diff)
        qval += T*q/(2*N*N*S*S)
        uniform += T*normal/(N*N*S*S)
        density += 2*T*trace/(N*N*S)
        if n<16:
            curvature += T*stiffness/(16*step*step*N*N*S*S)
        for h,value in enumerate(slopes):
            upper[h] += T*value/(P*N*N)
    eq += F(1,10**12)
    en += F(1,10**12)
    ec += F(1,10**7)+T*L**2*tail(16,4)
    tmax,tmin,t4 = (tail(count,2),tail(count,2,True),tail(count,4))
    cost = max(upper)+eq+2*T*tmax
    eh = eq+2*T*3*BAND**2*t4
    qlo = qval+2*T*tmin-eh
    qhi = qval+2*T*tmax+eh
    ulo = uniform+2*T*tmin-eh
    uhi = uniform+2*T*tmax+eh
    charge = 2+density
    et = en+8*T*BAND**3*t4
    tr = F(237,100)
    return dict(cost=cost,qlo=qlo,qhi=qhi,ulo=ulo,uhi=uhi,clo=curvature-ec,
                chi=curvature+ec,nlo=charge-2*T*tr*tmax-et,nhi=charge-2*T*tr*tmin+et,
                quad=eq,curv_err=ec)

SIZES = [768,256,192,128,96,96,64,64,64,64,48,48,48,48,48,48]

def all_q():
    W = {}
    err0 = err2 = F(0)
    density = F(2)
    chizero = en = eq = F(0)
    for n,N in enumerate(SIZES+[20]*(128-len(SIZES))):
        d,s = strip(n,N)
        rows = grid(N,n,100)
        tr = normal = 0
        cs = cosines(N)
        w0 = (2*n+1)*PI//50
        for j,row in enumerate(rows):
            mj = 1 if j in (0,N//2) else 2
            for i in range(j+1):
                g = row[i]
                z = green(cs[i],cs[j],w0,100,True)
                wt = mj*(1 if i in (0,N//2) else 2)*(1 if i==j else 2)
                normal += wt*bilinear(g,g)
                tr += wt*(g[0]+g[2]+z[0]+z[2])
        chizero += T*normal/(N*N*S*S)
        density += 2*T*tr/(N*N*S)
        eq += up(2*T*4*s/((1-s)*d*d))
        en += up(8*T*4*s/((1-s)*d))
        if n>=len(SIZES):
            continue
        require(s<F(1,100),"alias series")
        # Folded products of two Fourier series, plus fixed-point error.
        err = up(4*T*(4/d**2)*10*s)+F(N*N,10**19)
        err0 += 2*err
        err2 += (N//2)**2*err
        for i,j,w in weights(rows,N):
            W[i,j] = W.get((i,j),0)+w
    # Negative part of the remainder comes only from the odd diagonal component.
    m = len(SIZES)
    err0 += 4*T*BIAS**2*tail(m,4)
    err2 += 16*T*L**2*BIAS**2*tail(m,6)
    axis,other = [0]*65,[0]*65
    neg = [[0,0] for _ in range(8)]
    den = 25*S*S
    for (i,j),w in W.items():
        if w<0:
            b = min(7,(i*i+j*j)//64)
            neg[b][0] -= w
            neg[b][1] -= w*(i*i+j*j)
        elif i<=64:
            (axis if j==0 else other)[i] += w
    # u <= 1/25
    small = sum(F((axis[i]+other[i])*i*i*(12*625-i*i),24*625*den)
                for i in range(1,33))
    small -= F(sum(b[1] for b in neg),2*den)+err2
    # Remaining u. Use the larger coordinate in either orientation.
    cells = 2048
    cs = cosines(cells*4)
    start = 26
    require(start*PIHI/cells<F(1,25),"cover")
    rad = ceil(PIHI*S/(2*cells))
    least = None
    for k in range(start,cells):
        lo = 0
        for i in range(1,65):
            c = cs[(i*(2*k+1))%(4*cells)]
            lo += axis[i]*max(0,S-c-i*rad-100)
            lo += other[i]*max(0,S-abs(c)-i*rad-100)
        u2 = ((k+1)*PIHI/cells)**2
        loss = sum(min(2*a,b*u2/2) for a,b in neg)
        g = F(lo,S*den)-F(loss,den)-err0
        least = g if least is None or g<least else least
    tmax,tmin,t4 = tail(128,2),tail(128,2,True),tail(128,4)
    eh = eq+2*T*3*BAND**2*t4+F(1,10**12)
    et = en+8*T*BAND**3*t4+F(1,10**12)
    tr0 = F(237,100)
    return dict(small=small,outer=least,err0=err0,err2=err2,
                ulo=chizero+2*T*tmin-eh,uhi=chizero+2*T*tmax+eh,
                nlo=density-2*T*tr0*tmax-et,nhi=density-2*T*tr0*tmin+et)

# Independent 4 by 4 Gaussian-integer Cramer calculation at exact test points.
def mul(z,w):
    a,b = z
    c,d = w
    return a*c-b*d,a*d+b*c

def det(A):
    if not A:
        return 1,0
    re = im = 0
    for j,z in enumerate(A[0]):
        r,i = mul(z,det([row[:j]+row[j+1:] for row in A[1:]]))
        re += (-1)**j*r
        im += (-1)**j*i
    return re,im

def cramer(r,swap,mutation=""):
    x,y = F(1,2),F(-1,4)
    a = (776-966*(x+y)+276*x*y)/1000
    b = (409-220*(x+y)-68*x*y)/1000
    u = 478*(x-y)*r/100000
    v = -68*(x-y)*r/100000
    p,t,k = F(3,25),F(5,1000),F(-635,1000)
    if mutation=="reverse cross hopping":
        v = -v
    if mutation=="remove x hopping between layers":
        t = 0
    if mutation=="opposite z bias":
        p = -p
    if mutation=="remove orbital mixing":
        u = v = 0
    if mutation=="reverse z hopping between layers":
        k = -k
    h = [[a+BIAS,t,u,v],[t,a-BIAS,v,u],[u,v,b+p,k],[v,u,k,b-p]]
    w = PI//50
    A = [[(-int(e*S),w if i==j else 0) for j,e in enumerate(row)]
         for i,row in enumerate(h)]
    re,im = det(A)
    ans = []
    idx = 2 if swap else 0
    for i,j in ((idx,idx),(idx+1,idx+1),(idx,idx+1)):
        co = det([row[:i]+row[i+1:] for l,row in enumerate(A) if l!=j])
        for num in mul(co,(re,-im)):
            ans.append((-1)**(i+j)*num*S*S//(re*re+im*im))
    require(tuple(ans)==green(S//2,-S//4,w,r,swap),"resolvent mismatch")

def transform_check(mutant=False):
    vals = [S*i for i in (3,1,-5,2,-4,8,2)]
    cs = cosines(12)
    got = dct(vals)
    if mutant:
        got[1] *= 2
    for k,z in enumerate(got):
        direct = sum(vals[min(i,12-i)]*cs[i*k%12] for i in range(12))//S
        require(abs(z-direct)<10**8,"transform mismatch")

def controls():
    for r in (35,100):
        for swap in (False,True):
            cramer(r,swap)
    transform_check()
    bound_slopes(-10*P,400*P)
    strip(0,SIZES[0])
    names = ("reverse cross hopping","remove x hopping between layers",
             "opposite z bias","remove orbital mixing","reverse z hopping between layers")
    tests = [(name,lambda m=name: cramer(35,False,m),"resolvent mismatch") for name in names]
    tests += [("double odd Fourier mode",lambda: transform_check(True),"transform mismatch"),
              ("erase quartic stabilizer",lambda: bound_slopes(-10*P,0),
               "Bernstein denominator"),
              ("undersample first frequency",lambda: strip(0,32),"strip")]
    for name,test,expected in tests:
        try:
            test()
        except ValueError as exc:
            require(str(exc)==expected,"unexpected failure")
            print("REJECT",name)
        else:
            raise ValueError("undetected mutation: "+name)

def checks():
    check_constants()
    require(PILO*S<PI<PI+1<PIHI*S,"pi envelope")
    for speed,r in ((L,100),(F(129,100),35)):
        require((speed-F(1242,1000))*(speed-F(288,1000))>F(546*r,100000)**2,
                "directional norm")
    require(776+1932+276+120+5+1092<=1000*BAND and
            409+440+68+120+635+1092<=1000*BAND,"band norm")
    for N in SIZES:
        sizes = []
        while N>6:
            sizes.append(N)
            N //= 2
        require(N in (4,6),"DCT base")
        e = F(0)
        for k in reversed(sizes):
            e = F(k,4)*(F(5,2)*e+210)+1
        require(e<10**15,"DCT rounding")
    w = PILO*T
    a = F(1,5000)
    eps = F(2,10**6)
    shift = 4*T*eps*(w**-3+tail(1,3))
    rem = T*a*a*(w**-4+tail(1,4))/(1-(a/w)**2)
    require(shift<F(7,10000) and rem<F(6,100000),"robustness")
    require(F(923,1000)+shift<F(925,1000),"uniform exclusion")
    require((F(937-935,1000)-shift)/2-rem>F(1,2000),"trial advantage")

def digits(x,upper=False):
    require(x>=0 and isinstance(x,F),"format")
    n = ceil(x*10**6) if upper else x*10**6//1
    return f"{n//10**6}.{n%10**6:06d}"

def display(data,key,label,lo,hi):
    a,b = data[key+"lo"],data[key+"hi"]
    require(F(lo)<a<=b<F(hi),label)
    print(f"  {label} in [{digits(a)}, {digits(b,True)}]")

def main():
    checks()
    controls()
    print("PASS scalar bounds, independent inverses and transform, 8 negative controls")
    print("T=0.020 V=0.120 mu=0 (model energy units), q in radians")
    f = all_q()
    print("r=1")
    display(f,"n","normal electrons/Ni","1.493","1.509")
    display(f,"u","chi(0)","0.867","0.871")
    require(f["small"]>F("3.73") and f["outer"]>F("0.0056"),"global maximum")
    print("  inner loss/u^2 >=",digits(f["small"])," outer loss >=",digits(f["outer"]))
    print("  included error budgets (inner, outer) <=",
          digits(f["err2"],True),digits(f["err0"],True))
    g = positive()
    print("r=0.35")
    display(g,"n","normal electrons/Ni","1.309","1.326")
    display(g,"u","chi(0)","0.884","0.888")
    display(g,"q","chi(pi/10,0)","0.937","0.941")
    display(g,"c","local loss coefficient","0.27","0.35")
    require(g["cost"]<F("0.923"),"all uniform gaps")
    print("  all uniform t >= 0, S'(t) <=",digits(g["cost"],True))
    print("  included quadrature/rounding <=",digits(g["quad"],True),
          " curvature total error <=",digits(g["curv_err"],True))
    print("PASS lambda in [0.925,0.935], ||delta h|| <= 0.000002")
    print("PASS cosine trial at amplitude 1/5000 beats every uniform gap")
    print("PASS exact rational checks complete")

if __name__ == "__main__":
    main()

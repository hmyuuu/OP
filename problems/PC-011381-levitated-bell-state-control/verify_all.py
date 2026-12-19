#!/usr/bin/env python3
"""PC-11381. Deterministic integer certificate. No scientific libraries or data files."""
import sys
from fractions import Fraction as F
from math import factorial, isqrt

if not __debug__:
    raise SystemExit("Run without -O or -OO.")


def require(condition, message):
    if not condition:
        raise ArithmeticError(message)


# Quadratic B-spline coefficients, in units of 10^(-7).
S = (
    0, 0, -2792976, 2625142, 3456415, 772338, -394446, -285589,
    185366, -1167060, -422262, -208323, -480067, -1797835, 95947, -540365,
    1146323, -2117737, 383124, -867162, -196149, -1342145, -1596867, 265529,
    -189791, 342077, -1306615, 202786, -580259, -462500, -1690020, 75152,
    -129226, 631361, -1703299, 984959, -1181559, 353460, -2348805, -6184,
    -613841, 521855, -888922, -99035, 757054, -1868697, 1500758, 2160266,
    2504493, -1572787, -732728, 529012, -2017401, -772486, 863175, 3137126,
    2202865, -1961440, 402599, -2453323, -1142378, -844076, -1837141, -983,
    4144365, 3549811, 24734, -2435042, 1010393, -2774092, 0, 0,
)
V = (
    -815440, -1384493, -1582612, -1278517, -581449, 25884, 42524, -419934,
    -1064446, -1542315, -1476608, -1035082, -856287, -805226, -668244, -492730,
    -432992, -490519, -697825, -1095621, -1274177, -1212861, -1031141, -775037,
    -698433, -908011, -1168200, -1178805, -1175965, -1321451, -1256086, -1031578,
    -832100, -899427, -968772, -1126267, -1386879, -1492369, -1425021, -1260420,
    -1111150, -989310, -1019312, -1309301, -1220135, -1026931, -773254, -471363,
    -506137, -845169, -1214517, -1406631, -1349469, -1014663, -471328, -190008,
    -484236, -992208, -1512259, -1830401, -1716909, -1371571, -866932, -360068,
    -225331, -731400, -1340925, -1679950, -1636488, -1246414, -738498, -651032,
)
L = 44
SUB = 16
INV_H = 20
ORDER = 26
U = 10**7
C = 2 * U * SUB**2
# Common denominator for H, M and the trial absorber K.
D = C * 16 * 27
Z = 1 << 68
PREC = 10**15
basis = [(n-j, j) for n in range(L+4) for j in range(0, n+1, 2)]
index = {ij: a for a, ij in enumerate(basis)}
size = len(basis)
cut = index[L+1, 0]
# Use |i,j)=(a_+^dagger)^i(a_-^dagger)^j |vac>/4^(i+j).
weights = [factorial(i)*factorial(j) << (4*(L+3-i-j)) for i,j in basis]
unit = (Z*Z) << (4*(L+3))


def upper_sqrt(p, q=1):
    """Integer upper bound on PREC * sqrt(p/q)."""
    return isqrt(p * (PREC**2) // q) + 1


def spline(x, a, b):
    # t=(b+u)/SUB on segment a, 0<=u<=1. Denominator C.
    l, m, r = x[a:a+3]
    c = l-2*m+r
    return ((l+m)*SUB**2 + 2*(m-l)*SUB*b + c*b*b, 2*(m-l)*SUB + 2*c*b, c)


def make_rows():
    # Rows of D H_const, (D/C)(A^2+B^2), (D/C)A, and D K.
    # Missing columns refer to a trailing zero.
    rows = []
    for i,j in basis:
        n = i+j
        def col(x,y):
            k = index.get((x,y), cut)
            return min(cut, k)
        a,b,c,d,e,f,g,h,k,l,m,o,p = (
            col(i,j), col(i+1,j), col(i-1,j), col(i+2,j), col(i-2,j),
            col(i,j+2), col(i,j-2), col(i+3,j), col(i-3,j),
            col(i+1,j+2), col(i+1,j-2), col(i-1,j+2), col(i-1,j-2))
        q = D // C
        # Static part: N - 10 + (3/20)B^2 + (A^3+3AB^2)/100.
        rows.append((
            a,b,c,d,e,f,g,h,k,l,m,o,p,
            D*(n-10) + (D//20)*3*(2*j+1),
            D//400 * 3*(i+1)*(i+2*j+2), D//100 * 12*(i+2*j+1),
            D//320 * 3*(j+1)*(j+2), D//20 * 48,
            D//6400 * (i+1)*(i+2)*(i+3), D//100 * 64,
            D//6400 * 3*(i+1)*(j+1)*(j+2), D//100 * 12*(i+1),
            D//400 * 3*(j+1)*(j+2), D//100 * 192,
            q*2*(n+1), q//16*(i+1)*(i+2), q*16, q//16*(j+1)*(j+2),
            q//4*(i+1), q*4,
            (D//2700)*max(0,n-14)**3))
    return rows


ROWS = make_rows()
ZERO = [0]*(cut+1)
EXT = [0]*size


def apply(x):
    """Return D H_const x, (D/C)(A^2+B^2)x, (D/C)Ax including the exterior."""
    y,z,w = [],[],[]
    for (a,b,c,d,e,f,g,h,k,l,m,o,p, ca,cb,cc,cf,cg,ch,ck,cl,cm,co,cp,
         za,zd,ze,zf,wb,wc,_) in ROWS:
        y.append(ca*x[a]+cb*x[b]+cc*x[c]+cf*x[f]+cg*x[g]+ch*x[h]+ck*x[k]
                 +cl*x[l]+cm*x[m]+co*x[o]+cp*x[p])
        z.append(za*x[a]+zd*x[d]+ze*(x[e]+x[g])+zf*x[f])
        w.append(wb*x[b]+wc*x[c])
    return y,z,w


def component(x, prev, prev2, s, v):
    y,z,w = apply(x)
    z1,w1 = prev
    z2,w2 = prev2
    s0,s1,s2 = s
    v0,v1,v2 = v
    return ([a+s0*b+v0*c+s1*d+v1*e+s2*f+v2*g
             for a,b,c,d,e,f,g in zip(y,z,w,z1,w1,z2,w2)], (z,w))


# Coefficients for a closed Newton-Cotes formula on [0,1], 8 subintervals.
NC = (989,5888,-928,10496,-4540,10496,-928,5888,989)
NCD = 28350
DEG = ORDER+2
GAPS = []
for t in range(2*DEG+1):
    gap = abs(F(1,t+1) - F(sum(w*(j**t) for j,w in enumerate(NC)), NCD*(8**t)))
    GAPS.append((gap.numerator*PREC + gap.denominator-1)//gap.denominator)


def norm2(x,y,wt):
    return sum((a*a+b*b)*w for a,b,w in zip(x,y,wt))


def rms_upper(pol, wt, scale):
    """Upper bound for PREC * sqrt(integral ||pol||^2). Exact integer quadrature
    with an explicit error bound on every non-exact monomial.
    """
    n = len(pol)-1
    den = scale*scale*unit
    norms = [upper_sqrt(norm2(x,y,wt), den) for x,y in pol]
    err = sum(a*b*GAPS[i+j] for i,a in enumerate(norms)
              for j,b in enumerate(norms) if i+j>=10)
    # Horner evaluation at r/8, keeping denominator 8^n.
    value = 0
    for r,weight in enumerate(NC):
        if r == 0:
            value += weight*(norm2(*pol[0], wt) << (6*n))
            continue
        x,y = pol[n]
        for t in range(n-1,-1,-1):
            u,v = pol[t]
            sh = 3*(n-t)
            x = [r*a+(b<<sh) for a,b in zip(x,u)]
            y = [r*a+(b<<sh) for a,b in zip(y,v)]
        value += weight*norm2(x,y,wt)
    div = (den*NCD) << (6*n)
    return upper_sqrt(value*PREC**3 + err*div, div*PREC**3)


# Simpson error for each monomial.
SG = []
for t in range(2*ORDER+1):
    gap = abs(F(1,t+1) - (int(t==0)+4*F(1,2**t)+1)/6)
    SG.append((gap.numerator*PREC + gap.denominator-1)//gap.denominator)


def mean_upper(path, mpoly, end):
    """Simpson with an exact envelope on the missing products."""
    mc = 2*(D//C)
    a = [upper_sqrt(norm2(*z,weights),unit) for z in path]
    b = [upper_sqrt(norm2(*z,weights),unit*mc*mc) for z in mpoly]
    err = sum(u*v*SG[i+j] for i,u in enumerate(a)
              for j,v in enumerate(b) if i+j >= 4)

    def mean(x,y):
        m = apply(x)[1]
        n = apply(y)[1]
        return sum(w*(u*i+v*j) for u,v,i,j,w in zip(x,y,m,n,weights))

    x,y = path[-1]
    for j in range(ORDER-1,-1,-1):
        u,v = path[j]
        x = [a+(b<<(ORDER-j)) for a,b in zip(x,u)]
        y = [a+(b<<(ORDER-j)) for a,b in zip(y,v)]
    z = ((mean(*path[0])+mean(*end))<<(2*ORDER)) + 4*mean(x,y)
    return (z*PREC//((unit*6*mc)<<(2*ORDER))) + err//(PREC**2) + 2


def advance(state,s,v):
    # In u on [0,1] the trial solves INV_H w' = (-iH-K) w up to rounding
    # and Taylor termination. Residual below is for the UNDAMPED oscillator.
    x,y = state
    endx,endy = x[:],y[:]
    px = py = qx = qy = (EXT,EXT)
    res = []
    mpoly = []
    path = []
    for t in range(ORDER+3):
        hx,tx = component(x,px,qx,s,v)
        hy,ty = component(y,py,qy,s,v)
        if t<=ORDER:
            path.append((x,y))
            mpoly.append((tx[0],ty[0]))
        qx,px = px,tx
        qy,py = py,ty
        rx,ry = [],[]
        if t<ORDER:
            dn = INV_H*D*(t+1)
            nx,ny = [],[]
            for i in range(cut):
                k = ROWS[i][-1]
                a = (hy[i]-k*x[i])//dn
                b = (-hx[i]-k*y[i])//dn
                nx.append(a)
                ny.append(b)
                endx[i] += a
                endy[i] += b
                rx.append(dn*a-hy[i])
                ry.append(dn*b+hx[i])
            nx.append(0)
            ny.append(0)
            x,y = nx,ny
        else:
            x = y = ZERO
        rx.extend(-a for a in hy[len(rx):])
        ry.extend(hx[len(ry):])
        res.append((rx,ry))
    # Split the residual into high and low levels. On low levels it is
    # nearly zero except at the last three orders.
    first = index[15,0]
    low = sum(upper_sqrt(norm2(a[:first],b[:first],weights),unit*D*D)//(t+1)+1
              for t,(a,b) in enumerate(res))
    high = rms_upper([(a[first:],b[first:]) for a,b in res], weights[first:], D)
    # M = (A^2+B^2)/2.
    moment = rms_upper(mpoly,weights,2*(D//C))
    return (endx,endy),low+high,moment,mean_upper(path,mpoly,(endx,endy))


def propagate():
    require(S[:2]==S[-2:]==(0,0) and len(S)==len(V)==72, "pulse")
    require(all(D%j==0 for j in (20,400,320,6400,100,2700,C*16)), "denominators")
    require(not any(GAPS[:10]), "quadrature")
    state = ([Z]+[0]*cut, ZERO[:])
    eps = integ = mean = 0
    for a in range(70):
        for b in range(SUB):
            state,err,im,jm = advance(state,spline(S,a,b),spline(V,a,b))
            eps += err
            integ += im
            mean += jm
        if a%10==9:
            print("segments completed:",a+1,flush=True)
    x,y = state
    bell = index[1,0]
    full = F(norm2(x,y,weights),unit)
    overlap2 = F(weights[bell]*(x[bell]**2+y[bell]**2),unit)
    return F(eps,PREC*INV_H), F(integ,PREC*INV_H), F(mean,PREC*INV_H), full, overlap2


def independent_ladder_test():
    """Check every H and control column against ladder words, without cutoffs
    at intermediate steps. All word coefficients below are exact rationals.
    """
    def ladder(vec,axis):
        out = {}
        for pair,amp in vec.items():
            n = pair[axis]
            for step,c in ((1,4),(-1,F(n,4))):
                if c:
                    key = list(pair)
                    key[axis] += step
                    key = tuple(key)
                    out[key] = out.get(key,0)+c*amp
        return out

    for col,(i,j) in enumerate(basis[:cut]):
        x = ZERO[:]
        x[col] = 1
        actual = apply(x)
        e = {(i,j):F(1)}
        a = ladder(e,0)
        aa = ladder(a,0)
        bb = ladder(ladder(e,1),1)
        terms = (
            ((i+j-10,e), (F(3,20),bb), (F(1,100),ladder(aa,0)),
             (F(3,100),ladder(bb,0))),
            ((F(1,C),aa), (F(1,C),bb)),
            ((F(1,C),a),))
        for vec,words in zip(actual,terms):
            exp = [0]*size
            for c,part in words:
                for ij,val in part.items():
                    exp[index[ij]] += c*D*val
            require(vec==exp,"ladder check failed")
    print("ladder columns verified:",cut,"interior states,",size-cut,"exterior rows")


def decimal_bound(x,up=False,places=6):
    z = x*10**places
    a = -(-z.numerator//z.denominator) if up else z.numerator//z.denominator
    sign = "-" if a<0 else ""
    a = abs(a)
    return sign+str(a//10**places)+"."+str(a%10**places).zfill(places)


def check_pulse():
    # d = s/(3 eta/2). On each segment use convexity of spline weights.
    peak = F(0)
    for a in range(70):
        r = max(map(abs,S[a:a+3]))*F(50,3*U)
        acc = abs(S[a]-2*S[a+1]+S[a+2])*F(50*25,3*U*16)
        v = max(map(abs,V[a:a+3]))*F(1,U)
        require(r<7, "displacement")
        peak = max(peak, r+F(3,25)*r*r+acc+v)
    require(peak < 29, "force bound")
    print("dimensionless individual force magnitude <=", decimal_bound(peak,True))


def check_thresholds(eps,integ,mean,full,overlap2):
    require(eps<F(93,1000) and integ<175 and mean<125, "residual or moments")
    require(full>F(9993,10000) and overlap2>F(998,1000), "trial endpoint")
    # |w - e^(i phi)B|^2 = 1 + full - 2 sqrt(overlap2).
    dist = F(36,1000)
    require((1+full-dist**2)**2 < 4*overlap2, "endpoint distance")
    for title,x,up in (("integrated residual",eps,True),("M norm integral",integ,True),
                       ("M mean integral",mean,True),("endpoint norm squared",full,False),
                       ("trial Bell overlap squared",overlap2,False)):
        print(title, "<=" if up else ">=", decimal_bound(x,up,9))
    tau = F(56,1000)
    require(F(22,7)/(2*F(2828,100)) < tau and F(2828,100)**2<800, "expansion time")
    # Coherent corrections.
    expansion = F(3,10)*F(867,1000)*tau
    coulomb = F(9,20)*F(36,10**6)**2*96*integ
    completion = 2*17**4*F(1,10**10)*56*(1+eps)
    cutoff = F(2,25)*21**3*F(21,36)**48*56*(1+eps)
    require(cutoff<F(3,10**7) and F(1,25000)*84+cutoff<F(1,250)
            and 56*mean<84**2, "far field and force allowance")
    other = F(1,250)
    total = eps+dist+expansion+coulomb+completion+other
    require(total < F(15,100), "coherent budget")
    require(integ+F(3,2)*tau<175 and mean+tau<125, "expanded moments")
    print("total vector error incl. endpoint and allowances <=",decimal_bound(total,True))


def lower(gamma,n):
    # gamma in shallow phonons per second, n per input mode.
    g = F(gamma,628)
    a = 1-(F(15,100)+175*g)**2/2-125*g
    return (max(a,0)/(1+n))**2


def check_rates():
    require(lower(0,0)>F(9776,10000),"pure case")
    print("vacuum, no diffusion: F >=",decimal_bound(lower(0,0)))
    n = F(1,50)
    for r in (0,F(1,10),F(1,5),F(1,2),F(9,10),F(19,20),1):
        print("nbar=0.02, rate",str(r),"s^-1: F >=",decimal_bound(lower(r,n)))
    require(lower(F(19,20),n)>F(1,2)>lower(1,n),"sufficient range")
    # High heating counter-regime. pi > 3.14, sqrt(800) < 28.3.
    det = F(1,4)+25*F(314,100)/(4*F(283,10))
    require(det>F(97,100)**2, "determinant")
    var = F(1,2)+65*F(22,7)/(1600*28)
    upper = F(100,147)**2 + F(3,10)*F(1733,1000)*var*F(56,1000)
    require(upper<F(48,100), "large-noise exclusion")
    print("25 <= rate/omega <= 65, hot expansion: F <=",decimal_bound(upper,True))


def splitter_bounds(sl,sh,cl,ch):
    """Enclose the square of F for s in [sl,sh] and c in [cl,ch].
    The off-diagonal entries of the plus covariance are -c*s.
    """
    dl = (1+sl)**2-(ch*sh)**2
    dh = (1+sh)**2-(cl*sl)**2
    ul,uh = 1-(1+sh)/dl,1-(1+sl)/dh
    al,ah = (ul+sl/(F(16,9)+sl))/2,(uh+sh/(F(16,9)+sh))/2
    bl,bh = (ul+sl/(1+sl))/2,(uh+sh/(1+sh))/2
    zl,zh = sl*cl/(2*dh),sh*ch/(2*dl)
    require(dl>0 and min(al,bl,zl)>=0,"tilted covariance")
    low = 1-ah-bh+(3*al*al+3*bl*bl+2*al*bl+4*zl*zl)/4
    high = 1-al-bl+(3*ah*ah+3*bh*bh+2*ah*bh+4*zh*zh)/4
    require(low>0,"splitter numerator")
    return (low**2/(dh*(1+sh)*(1+F(9,16)*sh)),
            high**2/(dl*(1+sl)*(1+F(9,16)*sl)))


def check_splitter():
    def atan(n,k):
        return sum(F((-1)**i,(2*i+1)*n**(2*i+1)) for i in range(k))
    pl = 16*atan(5,14)-4*atan(239,5)
    ph = 16*atan(5,15)-4*atan(239,6)
    require(F(314,100)<pl<ph<F(22,7),"Machin bounds")
    cl,ch = 2/(3*ph),2/(3*pl)
    lo,hi = F(22808259,10**8),F(22808260,10**8)
    require(splitter_bounds(lo,lo,cl,ch)[0]>F(1,4)>splitter_bounds(hi,hi,cl,ch)[1],
            "splitter bracket")
    print("ideal corrected splitter: F=1/2 at 0.22808259 < rate*time < 0.22808260")
    for rate in (1,30,31,2100,31000):
        a,b = splitter_bounds(3*rate*pl/1256,3*rate*ph/1256,cl,ch)
        l = F(upper_sqrt(a.numerator,a.denominator)-1,PREC)
        h = F(upper_sqrt(b.numerator,b.denominator),PREC)
        print("splitter rate",rate,"s^-1: F in",decimal_bound(l,False,9),
              "to",decimal_bound(h,True,9))


def certify(score):
    require(score-F(7,100)-F(5,1000)-F(16,1000)>F(1,2), "readout below threshold")


def check_readout():
    g = F(1,628)
    transfer = F(56,1000)*(F(3,10)*F(867,1000)+2*g*(2+F(5,2)))
    require(transfer<F(16,1000), "compression")
    eta = F(4,5)
    q = 1-eta
    for n in range(20):
        p0 = q**n
        p1 = n*eta*q**(n-1)
        p2 = F(n*(n-1),2)*eta**2*q**(n-2)
        hp = p1/eta-2*q*p2/eta**2
        hm = p0-q*p1/eta
        require(hp==n*(2-n)*q**(n-1) and hm==(1-n)*q**n, "thinning")
        require(-F(3,25)<=hp<=int(n==1) and -F(1,25)<=hm<=int(n==0), "witness")
    # Integral of t^n exp(-t/2) is n! * 2^(n+1).
    bound = F(5,8)*2+F(5,16)*16+F(3,4)*2+F(1,4)*4
    exponent = 2*150000*F(7,100)**2/(2*bound)**2
    require(sum(exponent**i/factorial(i) for i in range(21))>100, "Hoeffding")
    post = lower(F(3,20),F(1,50))-F(16,1000)
    mu = 1-F(54,25)*(1-post)
    certify(mu-F(5,1000)-F(7,100))
    print("post-compression ideal mean >=",decimal_bound(mu),", pass if sample mean > 0.591")
    # The exact population-only mixture gives score zero. Also test the
    # strict boundary itself. These are deliberate failed certification calls.
    for score in (F(0),F(591,1000)):
        try:
            certify(score)
        except ArithmeticError:
            print("negative control rejected: score",str(score))
        else:
            raise ArithmeticError("false acceptance")


def main():
    independent_ladder_test()
    check_pulse()
    check_rates()
    check_splitter()
    check_readout()
    check_thresholds(*propagate())
    print("PASS. Conditional mathematical bounds only. No experimental data.")


if __name__ == "__main__":
    main()

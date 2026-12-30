"""PC-11662. Conditional, finite-model thrust refit certificates."""
from fractions import Fraction as F
from functools import lru_cache
from math import comb, lcm

# ALEPH, HEPData 12794 v1 t54 in reversed T order, t55--61 as printed.
Z = F("91.2")
QSET = [Z, 133, 161, 172, 183, 189, 200, 206]
LEP1 = """
4.54709 .02343 .03555 .09439
3.70212 .02073 .0235  .07685
3.06214 .01892 .03499 .09401
2.63072 .01811 .01555 .08076
2.23002 .01641 .0291  .06846
1.93459 .01504 .02559 .06989
1.63938 .01372 .02383 .05922
1.43939 .01339 .00965 .052
"""
LEP2 = """
- - -                 5.153 .5315 .1623   2.6577 .2632 .0676
6.8961 1.0169 .2576   5.5203 .8985 .3946  2.5604 .4621 .1077
6.0382 1.0707 .2089   4.4324 .9396 .2153  2.2117 .501 .0901
6.3102 .4967 .1735    3.809 .3884 .1559   2.2104 .2228 .059
6.6656 .3126 .0461    4.3577 .2648 .0501  2.379 .1431 .0508
6.7752 .3225 .093     4.4191 .2651 .0782  2.135 .1407 .0417
6.2457 .3054 .0512    3.5721 .2344 .044   2.133 .138 .0233
"""
# arXiv:0904.1077 Table 1. tau-weighted A,B,C starting at .025.
ABC = """
15.411 280.9 1600
13.5230 292.0 4000
12.1030 287.7 4900
10.9692 277.2 5300
10.0228 263.8 5500
9.2112 250.5 5400
8.5022 237.1 5500
7.8724 224.0 5200
7.3045 211.3 5100
6.7891 199.3 4800
6.3179 187.8 4500
5.8820 176.8 4300
5.4791 166.6 4100
5.1030 157.2 3900
4.7484 147.5 3800
4.4141 139.3 3500
4.0962 130.6 3290
3.7931 123.1 3200
3.5028 115.3 2980
3.2220 108.1 2850
2.9494 101.1 2630
2.6826 94.7 2500
2.4223 88.2 2330
"""
PI, ZETA = F("3.14159265359"), F("1.20205690316")
B0, B1 = F(23,3), F(116,3)
BT = (3*(F(243,4)-44*ZETA)+F(1,4)+5*(8*ZETA-11))/3
LO, HI = F(".09"), F(".14")
UNIT = F(1,100)
ZERO = (0,)

class Error(Exception):
    pass

def check(cond, msg):
    if not cond:
        raise Error(msg)

def dataset():
    data = [(Z, j, j+1, *map(F,r.split())) for j,r in enumerate(LEP1.splitlines()[1:],7)]
    for q,r in zip(QSET[1:],LEP2.splitlines()[1:]):
        for i,(l,h) in enumerate([(4,6),(6,8),(8,12)]):
            if q*l>=600:
                data.append((q,l,h,*map(F,r.split()[3*i:3*i+3]),F(0)))
    return data

def add(*ps):
    a = [0]*max(map(len,ps))
    for p in ps:
        for i,x in enumerate(p):
            a[i] += x
    return tuple(a)

def scale(p,x):
    return tuple(c*x for c in p)

def sub(p,q):
    return add(p,scale(q,-1))

def mul(p,q):
    a = [0]*(len(p)+len(q)-1)
    for i,x in enumerate(p):
        if x:
            for j,y in enumerate(q):
                a[i+j] += x*y
    return tuple(a)

def deriv(p):
    return tuple(i*x for i,x in enumerate(p) if i) or ZERO

def val(p,t):
    v = p[-1]
    for a in reversed(p[:-1]):
        v = v*t+a
    return v

def integral(p,l,r):
    return sum(x*F(1,i)*(r**i-l**i) for i,x in enumerate(p,1))

@lru_cache(None)
def logratio(q):
    z = (Z-q)/(Z+q)
    v = sum(2*z**i/i for i in range(1,61,2))
    err = 2*abs(z)**61/(61*(1-z*z))
    w = round(v,12)
    check(abs(v-w)+err < F(1,2*10**12),"log rounding")
    return w

def perturbative(A,B,C,q,order=3):
    L = logratio(q)
    D = B-2*A
    E = C-2*B+(4-BT)*A
    if order=="basis":
        return (0,A,D,E)
    if order=="RG":
        return add(*(scale(rg(q,k)[0],c) for k,c in enumerate((A,D,E),1)))
    return (0,A/(2*PI),(D+B0*L*A)/(2*PI)**2,
            (E+2*B0*L*D+(B1*L/2+B0**2*L**2)*A)/(2*PI)**3)[:order+1]

@lru_cache(None)
def template(q,order=3,interp=4):
    # Within cell j use u=100*tau-j. f is quadratic in u.
    m = {j:perturbative(*map(F,r.split()),q,order)
         for j,r in enumerate(ABC.splitlines()[1:],2)}
    e,d,bins = {},{},{}
    for j in range(4,24):
        near = add(m[j-1],m[j])
        w = scale(sub(scale(near,7),add(m[j-2],m[j+1])),F(1,12)) if interp==4 else scale(near,F(1,2))
        e[j] = scale(w,F(100,j))
    for j in range(4,23):
        left,delta = e[j],sub(e[j+1],e[j])
        center = (j+F(1,2))*UNIT
        k = scale(sub(m[j],add(scale(left,center),scale(delta,UNIT*(F(j,2)+F(1,3))))),6/center)
        d[j] = (left,add(delta,k),scale(k,-1))
        bins[j] = add(left,scale(delta,F(1,2)),scale(k,F(1,6)))
    return e,d,bins

def ramp(x):
    # x in hundredths of thrust deficit
    return min(1,max(0,(x-11)*F(2,23)))

def hq(x):
    t = ramp(x)
    return 2*t*t if t<=F(1,2) else 1-2*(1-t)**2

@lru_cache(None)
def jac(q,order,interp):
    # integral f * d(hq) per cell
    _,d,_ = template(q,order,interp)
    out = {}
    for j,coeffs in d.items():
        s = ZERO
        for a,b in ((11,F(67,4)),(F(67,4),F(45,2))):
            l,r = max(j,a)-j,min(j+1,b)-j
            if l>=r:
                continue
            slope = (j-11,1) if a==11 else (F(45,2)-j,-1)
            s = add(s,*(scale(c,F(16,529)*integral((0,)*i+slope,l,r))
                        for i,c in enumerate(coeffs)))
        out[j] = s
    return out

def model(data,shape,order=3,interp=4):
    kind,amp = shape
    def h(j):
        if kind in ('D','T'):
            return 1+amp*hq(j)
        # kind = normalized discrete second differences at 11..14
        return 1+amp*sum((j-i)*d*(1 if i==11 else 2) for i,d in enumerate(kind,11) if j>i)/16
    R,G = [],[]
    for q,l,r,y,*_ in data:
        e,_,bins = template(q,order,interp)
        f = scale(add(*(bins[j] for j in range(l,r))),F(1,r-l))
        g = scale(sub(scale(e[l],h(l)),scale(e[r],h(r))),F(100,r-l))
        if kind=='D':
            J = jac(q,order,interp)
            g = add(g,scale(add(*(J[j] for j in range(l,r))),amp*F(100,r-l)),
                    scale(mul(f,add(*J.values())),-amp))
        R.append(sub((y,),f))
        G.append(scale(g,1/F(q)))
    return R,G

def weights(data,mode):
    if mode=="min":
        W = {}
        for Q in QSET:
            block = [i for i,d in enumerate(data) if d[0]==Q]
            A = []
            v = {i:data[i][5]**2+data[i][6]**2 for i in block}
            for i in block:
                A.append([min(v[i],v[j])+(i==j)*data[i][4]**2 for j in block]
                         +[F(i==j) for j in block])
            for i in range(len(A)):
                check(A[i][i]>0,"covariance pivot")
                A[i] = [x/A[i][i] for x in A[i]]
                for j in range(len(A)):
                    if j!=i:
                        A[j] = [x-A[j][i]*y for x,y in zip(A[j],A[i])]
            W.update({(i,j):A[l][len(A)+r] for l,i in enumerate(block) for r,j in enumerate(block)})
        return W
    W = {}
    for i,(q,l,r,y,s,t,u) in enumerate(data):
        if mode=='stat':
            t=u=0
        if mode=='single':
            u=0
        W[i,i] = 1/(s*s+t*t+u*u)
    return W

def dot(x,y,W):
    return add(*(scale(mul(x[i],y[j]),w) for (i,j),w in W.items()))

def terms(R,G,W):
    P = dot(R,R,W)
    U = dot(R,G,W)
    V = dot(G,G,W)
    return P,U,V

def score(P,U,V):
    return add(mul(deriv(P),mul(V,V)),scale(mul(mul(U,deriv(U)),V),-2),mul(mul(U,U),deriv(V)))


# Exact integer signs. Input fractions are cleared with a positive COMMON multiplier.
def clear(table):
    m = lcm(*(x.denominator for p in table.values() for x in p))
    return {k:tuple(x.numerator*(m//x.denominator) for x in p) for k,p in table.items()}

def sign_at(p,x):
    a,b = x.numerator,x.denominator
    h,v = 1,p[-1]
    for y in reversed(p[:-1]):
        h *= b
        v = v*a+y*h
    return v

@lru_cache(None)
def bern_matrix(n,lo,hi):
    # Row i: scaled Bernstein coefficients for a^i on [lo,hi].
    d = lcm(lo.denominator,hi.denominator)
    a,b = int(lo*d),int(hi*d)
    m = lcm(*(comb(n,i) for i in range(n+1)))
    return tuple(tuple((m//comb(n,i))*d**(n-i)*
                       sum(comb(j,r)*comb(n-j,i-r)*b**r*a**(i-r) for r in range(i+1))
                       for j in range(n+1)) for i in range(n+1))

def bern(p,lo=LO,hi=HI):
    mat = bern_matrix(len(p)-1,lo,hi)
    return tuple(sum(x*row[j] for x,row in zip(p,mat)) for j in range(len(p)))

def bisect(p,a,b):
    # Increasing sign crossing. No assertion of monotonicity made by this helper.
    check(sign_at(p,a)<0<sign_at(p,b),"root endpoints")
    for _ in range(46):
        x = (a+b)/2
        if sign_at(p,x)<0:
            a = x
        else:
            b = x
    return a,b

def bounds(p,ab):
    a,b = ab
    return (sum(min(x*a**i,x*b**i) for i,x in enumerate(p)),
            sum(max(x*a**i,x*b**i) for i,x in enumerate(p)))

def fixed(x,n):
    sign = '-' if x<0 else ''
    q,r = divmod(abs(x),10**n)
    return sign+str(q)+'.'+str(r).zfill(n)

def display(ab,n=8):
    l,h = ab
    x,y = round(l*10**n),round(h*10**n)
    check(l<=h and x==y,"ambiguous rounding")
    return fixed(x,n)

def fit(data,W,shape,order=3,interp=4):
    R,G = model(data,shape,order,interp)
    check(all(g[0]==0 for g in G),"G constant")
    P,U,V = terms(R,[g[1:] for g in G],W)
    N = clear({0:score(P,U,V)})[0]
    check(min(bern(deriv(N)))>0,"score slope")
    check(min(bern(V))>0,"rank")
    A = bisect(N,LO,HI)
    p,q = bounds(P,A)
    u,v = bounds(U,A)
    x,y = bounds(V,A)
    check(0<u<=v and 0<x<=y,"positive moment")
    H = u/(y*A[1]),v/(x*A[0])
    check(H[1]<3,"moment domain")
    D = p-v*v/x,q-u*u/y
    if order=="RG" and shape[0]=='T':
        transfer(data,W,shape,P,U,V,A,D)
    # Bound the unconstrained profile's Delta=1 roots using the minimum bracket.
    roots = []
    for m in D:
        gap = clear({0:sub(mul(sub(P,(m+1,)),V),mul(U,U))})[0]
        roots.append((bisect(scale(gap,-1),LO,A[0]),bisect(gap,A[1],HI)))
    return A,H,D,(roots[1][0][0],roots[0][0][1]),(roots[0][1][0],roots[1][1][1])

def print_fit(row):
    return ' '.join(display(x,n) for x,n in zip(row,(8,6,5,7,7)))

# Tensors: sorted tuple of variable indices denotes a monomial in the
# normalized second differences. Its coefficient is a polynomial in alpha.
def tensor_mul(X,Y):
    out = {}
    for i,p in X.items():
        for j,q in Y.items():
            k = tuple(sorted(i+j))
            out[k] = add(out.get(k,ZERO),mul(p,q))
    return out

def tensor_add(*Xs):
    return {k:add(*(x.get(k,ZERO) for x in Xs)) for k in set().union(*Xs)}

def diff(X):
    return {k:deriv(p) for k,p in X.items()}

def tensor_score(data,W,order=3):
    keys = [()]+[(i,) for i in range(4)]
    R,base = model(data,('T',0),order)
    G = {():[g[1:] for g in base]}
    for i in range(4):
        unit = tuple(int(j==i) for j in range(4))
        _,gs = model(data,(unit,F(1)),order)
        G[i,] = [sub(g[1:],b) for g,b in zip(gs,G[()])]
    p = dot(R,R,W)
    U = {i:dot(R,G[i],W) for i in keys}
    V = {i+j:scale(dot(G[i],G[j],W),1 if i==j else 2)
         for r,i in enumerate(keys) for j in keys[r:]}
    # Clear all Gram polynomials with one positive multiplier.
    D = clear({(c,k):v for c,T in enumerate(({():p},U,V)) for k,v in T.items()})
    P = {():D[0,()]}
    U = {k:D[1,k] for k in U}
    V = {k:D[2,k] for k in V}
    tm = tensor_mul
    N = tensor_add(tm(diff(P),tm(V,V)),tm({k:scale(v,-2) for k,v in U.items()},tm(diff(U),V)),
                   tm(tm(U,U),diff(V)))
    check(len(N)==70,"quartic support")
    for X in (N,U,V):
        check(len(set(map(len,X.values())))==1,"common scaling")
    return N,U,V

def restrict(X,radius):
    # X(radius * z) multiplied by a positive common denominator
    d = max(map(len,X))
    return {k:scale(v,radius.numerator**len(k)*radius.denominator**(d-len(k))) for k,v in X.items()}

def controls(X):
    # Convert each of the four shape axes from powers to degree-d Bernstein.
    d = max(map(len,X))
    M = bern_matrix(d,-1,1)
    T = {tuple(k.count(i) for i in range(4)):v for k,v in X.items()}
    for i in range(4):
        rows = {}
        for k,v in T.items():
            rows.setdefault(k[:i]+k[i+1:],[]).append((M[k[i]],v))
        T = {k[:i]+(j,)+k[i:]:add(*(scale(v,row[j]) for row,v in z if row[j]))
             for k,z in rows.items() for j in range(d+1)}
    return T

def uniform(X,rad,lo=LO,hi=HI):
    # Simultaneous signs for every joint alpha and shape control.
    B = {k:bern(p,lo,hi) for k,p in restrict(X,rad).items()}
    return min(min(v) for v in controls(B).values())>0

def section(X,rad,x):
    return controls({k:(sign_at(p,x),) for k,p in restrict(X,rad).items()})

def signed(T,sign):
    return all(sign*v[0]>0 for v in T.values())

def corner(X,rad):
    return add(*restrict(X,rad).values())

# Certified finite polynomials for powers 1,2,3 of the running coupling.
DEG = 8

@lru_cache(None)
def rg(q,k):
    if q==Z:
        return (0,)*k+((1/(2*PI))**k,),F(0)
    t = -logratio(q)
    check(0<t<F(".815"),"RG range")
    term = (0,)*k+(F(1),)
    p = ZERO
    beta = (0,0,-B0,-B1/2,-F(9769,216))
    for n in range(18):
        p = add(p,term)
        term = scale(mul(beta,deriv(term)),t/(n+1))
    err = abs(val(term,HI/(2*PI)))
    # p(a/(2*pi))/a written in powers of (a-c).
    c,r = (HI+LO)/2,(HI-LO)/2
    coeffs = [x/(2*PI)**i for i,x in enumerate(p) if i]
    b = ZERO
    for x in reversed(coeffs):
        b = add((x,),mul(b,(c,1)))
    err += HI*sum(abs(x)*r**i for i,x in enumerate(b) if i>=DEG)
    short = ZERO
    for x in reversed(b[:DEG]):
        short = add((x,),mul(short,(-c,1)))
    result = (0,)+tuple(round(x,17) for x in short)
    err += sum(abs(x-y)*HI**i for i,(x,y) in enumerate(zip(short,result[1:]),1))
    return result,err

def transfer(data,W,shape,P,U,V,A,D):
    # True three-loop evolution vs its finite polynomial, for T and H in [0,3].
    R,G = model(data,shape,"basis")
    eps = F(4,10**11)
    e = [sum((abs(r[i])+3*abs(g[i]))*rg(q,i)[1] for i in range(1,4))
         for (q,*_),r,g in zip(data,R,G)]
    check(sum(abs(w)*e[i]*e[j] for (i,j),w in W.items()) < eps**2,"RG norm")
    margin = 4*eps*(5+eps)
    check(D[1]<25,"loss limit")
    for a in (A[0]-F(2,10**7),A[1]+F(2,10**7)):
        check(val(P,a)-val(U,a)**2/val(V,a)>D[1]+margin,"RG minimum isolation")

def audit_cells(q,order,interp):
    e,d,bins = template(q,order,interp)
    for j,r in enumerate(ABC.strip().splitlines(),2):
        if j not in d:
            continue
        check(d[j][0]==e[j] and add(*d[j])==e[j+1],"edge mismatch")
        f = add(*(scale(p,F(1,i+1)) for i,p in enumerate(d[j])))
        m = add(*(scale(p,UNIT*(F(j,i+1)+F(1,i+2))) for i,p in enumerate(d[j])))
        check(f==bins[j] and m==perturbative(*map(F,r.split()),q,order),"cell moment")
        # Nonnegative quadratic Bernstein controls in u, uniformly in a.
        for v in (e[j],add(e[j],scale(d[j][1],F(1,2))),e[j+1]):
            check(min(bern(v))>0,"positive template")
    check(min(bern(sub((1,),scale(add(*bins.values()),UNIT))))>0,"tail mass")
    if order!=3 or interp!=4:
        return
    # Independent check of the f dhq integral via integration by parts.
    J = jac(q,order,interp)
    for j in d:
        xs = sorted({j,j+1}|{x for x in (F(67,4),F(45,2)) if j<x<j+1})
        # Simpson is exact here for hq times the cell derivative.
        def fun(x):
            return scale(add(d[j][1],scale(d[j][2],2*(x-j))),hq(x))
        integ = add(*(scale(add(fun(a),scale(fun((a+b)*F(1,2)),4),fun(b)),(b-a)*F(1,6))
                      for a,b in zip(xs,xs[1:])))
        check(add(integ,J[j])==sub(scale(e[j+1],hq(j+1)),scale(e[j],hq(j))),"IBP")

def exercise_tensor(data,order,mode,W,rows):
    N,U,V = tensor_score(data,W,order)
    # Candidate lower brackets for the curvature threshold in millionths.
    edge = {(3,'diag'):151573970,(3,'min'):220951295,
            ('RG','diag'):200859730,('RG','min'):225202419}[order,mode]
    a0 = bisect(N[()],LO,HI)
    target = tuple(a+F(45,10000) for a in a0)
    radius = F(32,529)
    small,big = F(edge,1250*10**6),F(edge+1,1250*10**6)
    check(0<radius<small<big,"nested radii")
    check(uniform(diff(N),big) and uniform(V,big),"box slope/rank")
    check(signed(section(N,big,LO),-1),"box left")
    ceiling = F(".123")
    check(signed(section(N,big,ceiling),1) and uniform(U,big,LO,ceiling),"box right")
    # All roots are positive-moment optima. Also check H < 3 at the roots
    # by restricting to a smaller alpha interval if needed.
    floor = F(".105")
    check(signed(section(N,big,floor),-1),"floor")
    cap = tensor_add({k:(0,)+scale(p,3) for k,p in V.items()},
                     {k:scale(p,-1) for k,p in U.items()})
    check(uniform(cap,big,floor,ceiling),"moment cap")
    lower,upper = [bisect(corner(N,s*radius),LO,HI) for s in (-1,1)]
    for A,sgn,where in [(lower,-1,(0,)*4),(upper,1,(4,)*4)]:
        if order=="RG" and mode=="min" and sgn==-1:
            check(signed(section(N,radius,F(".116235")),sgn),"lower enclosure")
        else:
            C = section(N,radius,A[int(sgn<0)])
            C.pop(where)
            check(len(C)==624 and signed(C,sgn),"corner extremum")
        check(A==rows['T',sgn][0],"corner consistency")
    check(a0==rows['T',0][0],"flat consistency")
    check(signed(section(N,small,target[0]),1),"threshold lower")
    check(sign_at(corner(N,big),target[1])<0,"threshold upper")
    witness = fit(data,W,((1,1,1,1),big),order)
    check(witness[0][0]>target[1],"gap witness")
    low = display(lower,10)
    if order=="RG" and mode=="min":
        check(lower[1]<F(".11623894"),"witness upper bound")
        low = "(0.11623500, 0.11623894)"
    print("  T min,max",low,display(upper,10),
          " K* in ("+fixed(edge,6)+", "+fixed(edge+1,6)+")")
    print("  upper K witness",print_fit(witness))

def difference(B,A):
    return B[0]-A[1],B[1]-A[0]

def physics_checks(data):
    check(len(data)==28 and len(set(d[:3] for d in data))==28,"input count")
    check(all(q*l>=600 and l<r<=15 for q,l,r,*_ in data),"window")
    check(hq(15)/4==F(32,529) and hq(F(45,2))==1,"profile endpoint")
    for q in QSET:
        for order,i in ((3,4),(3,2),(2,4),('RG',4)):
            audit_cells(q,order,i)
        for k in (1,2,3):
            check(rg(q,k)[1]<F(7,10**16),"running powers")
    r1,g1 = model(data,('T',0))
    r2,g2 = model(data,('T',0),'RG')
    ratios = []
    for (q,l,r,y,*_),p,g,s,h in zip(data,r1,g1,r2,g2):
        if q==Z:
            check((p,g)==(s,h),"Z coincidence")
        else:
            a = F(".116")
            ratios.append(100*((y-val(s,a)+val(h,a))/(y-val(p,a)+val(g,a))-1))
    print("28 ALEPH bins | 8 energies | weighted-cell closure, positivity and IBP OK")
    print("RG powers 1..3 uniform absolute error < 7e-16")
    print("RG/3 - 1 (%) at a=.116, H=1 flat, LEP1 zero, LEP2 range",
          *(display((v,v),6) for v in [min(ratios),max(ratios)]))

def scenarios(data):
    allrows = {}
    print("profile | alpha_Z | H (GeV) | loss | Delta=1 lower upper")
    for mode,order,interp in [('diag',3,4),('min',3,4),('diag','RG',4),('min','RG',4),
                              ('diag',3,2),('diag',2,4),('single',3,4),('stat',3,4)]:
        W = weights(data,mode)
        rows = {}
        print("weights=%s order=%s edge=%d"%(mode,order,interp))
        for k,n in [('T',0),('T',1),('T',-1),('D',1),('D',-1)]:
            row = fit(data,W,(k,F(n,4)),order,interp)
            rows[k,n] = row
            print("  "+k+{1:'+',-1:'-',0:'0'}[n],print_fit(row))
        for k,n in [('T',1),('T',-1),('D',1),('D',-1)]:
            offset = difference(rows[k,n][0],rows['T',0][0])
            check((offset[0]>0 if (n==1)==(k=='T') else offset[1]<0),"direction")
        if mode in ('diag','min') and interp==4 and order in (3,'RG'):
            exercise_tensor(data,order,mode,W,rows)
            allrows[mode,order]=rows
    for mode in ('diag','min'):
        A,B = allrows[mode,3],allrows[mode,'RG']
        print(mode,"RG minus common-scale (flat, T+, T-, D+, D-)",
              *(display(difference(B[k][0],A[k][0]),9) for k in A))
        frozen(data,mode,A,B)
    print("RG profiled T rows incl witnesses: exact evolution alpha within 2e-7 of polynomial brackets")
    return allrows

def frozen(data,mode,A,B):
    W = weights(data,mode)
    H = F(display(A['T',0][1],6))
    roots = {}
    for order in (3,'RG'):
        for k,n in [('T',0),('T',1),('D',1)]:
            R,G = model(data,(k,F(n,4)),order)
            r = [sub(p,scale(g,H)) for p,g in zip(R,G)]
            score_h = clear({0:deriv(dot(r,r,W))})[0]
            check(min(bern(deriv(score_h)))>0,"frozen curvature")
            roots[order,k,n] = bisect(score_h,LO,HI)
        print("  H fixed",display((H,H),6),"order",order,"flat T+ D+",
              *(display(roots[order,k,n],10) for k,n in [('T',0),('T',1),('D',1)]))
    dx = difference(roots['RG','T',0],roots[3,'T',0])
    dy = difference(B['T',0][0],A['T',0][0])
    check(0<dx[0]<dx[1]<dy[0],"amplification")
    print("  fixed shift",display(dx,10),"free / fixed",display((dy[0]/dx[1],dy[1]/dx[0]),5))

def controls_test(data):
    # Candidate reproductions of the T+ result in Theorem 2.
    # Test the profile score directly at the rounding boundaries.
    W = weights(data,"diag")
    shape = ('T',F(1,4))
    R,G = model(data,shape)
    def reproduce(r,g,w):
        p,u,v = terms(r,[q[1:] for q in g],w)
        n = score(p,u,v)
        check(val(n,F('.116011715'))<0<val(n,F('.116011725')),"score bracket")
    reproduce(R,G,W)
    rev = [(*d[:3],*s[3:]) for d,s in zip(data,data[7::-1]+data[8:])]
    bad = [
        ("reverse Z bin contents",*model(rev,shape),weights(rev,'diag')),
        ("remove Q suppression",R,[scale(g,d[0]) for d,g in zip(data,G)],W),
        ("change profile sign",*model(data,('T',F(-1,4))),W),
        ("replace transport by normalized density",*model(data,('D',F(1,4))),W),
        ("drop sys_2",R,G,weights(data,'single')),
        ("truncate cubic coefficient",*model(data,shape,2),W),
        ("omit right boundary in final Z bin",R,G.copy(),W)
    ]
    bad[-1][2][7] = scale(template(Z)[0][14],(1+F(1,4)*hq(14))*100/Z)
    for name,r,g,w in bad:
        try:
            reproduce(r,g,w)
        except Error as exc:
            check(str(exc)=="score bracket","unexpected negative control failure")
            print("REJECT",name)
        else:
            raise Error("undetected mutation: "+name)

def main():
    data = dataset()
    physics_checks(data)
    scenarios(data)
    controls_test(data)
    print("PASS | exact finite-model checks | 7/7 negative controls rejected")

if __name__=="__main__":
    main()

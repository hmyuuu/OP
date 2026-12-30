#!/usr/bin/env python3
"""PC-008394. Integer residual certificate for a decaying, periodically driven n=2 block."""
from fractions import Fraction as Q
from math import comb

U = 1_000_000  # matrix units per MHz
P = 1 << 144    # fixed-point scale for trial solution
# Bright block: t, s, (x,y), (y,x), p_x
G = (1740000, 161600000, 51600000, 51600000, 51600000)
PAR = (0, 1, 1, 1, 0)
REF = 25424670000
L, H = 49002000, 153131250
# X, R, B, E are the half ranges in the four independent variables.
X, R = 2000000, 2000000
B0, B, E = 5, 1, Q(1,5)
K, N = 6, 17
DEG = (1,1,2,4)   # b,e,x,r

def check(ok, why):
    if not ok:
        raise ArithmeticError(why)

def exact(a):
    check(a == int(a), 'inexact unit')
    return int(a)

def ops(low, side, trial=0, dark=False):
    """Build real columns of A0, Ab, Ae, Ax, Ar, keeping two overflow harmonics."""
    numer = 128 if low else 425
    rates = (G[0],G[2],G[2],G[2],G[2]) if dark else G
    nu = REF + trial + side * (L if low else H)
    keys = [(n,i,j,t) for n in (*range(-K,K+1),-K-1,K+1)
            for i in range(5) for j in range(5)
            if (PAR[i]^PAR[j]^n)&1 == 0 for t in range(2)]
    index = {v:k for k,v in enumerate(keys)}
    size = next(i for i,k in enumerate(keys) if abs(k[0])>K)
    stat = (0, -REF, -10819560000, -10819560000, -11185370000)
    def links(pairs):
        d = [[] for _ in G]
        for a,b in pairs:
            d[a].append(b)
            d[b].append(a)
        return d
    so, mag, el = map(links, ([(2,3)], [(0,1),(2,4)], [(0,2),(1,4)]))
    mix = 2192850000
    if dark:
        # Triplet along x. Other states are P_xx,P_yy,P_zz and singlet P_y.
        # Reference q=1, with both coupling ranges extended down to zero.
        check(not low and side==0,'dark box')
        mix = -Q(18498250000-8626710000,3)
        diag = -8626710000+mix
        stat = (0,diag,diag,diag,-11185370000)
        so, mag, el = map(links, ([(1,2),(1,3),(2,3)], [(2,4)], [(0,1)]))
    matrices = [[] for _ in range(5)]
    for col,(n,i,j,t) in enumerate(keys[:size]):
        def add(which,k,a,b,imag,c):
            if c:
                row = index[k,a,b,t^imag]
                # Strip sqrt(q) from odd harmonics to keep integers.
                c = exact(3*c)*(numer if (n%2 and k != n) else 425)
                matrices[which].append((row,col,-c if (t and imag) else c))
        add(0,n,i,j,0,(rates[i]+rates[j])//2)
        add(0,n,i,j,1,stat[i]-stat[j]+n*nu)
        sdiff = 0 if dark else (i==1)-(j==1)
        add(3,n,i,j,1,sdiff*X)
        add(4,n,i,j,1,(n-sdiff)*(160*U if dark else R))
        for z,w in ((i,1),(j,-1)):
            def hop(m,k,a,imag,c):
                u,v = (a,j) if w==1 else (i,a)
                add(m,k,u,v,imag,c*w)
            for a in so[z]:
                hop(0,n,a,1,mix)
            for sign in (-1,1):
                for a in mag[z]:
                    hop(0,n+sign,a,1,exact(1400000*(0 if dark else B0)))
                    hop(1,n+sign,a,1,exact(1400000*(6 if dark else B)))
                for a in el[z]:
                    hop(2,n+sign,a,0,exact(sign*1151000000*E))
    return matrices,size,len(keys),[index[0,i,i,0] for i in range(5)]

def solver(A, size):
    """Sparse fixed-point elimination. Accuracy is verified separately."""
    rows = [{} for _ in range(size)]
    for i,j,c in A:
        if i < size:
            rows[i][j] = rows[i].get(j,0)+c*P
    lower,upper = [],[]
    for i,row in enumerate(rows):
        inv = P*P//row[i]
        co = [(j,c) for j,c in row.items() if j>i and c]
        upper.append((i,inv,co))
        lo = []
        for j in range(i+1,size):
            r = rows[j]
            if i in r:
                f = (r.pop(i)*inv)//P
                if f:
                    lo.append((j,f))
                    for k,c in co:
                        r[k] = r.get(k,0) - (f*c)//P
        lower.append((i,lo))
    upper.reverse()
    def solve(rhs):
        v = rhs[:size]
        for i,lo in lower:
            a = v[i]
            if a:
                for j,c in lo:
                    v[j] -= (c*a)//P
        for i,inv,co in upper:
            a = v[i]
            for j,c in co:
                a -= (c*v[j])//P
            v[i] = (a*inv)//P
        return v
    return solve

ZERO=(0,0,0,0)

def series(low, side, dark=False):
    # The second block has no x dependence and fits into one larger box.
    degree, weights = (23,(2,1,2,2)) if dark else (N,DEG)
    mats,size,total,idx = ops(low,side,dark=dark)
    # Each pending vector is source minus all previously generated terms.
    # Rows outside |n|<=K remain in the residual even at degree zero.
    solve = solver(mats[0],size)
    start = [0]*total
    start[idx[0]] = 1275*U*P
    pending = [{ZERO:start}] + [{} for _ in range(degree+max(weights))]
    out = {}
    err = [0]*len(pending)
    for d,level in enumerate(pending):
        while level:
            k,rhs = level.popitem()
            if d<=degree:
                v = solve(rhs)
                out[k] = tuple(v[a] for a in idx)
                for m,A in enumerate(mats):
                    if not A:
                        continue
                    if m:
                        kk = k[:m-1]+(k[m-1]+1,)+k[m:]
                        queue = pending[d+weights[m-1]]
                        dest = queue.get(kk)
                        if dest is None:
                            dest = queue[kk] = [0]*total
                    else:
                        dest = rhs
                    for i,j,c in A:
                        if v[j]:
                            dest[i] -= c*v[j]
            err[d] += sum(map(abs,rhs))
    # The largest power of the electric coordinate in A times v is degree+1.
    return out, Q(12*sum(err),1275*P*U)*Q(101,100)**(degree+1),err

TONES = (-L,L,-H,H)
W = (Q(1),-Q(1),-Q(L,H),Q(L,H))
KAP = Q(13,1000)
def poly(out,det,alpha):
    # Substitute e <- e(1+u*det/REF).
    p = {}
    for (b,e,x,r),v in out.items():
        y = Q(160*v[1]+alpha*50*v[4],P)
        if y:
            for m in range(e+1):
                p[b,e,x,r,m] = y*comb(e,m)*Q(det,REF)**m
    return p

def combine(*terms):
    a = {}
    for w,p in terms:
        for k,v in p.items():
            a[k] = a.get(k,0) + w*v
    return a

def split(p):
    a,b = {},{}
    for (i,j,k,l,m),v in p.items():
        if k:
            b[i,j,k-1,l,m] = v/2
        else:
            a[i,j,k,l,m] = v
    return a,b

def lower(p,fixed_e=False):
    """Bernstein in b and e^2, endpoints in x, l1 for remaining terms."""
    kept = {}
    rem = 0
    for (i,j,k,l,m),v in p.items():
        if l or m or k>1 or j%2:
            rem += abs(v)
        else:
            key = (i,0 if fixed_e else j//2,k)
            kept[key] = kept.get(key,0)+v
    ni = max(a[0] for a in kept)
    nj = max(a[1] for a in kept)
    # Split b at zero, using b=+/-s with 0<=s<=1.
    tb = [[Q(comb(i,a),comb(ni,a)) for i in range(a,ni+1)] for a in range(ni+1)]
    te = [[Q(comb(j,c),comb(nj,c)) for j in range(c,nj+1)] for c in range(nj+1)]
    ans = []
    for sign in (-1,1):
        for side in (-1,1):
            tmp = [[0]*(nj+1) for _ in range(ni+1)]
            for (a,c,k),v in kept.items():
                z = v*sign**a*side**k
                for i in range(a,ni+1):
                    tmp[i][c] += z*tb[a][i-a]
            for row in tmp:
                for j in range(nj+1):
                    ans.append(sum(row[c]*te[c][j-c] for c in range(j+1)))
    return min(ans)-rem

def sums(ps,w=W):
    f = combine(*zip(w,ps))
    d = combine(*[(Q(1,4),v) for v in ps])
    return f,d

def decimal(q, places=9, up=False):
    scale = 10**places
    n = -(-q*scale//1) if up else q*scale//1
    return ('-' if n<0 else '') + str(abs(n)//scale)+'.'+str(abs(n)%scale).zfill(places)

def interval(a,b,places=9):
    return '['+decimal(a,places)+', '+decimal(b,places,True)+']'

# Saturated two-state response Y=Mz c^2/(1+D0 z c^2), z=B^2.
A = Q(G[0]+G[1],2*U)
M = Q(160000000,G[1])*2*Q(7,5)**2/A/Q(G[0],U)
D0 = M*Q(G[0]+G[1],160000000)
RATE = Q(55,3)*Q('0.0115')
BG = Q('0.014')/RATE
TIME = 12*7*86400

def info2(c,z):
    v = z*c*c
    return ((M*v)**2*(1-c)**2*(1-c*c) /
            (A*A*(1+D0*v)**3*(BG+(M+BG*D0)*v)))

def bisect(co):
    a,b = [co[0]],[co[-1]]
    while len(co)>1:
        co = [(s+t)*Q(1,2) for s,t in zip(co,co[1:])]
        a.append(co[0])
        b.append(co[-1])
    return a,b[::-1]

def positive(c,depth=0):
    if min(min(row) for row in c)>0:
        return 1
    check(depth<28 and c[0][0]>0,'information upper bound')
    # Alternately subdivide the two axes by transposing the result.
    halves = [bisect(row) for row in c]
    return sum(positive(list(zip(*(pair[k] for pair in halves))),depth+1) for k in (0,1))

def upper_info(cap,z0=16,z1=36):
    # Sign of cap^2 denominator - numerator on c in [0,1], z in [z0,z1].
    terms = {}
    for i in range(4):
        for j,f in enumerate((BG,M+BG*D0)):
            key = (2*(i+j),i+j)
            terms[key] = terms.get(key,0)+cap**2*A**2*comb(3,i)*D0**i*f
    for j,v in enumerate((1,-2,0,2,-1)):
        terms[4+j,2] = terms.get((4+j,2),0)-v*M**2
    t = [[0]*5 for _ in range(9)]
    for (i,j),v in terms.items():
        for l in range(j+1):
            t[i][l] += v*comb(j,l)*z0**(j-l)*(z1-z0)**l
    return positive([[sum(t[i][j]*Q(comb(s,i)*comb(r,j),comb(8,i)*comb(4,j))
                          for i in range(s+1) for j in range(r+1))
                      for r in range(5)] for s in range(9)])

def design():
    """The reduced model only. The periodic calculation never calls info2."""
    h,l,c = Q(H,U),Q(L,U),Q(8,17)
    check((A*A+l*l)/(A*A+h*h)==Q(128,425),'power match')
    check(c*c*(A*A+h*h)==A*A and l*(1+c)==c*h,'optimal inner tone')
    check(L*25==H*8 and sum(W)==0,'contrast')
    cap=Q('0.00175')
    leaves=upper_info(cap)
    check((Q('.4619')*cap)**2*RATE*TIME<1,'12-week lower bound')
    check((Q('.25')*cap)**2*RATE*TIME*Q('3.41')<1,'exposure lower bound')
    leaves5=upper_info(Q('.001479'),25,25)
    check(info2(c,25)>Q('.001460')**2,'nominal design efficiency')
    check(info2(c,25)*RATE*TIME*Q('.554')**2>1,'nominal 12-week scale')
    check(info2(c,25)*RATE*TIME*Q('.553')**2<1,'nominal 12-week scale')
    print('PASS  matched power 128/425, detunings 49.002 and 153.13125 MHz, weight 8/25')
    print('PASS  information polynomials, positive rectangles',leaves,leaves5)
    print('PASS  two-state local SD > 0.4619 MHz at 12 weeks, time factor > 3.41')
    check(Q('.001460')>Q('.987')*Q('.001479'),'5 G efficiency')
    print('PASS  5 G design noise scale in (0.553,0.554) MHz at 12 weeks')

def tail(n,extra,wide=False,stage=False):
    # The two linear inequalities for the ratio. One common off sample.
    min_d = Q('.087')
    b = Q('.07')
    width,goal = (Q(2),Q('.50')) if wide else (Q('.50'),Q('.25'))
    k = KAP*(width+goal)
    jump = Q('2.708') if wide else Q('2.661')
    check(sum(map(abs,W))+k/(4*Q(8,66))<jump and 20*k<jump,'jump limit')
    m = KAP*min_d*(goal-SHIFT-REL*width)-(sum(map(abs,W))+k)*extra
    v = jump**2*(Q('1.03')*min_d+b+extra)+20*k*k*b
    exponent = n*m*m/(2*(v+jump*m/3))
    threshold = Q('4.4') if stage else Q('3.7')
    check(m>0 and exponent>threshold,'count budget')
    # Taylor minorant for exp(threshold).
    term = total = Q(1)
    for i in range(1,18):
        term *= threshold/i
        total += term
    check(total>(80 if stage else 40),'two-sided probability')
    print('PASS  radius',str(goal),'on exposure',n,'per-tone allowance',str(extra),'exponent >',decimal(exponent,5))

def atomic():
    check(Q(3289841960,2)*(Q(1,4)-Q(1,9))-30000>220000000,
          "nonrelativistic remote-state gap")
    check(H*100<REF,'frequency range')
    check(BG<Q('.07'),'benchmark background ratio')
    check((Q(160**2,G[1])+Q(50**2,G[4]))*U**2 < 12**2*min(G),'dual norm')
    h0=Q(REF,U)
    def f(d):
        return 1151**2*(1/(d-h0)+1/(d+h0))
    coeff=(f(Q('13012.41'))+f(Q('8626.71')))/2+f(h0-Q('11185.37'))
    check(Q('-141.154')<coeff<Q('-141.153'),'electric coefficient')
    d=6*Q('1.602176634e-19')*Q('5.29177210544e-11')*299792458/Q('6.62607015e-34')/10**10
    check(Q('2301.58')<d<Q('2301.59'),'dipole conversion')
    check(4*Q(5,9)*(1151*E)**2/220000000<Q('.00054'),'remote second order')
    check(-Q('5.647')<coeff*E**2<-Q('5.646'),'shift scale')
    check((-coeff)*Q('.043')**2>Q('.25'),'node scale')
    print('PASS  isolated second-order n=2 coefficient',interval(coeff,coeff,6),'MHz/G^2')

def point(low,side,trial,alpha,electric=True):
    # B=5 G, E/c=0.2 G (or zero), fixed true interval REF.
    mats,size,total,idx = ops(low,side,trial)
    matrix = mats[0]+(mats[2] if electric else [])
    rhs=[0]*total
    rhs[idx[0]]=1275*P*U
    v=solver(matrix,size)(rhs)
    for i,j,c in matrix:
        rhs[i]-=c*v[j]
    err=Q(12*sum(map(abs,rhs)),1275*P*U)
    check(err<Q(1,10000000),'point residual')
    return Q(160*v[idx[1]]+50*alpha*v[idx[4]],P),err

def point_high(trial,alpha,electric=True):
    a,r=point(False,-1,trial,alpha,electric)
    b,s=point(False,1,trial,alpha,electric)
    return a-b,r+s

def raw_bracket(alpha,electric=True):
    for trial,sgn in ((-5650000,-1),(-5600000,1)):
        v,r=point_high(trial,alpha,electric)
        check(sgn*v>r+2*DARK,'raw crossing bracket')
        if electric:
            print('PASS  bright full-power contrast at',trial,'Hz for cascade',alpha,interval(v-r,v+r))

EPS=Q(41,1000000000)
DARK=Q(2,1000000000)
SHIFT=Q('.026')
REL=Q('.066')
def projection(ps,w=W):
    """Test the two polynomial inequalities in section 5.3."""
    f,d=sums(ps,w)
    z,j=split(f)
    for s in (-1,1):
        check(lower(combine((s,z),(SHIFT*KAP,d)))>3*EPS,'constant bias')
        check(lower(combine((s,j),((REL-s)*KAP,d)))>0,'slope calibration')
    return z,j,d

def reject(name,why,fn):
    try:
        fn()
    except ArithmeticError as exc:
        if str(exc)!=why:
            raise
        print('REJECT',name,'--',why)
        return
    raise ArithmeticError('mutation escaped: '+name)

def audit(blocks,alpha):
    """Check one endpoint of the bright singlet-P cascade acceptance."""
    ps=[poly(b[0],t,alpha) for b,t in zip(blocks,TONES)]
    _,_,d=projection(ps)
    minus=lambda p:combine((-1,p))
    raw=lower(combine((1,ps[2]),(-1,ps[3])),True)-2*EPS
    check(raw>Q('.0058'),'high pair sign')
    lo,hi=lower(d)-EPS,-lower(minus(d))+EPS
    check(lo>Q('.087') and hi<Q('.179'),'normalizer')
    check(min(lower(p) for p in ps)-EPS>Q('.081'),'positive responses')
    check(max(-lower(minus(p)) for p in ps)+EPS<Q('.189'),'response upper')
    weighted=combine(*[(abs(w)/sum(map(abs,W)),p) for w,p in zip(W,ps)])
    check(lower(combine((Q('1.03'),d),(-1,weighted)))>3*EPS,'variance envelope')
    # Terms with u exponent zero reconstruct the polynomial before substitution.
    for p in ps:
        for i,cap in enumerate((Q('.0541'),Q('.022'))):
            check(sum(abs(v)*k[i]*Q(101,100)**k[1] for k,v in p.items()
                      if k[4]==0)<cap,'field sensitivity')
    check(Q('.0541')*Q('.0001')+Q('.022')*Q('.0004')+2*EPS<Q('.000015'),
          'per-tone allowance')
    print('PASS  cascade',alpha,'mean Y',interval(lo,hi),'raw at |e|=1 >',decimal(raw))
    print('PASS  cascade',alpha,'normalized error <= 0.026 + 0.066 |offset| MHz')
    raw_bracket(alpha)
    if alpha==0:
        reject('drop outer pair','constant bias',lambda:projection(ps,(1,-1,0,0)))
        reject('wrong contrast sign','constant bias',lambda:projection(ps,(1,-1,-W[2],-W[3])))
        q2=Q(128,425)**2
        reject('weight by squared power ratio','constant bias',lambda:projection(ps,(1,-1,-q2,q2)))
        reject('reverse all side labels','slope calibration',lambda:projection(ps,tuple(-w for w in W)))
        reject('discard electric drive',
               'raw crossing bracket',lambda:raw_bracket(0,False))

def plane():
    """Mean-value bounds with a stationary node and varying microwave frequency."""
    theta = Q('.05')
    r = Q(H,REF-R)
    check(6*r*(1+r)*theta**2/(1-theta**2/2)<Q('.0001'),'plane magnetic')
    check(r<Q('.0061') and r*R/REF<Q('.0000005'),'frequency drift')
    derivative = theta**2*((1+r)**2/2+Q(1,6))/(1-theta**2/6)
    check(r*derivative+Q('.0000005')<Q('.0004'),'plane electric')
    t = Q('.000015')
    w = sum(map(abs,W))
    d = Q('.087')
    check(KAP*d*((1-REL)*Q('.066')-SHIFT)>w*t,'imperfect lock')
    check(Q('.05')*299792458/(2*Q('3.14159')*(REF-R))<Q('0.000094'),'axial scale')
    check((d*Q('.059')+(w/KAP+Q('.5'))*t)/(d-t)<Q('.095'),'imperfect contrast')
    print('PASS  fixed-node standing wave, |phase| <= 0.05, lock < 0.066 MHz')

def main():
    atomic()
    design()
    out,err,_=series(False,0,True)
    dark=err+sum(abs(v[4])*50*Q(101,100)**k[1]/P for k,v in out.items())
    check(dark<DARK,'other spin cascade')
    print('PASS  other spin cascade <=',decimal(dark,12,True))
    check(sum(map(abs,W))+KAP*(SHIFT+2*REL+2)<3,'error multiplier')
    check((H+5650000)<160*U and (H+R)<160*U,'other spin frequency')
    blocks=[]
    for low in (True,False):
        for s in (-1,1):
            b=series(low,s)
            check(b[1]+DARK<EPS,'series residual')
            print('PASS  tone',TONES[len(blocks)],'Hz,',len(b[0]),'coefficients, error <=',
                  decimal(b[1],12,True))
            blocks.append(b)
    for alpha in (0,1):
        audit(blocks,alpha)
    check(SHIFT+REL/2==Q('.059') and Q('.25')-Q('.059')==Q('.191'),'systematic budget')
    check(SHIFT<(1-REL)*Q('.028'),'lock radius')
    plane()
    tail(185000000,0)
    tail(300000000,Q('.000015'))
    for first,second,extra in ((75000000,220000000,0),(100000000,350000000,Q('.000015'))):
        tail(first,extra,wide=True,stage=True)
        tail(second,extra,stage=True)
    reject('underfunded exposure','count budget',lambda:tail(10000000,0))
    reject('overly small information cap','information upper bound',lambda:upper_info(Q('.0017')))
    print('PASS  all certificates and 7 negative controls. No experimental data.')

if __name__=='__main__':
    main()

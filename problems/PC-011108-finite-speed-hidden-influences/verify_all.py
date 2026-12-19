#!/usr/bin/env python3
"""PC-11108. Exact certificates for a theoretical design. No empirical data.
Run with Python 3.9+ and no third-party modules. All decisions are exact.
"""
from collections import Counter
from fractions import Fraction as F
from itertools import product, permutations
from math import comb, factorial

if not __debug__:
    raise SystemExit("Please run without -O or -OO.")


def require(condition, message):
    if not condition:
        raise ValueError(message)


def negative(test, message):
    try:
        test()
    except ValueError as exc:
        require(str(exc) == message, "unexpected control failure")
        print("Expected rejection:", exc)
    else:
        raise ValueError("negative control was accepted")


def trunc(x, n=18):
    m = x * (10**n)
    i = m.numerator // m.denominator
    return "%d.%0*d" % (i // 10**n, n, i % 10**n)


# ABCD are ordered from the most to the least significant bit.
def bits(i):
    return tuple(map(int, format(i, '04b')))


witness = {
    'A0': -3, 'B0': -1, 'B1': -1, 'C0': -1, 'D0': -3,
    'A1B0': -1, 'A1B1': -1, 'A0C0': 1, 'A1C0': 2, 'A0D0': 1,
    'B0D1': 1, 'B1D1': -1, 'C0D0': -1, 'C1D1': -2,
    'A0B0D0': 1, 'A0B0D1': 1, 'A0B1D0': 1, 'A0B1D1': -1,
    'A1B0D0': -1, 'A1B1D0': -1, 'A0C0D0': 1, 'A1C0D0': 2,
    'A0C1D1': -2
}


def score(m):
    return sum(m[k]*v for k, v in witness.items())


def word(i, mask):
    return ''.join(p+str(a) for p, a, keep in zip('ABCD', bits(i), bits(mask)) if keep)


def parity_sign(j, mask):
    return (-1)**sum(bits(j & mask))


def corrs(table):
    # Requiring the same Fourier coefficient at every completion is full NS.
    require(len(table) == 16, "settings count")
    out = {}
    for i, row in enumerate(table):
        require(len(row) == 16 and min(row) >= 0 and sum(row) == 1, "probabilities")
        for mask in range(16):
            key = word(i, mask)
            v = sum(x*parity_sign(j, mask) for j, x in enumerate(row))
            require(out.setdefault(key, v) == v, "signaling marginal")
    require(len(out) == 81, "incomplete moments")
    return out


def expansion(events):
    # (setting, outcome, multiplier, retained mask)
    result = Counter()
    for i, j, w, keep in events:
        for mask in range(16):
            if mask & keep == mask:
                result[word(i, mask)] += F(w*parity_sign(j, mask), 2**sum(bits(keep)))
    return {k:v for k, v in result.items() if v}


dual = """001 011 031 051 061 084 091 0b1 0c1 0d1 0f1
112 131 161 212 261 2a1 302 334 344 372
431 461 482 502 521 571 632 641 681 702 772
824 861 882 8c5 a01 ae1 c01 c23 cc2 e21 ec1"""
ns_rows = """0010100100000010
0010010100000010
0010110000001000
0010020000001000
0010100100000010
0001011000000010
1000011000001000
0100011000001000
0000100000100011
0000010000100011
0000100000101100
0000010000101100
0000100000100011
0000010000010020
0000100010000110
0000010001001010"""


def bell_certificates():
    # 8 I = 7 - S. Conditional CH event a=d=0 at x=w=0.
    pos = "80 12 33 43 84 36 07 77 28 c8 2c cc"
    # Each pair of hex digits means outcome, setting.
    events = [(int(t[1],16), int(t[0],16), 8, 15) for t in pos.split()]
    events += [(0,0,8,9), (0,0,-8,13), (0,0,-8,11)]
    events += [(i,0,w,15) for i,w in ((0,8),(2,8),(4,8),(6,-8))]
    target = {k:-v for k,v in witness.items()}
    require(expansion(events) == dict(target, **{'':7}), "conditional CH expansion")
    for b, u, c, v in product(range(2), repeat=4):
        require(1-b-c+b*c+b*v+u*c-u*v >= 0, "conditional CH deterministic")
    events = [(int(i,16),int(j,16),2*int(w),15) for i,j,w in dual.split()]
    require(expansion(events) == dict(target, **{'':9}), "NS dual")
    print("Identities 7-S = 8I and 9-S = 2 sum mP verified. All 16 CH vertices passed.")

    # An NS maximizer and all four combinations of late-party setting maps.
    q = [[F(int(v),4) for v in row] for row in ns_rows.split()]
    vals = []
    for f,g in product(range(2),repeat=2):
        rows = [q[(i if f else i | 4) & (15 if g else 13)] for i in range(16)]
        val = score(corrs(rows))
        require(val == 5+2*f+2*g, "timing extremizer")
        vals.append(int(val))
    print("NS extremizer after local setting maps (00,01,10,11):", vals)
    bad = [row[:] for row in q]
    bad[0] = [F(1)] + [F(0)]*15
    negative(lambda: corrs(bad), "signaling marginal")


BASE = 2087036774724140705495
DEN = 10**21
LIMIT = F(421, 60)


def axes(p, den=10**12):
    return (F(den**2-p**2, den**2+p**2), F(2*den*p, den**2+p**2))


def measurements(t, b, c, d):
    return (((1,0),t), (b,(b[0],-b[1])), ((1,0),c), ((1,0),d))


def entry(pair, i, j):
    return (-1)**i * pair[0] if i == j else pair[1]


def make_table():
    obs = measurements(axes(567392551222), axes(405687367707), (0,1), (0,1))
    for pair in obs:
        for z,x in pair:
            require(z*z+x*x == 1, 'bad axis')
    state = {1:-653086124160, 2:10**12, 4:-1193480946365,
             7:1380020142520, 10:-1596343530478, 12:-541276498526}
    norm = sum(x*x for x in state.values())
    result = []
    for j in range(16):
        row = []
        for k in range(16):
            mass = 0
            for v,mv in state.items():
                for w,mw in state.items():
                    term = mv*mw
                    for h,(i,o,r,u) in enumerate(zip(bits(j),bits(k),bits(v),bits(w))):
                        term *= (r == u) + (-1)**o * entry(obs[h][i],r,u)
                    mass += term
            row.append(F(mass,16*norm))
        result.append(row)
    return result


def lost(m, assignment):
    # Polynomial in efficiency. Each factor is eta*X + f - eta*f.
    out = [0,0,0,0]
    for k,w in witness.items():
        a = [k[j:j+2] for j in range(0,len(k),2)]
        for sel in product((0,1,-1), repeat=len(a)):
            key = ''.join(x for x,y in zip(a,sel) if y == 1)
            v = m[key]*w
            for x,y in zip(a,sel):
                if y != 1:
                    v *= assignment[x]*(-1 if y == -1 else 1)
            out[len(a)-sel.count(0)] += v
    return out


def evaluate(poly,x):
    return sum(v*x**i for i,v in enumerate(poly))


def getassign(j):
    return {x+s:(-1)**int(c) for (x,s),c in zip(product('ABCD','01'),format(j,'08b'))}


def quantum_example(table):
    m = corrs(table)
    s = score(m)
    require(4*F(BASE,DEN)-1 < s < 4*F(BASE+5,DEN)-1, "quantum bracket")
    print("256 Born probabilities and all NS completions passed.")
    print("Exact S =", s)
    print("Truncated S, Vcrit, Vgrid:", trunc(s,22), trunc(7/s), trunc(LIMIT/s))
    curves = []
    for target in ({k:int(k=='') for k in m}, m):
        best = lost(target,getassign(254))
        curves.append(best)
        for j in range(256):
            other = lost(target,getassign(j))
            for h in range(4):
                coef = sum((best[r]-other[r])*F(comb(h,r),comb(3,r)) for r in range(h+1))
                require(coef >= 0, "better output assignment")
    require(curves[0] == [7,0,-12,5], "white noise curve")
    require(best[:2] == [7,0] and best[2]<0<best[3], "loss curve")
    print("Every fixed loss assignment dominated at both visibility endpoints.")
    print("Pure quadratic and cubic coefficients:", best[2], best[3])
    eta0 = -best[2]/best[3]
    lo = F(9751629882,10**10)
    require(eta0 < lo and evaluate(best,lo) < LIMIT < evaluate(best,lo+F(1,10**10)),
            "grid efficiency threshold")
    print("Truncated pure efficiency threshold:", trunc(eta0))
    print("Pure grid efficiency threshold in (0.9751629882, 0.9751629883)")
    mixed = [F(a+99*b,100) for a,b in zip(*curves)]
    joint = evaluate(mixed,F(99,100))
    require(joint > F(71395,10000), "combined loss and noise")
    print("Truncated S at visibility = efficiency = 0.99:", trunc(joint))
    negative(lambda: require(evaluate(best,F(97,100))>7, "97% efficiency fails"),
             "97% efficiency fails")


# Sparse integer polynomials. The four variables in determinant() are b,t,c,d.
ONE = {(0,0,0,0):1}



def multiply(p,q):
    out={}
    for i,v in p.items():
        for j,w in q.items():
            k=tuple(a+b for a,b in zip(i,j))
            out[k]=out.get(k,0)+v*w
    return {i:v for i,v in out.items() if v}


def add(*args):
    out={}
    for p in args:
        for i,v in p.items():out[i]=out.get(i,0)+v
    return {i:v for i,v in out.items() if v}


def prod(*args):
    p=ONE
    for q in args:p=multiply(p,q)
    return p


def scale(a,p):
    return {i:v*a for i,v in p.items() if a*v}


def sub(p,q): return add(p,scale(-1,q))


def var(j):
    return {tuple(int(i==j) for i in range(4)):1}


def determinant(num,den):
    # Each E row stores its diagonal, C flip, B flip, and joint flip.
    # The square roots from flips are restored only in the permutation sum.
    # E, G, M, N are scaled respectively by den**4, den**2, den, den.
    b,t,c,d=map(var,range(4))
    L=num*(num*num-4*den**2)
    E=[]
    for i in range(4):
        B=scale((-1)**(i//2),b)
        C=scale((-1)**(i%2),ONE)
        W=prod(t,sub(C,B))
        M=add(scale(num,ONE),scale(den,add(B,C,W)))
        N=add(prod(add(scale(-1,ONE),B,W),M),scale(den,prod(sub(ONE,prod(t,t)),sub(C,B),sub(C,B))))
        Z=prod(C,c)
        U=add(scale(2*den**2,B),scale(-num*den,ONE))
        Gs=[add(scale(num*num-2*den**2,ONE),scale(-num*den,B),prod(d,U,Z)),
            prod(d,U),add(scale(den*num,d),scale(-2*den**2,Z)),scale(-2*den**2,ONE)]
        E.append([sub(scale(L if j==0 else 0,M),scale(den,prod(g,N))) for j,g in enumerate(Gs)])
    out={}
    for p in permutations(range(4)):
        sign=(-1)**sum(p[i]>p[j] for j in range(4) for i in range(j))
        h=[i^p[i] for i in range(4)]
        ex=sum(z>=2 for z in h)
        ey=sum(z%2 for z in h)
        require((ex|ey)&1 == 0, 'odd flip count')
        term=prod(*(E[i][h[i]] for i in range(4)), *([sub(ONE,prod(b,b))]*(ex//2)), *([sub(ONE,prod(c,c))]*(ey//2)))
        out=add(out,scale(sign,term))
    require(all(i%2 == 0 and k+l in (0,2,4) for i,j,k,l in out), 'degree or parity')
    pair=sub(prod(E[1][0],E[2][0]),prod(sub(ONE,prod(b,b)),E[1][3],E[2][3]))
    return ({(i//2,j,k,l):v for (i,j,k,l),v in out.items()},
            {(i,j):v for (i,j,k,l),v in pair.items() if k==l==0})


def interpolate(samples):
    # m! times the interpolant at 0,...,m by Newton differences.
    m=len(samples)-1
    out={}
    a=[1]
    for j in range(m+1):
        for key,v in samples[0].items():
            for i,w in enumerate(a):
                x=key+(i,)
                out[x]=out.get(x,0)+v*w*(factorial(m)//factorial(j))
        samples=[sub(y,x) for x,y in zip(samples,samples[1:])]
        a=[x-j*y for x,y in zip([0]+a,a+[0])]
    return {i:v for i,v in out.items() if v}


def diff(p,i):
    return {a[:i]+(a[i]-1,)+a[i+1:]:v*a[i] for a,v in p.items() if a[i]}


def degrees(p):
    return tuple(map(max,zip(*p)))


def bern(p,lo,hi,D,scale):
    for h,m in enumerate(D):
        a,b=lo[h],hi[h]
        # x^i on [a,b] -> coefficient j is choose(j,k)choose(m-j,i-k)/choose(m,i)
        T=[]
        for i in range(m+1):
            f=factorial(i)*factorial(m-i)*scale[h]**(m-i)
            T.append([f*sum(comb(j,k)*comb(m-j,i-k)*a**(i-k)*b**k
                             for k in range(i+1)) for j in range(m+1)])
        out={}
        for idx,v in p.items():
            for j,f in enumerate(T[idx[h]]):
                ix=idx[:h]+(j,)+idx[h+1:]
                out[ix]=out.get(ix,0)+f*v
        p=out
    return [p.get(q,0) for q in product(*(range(d+1) for d in D))]


def split(arr,D,h):
    # Scaled de Casteljau subdivision at the midpoint.
    m=D[h]
    s=1
    for d in D[h+1:]:s*=d+1
    left=[0]*len(arr);right=[0]*len(arr)
    for r in range(0,len(arr),(m+1)*s):
        for i in range(r,r+s):
            a=arr[i:i+(m+1)*s:s]
            for j in range(m+1):
                left[i+j*s]=a[0]<<(m-j)
                right[i+(m-j)*s]=a[-1]<<(m-j)
                a=[x+y for x,y in zip(a,a[1:])]
    return left,right


def cert(p,lo,hi,scale=None):
    D=degrees(p)
    arr=bern(p,lo,hi,D,scale or (1,)*len(D))
    count=[0]*150
    def visit(a,k):
        if min(a)>0:
            count[k]+=1; return
        if k>140: raise ValueError('failed')
        l,r=split(a,D,k%len(D))
        visit(l,k+1);visit(r,k+1)
    visit(arr,0)
    return sum(count), max(i for i,v in enumerate(count) if v)


def optimum():
    ps,qs=zip(*(determinant(BASE+5*i,DEN) for i in range(17)))
    p=interpolate(ps)
    q=interpolate(qs[:9])
    require(degrees(p)==(6,4,2,4,16) and degrees(q)==(6,2,8), "determinant degrees")
    # Verify the central factorization on every interpolation slice.
    for a, b in zip(ps,qs):
        f=prod(b,{(i,j):v*(-1)**i for (i,j),v in b.items()})
        require(f=={(2*i,j):v for (i,j,k,l),v in a.items() if k==l==0}, 'factorization')
    print("Positive Bernstein covers (leaf count, maximum depth)")
    print('q at upper endpoint:',cert(qs[1],(-1,-1),(1,1)))
    for h in (2,3):
        for kind in (1,2):
            r={}
            for a,v in p.items():
                i,j,k,l,z=a
                if kind==1 and k+l==4: continue
                key=(i,j,a[h],z)
                r[key]=r.get(key,0)+v*(1+(kind==1 and k+l==0))
            print('radial',h,kind,cert(r,(0,-1,-1,0),(1,1,1,1)))
    for a,b,c,d in [(-100,71,-100,100),(72,100,-100,100),(71,72,-100,51),(71,72,52,100)]:
        print('exterior', (a,b,c,d),cert(q,(a,c,0),(b,d,1),(100,100,1)))
    x,y,z=[diff(q,i) for i in range(3)]
    xx,xy,yy=diff(x,0),diff(x,1),diff(y,1)
    for poly in (z,xx,sub(prod(xx,yy),prod(xy,xy))):
        print('interior derivative/minor',cert(poly,(71,51,0),(72,52,1),(100,100,1)))
    print('Optimum in (7.34814709889656282198, 7.34814709889656282200).')


def matrix_det(a):
    ans = F(1)
    for i,row in enumerate(a):
        if not row[i]:
            j = next((j for j in range(i+1,len(a)) if a[j][i]),None)
            if j is None:
                return F(0)
            a[i],a[j] = a[j],a[i]
            row = a[i]
            ans *= -1
        ans *= row[i]
        for other in a[i+1:]:
            factor = F(other[i],row[i])
            for j in range(i,len(a)):
                other[j] -= factor*row[j]
    return ans


def crosscheck():
    # Direct 16-dimensional operator evaluation, separate from the reduction.
    for pts, r in [((3,6,10,10), F(BASE,DEN)), ((15,4,7,12), F(7,3)),
                   ((10,10,0,15), F(11,5)), ((0,0,0,0), F(9,4))]:
        t,b,c,d = [axes(h,10) for h in pts]
        obs = measurements(t,b,c,d)
        matrix = []
        for i in range(16):
            row = []
            for j in range(16):
                elem = (4*r-1)*int(i == j)
                for term,w in witness.items():
                    for h,(party,u,v) in enumerate(zip('ABCD',bits(i),bits(j))):
                        if party in term:
                            arm = int(term[term.index(party)+1])
                            w *= entry(obs[h][arm],u,v)
                        else:
                            w *= int(u==v)
                    elem -= w
                row.append(elem/4)
            matrix.append(row)
        p,_ = determinant(r.numerator,r.denominator)
        value = sum(v*b[0]**(2*i)*t[0]**j*c[0]**k*d[0]**l
                    for (i,j,k,l),v in p.items()) / r.denominator**16
        L = r*(r*r-4)
        require(matrix_det(matrix) == (r-2)**4*r*r*value/L**2, 'Schur cross-check')
    print('Four independent 16 by 16 determinant evaluations agree.')


def marginal_cap():
    # Pairs of compatible-on-AD tripartite NS boxes. No joint extension needed.
    tokens = ("B012 B212 C042 B041 B111 B332 C422 B052 B661 C333 B072 C444 "
              "B301 C303 B402 B461 B602 B122 C021 B241")
    def embed(x, arm):
        a,t,d = map(int,format(int(x),'03b'))
        return 8*a + (4 if arm=='B' else 2)*t + d
    events = [(embed(i,p),embed(j,p),F(8*int(v),3),13 if p=='B' else 11)
              for p,i,j,v in tokens.split()]
    target = {k:-v for k,v in witness.items()}
    target[''] = F(37,3)
    require(expansion(events)==target, 'three-site dual')
    data = ["10010010 10010010 10010010 01100010 00101001 00101001 00101001 00100110",
            "10010010 10010010 01100010 01100010 10000011 10000011 00100110 00100110"]
    m = {}
    for arm,rows in zip('BC',data):
        for i,row in enumerate(rows.split()):
            require(sum(map(int,row))==3, 'three-site row sum')
            for h in range(8):
                mask = embed(h,arm)
                k = word(embed(i,arm),mask)
                v = sum(F(int(x),3)*parity_sign(embed(j,arm),mask) for j,x in enumerate(row))
                require(m.setdefault(k,v)==v, 'three-site NS and AD')
    require(score(m)==F(37,3), 'three-site maximum')
    require(7+(F(37,3)-7)/120 == 7+F(2,45), 'alternative timing bound')
    print("Two NS triples agreeing on AD: sharp cap 37/3.")


def layout():
    pos = (0,1000,2000,2050)       # AD BC
    start = (0,960,1830,1830)
    end = (0,960,1872,1872)
    for i,j in permutations(range(4),2):
        require(end[i]-start[j] < abs(pos[i]-pos[j]), "light separation")
    require(2*960**2 > 1000**2 and 2*870**2 > 1050**2, 'boost order')
    slack = []
    for i, n in enumerate([1,F(935,1000),F(855,1000),-1]):
        gap = start[i]-n*pos[i]-max(end[j]-n*pos[j] for j in range(4) if j!=i)
        slack.append(gap)
    require(min(slack) == F(3,4), 'collector margin')
    require(F(2050**2,2*(10**7-2050)) < F(1,4), 'finite collector')
    require(2*354**2 > 500**2, 'shift coverage')
    eps = F(1,10)
    require((F(354,10)+2*eps)**2 + 4*F(15,2)**2*F(100,19) < 50**2,
            'finite-duration blindness')
    require(min(slack)-F(1,4)-2*eps > 0 and
            2*(960-2*eps)**2 > 1000**2 and 2*(870-2*eps)**2 > 1050**2,
            'finite-duration collection and precedence')
    print("Finite duration cover: boost <= 0.9, epsilon <= 0.1, kappa*epsilon <= 7.5.")
    for k in range(-354,355):
        b,c = max(-k,0),max(k,0)
        require(c-b==k and max(b,c)+60<=414, 'window endpoints')
    require(7+2*F(1,20)/6 == LIMIT, "timing penalty")
    print("ADBC collector margins:", *(str(x) for x in slack))
    print("Two-axis cover, 709 shifts per axis. Uniform grid threshold:", LIMIT)


def payoff(arm,i,j):
    value = 0
    for key,w in witness.items():
        if ('B' in key and arm=='C') or ('C' in key and arm=='B'):
            continue
        p = w*2**len(key[::2])
        if 'B' not in key and 'C' not in key:
            p //= 2
        for name,setting in zip(key[::2],key[1::2]):
            h = 'ABCD'.index(name)
            if bits(i)[h] != int(setting):
                p = 0
            p *= (-1)**bits(j)[h]
        value += p
    return value


def tail(t,variance,bound,n=10**7):
    # Rational upper bound on exp(-x) via a partial sum for exp(x).
    x = n*t*t/(2*(variance+F(bound,3)*t))
    return 1/sum(x**j/factorial(j) for j in range(60))


def statistics(table):
    second = 0
    predicted = 0
    for arm in 'BC':
        p = [[payoff(arm,i,j) for j in range(16)] for i in range(16)]
        bounds = (min(map(min,p)),max(map(max,p)))
        require(bounds == {'B':(-17,14),'C':(-33,27)}[arm], 'score range')
        second += F(sum(max(x*x for x in row) for row in p),16)
        predicted += sum(p[i][j]*table[i][j] for i in range(16) for j in range(16))/16
    require(predicted == score(corrs(table)), 'estimator expectation')
    require(28*second == 14994 and predicted > LIMIT+F(33,100), 'power inputs')
    false_alarm = tail(F(13,100),14994,1848)
    miss = 1418*tail(F(1,5),14994,1848)
    comparisons = sum(8*64//k*(k-1) for k in (2,4,4,2))
    require(comparisons==1280, 'audit count')
    audit = 4*comparisons*tail(F(1,50),128,65)
    require(false_alarm<F(1,200) and miss+audit<F(1,200), 'statistical guarantees')
    print("Score variance bound 14994. 1280 coarse NS contrasts per layout.")
    print("Upper bounds rounded up to millionths (null, ideal miss, NS audit):",
          *("%d/1000000" % (-(-x*10**6//1)) for x in (false_alarm,miss,audit)))


if __name__ == '__main__':
    bell_certificates()
    table = make_table()
    quantum_example(table)
    crosscheck()
    optimum()
    marginal_cap()
    layout()
    statistics(table)
    print('PASS. Theoretical certificates only. No experimental observations.')

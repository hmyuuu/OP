#!/usr/bin/env python3
"""Independent, offline PC-90437 review checks. Standard library, Python 3.11+.

Run python3 -I -B -W error verify_review.py
Optional --pinned-dir accepts the PC-90437 directory or its submission directory.
Only the SHA-256 pinned verifier is run, on an isolated temporary copy.
Optional --mutate NAME runs one deliberately false check and must return 1.
"""
import argparse
from decimal import Decimal as D, getcontext
from fractions import Fraction as F
from functools import lru_cache
import hashlib
from itertools import permutations, product
from math import prod
from pathlib import Path
import subprocess
import sys
import tempfile

getcontext().prec = 75
LN2 = D(2).ln()
PIN = 'c2e502bc5ae250d25e97511b6dfd5e0fba8ddf88f66142cb4fc24c8e796a8801'
PROOF = '3f9467233978921b296347c97ae48774927a58cf2a881d5bf4b8084a21dcc040'


def require(ok, reason):
    if not ok:
        raise AssertionError(reason)


def dec(a):
    if isinstance(a, F):
        return D(a.numerator) / D(a.denominator)
    return D(a)


def close(a, b, msg, tol='1e-54'):
    require(abs(dec(a) - dec(b)) <= D(tol), msg)


def scaled(rows, n):
    return [[F(x, n) for x in row] for row in rows]


def diag(a):
    return [[x if i == j else F(0) for j in range(len(a))] for i, x in enumerate(a)]


def combine(a, b, sign=1):
    return [[x+sign*y for x, y in zip(r, s)] for r, s in zip(a, b)]


def kron(a, b):
    return [[x*y for x in r for y in s] for r in a for s in b]


def mm(a, b):
    return [[sum(x*y for x, y in zip(r, s)) for s in zip(*b)] for r in a]


def trace(a):
    return sum(r[i] for i, r in enumerate(a))


def cube(a):
    return trace(mm(mm(a, a), a))


def det(a):
    if not a:
        return F(1)
    return sum((-1)**i*x*det([r[:i]+r[i+1:] for r in a[1:]])
               for i, x in enumerate(a[0]) if x)


def minors(a):
    return [det([r[:i] for r in a[:i]]) for i in range(1, len(a)+1)]


def physical(a, x):
    require(sum(a) == 1 and trace(x) == 0 and all(list(r) == s for r, s in zip(zip(*x), x)),
            'bad normalization or symmetry')
    out = []
    for sign in (1, -1):
        m = minors(combine(diag(a), x, sign))
        require(min(m) > 0, 'signal is not positive definite')
        out.append(m)
    return out


@lru_cache(maxsize=None)
def integral(nodes):
    """Integral of product of (s+node)^-1 by confluent divided differences."""
    a, b = nodes[0], nodes[-1]
    n = len(nodes)
    if a == b:
        return dec(a)**(1-n)/(n-1)
    if n == 2:
        return (dec(b)/dec(a)).ln()/dec(b-a)
    return (integral(nodes[:-1])-integral(nodes[1:]))/dec(b-a)


def words(x, n):
    for w in product(range(len(x)), repeat=n):
        z = prod(x[i][j] for i, j in zip(w, w[1:]+w[:1]))
        if z:
            yield w, z


def moment(a, x, n, ibp=False):
    base = first = second = D(0)
    for w, z in words(x, n):
        v = tuple(a[i] for i in w)
        def J(*extra):
            return integral(tuple(sorted(v + extra)))
        base += (n-1)*dec(z)*J()
        if ibp:
            first += n*dec(z*v[0])*J(v[0])
            second += sum(dec(z*v[0]*y)*J(v[0], y) for y in v+(v[0],))
    if ibp:
        close(first, base, 'first integration by parts')
        close(second, base, 'second integration by parts')
    return base


def entropy(eigs):
    return -sum(p*p.ln() for p in map(dec, eigs) if p)/LN2


def h(p):
    return entropy([p, 1-p])


def c(k):
    if not k:
        return 1/(2*LN2)
    return (1-h((1-k)/2))/(k*k)


@lru_cache(maxsize=None)
def log_bounds(x):
    """Rational interval, via the atanh series after binary scaling."""
    require(x > 0,'log domain')
    shift = 0
    while x < 1:
        x *= 2
        shift -= 1
    while x > 2:
        x /= 2
        shift += 1
    z = (x-1)/(x+1)
    n = 42
    low = 2*sum(z**(2*j+1)/(2*j+1) for j in range(n))
    high = low + 2*z**(2*n+1)/((2*n+1)*(1-z*z))
    if shift:
        a,b = sorted(shift*l for l in log_bounds(F(2)))
        low,high = low+a,high+b
    return low,high


def certified_constants():
    l,h2 = log_bounds(F(2))
    a,b = log_bounds(F(3))
    lo,hi = 2-3*b/(4*l),2-3*a/(4*h2)
    require(F('0.81127812445913286390') < lo < hi < F('0.81127812445913286392'),
            'entropy enclosure')
    # c(k)^2 <= c(0) iff [(1+k)ln(1+k)+(1-k)ln(1-k)]^2 <= 2 k^4 ln 2.
    for s, below in [('0.84427282513318729',True), ('0.84427282513318730',False)]:
        k = F(s)
        a,b = [sum(t*log_bounds(t)[j] for t in (1-k,1+k)) for j in range(2)]
        require(a>0 and (b*b<2*k**4*l if below else a*a>2*k**4*h2),'root enclosure')
    print('  rational brackets verified: h in (0.81127812445913286390,0.81127812445913286392)')
    print('  k* in (0.84427282513318729,0.84427282513318730)')


def xchannel(a, b, z):
    # Two-level state with diagonal a,b and off-diagonal z. Trace need not be one.
    a, b, z = map(dec, (a, b, z))
    r = ((a-b)**2+4*z*z).sqrt()
    return entropy((a, b))-entropy(((a+b+r)/2, (a+b-r)/2))


def parity(a, x, b, y):
    return (xchannel(a[0]*b[0], a[1]*b[1], x*y)
            + xchannel(a[1]*b[0], a[0]*b[1], x*y))


def moments_and_bounds():
    half = h(D(1)/4)
    close(half, 2-D(3)*D(3).ln()/(4*LN2), 'benchmark')
    close(half, '0.81127812445913286391', 'benchmark digits', '5e-21')
    lo, hi = D(0), D(1)
    for _ in range(210):
        k = (lo+hi)/2
        if c(k)**2 < c(0):
            lo = k
        else:
            hi = k
    require(c(lo)**2 <= c(0) <= c(hi)**2, 'root not bracketed')
    ratio = (1+k)/(1-k)
    require(D('11.84297') < ratio < D('11.843'), 'Loewner ratio')
    print(f'T3 h2(1/4)={half:.22f} remaining={half-D(".75"):.18f} closed={400*(1-half):.14f}%')
    print(f'T4 c(0)={c(0):.16f} sqrt(c(0))={c(0).sqrt():.16f} k*={k:.20f} ratio={ratio:.18f}')
    certified_constants()
    for r in ('11.84297', '11.843'):
        print(f'  ratio={r} criterion residual={c((D(r)-1)/(D(r)+1))**2-c(0):+.12E}')
    # No eigensolver or integral quadrature. Exact sparse cyclic words.
    for i, j in [(2, 3), (3, 5), (4, 4), (0, 0), (1, 6)]:
        a, b = (F(3, 5), F(2, 5)), (F(1, 4), F(3, 4))
        x, y = F(i, 10), F(j, 16)
        u, v = [[0,x],[x,0]], [[0,y],[y,0]]
        av = [p*q for p in a for q in b]
        m, n = moment(a, u, 2), moment(b, v, 2)
        t = moment(av, kron(u, v), 2)
        require(t >= m*n-D('1e-60'), 'tensor M2')
        i1, i2 = xchannel(*a, x), xchannel(*b, y)
        out = parity(a, x, b, y)
        k1, k2 = dec(x)/dec(prod(a)).sqrt(), dec(y)/dec(prod(b)).sqrt()
        for info, mm2, kap in ((i1,m,k1),(i2,n,k2),(out,t,k1*k2)):
            require(1-h((1-mm2.sqrt())/2)-D('1e-60') <= info <= c(kap)*mm2+D('1e-60'),
                    'Holevo sandwich')
        s, r = 1-i1, 1-i2
        ub = min(s+r, h((1-(i1*i2).sqrt())/2), s+r-1+h((1-(s*r).sqrt())/2))
        require(1-out <= ub+D('1e-60'), 'three branches')
        if c(k1)*c(k2) <= c((i1*i2/(c(k1)*c(k2))).sqrt()):
            require(out >= i1*i2-D('1e-60'), 'sharp regime')
    # Dense noncommuting case, including nonzero diagonal entries
    a = (F(3, 5), F(2, 5))
    u = scaled([[1,2],[2,-1]], 10)
    physical(a, u)
    ev = lambda b: (D(1)+((2*b-1)**2+D('0.16')).sqrt())/2
    info = h(D('.6'))-(h(ev(D('.7')))+h(ev(D('.5'))))/2
    vals = [moment(a, u, n, True) for n in (2,4,6,8)]
    kap = (D(1)+D(121).sqrt())/24  # det(X-k A)=.24 k^2 + .02 k - .05
    for j, val in enumerate(vals[1:], 1):
        require(vals[0]**(j+1) <= val <= kap**2*vals[j-1], 'moment inequalities')
    weights = [1/(2*j*(2*j-1)*LN2) for j in range(1,5)]
    partial = sum(s*t for s,t in zip(vals,weights))
    require(partial < info < partial+vals[-1]*(1-sum(weights)), 'infinite tail')
    print('T1 dense IBP orders 2,4,6,8 residual <1e-54. M =', ' '.join(f'{s:.12f}' for s in vals))
    print(f'  partial={partial:.12f} exact I={info:.12f} upper={partial+vals[-1]*(1-sum(weights)):.12f}')
    # Commuting asymmetric signal and a pure-state block with overlap q.
    w = (F(1,3), F(2,3))
    z = F(1,6)
    b = (F(1,4), F(3,4))
    y = F(3,8)
    v = [[0,y],[y,0]]
    for n in (2,4,6):
        left = sum(moment([p*t for t in b], scaled([[0,z*y],[z*y,0]], 1), n) for p in w)
        right = moment(w, diag((z,-z)), n)*moment(b,v,n)
        close(left, right, 'commuting factor')
    q = F(3,5)
    pure = ((1+q)/2,(1-q)/2)
    i2 = xchannel(*b,y)
    ic = h(dec(w[0])) - (h(dec(w[0]+z))+h(dec(w[0]-z)))/2
    oc = sum(dec(p)*xchannel(*b,z*y/p) for p in w)
    ip, op = entropy(pure), parity(pure,F(2,5),b,y)
    require(min(oc-ic*i2, op-ip*i2)>0, 'mixed blocks')
    print(f'T2-T5 five parity tests, commuting moments and mixed blocks. Gaps {oc-ic*i2:.12f} {op-ip*i2:.12f}')
    left = c(D('.8'))*c(D('.99'))
    right = c((xchannel('.1','.9','.24')*xchannel('.1','.9','.297')/left).sqrt())
    require(left>right>c(0),'uncovered asymmetric example')
    print(f'  k=(.8,.99) conditions fail: {left:.12f} > {right:.12f} > c(0)')
    return half


def slope(e):
    a = 1-e
    return (integral(tuple(sorted((a,e))))-integral(tuple(sorted((a/2,e))))/2)/LN2


@lru_cache(maxsize=None)
def integral_bounds(nodes):
    a,b = nodes[0],nodes[-1]
    n = len(nodes)
    if a==b:
        return (a**(1-n)/(n-1),)*2
    if n==2:
        return tuple(t/(b-a) for t in log_bounds(b/a))
    left,right = integral_bounds(nodes[:-1]),integral_bounds(nodes[1:])
    return (left[0]-right[1])/(b-a),(left[1]-right[0])/(b-a)


def certify_quartic(terms,e,f):
    l,h2 = log_bounds(F(2))
    def slope_interval(t):
        a,b = integral_bounds(tuple(sorted((1-t,t))))
        c0,d0 = integral_bounds(tuple(sorted(((1-t)/2,t))))
        return (a-d0/2)/h2,(b-c0/2)/l
    a,b = slope_interval(e)
    c0,d0 = slope_interval(f)
    lo,hi = F(0),F(0)
    for nodes,weight in terms.items():
        u,v = sorted(t*weight for t in integral_bounds(nodes))
        lo,hi = lo+u,hi+v
    require(min(lo,a,c0)>0,'interval product sign')
    lo,hi = lo/h2-b*d0,hi/l-a*c0
    require(F('0.19719682778238489230')<lo<hi<F('0.19719682778238489231'),'quartic enclosure')
    print('  rational quartic enclosure (0.19719682778238489230,0.19719682778238489231)')


def quartic(e, f, b=(1,1), c2=(1,1)):
    """Mixed coefficient from the trace log of each parity state on its 7-d support.

    Each edge has bidegree (1,0), (0,1), or (1,1). Enumerate closed walks
    of bidegree (2,2) in the logdet expansion, integrating exactly up to
    Decimal logarithms. No differences of nearly equal entropies.
    """
    a, d = 1-e, 1-f
    terms = {}
    for parity_bit in (0,1):
        vertices = [(2,2)] + [(i, j) for i in range(3) for j in range(3)
                               if (i,j) != (2,2) and (2 in (i,j) or i^j == parity_bit)]
        weights = [F(0)]*7
        edges = [[] for _ in vertices]
        for i in (0,1):
            j = i ^ parity_bit
            for r, (p,q) in enumerate(vertices):
                if p not in (i,2) or q not in (j,2):
                    continue
                for t, (l,h2) in enumerate(vertices):
                    if l not in (i,2) or h2 not in (j,2):
                        continue
                    dx, dy = int(p!=l), int(q!=h2)
                    z = (b[i] if dx else (a if p==i else e)) * (c2[j] if dy else (d if q==j else f))*F(1,2)
                    if r==t:
                        weights[r] += z
                    elif z:
                        edges[r].append((t, dx, dy, z))
        require(sum(weights)==1 and min(weights)>0,'parity support')
        def paths(start, now, u, v, nodes, factor):
            if u==v==2:
                if now != start:
                    return
                k = len(nodes)
                # -log det, averaged over the two parities
                key = tuple(sorted(nodes))
                terms[key] = terms.get(key,0) + (-1)**k*factor/(2*k)
                return
            for t,dx,dy,z in edges[now]:
                if u+dx<=2 and v+dy<=2:
                    paths(start,t,u+dx,v+dy,nodes+(weights[now],),factor*z)
        for r in range(7):
            paths(r,r,0,0,(),F(1))
    if (e,f,b,c2)==(F(3,10),F(1,2),(1,1),(1,1)):
        certify_quartic(terms,e,f)
    coef = sum(dec(z)*integral(key) for key,z in terms.items())/LN2
    return coef - slope(e)*slope(f)*dec(sum(t*t for t in b)*sum(t*t for t in c2))/4


def perturbation():
    e, f = F(3,10), F(1,2)
    exact = quartic(e,f)
    print(f'7.3 slopes={slope(e):.20f} {slope(f):.20f} quartic={exact:.25f}')
    for b,c2 in [((2,2),(1,1)), ((1,2),(3,1)), ((0,0),(1,1)), ((1,0),(1,0))]:
        val = quartic(e,f,b,c2)
        print(f'  b={b} c={c2} quartic={val:.18f}')
        close(val, exact*sum(t*t for t in b)*sum(t*t for t in c2)/4, 'coherence scaling')
    require(exact>0 and abs(exact-D('0.196898'))>D('0.0000005'), 'coefficient audit')
    return exact


def kernel(a, x, u, psi=False):
    def value(w):
        if psi:
            return 1/(prod(a[i] for i in w)*sum(t/a[i] for i,t in zip(w,u)))
        return 1/sum(t*a[i] for i,t in zip(w,u))**3
    return sum(z*value(w) for w,z in words(x,4))


def sym(a, x, u, psi=False):
    # Group trace words by histogram. Average uniform assignments of the
    # multiset of letters to fixed simplex positions.
    buckets = {}
    for w,z in words(x,4):
        key = tuple(sorted(w))
        buckets[key] = buckets.get(key,0)+z
    ans = F(0)
    for key,z in buckets.items():
        perms = set(permutations(key))
        for w in perms:
            vals = [a[i] for i in w]
            if psi:
                den = prod(vals)*sum(i/j for i,j in zip(u,vals))
            else:
                den = sum(i*j for i,j in zip(u,vals))**3
            ans += z/den/len(perms)
    return ans


def majorizes(u,v):
    s,t = sorted(u,reverse=True), sorted(v,reverse=True)
    return (min(s+t)>0 and sum(s)==sum(t)==1 and
            all(sum(s[:k])>=sum(t[:k]) for k in range(1,len(u))))


def kernels():
    a = [F(i,500) for i in (2,228,270)]
    x = scaled([[-2,-6,25],[-6,-340,-80],[25,-80,342]],1000)
    u = [F(i,2000) for i in (2,1100,2,896)]
    v = [F(i,2000) for i in (551,551,2,896)]
    for sign, ms in zip((1,-1),physical(a,x)):
        mat = combine(diag(a),x,sign)
        lo,hi = F(0),F(1)
        for _ in range(64):
            t = (lo+hi)/2
            if min(minors(combine(mat,diag([t]*3),-1)))>0:
                lo = t
            else:
                hi = t
        print('7.1 sign',sign,'minors',*[str(f) for f in ms],
              f'lambda_min in ({dec(lo):.20f},{dec(hi):.20f}] (rounded endpoints)')
    require(majorizes(u,v) and not majorizes(v,u),'majorization')
    m,n = sym(a,x,u),sym(a,x,v)
    require(F(-861156,10**6)<m<F(-861154,10**6) and F(288089,10**6)<n<F(288091,10**6),
            'Phi certificate')
    print('  majorization prefixes',*[tuple(str(sum(sorted(t,reverse=True)[:j])) for j in range(1,5)) for t in (u,v)])
    print(f'  Phi4 major={dec(m):.18f} minor={dec(n):.18f} (exact rational comparisons)')
    # Two further independent witnesses for the numerical assertions on line 265.
    r = [F(1,101),F(100,101)]
    y = scaled([[100,1],[1,-100]],20000)
    physical(r,y)
    w = [F(i,40) for i in (2,4,2,32)]
    z = [F(i,40) for i in (3,3,2,32)]
    diff = sym(r,y,w,True)-sym(r,y,z,True)
    require(majorizes(w,z) and diff<0, 'Psi example')
    print(f'  qubit Psi4 symmetric difference={dec(diff):.14E}')
    r = [F(i,573) for i in (1,27,545)]
    y = scaled([[-3,-5,1],[-5,1,-4],[1,-4,2]],5730)
    physical(r,y)
    w = [F(i,5734) for i in (1,11,1,5721)]
    cross = sum(kernel(r,y,t)*kernel(r,y,t,True) for t in permutations(w))/24
    cov = cross-sym(r,y,w)*sym(r,y,w,True)
    require(cov<0,'alignment example')
    print(f'  qutrit alignment covariance={dec(cov):.14E}')
    return a,x,u,v,m,n


def renyi():
    # Average = diag(r^3)/N. Negative cube roots on support carry
    # a common N^(1/3) whose sixth power is rational.
    def q(r, signals):
        n = sum(t**3 for t in r)
        w = diag([F(1,t) if t else F(0) for t in r])
        return sum(cube(mm(mm(w,rho),w)) for rho in signals)*n**2/8
    def pair(r,x):
        norm = sum(t**3 for t in r)
        av = diag([F(t**3,norm) for t in r])
        return [combine(av,x,s) for s in (1,-1)]
    r,s = [1,2,0],[3,2]
    p = pair(r,scaled([[0,2,0],[2,0,0],[0,0,0]],9))
    b = pair(s,scaled([[1,5],[5,-1]],35))
    out = [scaled(combine(kron(p[0],b[j]),kron(p[1],b[1-j])),2) for j in (0,1)]
    q1,q2,q12 = q(r,p),q(s,b),q([i*j for i in r for j in s],out)
    require(q12==F(1,4)+(4*q1-1)*(4*q2-1)/12,'sandwiched order three')
    # Positive cube roots of two trace-one signals up to common normalization.
    u = diag([1,0])
    v = scaled([[9,12],[12,16]],25)
    w = diag([1,2])
    rot = scaled([[3,-4],[4,3]],5)
    t = mm(mm(rot,w),list(zip(*rot)))
    require(cube(u)==cube(v)==1 and cube(w)==cube(t)==9,'Petz normalization')
    p1,p2 = cube(combine(u,v))/2,cube(combine(w,t))/18
    p12 = (cube(combine(kron(u,w),kron(v,t)))+cube(combine(kron(v,w),kron(u,t))))/36
    require(p12==1+(p1-1)*(p2-1)/3,'Petz order one third')
    print('T6 noncommuting exact traces including singular inputs. Q',q1,q2,q12,'R',p1,p2,p12)
    return q1,q2,q12,p1,p2,p12


def mellin():
    # Scalar p=2, alpha=1, A=B=X=Y=1. The integrand in dt/t is
    # (1+1/t)^-2 (t+1/s)^-2. For t in [1,2], s >= 1, it is >=1/36.
    # The corrected s weight yields integral 1, via u=st.
    for a,b,t in product((F(1,3),F(1),F(4)),repeat=3):
        ml = lambda z: (1+1/z)*(z+a*b)
        require(ml(b*t)==(t+a)*(1/t+b),'dilation identity')
        # AM-GM minima reached at different times
        va,vb = dec(a),dec(b)
        tl,tr = (va*vb).sqrt(),(va/vb).sqrt()
        close((1+1/tl)*(tl+va*vb),(tr+va)*(1/tr+vb),'supremum')
    print('7.3(1,3) dilation and scalar minima pass. 7.3(2) scalar p=2 alpha=1')
    print('  printed weight gives >= ln(2)*(R-1)/36 on s in [1,R], divergent. Corrected integral = 1.')


def eig_entropy(mat):
    # Independent high precision symmetric diagonalization for a second
    # check on the quartic term. The parity states have two exact zeros.
    a = [list(map(dec,r)) for r in mat]
    n = len(a)
    for _ in range(1000):
        m,i,j = max((abs(a[i][j]),i,j) for i in range(n) for j in range(i))
        if m < D('1e-65'):
            break
        z = (a[j][j]-a[i][i])/(2*a[i][j])
        t = (1 if z>=0 else -1)/(abs(z)+(1+z*z).sqrt())
        cs = 1/(1+t*t).sqrt()
        sn = t*cs
        for k in range(n):
            if k not in (i,j):
                x,y = a[k][i],a[k][j]
                a[k][i] = a[i][k] = cs*x-sn*y
                a[k][j] = a[j][k] = sn*x+cs*y
        a[i][i] -= t*a[i][j]
        a[j][j] += t*a[i][j]
        a[i][j] = a[j][i] = D(0)
    else:
        raise ArithmeticError('eigensolver stalled')
    ev = [a[i][i] for i in range(n)]
    require(min(ev)>=0,'positive state')
    close(sum(ev),1,'trace')
    return entropy(ev)


def entropy_ratio(eta):
    def signal(e,k):
        a = diag([1-e if j==k else 0 for j in (0,1)]+[e])
        a[k][2]=a[2][k]=eta
        return a
    def info(p):
        return eig_entropy(scaled(combine(*p),2))-sum(eig_entropy(x) for x in p)/2
    a,b = [[signal(e,k) for k in (0,1)] for e in (F(3,10),F(1,2))]
    z = [scaled(combine(kron(a[0],b[k]),kron(a[1],b[1-k])),2) for k in (0,1)]
    return (info(z)-info(a)*info(b))/dec(eta)**4


def compare_quartic(exact):
    for j in (2,3,5,8):
        value = entropy_ratio(F(1,10**j))
        print(f'  direct entropy quotient eta=1e-{j} gives {value:.22f}')
    close(exact,value,'quartic and direct entropy disagree','1e-15')

MUTATIONS = ('benchmark','ratio','renyi3','petz','witness','majorization','mellin','quartic','rank','tail')


def control(name, half, rq, witness, coeff):
    a,x,u,v,major,minor = witness
    q1,q2,q12,p1,p2,p12 = rq
    if name=='benchmark':
        close(half,h(D('0.24')),'h2(0.24) substituted for h2(0.25)')
    elif name=='ratio':
        k = D('10.843')/D('12.843')
        require(c(k)**2<=c(0),'11.843 used as a sufficient ratio')
    elif name=='renyi3':
        require(q12==F(1,4)+(4*q1-1)*(4*q2-1)/11,'1/11 substituted for 1/12')
    elif name=='petz':
        require(p12==1+(p1-1)*(p2-1)/4,'1/4 substituted for 1/3')
    elif name=='witness':
        y = [r[:] for r in x]
        y[0][2]=y[2][0]=0
        physical(a,y)
        require(sym(a,y,u)<0<sym(a,y,v),'deleted the 0,2 coherence')
    elif name=='majorization':
        require(majorizes(v,u),'reversed majorization')
    elif name=='mellin':
        # A weight s^k times s^p from B/s must have k+p=alpha-1.
        p,alpha = 2,1
        power = alpha-1
        require(power+p==alpha-1,'printed Mellin weight leaves s^p')
    elif name=='quartic':
        close(coeff,'0.196898','submitted six-place quartic','0.0000005')
    elif name=='rank':
        d = scaled([[500,0,1],[0,-500,-1],[1,-1,0]],2000)
        require(det(d)!=0,'rank three claimed for equal coherence magnitudes')
    elif name=='tail':
        # BEC(1/2) has every normalized moment equal to 1/2.
        w = lambda j: 1/(2*j*(2*j-1)*LN2)
        err = (1-sum(w(j) for j in range(1,31)))/2
        bound = sum(w(j) for j in range(31,400))/2
        require(err<=bound+D('1e-7'),f'finite tail on BEC(1/2) short by {err-bound:.10f}')
    else:
        raise ValueError(name)


def replay(root):
    verify = root/'verify.py'
    if not verify.is_file():
        verify = root/'submission'/'verify.py'
    data = verify.read_bytes()
    digest = hashlib.sha256(data).hexdigest()
    require(digest==PIN,'unexpected verifier hash, refusing execution')
    print('Pinned verify.py SHA256', digest)
    proof = verify.with_name('solution.md')
    if proof.is_file():
        require(hashlib.sha256(proof.read_bytes()).hexdigest()==PROOF,'unexpected solution hash')
        print('Pinned solution.md SHA256', PROOF)
    with tempfile.TemporaryDirectory(prefix='pc4109-check-',dir='/tmp') as folder:
        def run(name, content, marker=None):
            (Path(folder)/name).write_bytes(content)
            args = [sys.executable,'-B','-I','-W','error',name]
            result = subprocess.run(args,cwd=folder,stdin=subprocess.DEVNULL,
                                    stdout=subprocess.PIPE,stderr=subprocess.STDOUT,timeout=90)
            print('$ python3',' '.join(args[1:]))
            print(result.stdout.decode(),end='')
            print('exit', result.returncode)
            if marker is None:
                require(result.returncode==0 and b'"valid": true' in result.stdout,'replay failed')
            else:
                require(result.returncode==1 and b'AssertionError' in result.stdout and
                        marker in result.stdout,'mutant did not fail the intended check')
        run('verify.py',data)
        for name,old,new,marker in [
            ('bad_cube.py',b'1.0 / 12.0',b'1.0 / 11.0',b'assert max_err_3'),
            ('bad_signal.py',b'Fraction(1, 40)',b'Fraction(0, 40)',b'assert phi_maj')
        ]:
            require(data.count(old)==(1 if name=='bad_cube.py' else 2),'mutation site')
            run(name,data.replace(old,new),marker)
    print('Disposable replay and mutants removed.')


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--pinned-dir',type=Path)
    parser.add_argument('--mutate',choices=MUTATIONS)
    args = parser.parse_args()
    print('Python',sys.version.split()[0])
    if args.pinned_dir:
        replay(args.pinned_dir)
    print('Independent checks, Decimal precision',getcontext().prec)
    half = moments_and_bounds()
    rq = renyi()
    witness = kernels()
    mellin()
    coeff = perturbation()
    compare_quartic(coeff)
    if args.mutate:
        control(args.mutate,half,rq,witness,coeff)
        raise RuntimeError('mutation survived')
    for name in MUTATIONS:
        try:
            control(name,half,rq,witness,coeff)
        except AssertionError as err:
            print('EXPECTED FAIL',name,'-',err)
        else:
            raise RuntimeError('mutation survived: '+name)
    print('All independent checks completed. All',len(MUTATIONS),'false controls rejected.')
    print('Completion means the review findings reproduced, including errors in the submission.')


if __name__=='__main__':
    try:
        main()
    except AssertionError as exc:
        print('FAIL',exc)
        sys.exit(1)

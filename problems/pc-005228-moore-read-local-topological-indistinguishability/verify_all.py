"""Exact checks for PC-5228. Only the Python standard library is used."""
from itertools import combinations
from math import comb, lcm, isqrt
from fractions import Fraction as Q


def require(ok, message):
    if not ok:
        raise ValueError(message)


def masks(n, k):
    """k-subsets of [0,n) in increasing binary order."""
    x = (1 << k)-1
    while x < 1 << n:
        yield x
        a = x & -x
        y = x+a
        x = y | (((x ^ y) >> 2)//a)


def bits(x):
    while x:
        a = x & -x
        yield a.bit_length()-1
        x -= a


def shear(coeffs, width):
    # Multiply the alternating polynomial by prod_i(1-z_i).
    out = coeffs.copy()
    for i in range(width-1, -1, -1):
        m = 1 << i
        changes = [(x+ m, c) for x, c in out.items() if x & (3*m) == m]
        for y, c in changes:
            out[y] = out.get(y, 0)-c
    return {x:c for x,c in out.items() if c}


def raise_flux(coeffs, width):
    out = coeffs
    for w in range(width,width+4):
        out = shear(out,w)
    return out


def fuse_step(n, old):
    """One component. old groups monomial coefficients by total degree."""
    width = 2*n
    low = min(old)+4*n-7
    full = n*(width-1)
    sign = (-1)**(n//2+((low-n*(n-1)+n//2)%4)//2)
    def reflect(coeffs):
        return {int(format(mask, '0%db'%width)[::-1],2):sign*v for mask,v in coeffs.items()}
    total = (1 << width)-1
    bucket = {s:[] for s in range(low,full//2+1,4)}
    sums = [sum(bits(i)) for i in range(1<<n)]
    for holes in masks(width, n):
        mask = holes ^ total
        hi = mask>>n
        degree = sums[mask & ((1<<n)-1)] + sums[hi]+n*hi.bit_count()
        if degree in bucket:
            bucket[degree].append(mask)
    result = {}
    prev = {}
    for degree, group in bucket.items():
        current = raise_flux(old.get(degree-(4*n-7), {}), width-4)
        coeffs = {}
        for x in group:
            pair = x & (x >> 1)
            dist = 1
            if not pair:
                pair = x & (x >> 2)
                dist = 2
            require(pair, "missing reducible pair")
            i = (pair & -pair).bit_length()-1
            j = i+dist
            r = x ^ (1<<i) ^ (1<<j)
            val = prev.get(r,0)-current.get(r,0)
            for h in range(1, min(i+1,width-j)):
                a, b = i-h, j+h
                ij = (1<<a) | (1<<b)
                if not (ij & r):
                    c = coeffs.get(r | ij, 0)
                    if c:
                        if (r & ((1<<b)-(1<<a))).bit_count() & 1:
                            c = -c
                        val -= (b-a)*c
            if val:
                require(val % dist == 0, "nonintegral pair step")
                coeffs[x] = val//dist
        result[degree] = coeffs
        if degree*2 < full:
            result[full-degree] = reflect(coeffs)
        else:
            require(coeffs == reflect(coeffs), "reflection")
        prev = current
    return result


def seeds():
    return ({1:{3:-1}, 5:{12:1}}, {3:{9:1, 6:-3}})


def density(n, states):
    width = 2*n
    binoms = [comb(width-1,i) for i in range(width)]
    base = lcm(*binoms)
    weights = [base//v for v in binoms]
    vectors = [{x:c for g in state.values() for x,c in g.items()} for state in states]
    mats = [[[0]*width for _ in range(width)] for _ in range(3)]
    norms = [0,0]
    # Group annihilations by the smallest spectator orbital in blocks.
    for bottom in range(width-n+2):
        rows = {}
        for a,vec in enumerate(vectors):
            for x,c in vec.items():
                low = (x & -x).bit_length()-1
                if low > bottom:
                    continue
                if low == bottom:
                    w = 1
                    for j in bits(x):
                        w *= weights[j]
                    norms[a] += w*c*c
                    y = x ^ (1 << low)
                    v = -c
                    while y:
                        bit = y & -y
                        r = x ^ bit
                        if r not in rows:
                            rows[r] = ([],[])
                        rows[r][a].append((bit.bit_length()-1,v))
                        v = -v
                        y -= bit
                else:
                    r = x ^ (1 << low)
                    if r & -r == 1 << bottom:
                        if r not in rows:
                            rows[r] = ([],[])
                        rows[r][a].append((low,c))
        for r,entries in rows.items():
            w = 1
            for i in bits(r):
                w *= weights[i]
            for a,b in ((0,0),(0,1),(1,1)):
                mat = mats[a+b]
                for i,c in entries[a]:
                    wc = w*c
                    row = mat[i]
                    for j,d in entries[b]:
                        row[j] += wc*d
    for a in range(2):
        require(norms[a] > 0, "zero norm")
        require(sum(weights[i]*mats[2*a][i][i] for i in range(width)) == n*norms[a], "trace")
    return mats,norms,base


def lap(terms, d, factor=1):
    result = {}
    for (r,h),v in terms.items():
        k = h*factor
        require(k%2 == 0, "odd harmonic")
        a, b = r*r-(k//2)**2, (d-r)**2-(k//2)**2
        for s,w in [(r-1,a),(r,a+b-d*(d+1)),(r+1,b)]:
            if w and v:
                result[s,h] = result.get((s,h),0)+v*w
    return result


def add(x,y,scale=1):
    out = x.copy()
    for i,v in y.items():
        out[i] = out.get(i,0)+scale*v
    return out


def symbols(data):
    mats, (a,b), base = data
    d = len(mats[0])-1
    delta, cross = {}, {}
    for i in range(d+1):
        for j in range(d+1):
            c = mats[0][i][j]*b - mats[2][i][j]*a
            if c:
                require((i-j)%4 == 0, "diagonal selection")
                delta[(i+j)//2,j-i] = c
            if mats[1][i][j]:
                require((i-j)%4 == 2, "cross selection")
                cross[(i+j)//2,j-i] = mats[1][i][j]
    # S^2 = (A-B)^2/4 + |C|^2. Fourier coefficients with common denominator.
    poly, grad, shifted = {}, {}, {}
    for terms, scale in [(delta,1), (cross,4*a*b)]:
        dt = lap(terms,d)
        st = add(dt,terms,d)
        for x,y,z in [(terms,terms,poly),(dt,terms,grad),(terms,dt,grad),(st,st,shifted)]:
            for (r,k),v in x.items():
                for (s,l),w in y.items():
                    key = r+s,(k-l)//4
                    z[key] = z.get(key,0)+v*w*scale
    grad = add(lap(poly,2*d,4),grad,-1)
    den = (2*a*b)**2
    return [bernstein(u, d, den*k, base) for u,k in [(poly,1),(grad,d),(shifted,d*d)]]


def bernstein(poly,d,den,base):
    m = max(h for r,h in poly)
    # T_h(2u-1) in homogeneous degree m in u,1-u
    cheb = [[1]]
    for h in range(m):
        row = [0]*(h+2)
        for i,v in enumerate(cheb[-1]):
            row[i] -= (2 if h else 1)*v
            row[i+1] += (2 if h else 1)*v
        if h:
            for i,v in enumerate(cheb[-2]):
                for j in range(3):
                    row[i+j] -= v*comb(2,j)
        cheb.append(row)
    coeffs = [[0]*(m+1) for _ in range(2*d+1)]
    for (r,h),v in poly.items():
        require(poly.get((r,-h),0) == v, "reflection symmetry")
        for i,x in enumerate(cheb[abs(h)]):
            for j in range(m-abs(h)+1):
                coeffs[r][i+j] += v*x*comb(m-abs(h),j)
    return [[Q(v*base*base,den*comb(2*d,r)*comb(m,i))
             for i,v in enumerate(row)] for r,row in enumerate(coeffs)]


def bisect_rows(matrix):
    left, right = [], []
    for row in matrix:
        l, r = [], []
        while row:
            l.append(row[0])
            r.append(row[-1])
            row = [(a+b)/2 for a,b in zip(row,row[1:])]
        left.append(l)
        right.append(r[::-1])
    return left,right


def maximum(matrix, tol=Q(1,10**9)):
    best, stack = Q(0),[matrix]
    count = 0
    while stack:
        a = stack.pop()
        best = max(best, a[0][0],a[0][-1],a[-1][0],a[-1][-1])
        if max(map(max,a)) <= best+tol:
            continue
        count += 1
        for b in bisect_rows(a):
            stack.extend(bisect_rows(list(zip(*b))))
    return best,best+tol,count


def root(x, upper=False):
    require(x>=0,"negative radicand")
    scale = 10**14
    return Q(isqrt(x.numerator*scale**2//x.denominator)+int(upper),scale)


def cap(n, radius):
    d = 2*n-1
    v = radius**2/(2*d)
    require(0<v<1,"cap radius range")
    lo,hi = v-v*v/3,v-v*v/3+2*v**3/45
    def values(t):
        remain = Q(0)
        a = []
        for k in range(d+1,0,-1):
            remain += comb(d+1,k)*t**k*(1-t)**(d+1-k)
            a.append(remain)
        require(sum(a)==(d+1)*t,"cap trace")
        return a[::-1]
    return values(lo)[0],values(hi)


def bounds(n, radius, s_lo, s, g, s1):
    small,z = cap(n,radius)
    a,b,c = z[:3]
    v = a*s+root((a*s)**2+2*a*b*g+4*a*c,True)
    v += 2*b*s1+2*root(b*c,True)+2*sum(z[2:])+4*sum(z)*sum(z[1:])
    return 2*small*s_lo, v


def display(x, up=False, digits=8):
    scale = 10**digits
    sign = -1 if up else 1
    a = sign*(sign*x*scale//1)
    return str(a//scale)+'.'+str(a%scale).zfill(digits)


def continuum(n, radius, slo, s, g, s1, start=Q(0)):
    d = 2*n-1
    x = radius*radius/2
    a = Q(d+1,2*d)
    b,c = a*x/2,a*x*x/6
    tail = c/(1-x/4)
    a0 = (1-(1-start**2/(2*d))**(d+1))/start**2 if start else a
    v = a0*s+root((a0*s)**2+2*a0*b*g+4*a0*c,True)
    v += 2*b*s1+2*root(b*c,True)+2*tail+4*radius**2*a*(b+tail)
    return 2*a*(1-x/(3*d)-x/2)*slo, v


def check_polynomial(n, states, ratio=2):
    """Direct evaluation on z_i=ratio^i, as integers (small n), or modulo p."""
    p = 1000000007 if n>8 else None
    z = [ratio**i for i in range(1,n+1)]
    def reduce_int(x):
        return x % p if p else x
    def pf(indices):
        if not indices:
            return Q(1),Q(0)
        i,*rest = indices
        a = b = Q(0)
        for k,j in enumerate(rest):
            c,d = pf(rest[:k]+rest[k+1:])
            h = (z[j]-z[i])*(-1)**k
            m = Q(z[i]**2*z[j]**2-1,h)
            a += m*c
            b += m*d+h*c
        return a,b
    jac = 1
    for i,j in combinations(z,2):
        jac *= (j-i)**2
    expected = [x*jac for x in pf(list(range(n)))]
    pw = [ratio**i for i in range(2*n)]
    diff = [[reduce_int(b-a) for b in pw] for a in pw]
    for state,e in zip(states,expected):
        require(e.denominator==1, "uncancelled pole")
        value = 0
        for degree,g in state.items():
            total = 0
            for mask,c in g.items():
                exps = list(bits(mask))
                require(len(exps)==n and sum(exps)==degree,"bad exponents")
                v = c
                for i,j in combinations(exps,2):
                    v *= diff[i][j]
                total += v
            value += ratio**degree*total
        require(reduce_int(value-e.numerator)==0,"Pfaffian evaluation")


def check_replica(factor=1):
    # Rank two position measurement (3 real effects that sum to the identity).
    effects = [(Q(1,2),0,0),(Q(1,4),Q(1,4),Q(1,4)),(Q(1,4),-Q(1,4),Q(3,4))]
    feature = [(Q(1,3),Q(1,5)),(Q(1,2),0),(0,Q(2,3))]
    ind = anti = energy = Q(0)
    for (a,b,c),x in zip(effects,feature):
        for (d,e,f),y in zip(effects,feature):
            kernel = sum(u*v for u,v in zip(x,y))
            ind += kernel*(a+c)*(d+f)/4
            anti += kernel*(a*f+c*d-2*b*e)/2
    for k in range(2):
        u = sum(x[k]*(a-c)/2 for (a,b,c),x in zip(effects,feature))
        v = sum(x[k]*b for (a,b,c),x in zip(effects,feature))
        energy += u*u+v*v
    require(ind>anti>0 and ind-anti==factor*energy,"replica identity")


def check_distinct(sign=-1):
    values = [2,3,5,7]
    def p(k):
        return sum(x**k for x in values)
    value = p(1)*p(2)*p(3)+sign*(p(3)**2+p(4)*p(2)+p(5)*p(1))+2*p(6)
    actual = sum(x*y**2*z**3 for x in values for y in values for z in values
                 if len({x,y,z}) == 3)
    require(value==actual, "factorial moment identity")


def check_lap(freq=2):
    # Unit-sphere l=2 harmonic t(1-t) exp(2i phi).
    require(lap({(1,freq):1},2)=={(1,2):-6},"spherical Laplacian")


def rejects(label, f):
    try:
        f()
    except ValueError as e:
        print("REJECT",label,"-",str(e))
        return
    raise ValueError("mutation accepted: "+label)


def pole(data):
    require(symbols(data)[0][0][0]==Q(13213225,2092056121),"north pole density")


def controls():
    check_replica()
    check_distinct()
    check_lap()
    four = tuple(fuse_step(4,s) for s in seeds())
    check_polynomial(4,four,3)
    pole(density(4,four))
    print("PASS small identities and independent four-electron checks")
    rejects("exchange factor x2",lambda:check_replica(2))
    rejects("coincidence subtraction sign",lambda:check_distinct(1))
    rejects("deleted angular frequency",lambda:check_lap(0))
    bad = seeds()
    bad[1][3][6] = 3
    rejects("cubic coefficient sign",lambda:check_polynomial(2,bad))
    altered = tuple(fuse_step(4,s) for s in seeds())
    g = altered[0][min(altered[0])]
    g[next(iter(g))] += 1
    rejects("perturbed fusion coefficient",lambda:check_polynomial(4,altered,3))
    m,ns,b = density(4,four)
    rejects("missing orbital scale",lambda:pole((m,ns,1)))
    m[1][0][0] = 1
    rejects("forbidden channel harmonic",lambda:symbols((m,ns,b)))


def main():
    print("PC-5228 | Partial Result | exact integer and rational checks")
    controls()
    print("Four equatorial holes, F=2N-1. S, G and S1 use the unit sphere.")
    st = seeds()
    last = last_fixed = Q(1)
    for n in (2,4,6,8,10,12):
        if n>2:
            st = tuple(fuse_step(n,s) for s in st)
        check_polynomial(n,st)
        sizes = [sum(map(len,s.values())) for s in st]
        print("N =",n,"| Slaters",*sizes,"| Pfaffian check",("integer" if n<=8 else "mod 1000000007"))
        mat,gmat,shift = symbols(density(n,st))
        l,u,_ = maximum(mat,Q(1,10**11))
        g = maximum(gmat,Q(1,10**6))[1]
        s1 = root(maximum(shift,Q(1,10**6))[1],True)
        slo,s = root(l),root(u,True)
        print("  S in",display(slo),display(s,True),"| G <=",display(g,True),"| S1 <=",display(s1,True))
        lo1,hi1 = continuum(n,Q(1,5),slo,s,g,s1)
        lo2,hi2 = continuum(n,Q(1,4),slo,s,g,s1,Q(1,5))
        lo,hi = min(lo1,lo2),max(hi1,hi2)
        print("  D(r)/r^2 in",display(lo),display(hi,True),"for 0 < r <= 1/4")
        require(0<lo<=hi<last,"continuum separation")
        last = lo
        lo,hi = bounds(n,Q(1,4),slo,s,g,s1)
        print("  D(1/4) in",display(lo),display(hi,True))
        require(0<lo<=hi<last_fixed,"fixed radius separation")
        last_fixed = lo
    print("PASS strict decrease across six sizes for the supremum over centers and probe contractions")
    print("No thermodynamic extrapolation is checked.")


if __name__=="__main__":
    main()

"""PC-3598. Deterministic finite checks for proof.md. No external inputs."""
from fractions import Fraction as F
from itertools import combinations, permutations
from math import comb, factorial, prod


def check(test, tag):
    if not test:
        raise AssertionError(tag)


def inversions(a):
    return (-1) ** sum(i > j for i, j in combinations(a, 2))


def colours(N, n):
    for B in combinations(range(N), n):
        A = tuple(i for i in range(N) if i not in B)
        yield A, B, inversions(A+B)


def f(x, holes):
    return prod(x-w for w in holes)


def gram(k, u, v, extra=0):
    return ((k+1)*u+k*v, k*u+(k+1)*v, k*(u+v)**2+u*u+v*v+extra)


def jet(z, n, k, r, holes=(), eta=0, covariance=True, alternating=True):
    """Full unreduced split OPE. Multiply square-free pair jets including powers."""
    alpha, beta, gamma = r
    answer = 0
    for A, B, sign in colours(len(z), n):
        bit = {i: 1 << j for j, i in enumerate(B)}
        p = [1] + [0]*((1 << n)-1)
        def multiply(c, x=0, y=0, cx=0, cy=0, cxy=0):
            for mask in range(len(p)-1, -1, -1):
                val = p[mask]*c
                if mask & x:
                    val += p[mask ^ x]*cx
                if mask & y:
                    val += p[mask ^ y]*cy
                if mask & x and mask & y:
                    val += p[mask ^ x ^ y]*cxy
                p[mask] = val
        for i, j in combinations(range(len(z)), 2):
            d, x, y = z[i]-z[j], bit.get(i, 0), bit.get(j, 0)
            e = k + (bool(x) == bool(y))
            l = (beta if y else alpha) if x else 0
            t = -(beta if x else alpha) if y else 0
            mixed = l*t + (gamma if x and y and covariance else 0)
            multiply(d**e, x, y, l*d**(e-1), t*d**(e-1), mixed*d**(e-2))
        for i in B:
            for w in holes:
                multiply(z[i]-w, bit[i], cx=eta)
        answer += (sign if alternating else 1)*p[-1]
    return answer


def normal(z, n, k, alpha, h, holes=(), perm=False):
    """Reduced matching formula or independent opposite-colour permanent."""
    idx = tuple(range(len(z)))
    inv = {(i,j): F(1,z[i]-z[j]) for i in idx for j in idx if i != j}
    S = [sum(inv[i,j] for j in idx if j != i) for i in idx]
    def vand(L):
        return prod(z[i]-z[j] for i,j in combinations(L,2))
    def match(L):
        if not L:
            return 1
        i, R = L[0], L[1:]
        return alpha*S[i]*match(R) + sum(
            h*inv[i,j]**2*match(R[:s]+R[s+1:]) for s,j in enumerate(R))
    result = 0
    for A,B,sign in colours(len(z),n):
        m = (sum(prod(inv[i,j] for i,j in zip(B,p)) for p in permutations(A))
             if perm else match(B))
        result += sign*vand(A)*vand(B)*prod(f(z[i],holes) for i in B)*m
    return vand(idx)**k*result


def rank(rows):
    a = [list(map(F,r)) for r in rows]
    d = 0
    for j in range(len(a[0])):
        p = next((i for i in range(d,len(a)) if a[i][j]), None)
        if p is None:
            continue
        a[d],a[p] = a[p],a[d]
        for i in range(d+1,len(a)):
            t = a[i][j]/a[d][j]
            a[i] = [x-t*y for x,y in zip(a[i],a[d])]
        d += 1
    return d


def test_jets():
    count = 0
    for k,n,holes in [(2,1,()),(2,2,()),(2,3,()),(4,3,()),(2,2,(2,2,7)),
                      (2,3,(9,)),(4,2,(0,1)),(2,4,())]:
        z = [i*i+2*i for i in range(2*n+len(holes))]
        for u,v in [(0,1),(1,0),(1,-1),(k,-k-1),(2,-3),(F(2,3),F(-1,5))]:
            r = gram(k,u,v)
            a,b,c = r
            h = c-(b-a)**2
            check(k*h == a*a-(2*k+1)*u*u,'minimal-plane identity')
            direct = jet(z,n,k,r,holes,v)
            check(direct == normal(z,n,k,a,h,holes),'split jet reduction')
            check(bool(direct) == bool(a or n%2 == 0),'even endpoint test point')
            count += 1
        # C has length squared k, orthogonal to the two unit vectors.
        check(jet(z,n,k,(k,k,k),holes,0) ==
              jet(z,n,k,gram(k,0,1),holes,1),'common factor = left')
        # At a hole position an electron coordinate may equal w.
        check(jet(z,n,k,(k,k,k),holes,7) ==
              jet(z,n,k,(k,k,k),holes,0),'hole derivative removal')
    print('Raw pair jets vs matching formula:',count,'cases, k=2,4; common factor and hole checks pass')


def test_gaffnian():
    for n in range(1,6):
        z = [i*i+3*i+1 for i in range(2*n)]
        p = normal(z,n,2,1,0,perm=True)
        check(p and p == normal(z,n,2,1,-3),'paired formula')
        if n <= 4:
            # R(u)=jet with alpha=1 has degree <= n. Interpolate R(+/- sqrt(7/5))
            # by its even and odd parts, using integer directions (rescaled by 2).
            def raw(u):
                return F(jet(z,n,2,gram(2,2*u,1-3*u)),2**n)
            # Evaluate the Lagrange bases in Q[X]/(X^2-7/5).
            a = b = 0
            for i in range(n+1):
                u,v = raw(i),0
                for j in range(n+1):
                    if i != j:
                        u,v = (F(7,5)*v-j*u)/(i-j),(u-j*v)/(i-j)
                a,b = a+u,b+v
            check((a,b) == (p,0),'algebraic direction')
    print('Gaffnian permanent: N=2,4,6,8,10; both irrational split jets through N=8 pass')


def test_rank():
    dims = []
    for n in range(2,7):
        d = n//2
        rows = []
        for s in range(d+1):
            z = [(i+1)**(2+s)+i for i in range(2*n)]
            rows.append([normal(z,n,2,1,t) for t in range(-3,-3+d+1)])
        dims.append(rank(rows))
        check(dims[-1] == d+1,'evaluation rank')
    print('Ranks for n=2..6 at distinct parameter values:', *dims)


def predicted_cluster(k,n,holes,j,t,centers,local=3):
    groups = [(1,2)]*j+[(1,1)]*(n-2*j)+[(1,0)]*(len(holes)+j)
    out = (-local*2**(k-1)*(t+3))**j*2**(n-2*j)
    for s,(a,b) in enumerate(groups):
        out *= f(centers[s],holes)**b
        for l,(c,d) in enumerate(groups[:s]):
            out *= (-1)**(d*a)*(centers[l]-centers[s])**(k*(a+b)*(c+d)+a*c+b*d)
    return out


def cluster(k,n,holes,j,direction):
    # Evaluate the entire undivided integer jet on a one-variable line.
    # Recover the leading coefficient and test every lower order by
    # interpolation up to the full degree bound.
    N = 2*n+len(holes)
    degree = k*comb(N,2)+comb(n,2)+comb(N-n,2)-n+n*len(holes)
    low = j*(3*k-1)+(n-2*j)*(k-1)
    centers = [7+(3*degree+17)*s for s in range(n+len(holes))]
    sizes = [3]*j+[2]*(n-2*j)+[1]*(len(holes)+j)
    def value(x):
        z = [c+x*i for c,size in zip(centers,sizes) for i in range(size)]
        return jet(z,n,k,direction,holes,1)
    vals = [value(i) for i in range(degree+1)]
    # Forward differences give sum Delta^l P(0) * binom(x,l).
    basis, coeffs = [F(1)],[F(0)]*(low+1)
    for l in range(degree+1):
        for d,c in enumerate(basis):
            coeffs[d] += c*vals[0]
        vals = [b-a for a,b in zip(vals,vals[1:])]
        basis = [((basis[d-1] if d else 0)-l*(basis[d] if d<len(basis) else 0))/(l+1)
                 for d in range(min(low+1,len(basis)+1))]
    check(not any(coeffs[:-1]),'orders below cluster bound')
    return coeffs[-1],centers


def test_clusters():
    count = 0
    for n,holes in [(2,()),(3,(0,)),(4,())]:
        for j in range(1+n//2):
            a,centers = cluster(2,n,holes,j,(2,3,3))
            b = 2**n*predicted_cluster(2,n,holes,j,F(1,2),centers)
            check(a == b and a,'interpolated cluster coefficient')
            count += 1
    print('Cluster coefficients and all lower orders from integer jets:',count,'pass')


def factor_product(N, powers):
    # Sparse exponents in N electron variables plus one moving coordinate.
    P = {(0,)*(N+1):1}
    for (i,j), power in powers.items():
        for _ in range(power):
            Q = {}
            for m,c in P.items():
                for l,sign in ((i,1),(j,-1)):
                    v = m[:l]+(m[l]+1,)+m[l+1:]
                    Q[v] = Q.get(v,0)+sign*c
            P = {m:c for m,c in Q.items() if c}
    return P


def slaters(N,t,permanent=False):
    # n=2, k=2. Expand a fixed colouring, then alternate by sorting.
    # Quotient by the same internal factorials for every term.
    a,b = N-2,N-1
    powers = {(i,j):2+((i<a)==(j<a)) for i,j in combinations(range(N),2)}
    if N == 5:
        powers[a,N] = powers[b,N] = 1
    terms = [(1,((a,i),(b,j))) for i in range(N) if i!=a
             for j in range(N) if j!=b]+[(t,((a,b),(a,b)))]
    if permanent:
        terms = [(1,((a,i),(b,j))) for i,j in permutations(range(2))]
    P = {}
    for c,edges in terms:
        q = powers.copy()
        for i,j in edges:
            if i>j:
                i,j,c = j,i,-c
            q[i,j] -= 1
        for m,v in factor_product(N,q).items():
            if len(set(m[:N])) != N:
                continue
            key = tuple(sorted(m[:N]))+(m[-1],)
            P[key] = P.get(key,0)+inversions(m[:N])*v*c
    return {m:c//(2*factorial(a)) if isinstance(c,int) and c%(2*factorial(a))==0
            else F(c,2*factorial(a)) for m,c in P.items() if c}


def two_hole_expansion():
    """N=6, n=2. Keep only increasing A exponents after expanding Delta_A^3 C.
    C is the product of squared cross differences. Write a,b for B sites.
    In d=a-b, the B polynomial before f is
    d^3 C_ab/4 + d^2 (C_b-C_a)/2 + (t-1)d C.
    Keep the two coefficients in t separately and alternate at the end.
    """
    powers = {(i,j):3 for i,j in combinations(range(4),2)}
    powers.update({(i,j):2 for i in range(4) for j in (4,5)})
    base = factor_product(6,powers)
    table = {}
    for m,c in base.items():
        if not m[0]<m[1]<m[2]<m[3]:
            continue
        x,y = m[4:6]
        for a,b,d,p,q in ((x-1,y-1,3,x*y,0),(x,y-1,2,2*y,0),
                          (x-1,y,2,-2*x,0),(x,y,1,-4,4)):
            if not (p or q):
                continue
            for l in range(d+1):
                key = m[:4]+(a+d-l,b+l)
                u = c*comb(d,l)*(-1)**l
                v,w = table.get(key,(0,0))
                table[key] = v+u*p,w+u*q
    return table


def two_hole_slater(table,t,center):
    out = {}
    for e,(p,q) in table.items():
        if e[4] >= e[5] or (p == 0 and q == 0):
            continue
        for i,j,s in ((1,1,1),(0,1,-1),(1,0,-1),(0,0,1)):
            m = e[:4]+(e[4]+center+i,e[5]+center+j)
            if len(set(m)) != 6:
                continue
            key = tuple(sorted(m))+(2-i-j,)
            out[key] = out.get(key,0)+s*inversions(m)*F(p+q*t,4)
    return {m:v for m,v in out.items() if v}


def test_two_holes():
    table = two_hole_expansion()
    z = (1,3,4,8,12,19)
    dets = {}
    for t,lo in ((F(1,2),221),(F(2,9),216),(-3,148)):
        phases = []
        for center in (0,1):
            P = two_hole_slater(table,t,center)
            weights = [0]*3
            vals = [0]*3
            for m,c in P.items():
                check(sum(m)==37+2*center,'two-hole degree')
                weights[m[-1]] += c*c*prod(factorial(i) for i in m[:-1])
                if m[:-1] not in dets:
                    dets[m[:-1]] = sum(inversions(p)*prod(x**j for x,j in zip(z,p))
                                       for p in permutations(m[:-1]))
                vals[m[-1]] += c*dets[m[:-1]]
            for w in (0,2,3):
                holes = (w,0) if center else (w,)
                check(sum(v*w**p for p,v in enumerate(vals)) == normal(z,2,2,1,t,holes),
                      'two-hole Slater evaluation')
            phases.append(F(-sum(j*w for j,w in enumerate(weights)),sum(weights)))
        check(lo < 1000*(phases[1]-phases[0]) < lo+1,'two-hole interval')
        print('N=6, radius 1, t=%s, (Berry_center-Berry_infinity)/(2*pi)=%s' %
              (t,phases[1]-phases[0]))


def test_slater():
    check(slaters(4,-3) == slaters(4,0,True),'all Gaffnian coefficients N=4')
    print('N=4 entire Slater expansion equals the paired polynomial at t=-3')
    z = [0,1,3,6,10]
    results = []
    for t in (F(1,2),F(2,9),-3):
        P = slaters(5,t)
        weights = [0]*3
        val = 0
        for m,c in P.items():
            check(sum(m)==24,'homogeneity')
            weights[m[-1]] += c*c*prod(factorial(i) for i in m[:-1])
            det = sum(inversions(p)*prod(x**j for x,j in zip(z,p))
                      for p in permutations(m[:-1]))
            val += c*det*2**m[-1]
        check(val == normal(z,2,2,1,t,(2,)),'Slater evaluation')
        berry = F(-sum(j*w for j,w in enumerate(weights)),sum(weights))
        check(-2 < berry < 0,'Berry range')
        results.append(berry)
        print('N=5 B hole, radius 1 in Gaussian units, t=%s, Berry/(2*pi)=%s'%(t,berry))
    check(results == [F(-8622316,14422109),F(-13761437,23436313),F(-202892,483439)],
          'one-hole table')
    return results


def electrostatics(k,shift=0,wrong_core=False,wrong_braid=False):
    q = 2*k+1
    # Columns of K^{-1}; densities measured in units d^2x/pi.
    K = ((k+1,k),(k,k+1))
    y = (F(-k,q),F(k+1,q)+shift)
    times = lambda p: tuple(sum(a*b for a,b in zip(row,p)) for row in K)
    check(times(y)==(0,1),'hole dual')
    b = F(1,12)
    R2 = (q+b)/2
    r2 = (k+1+int(wrong_core))*b
    mix = (F(1,q),)*2
    core = (F(1,k+1),0)
    check(times(mix)==(1,1) and times(core)==(1,F(k,k+1)),'potential')
    check(tuple((R2-r2)*i+r2*j for i,j in zip(mix,core)) ==
          ((1+b)/2,(1-b)/2),'component masses')
    check(tuple(r2*(i-j) for i,j in zip(mix,core)) == tuple(b*x for x in y),
          'missing measure')
    check(sum(y) == F(1,q),'charge')
    # For a moving packet, d/d(log r) of the pair term, then -1/2.
    check(F(-1,2)*(-2+int(wrong_braid))*y[1]==F(k+1,q),'mutual coefficient')


def controls(results):
    z = (0,1,4,9,16,25)
    target = normal(z,3,2,1,F(1,2))*8
    r = (2,3,3)
    seen = []
    def reject(label,fn):
        try:
            fn()
        except AssertionError as e:
            check(str(e) == label,'unexpected control failure')
            seen.append(label)
            print('REJECT',label)
            return
        raise AssertionError('undetected mutation '+label)
    reject('omit current covariance',lambda:check(jet(z,3,2,r,covariance=False)==target,
                                                   'omit current covariance'))
    reject('unsigned shuffle',lambda:check(jet(z,3,2,r,alternating=False)==target,
                                           'unsigned shuffle'))
    reject('omit d squared',lambda:check(normal(z,3,2,2,3)==target,'omit d squared'))
    reject('wrong Gaffnian sign',lambda:check(normal(z,3,2,1,3)==normal(z,3,2,1,0,perm=True),
                                              'wrong Gaffnian sign'))
    c = [7,41,75]
    reject('triple constant',lambda:check(predicted_cluster(2,3,(),1,0,c,2)==
                                          predicted_cluster(2,3,(),1,0,c),'triple constant'))
    reject('hole dual',lambda:electrostatics(2,shift=1))
    reject('component masses',lambda:electrostatics(2,wrong_core=True))
    reject('mutual coefficient',lambda:electrostatics(2,wrong_braid=True))
    reject('equate finite Berry phases',lambda:check(results[0]==results[2],
                                                     'equate finite Berry phases'))
    check(len(seen)==9,'control count')


if __name__ == '__main__':
    print('PC-3598 | Partial Result | exact finite checks')
    test_jets()
    test_gaffnian()
    test_rank()
    test_clusters()
    values = test_slater()
    test_two_holes()
    for k in range(2,22,2):
        electrostatics(k)
    print('Equilibrium masses, potentials and response constants: k=2,4,...,20 pass')
    controls(values)
    print('PASS | 9 negative controls rejected | asymptotic proofs are in proof.md')

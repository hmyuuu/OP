"""Exact algebra checks for PC-9085. No data files, floats, network or subprocesses."""
from fractions import Fraction as Q
from itertools import product
from math import factorial, prod

CHANNELS = ((0, 0), (0, 2), (1, 1), (2, 0), (2, 2))
AX = range(3)
IND = tuple(product(AX, repeat=4))
ZERO = (Q(0),) * 81


class Mismatch(Exception):
    pass


def check(ok, what):
    if not ok:
        raise Mismatch(what)


def eye(n, i):
    return tuple(Q(j == i) for j in range(n))


def combine(coeffs, vectors):
    return tuple(sum(c*x for c, x in zip(coeffs, col)) for col in zip(*vectors))


def minus(a, b):
    return combine((1, -1), (a, b))


def at(t, i, j, k, l):
    return t[27*i + 9*j + 3*k + l]


def cross(t, sign=True):
    return tuple(at(t, i, l, k, j)*(-1 if sign and (j == 2) != (l == 2) else 1)
                 for i, j, k, l in IND)


def slots(t):
    return tuple(at(t, *idx) for idx in ((0,0,1,1), (0,1,0,1), (0,1,1,0),
                                         (2,2,0,0), (2,0,2,0), (2,0,0,2), (2,2,2,2)))


def inverse(difference):
    x, y, z, h, j, k, l = slots(difference)
    b = (k-z)/4
    e = (k+z-2*y)/4
    return ((h+x)/2-b, b, y+e, (h-x)/2-e, e)


def amplitudes(w, mutation=''):
    a, b, c, d, e = w
    t = 2*(d+e)
    return (9*a+6*b+6*c+t, t+6*b, 2*(d+e if mutation == 'spin' else d-e),
            t+6*c, t)


def reconstruct(delta):
    return amplitudes(inverse(delta))


def elimination(matrix):
    a = [list(map(Q, row)) for row in matrix]
    pivots = []
    n = len(a)
    for j in range(len(a[0])):
        r = len(pivots)
        i = next((i for i in range(r, n) if a[i][j]), None)
        if i is None:
            continue
        a[i], a[r] = a[r], a[i]
        c = a[r][j]
        a[r] = [x/c for x in a[r]]
        for k in range(n):
            if k != r and a[k][j]:
                a[k] = minus(a[k], [a[k][j]*v for v in a[r]])
        pivots.append(j)
    return a, pivots


def is_psd(t):
    a = [list(t[9*i:9*i+9]) for i in range(9)]
    if any(a[i][j] != a[j][i] for i in range(9) for j in range(i)):
        return False
    while a:
        p = a[0][0]
        if p < 0 or (not p and any(a[0])):
            return False
        a = [[a[i][j] - (a[i][0]*a[0][j]/p if p else 0)
              for j in range(1, len(a))] for i in range(1, len(a))]
    return True


def pairs(i, j, k, l):
    return (Q(i == j and k == l), Q(i == k and j == l), Q(i == l and j == k))


PAIR = tuple(zip(*(pairs(*idx) for idx in IND)))


def test_tensors(mutation=''):
    # Project a full pair tensor with the three SO(3) projectors, by traces.
    p0 = combine((Q(1,3), 0, 0), PAIR)
    p1 = combine((0, Q(1,2), Q(-1,2)), PAIR)
    p2 = minus(PAIR[1], combine((1, 1), (p0, p1)))
    coeff = [[sum(a*b for a,b in zip(p, v))/(2*s+1) for v in PAIR]
             for s,p in enumerate((p0,p1,p2))]
    # Contractions of the flavor deltas with charged Cartesian vectors.
    # The bilinear dot of (1, i*a, 0) with (1, i*b, 0) is 1-a*b.
    def charge(seq):
        return tuple(Q((1-seq[i]*seq[j])*(1-seq[k]*seq[l]),4)
                     for i,j,k,l in ((0,1,2,3),(0,2,1,3),(0,3,1,2)))
    cp, fp = charge((1,-1,-1,1)), charge((1,1,-1,-1))
    check((cp, fp) == ((1,1,0),(0,1,1)), 'charge')
    rows, transverse = [], []
    for col in range(5):
        w = eye(5, col)
        a,b,c,d,e = w
        mat = ((a,b,b),(c,d,e),(c,e,d))
        def project(v, u):
            return sum(v[r]*mat[r][s]*u[s] for r,s in product(AX, repeat=2))
        eig = tuple(project(coeff[s], coeff[i]) for s,i in CHANNELS)
        check(eig == amplitudes(w, mutation), 'projectors')
        check(all(not project(coeff[s],coeff[i]) for s,i in product(AX,repeat=2)
                  if (s+i)%2), 'Bose')
        C,F = [tuple(project(pairs(*idx), u) for idx in IND) for u in (cp,fp)]
        check(cross(cross(F)) == F, 'involution')
        delta = minus(C, cross(F, mutation != 'sign'))
        check(inverse(delta) == w, 'crossing')
        x,y,z,h,j,k,l = slots(delta)
        check(j == y and l == x+y+z, 'slot nulls')
        v = (Q(-1,2),0,0,0,Q(-1,2),0,0,0,Q(1))
        u = (0,1,0,1,0,0,0,0,0)  # sqrt(2) times the normalized vector
        def form(vec):
            return sum(a*b for a,b in zip(delta, outer(vec)))
        check(2*form(v)==eig[3]-eig[1]-4*eig[4] and
              3*form(u)==2*(eig[3]-eig[1]), 'quadratic tests')
        rows.append(delta)
        transverse.append([v for idx,v in zip(IND,delta) if max(idx)<2])
    check(len(elimination(rows)[1]) == 5, 'rank')
    check(len(elimination(transverse)[1]) == 3, 'transverse rank')


# Polynomials in the inverse pole position r, constant first.
def mul(a, b):
    t = [Q(0)]*(len(a)+len(b)-1)
    for i,x in enumerate(a):
        for j,y in enumerate(b):
            t[i+j] += x*y
    return t


def prodpol(factors):
    p = [Q(1)]
    for f in factors:
        p = mul(p, f)
    return p


def ev(poly, r):
    v = Q(0)
    for a in reversed(poly):
        v = v*r+a
    return v


def cheb(n, q):
    a, b = [Q(1)], [-1, 2/q]
    for i in range(n):
        new = mul([-2,4/q],b)
        for j,x in enumerate(a):
            new[j] -= x
        a, b = b, new
    return [x/ev(a,1) for x in a]


def adaptive(nodes, low, p, degree, measured):
    # From the measured matrices alone compute trace moments and minimize
    # c^T H c subject to sum(c)=1, allowing a singular moment matrix.
    traces = [sum(x[10*i] for i in range(9)) for x in measured]
    h = degree+1
    scale = prod(1-u for u in nodes)*prod(r/(r-1) for r in low)
    poly = prodpol([1,-1/r] for r in low)
    mom = []
    for k in range(2*degree+1):
        # Evaluate partial fractions at 1/u_i. Constant term at r=0
        # determines the coefficient of the node u_0=0.
        coeff = [Q(0)]
        for u in nodes[1:]:
            x = 1/u
            c = scale*x**(p+k)*ev(poly,x)
            for v in nodes[1:]:
                if v!=u:
                    c /= (1-v*x)
            coeff.append(c)
        coeff[0] = -sum(coeff)
        mom.append(sum(v*c for v,c in zip(traces,coeff)))
    mat = [mom[i:i+h]+[-1,0] for i in range(h)] + [[1]*h+[0,1]]
    reduced,piv = elimination(mat)
    check(h+1 not in piv, 'moment program')
    sol = [Q(0)]*(h+1)
    for j,row in zip(piv,reduced):
        sol[j]=row[-1]
    check(sum(sol[:-1])==1 and sol[-1]>=0, 'minimizer')
    return sol[:-1]


def filter_weights(nodes, low, p, T, mutation=''):
    n = len(nodes)
    D = prodpol([1,-u] for u in nodes[1:])
    P = prodpol([r/(r-1), -1/(r-1)] for r in low)
    P = mul(P, mul(T,T))
    factor = ev(D, 1) if mutation != 'scale' else Q(1)
    B = [Q(0)]*p + [factor*x for x in P]
    check(len(B) <= n, 'degree budget')
    B.extend([Q(0)]*(n-len(B)))
    check(ev(B, 1) == ev(D, 1), 'filter normalization')
    A = [sum(D[:i])-sum(B[:i]) for i in range(1,n)] + [Q(0)]
    check(mul(A,[1,-1]) == list(minus(D,B))+[0], 'rational identity')
    basis = [prodpol([1,-u] for i,u in enumerate(nodes) if i != j and u)
             for j in range(n)]
    for row in basis:
        row.extend([Q(0)]*(n-len(row)))
    mat = [list(row)+[a,b] for row,a,b in zip(zip(*basis), A, B)]
    red, piv = elimination(mat)
    check(piv == list(range(n)), 'basis rank')
    la, eta = zip(*[row[n:] for row in red])
    for h in range(p):
        check(sum(c*u**h for c,u in zip(la,nodes)) == 1, 'subtractions')
        check(not sum(c*u**h for c,u in zip(eta,nodes)), 'annihilation')
    for r in low:
        check(not ev(B,r), 'light zeros')
    return la, eta


# Fully crossed artificial scalar exchange plus contact polynomial at forward t=0.
CONTACT = tuple(map(Q,(1, -2, 3, 5, -1)))  # d0,e0,alpha,beta,gamma
POLES = ((Q(1,3),2), (Q(3,4),1), (Q(2),1), (Q(3),3), (Q(5),2))


def fixture(w, same_charge):
    d0,e0,alpha,beta,gamma = CONTACT
    inv = (w, Q(0), 1-w)
    flavor = (1,2) if same_charge else (0,1)
    f = (Q(1),Q(1),2*w-1)
    weights = []
    for p in AX:
        weights.append(sum((d0+alpha*inv[p]+sum(g/(m-inv[p]) for m,g in POLES)
                            if p == q else e0+beta*inv[p]+gamma*inv[q])
                           for q in flavor))
    values = []
    for i,j,k,l in IND:
        s,t,u = pairs(i,j,k,l)
        values.append(weights[0]*s*f[i]*f[k] + weights[1]*t + weights[2]*u*f[i]*f[j])
    return tuple(values)


def pole_vector(m):
    return (Q(1),0,0,0,Q(1),0,0,0,2*m-1)


def outer(v):
    return tuple(x*y for x in v for y in v)


def outward(x, up):
    d = 10**7
    return Q(-((-x*d)//1) if up else (x*d)//1, d)


def finite_test(mutation='', degree=0, fit=False):
    p = (3 if mutation == 'degree' else 4)
    low = [1/m for m,g in POLES if m<1]
    if mutation == 'light':
        low = low[1:]
    q = Q(1,2)
    n = p+len(low)+2*degree+1
    nodes = [Q(-i, 2*(n-1)) for i in range(n)]
    measured = [cross(fixture(1-u, True)) for u in nodes]
    T = adaptive(nodes,low,p,degree,measured) if fit else cheb(degree,q)
    la, eta = filter_weights(nodes, low, p, T, mutation)
    check(measured == [fixture(u,False) for u in nodes], 'sample crossing')
    pred = minus(combine(la, measured), measured[0])
    budget = combine(eta, measured)
    actual = minus(fixture(Q(1),False), measured[0])
    d0,e0,alpha,beta,gamma = CONTACT
    exact = amplitudes((d0+alpha+sum(g/(m-1) for m,g in POLES), e0+beta,
                        e0+gamma, d0+sum(g/m for m,g in POLES), e0))
    check(reconstruct(actual) == exact, 'threshold truth')
    # Independent evaluation from just the high poles, including the matrix residues.
    high = [m for m,g in POLES if m>1]
    co = []
    for m,g in POLES:
        if m>1:
            r = 1/m
            f = r**p
            for u in nodes:
                f *= (1-u)/(1-r*u)
            for s in [1/mu for mu,v in POLES if mu<1]:
                f *= (r-s)/(1-s)
            def value(x):
                a,b = Q(1),x
                for i in range(degree):
                    a,b = b,2*x*b-a
                return a
            f *= ev(T,r)**2 if fit else (value(2*r/q-1)/value(2/q-1))**2
            co.append(f*g*r)
    residues = [outer(pole_vector(m)) for m in high]
    check(budget == combine(co,residues), 'high budget')
    err = minus(actual, pred)
    check(err == combine([c*m/(m-1) for c,m in zip(co,high)],residues), 'remainder')
    upper = Q(1)/(1-q) if mutation != 'gap' else Q(3,2)
    check(is_psd(budget) and is_psd(minus(err,budget)), 'lower matrix bound')
    check(is_psd(minus([upper*b for b in budget],err)), 'upper matrix bound')
    if fit and degree>=len(high):
        check(all(ev(T,1/m)==0 for m in high) and budget==ZERO and actual==pred,
              'finite support recovery')
    center = reconstruct(combine((1,(upper+1)/2),(pred,budget)))
    rad = (upper-1)/2*sum(budget[10*i] for i in range(9))
    norm = [sum(map(abs,row)) for row in zip(*(reconstruct(eye(81,i)) for i in range(81)))]
    boxes = [(outward(v-rad*h,False),outward(v+rad*h,True)) for v,h in zip(center,norm)]
    check(all(l <= t <= u for t,(l,u) in zip(exact,boxes)), 'output boxes')
    amp = max(norm)*(sum(abs(v) for v in la)+1+(5*upper-4)*sum(abs(v) for v in eta))
    return exact,boxes,rad,n,amp


def swap(state, i, j):
    a = list(state)
    a[i],a[j] = a[j],a[i]
    return tuple(a)


def colors(mutation=''):
    # Quarks 0,2 and antiquarks 1,3. Apply the full fundamental Fierz rule.
    for n in (3,4,7):
        states = list(product(range(n),repeat=4))
        def A(s):
            return int(s[0]==s[1] and s[2]==s[3])
        def B(s):
            return int(s[0]==s[3] and s[2]==s[1])
        check(sum(A(s)*B(s) for s in states)==n, 'overlap')
        cf = Q(n*n-1,2*n)
        for i,j in ((0,2),(1,3),(0,3),(1,2)):
            like = (i-j)%2==0
            def act(s):
                if like:
                    return (A(swap(s,i,j))-Q(A(s),n))/2
                delta = 0
                if s[i]==s[j]:
                    for k in range(n):
                        a = list(s)
                        a[i]=a[j]=k
                        delta += A(a)
                return (Q(A(s),n)-delta)/2
            direct = sum(act(s) for s in states if A(s))/(n*n)
            exchange = sum(act(s) for s in states if B(s))/(n*n)
            check(not direct, 'color direct')
            expected = cf/n if like or mutation=='color' else -cf/n
            check(expected == exchange, 'color sign')


def spins(mutation=''):
    # Unnormalized triplet-pair states of definite total spin, highest weight.
    states = list(product((0,1), repeat=4))
    out = []
    for s in AX:
        def weight(bits):
            a,b = sum(bits[:2]),sum(bits[2:])
            if s==2:
                return int(a+b==0)
            if s==1:
                return (b-a)*int(a+b==1)
            return (2 if a!=1 else -1)*int(a+b==2)
        norm = sum(weight(t)**2 for t in states)
        def overlap(*pairs):
            u = 0
            for t in states:
                v=t
                for i,j in pairs:
                    v=swap(v,i,j)
                u += weight(t)*weight(v)
            return Q(u,norm)
        check(overlap((0,2),(1,3))==(-1)**s,'pair exchange')
        a = overlap((1,3))
        check(a == overlap((0,2)) == (Q(-1,2),0,1)[s], 'spin swap')
        out.append(a)
        if s!=1:
            for i,j in ((0,2),(1,3),(0,3),(1,2)):
                val = overlap((i,j),(1,3))/2-a/4
                expected = Q(1,2)-a/4 if (i-j)%2==0 else a/4
                if mutation=='Pauli':
                    val += a/4
                check(val==expected,'spin contact')
    return out


def heavy(mutation=''):
    colors(mutation)
    sig = spins(mutation)
    # Prolate integrals after the angular and nu integrals, a_B = 1.
    # r^k integral_1^infinity t^n exp(-rt) dt, divided by exp(-r).
    def term(k,n):
        z = [Q(0)]*(k+1)
        for i in range(n+1):
            z[k-i-1] = Q(factorial(n),factorial(n-i))
        return z
    S = list(combine((Q(1,2), Q(-1,6)), (term(3,2),term(3,0))))
    H = term(2,1)
    check(S == [1,1,Q(1,3),0] and H == [1,1,0], 'overlap polynomials')
    def integrate(p,n):
        return sum(x*Q(factorial(i+n),2**(i+n+1)) for i,x in enumerate(p))
    A = 4*integrate(mul(S,S),1)
    B = 4*integrate(mul(S,H),2)
    check((A,B)==(Q(25,3),Q(21,2)), 'Coulomb integrals')
    # Independent momentum integral for B/pi via beta(3/2,11/2)/pi.
    check(B == 512*Q(1,2)*Q(factorial(10),4**5*factorial(5)*factorial(6)),
          'Fourier check')
    coef = (1 if mutation=='Fermi' else 2)*(A-B)
    vals = tuple(coef*sig[s]*sig[i] for s,i in CHANNELS)
    check(vals==(Q(-13,12), Q(13,6), 0, Q(13,6), Q(-13,3)), 'Coulomb result')
    capture = 4*integrate(S,2)
    check(capture==Q(7,2), 'delta integral')
    def ss(s):
        u = sig[s]
        return Q(-4,3)*(Q(1,2)-u/4-capture*u/4)
    corr = ss(0)+ss(2)/2
    if mutation=='Breit':
        corr = -corr
    check(corr==-1 and corr/vals[4]==Q(3,13),'hyperfine result')
    return vals


def decimal7(x):
    n = abs(x)*10**7
    check(n.denominator == 1, 'format rounding')
    a,b = divmod(n.numerator,10**7)
    return ('-' if x<0 else '') + f'{a}.{b:07d}'


def main():
    test_tensors()
    print('PC-9085 | exact rational checks | channel order 00 02 11 20 22 (S,I)')
    print('PASS  Cartesian projectors, Bose zeros, charge contractions, crossing, inverse')
    print('PASS  ranks: transverse 3, with longitudinal 5, both quadratic identities')
    rough = finite_test()
    truth, boxes, rad, n, amp = finite_test(degree=4)
    check(rad*10000<rough[2], 'improvement on fixture')
    print('PASS  synthetic crossed example only (dimensionless amplitudes, no QCD data)')
    print('PASS  polynomial identity, subtractions, light zeros, high residues, PSD bounds')
    print(f'      {n} exact same-charge samples, p=4, two light poles, q=1/2, Chebyshev degree 4')
    for (s,i), value,(lo,hi) in zip(CHANNELS,truth,boxes):
        print(f'      {s}{i}  [{decimal7(lo)}, {decimal7(hi)}] contains {value}')
    print('      sufficient noise allowance per unit uniform sample error, rounded up:', -((-amp)//1))
    _,_,two,_,_ = finite_test(degree=2,fit=True)
    check(0<two<=finite_test(degree=2)[2], 'adaptive improvement')
    _,_,three,samples,_ = finite_test(degree=3,fit=True)
    check(three==0 and finite_test(degree=4,fit=True)[2]==0, 'adaptive radius')
    print(f'PASS  adaptive filter recovers all five exactly with {samples} exact samples on this fixture')
    values = heavy()
    print('PASS  Fierz examples, triplet swaps, Coulomb and contact integrals')
    print('      Coulomb model in Bohr radii:', ' '.join(map(str,values)))
    print('      I=2 spin combination / (Bohr radius * kappa^2): -1 at Breit order')
    mutations = [
        (test_tensors,'sign','crossing'), (test_tensors,'spin','projectors'),
        (finite_test,'scale','filter normalization'), (finite_test,'degree','high budget'),
        (finite_test,'light','high budget'), (finite_test,'gap','upper matrix bound'),
        (heavy,'color','color sign'), (heavy,'Pauli','spin contact'),
        (heavy,'Fermi','Coulomb result'), (heavy,'Breit','hyperfine result')]
    for test,mutation,expected in mutations:
        try:
            test(mutation)
        except Mismatch as exc:
            check(str(exc) == expected, 'unexpected failure: '+str(exc))
            print(f'REJECT  {mutation} mutation -> {exc}')
        else:
            raise Mismatch('mutation survived: '+mutation)
    print(f'PASS  {len(mutations)} negative controls rejected as expected')
    print('PASS  algebra and fixtures only, continuum inputs and EFT matching remain external')


if __name__=='__main__':
    main()

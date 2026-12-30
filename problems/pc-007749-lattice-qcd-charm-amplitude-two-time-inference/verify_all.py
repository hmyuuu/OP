"""Standalone certificates for PC-007749. Python >=3.9. No file or network inputs."""
from fractions import Fraction as Q
from math import comb, isqrt


class Rejected(Exception):
    pass


def check(ok, reason):
    if not ok:
        raise Rejected(reason)


# Closed rational intervals. Round OUT after arithmetic to bound integer sizes.
S = 10**46


def floor(x):
    return x.numerator // x.denominator


def down(x):
    return Q(floor(x*S), S)


def up(x):
    return -down(-x)


def as_iv(x):
    return x if isinstance(x, IV) else IV(x)


class IV:
    def __init__(self, lo, hi=None):
        lo, hi = Q(lo), Q(lo if hi is None else hi)
        check(lo <= hi, 'interval order')
        self.lo, self.hi = down(lo), up(hi)

    def __add__(self, b):
        b = as_iv(b)
        return IV(self.lo+b.lo, self.hi+b.hi)

    __radd__ = __add__

    def __neg__(self):
        return IV(-self.hi, -self.lo)

    def __sub__(self, b):
        return self + (-as_iv(b))

    def __rsub__(self, b):
        return -self+b

    def __mul__(self, b):
        b = as_iv(b)
        v = [x*y for x in (self.lo,self.hi) for y in (b.lo,b.hi)]
        return IV(min(v), max(v))

    __rmul__ = __mul__

    def __truediv__(self, b):
        b = as_iv(b)
        check(b.lo*b.hi > 0, 'division by possible zero')
        return self * IV(1/b.hi, 1/b.lo)

    def __rtruediv__(self, b):
        return as_iv(b)/self

    def __pow__(self, n):
        check(isinstance(n,int) and n >= 0, 'power')
        a, x = IV(1), self
        while n:
            if n%2:
                a = a*x
            n //= 2
            if n:
                x = x*x
        return a

    def sqrt(self):
        check(self.lo >= 0, 'negative radicand')
        return IV(Q(isqrt(floor(self.lo*S*S)), S),
                  Q(isqrt(floor(self.hi*S*S))+1, S))

    def fmt(self, d=8):
        m = 10**d
        def dec(n):
            return ('-' if n < 0 else '')+str(abs(n)//m)+'.'+str(abs(n)%m).zfill(d)
        return '['+dec(floor(m*self.lo))+','+dec(-floor(-m*self.hi))+']'


def exp_neg(x):
    check(Q(0) <= x <= 3, 'exp domain')
    term = s = Q(1)
    for j in range(1,81):
        term *= x/j
        s += term
    return 1/IV(s, s+term*x/81/(1-x/82))


# Energies and smoothing widths are exact design inputs in GeV.
a = Q(2,5)
M, W = Q('5.280'), Q('.892')
eta, eps = Q('.030'), Q('.100')
delta, tol = a*(eta+eps), Q(1,10)


def pole(E, gamma, mutation=''):
    t = exp_neg(a*E)
    c = 2*t-1
    b = (1 if mutation == 'transfer scale' else 2)*a*gamma*t
    d = (((1-c)**2+b**2).sqrt() + ((1+c)**2+b**2).sqrt())/2
    h = (d*d-1).sqrt()
    r = d-h
    sn = b/h
    cs = c/d
    check((sn**2+cs**2).lo <= 1 <= (sn**2+cs**2).hi, 'ellipse')
    check(0 < r.lo <= r.hi < 1, 'conformal radius')
    # Cross-check the scale at the center, without using b.
    w = ((1/r-r)*sn)/2
    check((w-2*a*gamma*t).lo <= 0 <= (w-2*a*gamma*t).hi, 'pole width')
    L = sn/(((1-r*r)**2+4*r*r*sn*sn).sqrt())
    check(0 < L.lo and (2*(1+r)*L).hi < Q(5,2), 'tail constant')
    return r, L


def tail(r, s, k):
    check(r.lo > s.hi or s.lo > r.hi, 'distinct radii needed')
    return ((1-s)*r**(k+1)-(1-r)*s**(k+1))/(r-s)


def first_true(test):
    left, right = -1, 1
    while not test(right):
        left, right = right, 2*right
        check(right < 100000, 'depth limit')
    while right-left > 1:
        mid = (left+right)//2
        if test(mid):
            right = mid
        else:
            left = mid
    return right


def depths(mutation='', report=False):
    s, G = pole(M,eps,mutation)
    if report:
        print('B-rest design  a=2/5  M=132/25  W=223/250  eta=3/100  eps=1/10')
        print('normalized tolerance = 1/10, transfer comparison loss =',delta)
        print('intermediate r =', s.fmt(), 'c0 =', G.fmt())
    rows = []
    for q in [8,10,12,14]:
        E = (M*M+W*W-q)/(2*M)
        r,F = pole(E,eta)
        rn,_ = pole(E-1/(2*M),eta)
        check(r.lo > rn.hi, 'wrong bin endpoint')
        def low(N):
            pair = [F*r**(N+1),G*s**(N+1)]
            return IV(max(x.lo for x in pair),max(x.hi for x in pair))-delta
        def high(N):
            return Q(25,4)*tail(r,s,N+1)+delta
        l = first_true(lambda n: low(n).hi < tol)
        u = first_true(lambda n: high(n).hi < tol)
        if mutation == 'depth':
            u -= 1
        check(low(l-1).lo > tol and low(l).hi < tol, 'lower crossing')
        check(high(u-1).lo > tol and high(u).hi < tol, 'upper crossing')
        # Direct positive convolution check of the closed formula at k=7.
        direct = r**7+sum((1-r)*r**i*s**(7-i) for i in range(7))
        diff = direct-tail(r,s,7)
        check(diff.lo <= 0 <= diff.hi, 'convolution')
        rows.append((l,u))
        if report:
            print(f'q2=[{q},{q+1}]  rF={r.fmt()}  {l} <= Nmin <= {u}')
            print(f'  lower({l-1})={low(l-1).fmt()}  upper({u})={high(u).fmt()}')
    return rows


def invisible(width, d, k=12, mutation=''):
    # Signed quadrature on squared nodes. Split all positive nodes in half.
    ys = [d*d]+[Q(j,k)**2 for j in range(1,k+1)]
    check(0 < d < Q(1,k), 'split')
    lam = [Q(1)]
    for y in ys:
        v = Q(-1)
        for t in ys:
            if t != y:
                v *= t/(t-y)
        lam.append(v)
    if mutation == 'node weight':
        lam[-1] += Q(1,10**20)
    xs = [Q(0)]
    ell = [lam[0]]
    for j,x in enumerate([d]+[Q(i,k) for i in range(1,k+1)]):
        xs.extend([x,-x])
        ell.extend([lam[j+1]/2]*2)
    for deg in range(2*k+2):
        check(sum(l*(1+x/2)**deg for l,x in zip(ell,xs)) == 0, 'moment nullity')
    check(sum(l*x**(2*k+2) for l,x in zip(ell,xs)) != 0, 'next moment')
    V = sum(abs(l) for l in lam[1:])
    p = Q(3,4)
    mu = [p]+[(1-p)*abs(l)/V for l in ell[1:]]
    check(sum(mu)==1 and min(mu)>0, 'positive marginal')
    n2 = sum(l*l/w for l,w in zip(ell,mu))
    check(n2 == 1/p+V*V/(1-p), 'norm formula')
    check(V <= (1+4*(k*d)**2)/(1-4*(k*d)**2), 'variation bound')
    b = 2*a*width
    # The imaginary parts cancel exactly by evenness.
    vals = [b*b/(x*x+b*b) for x in xs]
    A = sum(w*f for w,f in zip(mu,vals))
    B = sum(l*f for l,f in zip(ell,vals))/IV(n2).sqrt()
    check(B.lo > 0, 'orientation of quadrature')
    return A,B


def plateau(mutation='', report=False):
    # Equality example for the constant universal upper bound.
    p = Q(3,4)
    t = Q(3,8) if mutation!='center' else Q(1,2)
    def sq(x):
        return t*t+(1-2*t)*x*x+2*t*x*(1-x)
    check(sq(p)==Q(27,64) and (2-8*t)*p+2*t==0, 'constant minimax center')
    for x in [Q(0),Q(1,3),p,Q(1)]:
        check(Q(27,64)-sq(x)==(p-x)**2/2, 'concave maximum')
    A,B = invisible(Q(1,500),Q(1,120),mutation=mutation)
    C,D = invisible(Q(1,200),Q(1,80))
    f = A*D+C*B
    g = f-a*Q(7,1000)
    check(f.hi < IV(Q(27,64)).sqrt().lo, 'plateau upper')
    check(exp_neg(a*(M*M+W*W-15)/(2*M)).hi*Q(3,2)<1, 'final spectrum')
    check(exp_neg(a*M).hi*Q(3,2)<1, 'intermediate spectrum')
    rf = Q(3,2)*exp_neg(a*(M*M+W*W-15)/(2*M))
    ri = Q(3,2)*exp_neg(a*M)
    power = 25 if mutation=='noise exponent' else 26
    leakage = ri**power / ((1-rf*rf)*(1-ri*ri)).sqrt()
    signal = A*D-a*Q(7,1000)
    check(leakage.hi < Q('1.218e-19'), 'all-times noise ceiling')
    check(Q('.2751073516') < signal.lo <= signal.hi < Q('.2751073517'),
          'all-times signal')
    if report:
        print('plateau sqrt(27/64) =',IV(Q(27,64)).sqrt().fmt(10))
        print('bin pair 27 x 27 states, zero mixed grid 26 x 26, local = 1/2')
        print('  transfer signal =',f.fmt(10),'physical-kernel lower certificate =',g.fmt(10))
        print('  one-sided all-times norm bound x 10^19 =',(leakage*10**19).fmt(10))
        print('  one-sided energy-kernel lower certificate =',signal.fmt(10))
    return g


# Exact Gaussian rationals, encoded as pairs. Ordinary scalars are real.
def z(x):
    return x if isinstance(x,tuple) else (Q(x),Q(0))


def add(*terms):
    return tuple(sum(c) for c in zip(*(z(t) for t in terms)))


def mul(*terms):
    a0,b0 = Q(1),Q(0)
    for t in terms:
        c,d = z(t)
        a0,b0 = a0*c-b0*d,a0*d+b0*c
    return a0,b0


def conj(x):
    r,i = z(x)
    return r,-i


def dot(x,y):
    return add(*(mul(u,v) for u,v in zip(x,y)))


def adj(A):
    return [[conj(v) for v in c] for c in zip(*A)]


def mm(A,B):
    return [[dot(row,c) for c in zip(*B)] for row in A]


def kernel(t,d,b,mutation=''):
    T = [[t,d,0],[d,t,d],[0,d,t]]
    check(2*d < t < 1-2*d, 'strict spectral support')
    v = [1,0,0]
    K = []
    for j in range(7):
        K.append(v)
        v = [dot(row,v) for row in T]
    check(K[1][1]==z(d) and K[2][2]==z(d*d), 'cyclicity')
    poly = [-t**3+2*d*d*t,3*t*t-2*d*d,-3*t,1]
    mom = [z(row[0])[0] for row in K]
    check(sum(poly[j]*poly[k]*mom[j+k] for j in range(4) for k in range(4))==0,
          'spectral termination')
    s = b*b+2*d*d
    w = [z((b*b+d*d)/s),(Q(0),b*d/s),z(-d*d/s)]
    if mutation=='causal sign':
        w = [conj(x) for x in w]
    for j in range(3):
        lhs = add(dot(T[j],w),mul((-t,b),w[j]))
        check(lhs==z((0,b) if j==0 else 0), 'causal linear system')
    return K[:3],w,mom


def disk(mutation='',report=False):
    K,f,mf = kernel(Q(1,2),Q(1,8),Q(1,16),mutation)
    R,g,mg = kernel(Q(1,8),Q(1,32),Q(1,128))
    i = (0,1)
    a0 = [Q(1,2),Q(1,3)]
    b = [Q(1,4),Q(1,3)]
    c = [Q(1,4),mul(i,Q(1,3))]
    den = [1-j*j for j in a0]
    # Eliminate the leading paired rows of [[I,J],[J*,I]].
    A = 1-sum(mul(x,conj(x))[0]/h for x,h in zip(c,den))
    B = 1-sum(x*x/h for x,h in zip(b,den))
    center = add(*(mul(-x*y/h,w) for x,y,w,h in zip(a0,b,c,den)))
    if mutation=='Schur phase':
        center = conj(center)
    check(A==B==Q(19,24) and center==(-Q(1,24),-Q(1,24)), 'Schur complement')
    def J(x):
        return [[a0[0],0,b[0]],[0,a0[1],b[1]],c+[x]]
    def data(x):
        return mm(mm(K,J(x)),adj(R))
    def signal(x):
        return dot(f,[dot(row,g) for row in J(x)])
    raw = data(center)
    L = f[0][0]
    H = add(mul(i,signal(center)),L/5)
    rad = mul(f[2],g[2],A)[0]
    cross = 2*L*H[0]
    rr = 2*L*rad
    if mutation=='interference factor':
        rr /= 2
    for phase in [1,-1,i,conj(i),(Q(3,5),Q(4,5)),Q(0),Q(1001,1000)]:
        dx = mul(A,phase)
        x = add(center,dx)
        D = data(x)
        for m in range(3):
            for n in range(3):
                gap = add(D[m][n],mul(-1,raw[m][n]))
                check(gap==mul(K[m][2],dx,R[n][2]), 'grid compression')
        det = A*B-mul(dx,conj(dx))[0]
        check((det>=0)==(phase!=Q(1001,1000)), 'disk edge')
        # Independent PSD check by exact congruence on the full 6 x 6 block.
        mat = [[z(int(j==k)) for k in range(6)] for j in range(6)]
        for j in range(3):
            for k in range(3):
                mat[j][k+3] = z(J(x)[j][k])
                mat[k+3][j] = conj(mat[j][k+3])
        for j in [0,3,1,4,2]:
            pivot,imag = mat[j][j]
            check(pivot>0 and imag==0, 'Gram pivot')
            mat = [[add(mat[p][q],mul(-1/pivot,mat[p][j],mat[j][q]))
                    for q in range(6)] for p in range(6)]
        check(mat[5][5]==z(det/A), 'Gram determinant')
        value = add(mul(i,signal(x)),L/5)
        check(value==add(H,mul(i,phase,rad)), 'amplitude phase')
        check(2*L*value[0]==cross-rr*z(phase)[1], 'interference normalization')
        shift = (Q(2,7),Q(3,8))
        check(add(value,mul(shift,L),L,mul(-1,shift,L))==add(value,L),
              'finite scheme shift')
    if report:
        print('three-state disk, causal transfer surrogate')
        print('  center(eps H) =',H[0],'+ i *',H[1],' radius =',rad,' L =',L)
        print('  2 Re(L* eps H) in ['+str(cross-rr)+', '+str(cross+rr)+']')
    return H,rad,cross-rr,cross+rr


def staircase(mutation='',report=False):
    # Primal + dual prefix certificate for the geometric comparison problem.
    r, h, k = Q(3,5),Q(4,5),8
    x = [h*r**i for i in range(k)]+[r**k]
    t = x[::-1]
    if mutation=='prefix budget':
        t[0] += Q(1,10**10)
    ratios = [u/v for u,v in zip(x,t)]+[Q(0)]
    lam = [(ratios[j]-ratios[j+1])/2 for j in range(k+1)]
    if mutation=='dual multiplier':
        lam[3] += Q(1,1000)
    check(min(lam)>=0, 'dual sign')
    for j in range(k+1):
        check(sum(u*u for u in t[:j+1])==r**(2*(k-j)), 'nested budget')
        check(2*t[j]*sum(lam[j:])==x[j], 'stationarity')
    val = sum(u*v for u,v in zip(x,t))
    check(val==(2*h+(k-1)*h*h)*r**k, 'anti-diagonal')
    # Rational pole w=3i/5. Verify the normalization of the Hardy expansion.
    beta = (1/r-r)/2
    c0 = 1/(1+r*r)
    coeff = beta/IV(1+beta*beta).sqrt()
    check(coeff.lo <= c0*(1-r*r) <= coeff.hi, 'Hardy prefactor')
    if report:
        print('triangle geometric program k=8 r=s=3/5 primal=dual =',val)
    return val


def abel(mutation='', report=False):
    # Partial fractions after clearing prod_(j=1)^h (z+j).
    # The numerator difference has degree <= h-1. Check h distinct points.
    for h in range(1,9):
        for z0 in range(h):
            prod = fact = 1
            for j in range(1,h+1):
                prod *= z0+j
                fact *= j
            total = Q(0)
            for j in range(1,h+1):
                sign = 1 if mutation=='Abel sign' else (-1)**(j-1)
                total += sign*comb(h,j)*Q(j*prod,z0+j)
            check(total==fact, 'Abel numerator')
    if report:
        print('outgoing Abel filter orders 1..8 polynomial identities PASS')


def shifted_chebyshev(mutation='',report=False):
    # Ascending coefficients of T_j(2x-1), and exact l1 growth.
    last, curr = [1],[-1,2]
    prev, val = 1,3
    base = 3+IV(8).sqrt()
    for j in range(1,41):
        check(sum(map(abs,curr))==val,'Chebyshev growth')
        check(sum(curr)==1 and val<(base**j).lo, 'shifted endpoint')
        step = [0]*(len(curr)+1)
        for k,b in enumerate(curr):
            step[k] -= 2*b
            step[k+1] += 4*b
        for k,b in enumerate(last):
            step[k] -= b
        last,curr = curr,step
        prev,val = val,6*val+prev if mutation=='recurrence' else 6*val-prev
    if report:
        print('shifted Chebyshev l1 recurrence degrees 1..40 PASS')


def main():
    print('PC-007749 | exact fractions and directed rational intervals')
    rows = depths(report=True)
    g = plateau(report=True)
    v = disk(report=True)
    staircase(report=True)
    abel(report=True)
    shifted_chebyshev(report=True)
    check(rows==[(109,556),(101,531),(94,506),(86,483)],'quoted depths')
    check(Q('.5880070780') < g.lo and g.hi < Q('.5880070781'),'quoted lower certificate')
    check(v==((Q(139,891),Q(1,54)),Q(152,891),-Q(130,8019),Q(970,2673)),
          'quoted disk')
    tests = [(abel,'Abel sign','Abel numerator'),
             (shifted_chebyshev,'recurrence','Chebyshev growth'),
             (plateau,'noise exponent','all-times noise ceiling'),
             (depths,'transfer scale','pole width'),(depths,'depth','upper crossing'),
             (plateau,'node weight','moment nullity'),(plateau,'center','constant minimax center'),
             (disk,'causal sign','causal linear system'),(disk,'Schur phase','Schur complement'),
             (disk,'interference factor','interference normalization'),
             (staircase,'prefix budget','nested budget'),(staircase,'dual multiplier','stationarity')]
    for fn,kind,reason in tests:
        try:
            fn(kind)
        except Rejected as e:
            check(str(e)==reason, 'wrong reason for rejection')
            print('REJECT',kind,'|',reason)
        else:
            raise Rejected('mutation survived: '+kind)
    print('PASS | 12/12 mutations rejected | synthetic and analytic checks only')


if __name__=='__main__':
    main()

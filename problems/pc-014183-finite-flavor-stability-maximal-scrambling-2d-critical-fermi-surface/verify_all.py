"""PC-14183. Integer certificates for the bounds in proof.md. No data files."""
from fractions import Fraction as Q
from math import isqrt, factorial, comb
from functools import lru_cache
from collections import Counter

S = 10**18
R = 2**38
GRID = 4096
LIMIT = 8
G = 256
U = 1024
K = 24


def require(ok, label):
    if not ok:
        raise AssertionError(label)


def up(a, b=S):
    return -((-a) // b)


def qlo(x):
    return x.numerator * S // x.denominator


def qhi(x):
    return up(x.numerator * S, x.denominator)


def show(x):
    return ('-' if x < 0 else '') + str(abs(x) // S) + '.' + str(abs(x) % S).zfill(18)


def root(a, b=1):
    # floor(S*(a/b)**(1/3))
    z = (a * S**3) // b
    if not z:
        return 0
    w = 1 << ((z.bit_length()+2)//3)
    while True:
        v = (2*w + z//(w*w))//3
        if v >= w:
            require(w**3 <= z < (w+1)**3, 'integer cube root')
            return w
        w = v


def atan_bounds(n):
    a = sum(Q((-1)**j, (2*j+1)*n**(2*j+1)) for j in range(20))
    return a, a + Q(1, 41*n**41)


aa, bb = atan_bounds(5)
cc, dd = atan_bounds(239)
PL, PH = qlo(16*aa - 4*dd), qhi(16*bb - 4*cc)
require(PH-PL <= 2 and 3*S < PL < PH < 4*S, 'pi')


def exp_step(lo, hi):
    # negative exponential for an argument in [lo,hi] inside [0,1]
    require(0 <= lo <= hi <= 1, 'alternating series range')
    def partial(x, n):
        return sum((-x)**j/factorial(j) for j in range(n+1))
    return qlo(partial(hi, 9)), qhi(partial(lo, 10))


def exp_grid():
    l, h = exp_step(Q(PL, S*GRID), Q(PH, S*GRID))
    a = b = S
    out = [(a, b)]
    for _ in range(9*GRID):
        a, b = a*l//S, up(b*h)
        out.append((a, b))
    require(a > 0 and b < S//10**10, 'exponential tail')
    return out


EXP = exp_grid()


def bell(n, alpha):
    # exp(-alpha*(i/n)^2) via its geometric sequence of successive ratios
    l, h = exp_step(alpha/n**2, alpha/n**2)
    ll, hh = l*l//S, up(h*h)
    a = b = S
    out = [(a, b)]
    for _ in range(LIMIT*n):
        a, b = a*l//S, min(S, up(b*h))
        l, h = l*ll//S, min(S, up(h*hh))
        out.append((a, b))
    return out


def sech(i, n, upper):
    require(GRID % n == 0, 'mesh')
    e = EXP[i*(GRID//n)][upper]
    return (up if upper else int_div)(2*e*S*S, S*S+e*e)


def int_div(x, y):
    return x//y


def static_bounds():
    # Enclose J on a Gaussian (alpha=3/4) and from below on constants.
    f = bell(GRID, Q(3, 4))
    left_sum = right_sum = 0
    prev = root(GRID)
    prev_def = 0
    for i in range(1, LIMIT*GRID+1):
        a, b = EXP[i]
        # pi*y/sinh(pi*y), y=i/GRID
        lo = 2*PL*i*a*S//(GRID*(S*S-a*a))
        hi = min(S, up(2*PH*i*b*S, GRID*(S*S-b*b)))
        w = root(GRID, i)
        if i == 1:
            # 1 - exp(-3y^2/4)*pi*y/sinh(pi*y) <= 3 y^2
            right_sum += up(9*S**4, 5*PL*GRID*w*w)
        else:
            left_sum += 3*max(0, prev-w-1)*prev_def//PH
            right_sum += up(3*(prev+1-w)*(S-lo*f[i][0]//S), PL)
        prev_def = S-hi
        prev = w
    left_sum += 3*prev*prev_def//PH
    right_sum += up(3*(prev+1)*S, PL)
    return left_sum, right_sum


@lru_cache(None)
def initial(n):
    return root(1, n)


def parts(a, b, i, n):
    # real part A of (a/b - sqrt(-1)*i/n)^(-1/3), t=imaginary part/A.
    # tan(3 atan t)=b*i/(a*n). The sign changes only once on [0, 3/5].
    left, right = 0, 3*R//5
    d, e = a*n, b*i
    while right-left > 1:
        m = (left+right)//2
        if d*m*(3*R*R-m*m) <= e*R*(R*R-3*m*m):
            left = m
        else:
            right = m
    low = root(b*(R*R-3*right*right), a*R*R)*R*R//(R*R+right*right)
    high = up((root(b*(R*R-3*left*left), a*R*R)+1)*R*R, R*R+left*left)
    return low, high, left, right


def potential(i, n, modified):
    # V upper bound (without tail), or lower bound for V + (3/4)D.
    z = 0
    for k in range(1, K+1):
        a, b, l, h = parts(k, 1, i, n)
        if modified:
            d = k*n*R-i*h
            z += 2*(initial(k)-b) + (a if d >= 0 else b)*n*d//(4*R*((k*n)**2+i*i))
        else:
            z += 2*(initial(k)+1-a)
    if modified:
        # lower sum of (3/4)D(0) past K
        z += sum(initial(k)//(4*k) for k in range(K+1, 513)) + 3*initial(513)//4
    return z


def box(i, n):
    a, b, l, h = parts(1, 2, i, n)
    # t/x=2(1-3t^2)/(3-t^2). Return b_lo, b_hi, (-3/4 db/du)_lo at u=1.
    r = (R*R-3*h*h)*S//(3*R*R-h*h)
    s = up((R*R-3*l*l)*S, 3*R*R-l*l)
    return a*r//S, up(b*s), a*(S+r)*n*n//(4*S*(n*n+4*i*i))


# Exact nonnegative integer convolution by radix packing. A coefficient
# cannot exceed the product of the input 1-norms.
def packed_kernel(x, bound):
    require(min(x) >= 0, 'nonnegative convolution')
    width = (sum(x)*bound).bit_length()//8+1
    value = int.from_bytes(b''.join(i.to_bytes(width, 'little') for i in x), 'little')
    def apply(y, first, count):
        require(min(y) >= 0 and sum(y) <= bound and first >= 0, 'packing bound')
        yv = int.from_bytes(b''.join(i.to_bytes(width, 'little') for i in y), 'little')
        data = (value*yv).to_bytes(width*(len(y)+len(x)-1), 'little')
        require((first+count)*width <= len(data), 'convolution range')
        return [int.from_bytes(data[j:j+width], 'little')
                for j in range(width*first, width*(first+count), width)]
    return apply


def reflect(x):
    return x[::-1]+x


def integrate(data, num, n, upper):
    # positive half of the output, cell-centered grids at (i+1/2)/n
    m = len(data)
    distance = num+m-1
    half = [sech(max(d-1, 0) if upper else d+1, n, upper)
            for d in range(distance+1)]
    a = reflect(data)
    conv = packed_kernel(half[:0:-1]+half, sum(a))
    vals = conv(a, m+distance, num)
    return [(up if upper else int_div)(v, n*S) for v in vals]


def trial(joint_upper):
    f = bell(U, Q(3, 2))
    count = 3*U
    norm = isqrt(PL*S//3)
    a = 2*sum(potential(i+1, U, False)*f[i][1]**2 for i in range(count))
    # V <= (4/9) zeta(7/3) x^2 <= x^2, exp(-3x^2) <= exp(-9x) past 3.
    value = up(a, U*S*norm)+S//10**9
    value += up(initial(K)+1, 18*K)
    cf = integrate([v[0] for v in f[:count]], count, U, False)
    norm_hi = isqrt(PH*S//3)+1
    b = 2*sum(box(i+1, U)[0]*cf[i]**2 for i in range(count))//(U*S*norm_hi)
    return joint_upper+value, b


def modified_upper():
    # phi=1/5+(1/(1+3x^2/2)-1/5)_+. Compact part supported on [-2,2].
    a = [max(0, up(S*2*G*G, 2*G*G+3*i*i)-S//5) for i in range(2*G)]
    c = integrate(a, 6*G, G, True)
    m = [box(i, G) for i in range(6*G+1)]
    mult = [max(0, m[i][1]-m[i+1][2]) for i in range(6*G)]
    require(max(mult) < S//5 and m[-1][1] < S//5, 'modified box tail')
    cm = integrate([up(v*(S//5+w)) for v,w in zip(mult,c)], 3*G, G, True)
    # missing |y|>6 bounded by (1/5)*4/pi exp(-3 pi)
    outside = up(4*EXP[3*GRID][1]*S, 5*PL)
    return [up((w+outside)*S, max(S//5, 2*G*G*S//(2*G*G+3*(i+1)**2)))
            for i,w in enumerate(cm)]


def kinetic(n):
    weights = [0]
    for d in range(1, 2*n):
        a = EXP[(d+1)*(GRID//G)][0]
        weights.append(root(G,d+1)*a*S//(G*(S*S-a*a)))
    return weights


def margin(j0):
    n = 3*G
    u = modified_upper()
    p = [potential(i, G, True)+j0 for i in range(n+1)]
    def diag(w, b):
        return w-up(b,2)-isqrt((21*S//10)**2+up(b*b,4))-1
    v = [diag(w,b) for w,b in zip(p,u)]
    tail = diag(p[n], S)
    require(tail > 0, 'exterior')
    wt = kinetic(n)
    cumul = [0]
    for w in wt[1:]:
        cumul.append(cumul[-1]+w)
    d = [v[i]+cumul[n+i]+cumul[n-i-1] for i in range(n)]
    require(min(d) > 0, 'positive graph diagonal')
    conv = packed_kernel(wt[:0:-1]+wt, 2*n*S)
    # Find a positive vector, then check every row by integer multiplication.
    f = [S]*n
    for it in range(801):
        y = conv(reflect(f), 3*n-1, n)
        if it % 20 == 0:
            res = min(min((a*b-c)//b for a,b,c in zip(d,f,y)), tail)
            if res >= 15*S//1000:
                return res
        z = [a//b for a,b in zip(y,d)]
        mx = max(z)
        f = [max(1,t*S//mx) for t in z]
    raise AssertionError(('insufficient graph margin',show(res)))




def pairings(x):
    if not x:
        yield []
        return
    for i in range(1, len(x)):
        for pairs in pairings(x[1:i]+x[i+1:]):
            yield [(x[0],x[i])] + pairs


def raw(k):
    """Wick expansion. Keys are exponents of M and d respectively."""
    if not k:
        return {(0,0): 1}
    c = Counter()
    for pairs in pairings(list(range(2*k))):
        z = list(range(2*k))
        for a,b in pairs:
            for i,j in ((a//2,b//2), (k+((a+1)//2)%k,k+((b+1)//2)%k)):
                u,v = z[i],z[j]
                z = [u if w == v else w for w in z]
        c[len(set(z[k:]))-1, len(set(z[:k]))-k] += 1
    return c


def moments(bad=False):
    terms = [raw(k) for k in range(5)]
    ref = [{}, {}, {(0,-1):1,(1,-1):1},
           {(0,-2):4,(1,-2):3,(2,-2):1},
           {(0,-2):5,(1,-2):5,(2,-2):2,(0,-3):20,(1,-3):21,(2,-3):6,(3,-3):1}]
    if bad:
        del ref[2][0,-1]
    for k in range(1,5):
        c = Counter()
        for i in range(k+1):
            for key,value in terms[i].items():
                c[key] += comb(k,i)*(-1)**(k-i)*value
        require({key:v for key,v in c.items() if v} == ref[k], 'centered Wick polynomial')


def mul(x,y):
    return tuple(sum(x[i*2+k]*y[k*2+j] for k in range(2))
                 for i in range(2) for j in range(2))


def tr(x):
    return Q(x[0]+x[3],2)


def edge_test(repeat=False):
    # Real matrices at t=0, non-Hermitian insertions and unnormalized Y.
    # Check both thermal conjugations against direct square expansion.
    def transpose(x):
        return (x[0],x[2],x[1],x[3])

    def chain(*args):
        x = args[0]
        for y in args[1:]:
            x = mul(x,y)
        return x

    y = (2,0,0,5)
    yi = (Q(1,2),0,0,Q(1,5))
    y2 = mul(y,y)
    p = (1,-2,3,1)
    q = (0,3,-5,2)

    def norm(x):
        return tr(chain(y2,x,y2,transpose(x)))

    def cross(b):
        x,t = mul(p,b), mul(b,p)
        return norm(tuple(i+j for i,j in zip(x,t)))-norm(x)-norm(t)

    def edge(a,b):
        return tr(chain(y,a,p,b,y,q,y,a,transpose(p),b,y,transpose(q)))

    require(cross(q) == 2*edge(y,yi), 'upper edge')
    require(cross(q if repeat else transpose(q)) == 2*edge(yi,y), 'lower edge charge')


def color(rung=2, power=4):
    # Two noncommuting Hermitian matrices with Gram eigenvalues 8,1.
    xs = [(4,0,0,0),(0,1,1,0)]
    roots = [2,1]
    ident = (1,0,0,1)
    test = [(1,2,3,4),ident,(4,1,-2,-1)]
    for x in xs:
        for f in test:
            y = mul(x,x)
            a,b,c = mul(y,f),mul(f,y),mul(mul(x,f),x)
            left = sum(v*(l+r-rung*t) for v,l,r,t in zip(f,a,b,c))
            right = sum((l-r)**2 for l,r in zip(mul(x,f),mul(f,x)))
            require(left == right, 'static commutator form')
    rail = sum(tr(mul(x,x))/k for x,k in zip(xs,roots))/2
    box_sum = sum(tr(mul(x,z))*tr(mul(z,x))/k**power
                  for x,k in zip(xs,roots) for z in xs)/2
    require(rail == box_sum == Q(5,2), 'box and rail scale')


def check_static(j0):
    require(j0 > 1143*S//1000, 'static subtraction')
    require(2**4 * 100**3 < (6*43)**3, 'b(0) bound')


def check_trial(a,b,q):
    shift = 4*S//1000
    require(0 < b < a and (a+shift)*(a-b+shift) < q*q, 'trial determinant')


def check_margin(m,err):
    require(m >= 15*S//1000 and m-err > 75*S//10000, 'derivative form budget')


def check_convolution(flip=0):
    x = [1,3,7,20000001,3]
    y = [13,40,9,10**20]
    found = packed_kernel(x,sum(y))(y,1+flip,5)
    require(found == [sum(x[i]*y[k-i] for i in range(len(x)) if 0 <= k-i < len(y))
                      for k in range(1,6)], 'convolution origin')


def reject(title, fn, msg):
    try:
        fn()
    except AssertionError as failure:
        require(str(failure) == msg, 'unexpected rejection')
        print('REJECT', title, '|', msg)
        return
    raise AssertionError('mutation survived: '+title)


def main():
    check_convolution()
    edge_test()
    color()
    moments()
    print('PASS exact convolution, thermal edge example, commutator form, flavor weights, Wick orders 1..4')
    j0, jg = static_bounds()
    check_static(j0)
    a,b = trial(jg)
    q = 6*S//5
    check_trial(a,b,q)
    print('J0 >=',show(j0),' Gaussian static+rung <=',show(jg))
    print('Gaussian diagonal <=',show(a),' box >=',show(b))
    print('PASS trial at q=6/5 with diagonal perturbation +1/250')
    m = margin(j0)
    err = 7*S//1000
    check_margin(m,err)
    print('Modified form >=',show(m),' after budget >=',show(m-err))
    print('PASS continuum slope certificate on',6*G,'cells plus both exterior tails')
    reject('shift packed output by one cell',lambda:check_convolution(1),'convolution origin')
    reject('reuse charge on lower edge',lambda:edge_test(True),'lower edge charge')
    reject('halve static rung',lambda:color(1),'static commutator form')
    reject('change box power from -4/3 to -1',lambda:color(power=3),'box and rail scale')
    reject('drop real Wishart contraction',lambda:moments(True),'centered Wick polynomial')
    reject('omit static remainder',lambda:check_static(0),'static subtraction')
    reject('omit box',lambda:check_trial(a,0,q),'trial determinant')
    reject('move test momentum to 11/10',lambda:check_trial(a,b,11*S//10),'trial determinant')
    reject('overspend derivative margin',lambda:check_margin(m,m+1),'derivative form budget')
    print('PASS 9 negative controls. Partial result for the stated ladder and trace identities.')


if __name__ == '__main__':
    main()

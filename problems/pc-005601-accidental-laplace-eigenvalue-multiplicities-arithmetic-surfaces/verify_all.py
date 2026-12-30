"""PC-5601. Standalone finite spectral certificates. See proof.md for normalization."""
from decimal import Decimal, localcontext, ROUND_HALF_EVEN
from math import isqrt, gcd, prod, comb
from functools import lru_cache
from array import array


def check(condition, reason):
    if not condition:
        raise ArithmeticError(reason)


# Fixed-point intervals with inclusive endpoints.
S = 10**80


class I:
    __slots__ = ('l', 'h')

    def __init__(self, a, b=None):
        if b is None:
            self.l = self.h = a * S
        else:
            self.l, self.h = a, b
            check(a <= b, 'empty interval')

    def __add__(a, b):
        if type(b) is int:
            return I(a.l+b*S, a.h+b*S)
        return I(a.l+b.l, a.h+b.h)

    __radd__ = __add__

    def __neg__(a):
        return I(-a.h, -a.l)

    def __sub__(a, b):
        return a + (-b)

    def __rsub__(a, b):
        return -a + b

    def __mul__(a, b):
        if type(b) is int:
            return I(a.l*b, a.h*b) if b >= 0 else I(a.h*b, a.l*b)
        if a.l >= 0 and b.l >= 0:
            return I(a.l*b.l//S, -(-a.h*b.h//S))
        z = (a.l*b.l, a.l*b.h, a.h*b.l, a.h*b.h)
        return I(min(z)//S, -(-max(z)//S))

    __rmul__ = __mul__

    def __truediv__(a, b):
        if type(b) is int:
            check(b > 0, 'divisor')
            return I(a.l//b, -(-a.h//b))
        check(b.l > 0, 'interval divisor')
        return a * I(S*S//b.h, -(-S*S//b.l))

    def sqrt(a):
        return I(isqrt(a.l*S), isqrt(a.h*S)+1)

    def log(a):
        return I(trans(a.l, True)-2, trans(a.h, True)+2)

    def exp(a):
        if a.h <= -180*S:
            return I(0,100)
        low = max(0, trans(a.l, False)-2) if a.l > -180*S else 0
        return I(low, trans(a.h, False)+2)


def trans(x, log):
    # Decimal(int) is exact. Bound the scaled result before conversion to int.
    check(x.bit_length() < 10**8, 'transcendental input size')
    if log:
        check(x > 0, 'log domain')
        y = Decimal(x).ln() - LOGS
    else:
        check(-180*S <= x <= 20*S, 'exp domain')
        y = (Decimal(x)/S).exp()
    check(abs(y) < 10**10, 'transcendental range')
    return int(y*S)


def atan_inv(k):
    return sum((I((-1)**j)/((2*j+1)*k**(2*j+1)) for j in range(64)), I(0)) + I(0, 1)


def init():
    global PI, LOGS
    LOGS = Decimal(S).ln()
    PI = 16*atan_inv(5)-4*atan_inv(239)


@lru_cache(None)
def table(p):
    # One square root per residue, or -1 for a nonsquare.
    a = array('i', [-1])*p
    for x in range(p//2+1):
        a[x*x % p] = x
    return a


def primes(limit):
    return [i for i in range(2, limit+1) if all(i % j for j in range(2, isqrt(i)+1))]


def local(d, ram):
    """Strip conductor at ramified primes, return discriminant and embedding factor."""
    c = 1
    for p in ram:
        while d % (p*p) == 0 and d//(p*p) % 4 in (0, 1):
            d //= p*p
        if d % p:
            if (d % 8 == 1 if p == 2 else table(p)[d % p] >= 0):
                return d, 0
            c *= 2
    return d, c


def imag(d):
    # All orders, choosing one representative on identified boundaries.
    h = 0
    for a in range(1, isqrt(-d//3)+1):
        for b in range(1-a, a+1):
            c, r = divmod(b*b-d, 4*a)
            if not r and (c > a or (c == a and b >= 0)):
                check(d//gcd(a, gcd(b, c))**2 < -4, 'extra imaginary units')
                h += 1
    return h


def reduced(d, ps):
    """All reduced quotients of discriminant d, including imprimitive triples."""
    w = isqrt(d)
    first = 1 if d % 2 else 2
    h = [(d-b*b)//4 for b in range(first, w+1, 2)]
    factors = [[] for _ in h]
    for p in ps:
        if 4*p*p > d:
            break
        if p == 2:
            starts = [j for j in range(min(2, len(h))) if h[j] % 2 == 0]
        else:
            r = table(p)[d % p]
            if r < 0:
                continue
            starts = [((r-first)*((p+1)//2)) % p]
            if r:
                starts.append(((-r-first)*((p+1)//2)) % p)
        for k in starts:
            for i in range(k, len(h), p):
                z = h[i]
                check(z % p == 0, 'sieve root')
                pp = p
                z //= p
                while z % p == 0:
                    pp *= p
                    z //= p
                factors[i].append((p, pp))
                h[i] = z
    pairs = set()
    for i, rem in enumerate(h):
        b = first+2*i
        if rem > 1:
            factors[i].append((rem, rem))
        divs = [1]
        for p, pp in factors[i]:
            size = len(divs)
            while pp > 1:
                for j in range(size):
                    divs.append(divs[j]*pp)
                pp //= p
        for a in divs:
            if w-b < 2*a <= w+b:
                pairs.add((a, b))
    return pairs


def real(d, ps):
    """Sum of ordinary h*regulator over all overorders, by continued fractions."""
    pairs = reduced(d, ps)
    w = isqrt(d)
    units = {}
    while pairs:
        start = a, b = pairs.pop()
        A, B, C, F = 1, 0, 0, 1
        while True:
            q = (w+b)//(2*a)
            A, B, C, F = A*q+B, A, C*q+F, C
            b = 2*a*q-b
            a = (d-b*b)//(4*a)
            if (a, b) == start:
                break
            pairs.remove((a, b))
        u = A+F
        f = gcd(gcd(a,b), (d-b*b)//(4*a))
        D = d//(f*f)
        v, r = divmod(C, a//f)
        check(not r and abs(u*u-D*v*v) == 4, 'cycle unit')
        x, y = units.get(D, (2, 0))
        check((x*u+D*y*v) % 2 == (x*v+y*u) % 2 == 0, "order product")
        units[D] = (x*u+D*y*v)//2, (x*v+y*u)//2
    return sum((unitlog(D,x,y) for D,(x,y) in units.items()), I(0))


def unitlog(d,x,y):
    check(y > 0 and abs(x*x-d*y*y) == 4, 'product unit')
    return ((I(x)+I(d*y*y).sqrt())/2).log()


def geometry(ram, T):
    """Lists indexed by signed divisor mask, sign bit last."""
    ps = primes(isqrt(prod(ram)*T*T+4*prod(ram))//2+1)
    orbits = []
    for mask in range(2 << len(ram)):
        n = prod(p for j, p in enumerate(ram) if (mask >> j) & 1)
        if mask >> len(ram):
            n = -n
        m = abs(n)
        E = 0
        H = []
        for t in range(0, isqrt(T*T*m)+1, m):
            delta = t*t-4*n
            if delta >= 0 and isqrt(delta)**2 == delta:
                continue
            d, c = local(delta, ram)
            if not c:
                continue
            if delta < 0:
                check(t == 0, 'elliptic not half-turn')
                E += c*imag(d)
            else:
                root = I(delta).sqrt()
                length = ((t+root)/(2*I(m).sqrt())).log()*2 if t else I(0)
                weight = real(d, ps)*(4*c)*I(m).sqrt()/root
                if not t:
                    weight = weight/2
                H.append((length*length/4, weight))
        orbits.append((E, H))
    return orbits


@lru_cache(None)
def quadrature(snum, sden):
    s = I(snum)/sden
    h = s.sqrt()/32
    step = h.exp()
    v = I(1)
    idsum = I(1)
    ell = I(1)
    for j in range(1, 32*14+1):
        v = v*step
        rec = I(1)/v
        f = 4*gauss(j)
        idsum += f*(h*j)/(v-rec)
        ell += f/(v+rec)
    err = I(-10**3, 10**3)
    scale = (-s/4).exp()/PI.sqrt()
    return ((idsum/32+err)*scale/s, (ell/32+err)*scale/4, scale/(2*s.sqrt()))


@lru_cache(None)
def gauss(j):
    return (I(-j*j)/1024).exp() if j*j <= 180*1024 else I(0, 100)


def hadamard(a):
    a = list(a)
    k = 1
    while k < len(a):
        for j in range(0, len(a), 2*k):
            for i in range(j, j+k):
                a[i], a[i+k] = a[i]+a[i+k], a[i]-a[i+k]
        k *= 2
    return a


def decay(v):
    # exp(-v), v >= 0. Evaluate one endpoint and use the Lipschitz bound.
    check(v.l >= 0, 'negative exponent input')
    if v.l >= 180*S:
        return I(0, 100)
    z = v.l//1024
    a = S
    for j in range(44,0,-1):
        a = S - a*z//(S*j)
    for j in range(10):
        a = a*a//S
    return I(max(0,a-10000-(v.h-v.l)),a+10000)


def powers(ram, T, orbits, den, N):
    A = prod(p-1 for p in ram)//12
    L = I(T-1).log()*2
    g = len(orbits)
    result = [[] for _ in range(g)]
    elliptic = []
    mirror = []
    mirror_mass = sum((w for _, H in orbits for u,w in H if u.h == 0), I(0))
    for j in range(1, N+1):
        s = I(j)/den
        check(s.h <= S, 'quadrature domain')
        ident, ell, base = quadrature(j, den)
        elliptic.append(ell*sum(e for e,_ in orbits)/g)
        mirror.append(base*mirror_mass/g)
        tw = []
        for k, (E, H) in enumerate(orbits):
            hyp = I(0)
            for u, w in H:
                hyp += w*decay((u*den)/j)
            tw.append((ident*A if not k else I(0)) + ell*E + base*hyp)
        c = (L/s).sqrt()*(-((L-s)*(L-s))/(4*s)).exp()
        check(0 <= c.l <= c.h < S, "geometric tail ratio")
        err = (c*tw[0]/(1-c)).h
        for k, z in enumerate(hadamard(tw)):
            v = z/g - int(k == 0) + I(-err, err)
            check(v.l > 0, 'positive sector heat trace')
            result[k].append(v)
    return result, elliptic, mirror


def newton(ps):
    # Signed Taylor coefficients of the Fredholm product.
    a = [I(1)]
    for i in range(1, len(ps)+1):
        a.append(-sum((a[i-j]*ps[j-1] for j in range(1, i+1)), I(0))/i)
    return a


def disk_count(a, lower):
    """Schur reduction with certified boundary margins and rounding."""
    n = len(a)-1
    check(lower > 0, 'Schur margin')
    if n == 0:
        return 0
    if abs(a[-1]) > abs(a[0]):
        return n-disk_count(a[::-1], lower)
    check(abs(a[-1]) < abs(a[0]), 'Schur tie')
    b = [a[i] - a[-1]*a[n-i]//a[0] for i in range(n)]
    d = lower*(abs(a[0])-abs(a[-1]))//abs(a[0])-n
    return disk_count(b,d)


def model(a, limit, den):
    z = (I(limit)/den).exp()
    rad = I(1)
    poly = []
    errors = []
    err = 0
    ratio = None
    prev = 0
    best = None
    for i, c in enumerate(a):
        v = c*rad
        b = (v.l+v.h)//2
        poly.append(b)
        errors.append(v.h-b)
        err += v.h-b
        e = v if i % 2 == 0 else -v
        check(e.h > 0, 'Newton positivity')
        if prev > 0:
            r = I(e.h, e.h)/I(prev, prev)
            ratio = r.h if ratio is None else min(ratio, r.h)
        if ratio is not None and ratio < S:
            cost = err - (-e.h*ratio//(S-ratio))
            if best is None or cost < best[0]:
                best = cost, poly.copy(), errors[:-1]+[errors[-1]+cost-err]
        prev = e.l
        rad *= z
    check(best is not None, 'no tail bound')
    return best


def val(poly, x, unit):
    # Horner with downward rounding in units of 1/S (for searching only).
    r = 0
    for b in reversed(poly):
        r = b + r*x//unit
    return r


U = 10**12


def guess(b, n, limit, den):
    # Nominate roots of P on [0,1]. The count and endpoint tests are independent.
    roots = []
    unit = 2048 << 60
    lo = 0
    sign = 1
    for i in range(1, 2049):
        hi = i << 60
        if sign*val(b, hi, unit) <= 0:
            left, right = lo, hi
            while right-left > 1:
                mid = (left+right)//2
                if sign*val(b, mid, unit) <= 0:
                    right = mid
                else:
                    left = mid
            x = limit+(I(right)/unit).log()*den
            roots.append(x.l*U//S)
            sign = -sign
        lo = hi
    check(len(roots) == n, 'root nomination')
    return roots


def point(b, errors, l, limit, den, sign):
    x = (I(l-limit*U)/(U*den)).exp()
    z = I(0)
    for m, e in zip(reversed(b), reversed(errors)):
        z = z*x + I(m-e, m+e)
    return z.l > 0 if sign == 1 else z.h < 0


def certify(a, limit, den):
    err, b, errors = model(a, limit, den)
    check(abs(sum(b)) > 2*err, 'outer circle')
    n = disk_count(b, abs(sum(b))-2*err)
    sign = 1
    out = []
    for m in guess(b, n, limit, den):
        h = 1
        while h < U:
            if (m-h > 0 and m+h < limit*U and
                    point(b, errors, m-h, limit, den, sign) and
                    point(b, errors, m+h, limit, den, -sign)):
                break
            h *= 2
        check(h < U, 'root bracket')
        out.append((m-h, m+h))
        sign = -sign
    check(len(out) == n, "count mismatch")
    return out


RAM = (2, 3, 5, 7)
T = 1100
DEN = 70
N = 43
LIMIT = 70


def moment_test(p):
    # An independent necessary inequality. Weight a squared polynomial by y.
    # q is the shifted Legendre reproducing kernel at 0, degree 21.
    n = 21
    q = [sum((2*j+1)*(-1)**i*comb(j,i)*comb(j+i,i)
             for j in range(i,n+1)) for i in range(n+1)]
    w = [0]*(2*n+1)
    for i,a in enumerate(q):
        for j,b in enumerate(q):
            w[i+j] += a*b
    check(len(w) == len(p), 'power count')
    check(sum((v*c for v,c in zip(p,w)), I(0)).l > 0, 'square moment')


def verify_sector(p, rows):
    # Independent of root nomination and any expected total.
    moment_test(p)
    err, b, errors = model(newton(p), LIMIT, DEN)
    n = disk_count(b, abs(sum(b))-2*err)
    check(n == len(rows), 'count mismatch')
    prev = 0
    sign = 1
    for l,h in rows:
        check(prev < l < h < LIMIT*U, 'sector order')
        check(point(b, errors, l, LIMIT, DEN, sign) and
              point(b, errors, h, LIMIT, DEN, -sign), 'endpoint signs')
        prev = h
        sign = -sign


def combine(sectors):
    rows = sorted((l,h,k) for k,v in enumerate(sectors) for l,h in v)
    for r, t in zip(rows, rows[1:]):
        check(r[1] < t[0], 'global separation')
    return rows


def must_fail(label, test):
    try:
        test()
    except ArithmeticError as error:
        print('REJECT', label, '|', str(error))
        return
    raise RuntimeError('negative control accepted: '+label)


def controls(p, sectors, elliptic, mirror):
    r = sectors[0]
    f = p[0]
    check(elliptic[0].l > 0 and mirror[0].l > 0, 'inactive control')
    for name, wrong in [
        ('omit half-turns', [a-b for a,b in zip(f, elliptic)]),
        ('double reflection weights', [a+b for a,b in zip(f, mirror)]),
        ('retain constant mode', [v+1 for v in f]),
        ('substitute sector 01 for 00', p[1]),
        ('perturb second power', f[:1]+[f[1]+I(1)/10000]+f[2:])
    ]:
        must_fail(name, lambda: verify_sector(wrong, r))
    must_fail('drop one bracket', lambda: verify_sector(f, r[1:]))
    must_fail('move first bracket to zero neighborhood',
              lambda: verify_sector(f, [(1,2)]+r[1:]))
    must_fail('duplicate sector', lambda: combine([r]+sectors))


def fmt(x):
    return '%d.%012d' % divmod(x,U)


def main():
    init()
    check(prod(RAM) == 210 and prod(p-1 for p in RAM) == 48, 'area')
    check(local(-3, RAM)[1] == local(-4, RAM)[1] == 0, 'torsion')
    o = geometry(RAM,T)
    check(len(o) == 32 and sum(e for e,_ in o) == 40, 'half-turn count')
    print('PC-005601 | Partial Result | D=210 genus=5 sectors=32')
    print('T=%d heat step=1/%d powers=%d lambda<=%d' % (T,DEN,N,LIMIT))
    print('half-turns', sum(e for e,_ in o), 'real trace groups',
          sum(len(h) for _,h in o))
    p, elliptic, mirror = powers(RAM,T,o,DEN,N)
    sectors = []
    for f in p:
        v = certify(newton(f), LIMIT, DEN)
        verify_sector(f,v)
        sectors.append(v)
    rows = combine(sectors)
    gaps = [(b[0]-a[1],i+1) for i,(a,b) in enumerate(zip(rows,rows[1:]))]
    sep, index = min(gaps)
    check(len(rows) == 278 and sep > 22*10**6, 'claimed count or separation')
    check(rows[index][1]-rows[index-1][0] < 23*10**6, 'near pair')
    check(min(g for g,i in gaps if i != index) > 23*10**6, 'closest pair')
    print('counts by decimal mask', *(len(v) for v in sectors))
    print('index mask lambda_lower lambda_upper')
    for j,(l,h,k) in enumerate(rows,1):
        print('%03d %02d %s %s' % (j,k,fmt(l),fmt(h)))
    print('maximum bracket width',fmt(max(h-l for l,h,k in rows)))
    print('closest indices',index,index+1,'gap in',
          fmt(sep),fmt(rows[index][1]-rows[index-1][0]))
    controls(p,sectors,elliptic,mirror)
    print('PASS | 278 simple positive eigenvalues | 8 controls rejected')


if __name__ == '__main__':
    with localcontext() as ctx:
        ctx.prec = 100
        ctx.rounding = ROUND_HALF_EVEN
        main()

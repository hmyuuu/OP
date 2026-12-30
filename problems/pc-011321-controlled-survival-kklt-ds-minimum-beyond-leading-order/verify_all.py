"""PC-11321. Offline deterministic interval certificate for the smeared KS response."""
from fractions import Fraction as Q
from math import factorial
from functools import lru_cache


class CheckError(Exception):
    pass


def check(ok, msg):
    if not ok:
        raise CheckError(msg)


S = 1 << 288
N = 12
IR = Q(1, 2**38)
UV = 32


def cube_floor(x):
    check(x >= 0, "real root domain")
    a = 1 << ((x.bit_length()+2)//3)
    while a:
        b = (2*a + x//(a*a))//3
        if b >= a:
            break
        a = b
    check(a**3 <= x < (a+1)**3, "integer cube root")
    return a


class I:
    """Closed interval, endpoints are integer multiples of 1/S."""
    __slots__ = ('l', 'h')

    def __init__(self, l, h):
        self.l, self.h = l, h

    def __add__(self, y):
        if isinstance(y, Jet):
            return NotImplemented
        y = num(y)
        return I(self.l+y.l, self.h+y.h)

    __radd__ = __add__

    def __neg__(self):
        return I(-self.h, -self.l)

    def __sub__(self, y):
        return self + (-y)

    def __rsub__(self, y):
        return -self + y

    def __mul__(self, y):
        if isinstance(y, int):
            return I(self.l*y, self.h*y) if y >= 0 else I(self.h*y, self.l*y)
        if isinstance(y, Jet):
            return NotImplemented
        y = num(y)
        w = (self.l*y.l, self.l*y.h, self.h*y.l, self.h*y.h)
        return I(min(w)//S, -((-max(w))//S))

    __rmul__ = __mul__

    def inv(self):
        check(self.l*self.h > 0, "division through zero")
        return I(S*S//self.h, -((-S*S)//self.l))

    def __truediv__(self, y):
        if isinstance(y, int) and y > 0:
            return I(self.l//y, -((-self.h)//y))
        if isinstance(y, Jet):
            return NotImplemented
        return self*num(y).inv()

    def __rtruediv__(self, y):
        return self.inv()*y

    def cube_root(self):
        return I(cube_floor(self.l*S*S), cube_floor(self.h*S*S)+1)

    def inside(self, a, b):
        return self.l > Q(a)*S and self.h < Q(b)*S and self.l <= self.h

    def show(self, n=8):
        def fmt(x):
            z = str(abs(x)).zfill(n+1)
            return ('-' if x < 0 else '') + z[:-n] + '.' + z[-n:]
        return '['+fmt(self.l*10**n//S)+', '+fmt(-((-self.h*10**n)//S))+']'


def num(x):
    if isinstance(x, I):
        return x
    if type(x) is int:
        return I(x*S, x*S)
    x = Q(x)
    return I(x*S//1, -((-x*S)//1))


zero = num(0)
one = num(1)


def hull(x, y):
    return I(min(x.l, y.l), max(x.h, y.h))


def conv(a, b, n):
    return sum((a[i]*b[n-i] for i in range(n+1)), zero)


class Jet:
    """Taylor coefficients through order N. Interval centres may cover a panel."""
    __slots__ = ('v',)

    def __init__(self, v):
        self.v = v

    def __add__(self, y):
        if isinstance(y, Jet):
            return Jet([x+w for x, w in zip(self.v, y.v)])
        return Jet([self.v[0]+y]+self.v[1:])

    __radd__ = __add__

    def __neg__(self):
        return Jet([-x for x in self.v])

    def __sub__(self, y):
        return self + (-y)

    def __rsub__(self, y):
        return -self + y

    def __mul__(self, y):
        if not isinstance(y, Jet):
            return Jet([x*y for x in self.v])
        return Jet([conv(self.v, y.v, n) for n in range(N+1)])

    __rmul__ = __mul__

    def inv(self):
        r = [self.v[0].inv()]
        for n in range(1, N+1):
            r.append(-r[0]*conv(self.v[1:], r, n-1))
        return Jet(r)

    def __truediv__(self, y):
        if isinstance(y, int):
            return Jet([x/y for x in self.v])
        return self * (y.inv() if isinstance(y, Jet) else num(y).inv())

    def __rtruediv__(self, y):
        return self.inv()*y

    def power23(self):
        # 3 b r' = 2 b' r
        b = self.v
        root = b[0].cube_root()
        r = [root*root]
        for n in range(1, N+1):
            r.append(sum((5*k-3*n)*b[k]*r[n-k] for k in range(1, n+1))/(3*n*b[0]))
        return Jet(r)

    def primitive(self, value):
        return Jet([value]+[self.v[i-1]/i for i in range(1, N+1)])


@lru_cache(None)
def values(t):
    # exp(t/64), t/64 <= 1/2. Taylor remainder <= 2/(81! 2^81).
    x = num(t/64)
    u = one
    for k in range(80, 0, -1):
        u = one + x*u/k
    u = u + hull(zero, num(Q(2, factorial(81)*2**81)))
    for _ in range(6):
        u = u*u
    s, c = (u-1/u)/2, (u+1/u)/2
    return s, c, s*c-num(t), num(t)*c/s-1


def base(a, b):
    # The four functions in values are increasing.
    s0, c0, B0, W0 = [hull(x, y) for x, y in zip(values(a), values(b))]
    t = Jet([hull(num(a), num(b)), one]+[zero]*(N-1))
    s = Jet([(c0 if k%2 else s0)/factorial(k) for k in range(N+1)])
    c = Jet([(s0 if k%2 else c0)/factorial(k) for k in range(N+1)])
    s2 = s*s
    B = (2*s2).primitive(B0)
    R = (3*B/2).power23()
    si, ri = s.inv(), R.inv()
    wp = B*si*si
    W = wp.primitive(W0)
    K = 2*W*wp
    # Derivatives of A = h-H, T, and -L
    return (K*ri, B*ri, W*si*si*ri), (t, s, c, B, si, ri, wp, W, K)


def integrate(point, box, radius):
    # integral over symmetric panel via Taylor's theorem with order-N remainder
    x = num(radius)
    v = box.v[N]/(N+1)
    for k in range(N-2, -1, -2):
        v = point.v[k]/(k+1)+x*x*v
    return 2*x*v


def left_half(point, box, radius):
    x = num(radius)
    v = box.v[N]/(N+1)
    for k in range(N-1, -1, -1):
        v = point.v[k]/(k+1)-x*v
    return x*v


def values_at_minus(u):
    x = Q(u,S)
    return values(x)[0]-num(x)


def response(base_pair, h, init, inspect=False):
    (da, dt, dl), (t, s, c, B, si, ri, wp, W, K) = base_pair
    A = da.primitive(init[0])
    T = dt.primitive(init[1])
    L = (-dl).primitive(init[2])
    H = (-da).primitive(init[3])
    J = 3*(2*L+wp*ri)/4
    z = 4*A
    x = -(z+8*B*L)/3
    sig = 4*h/3-2*J
    w = (2*T-4*B*J)*si/3
    d = t*si*sig+w
    st = s-t
    st.v[0] = hull(values_at_minus(t.v[0].l), values_at_minus(t.v[0].h))
    vk = (st*si*sig-w)/2
    vf = sig-vk
    r = W*si
    C = c*si
    vF = r*sig+4*s*L+C*w
    # -f vf-k vk = W(c sig - d)/s
    vP = -A+W*(s/(c+1)*vf+(c+1)*si*vk)
    e = (c+1)*si
    inv_e = e*e
    D = 2/(3*wp)
    e2 = s/(c+1)
    e2 = e2*e2
    if t.v[0].h <= 2*S:
        # (-v_y)/s from the constraint
        m = z*D/2+x*(3*D/2-C)-e2*(1+t*si)*vf-st*si*inv_e*vk
        y = -s*(K*ri+m+r*vF)
    else:
        gap = C*(t*si*si-si/(c+s))+W*si*si
        m = 4*(h*gap-H*C)/3-8*B*L*(3*D/2-C)/3+2*J*(wp*C-W*si*si)
        y = -s*(K*ri+m+(wp*si-C*r)*d+r*vF)
    if inspect:
        return (z, x, vf, vk, vF, vP, y)
    gravity = (x*z+5*x*x/2+2*y*y+4*vP*vP)*ri
    flux = H*(4*vf*vf*e2+4*inv_e*vk*vk+2*vF*vF)
    warp = -4*A*(h+H)*ri
    return gravity, flux, warp


def pi_bound():
    # Machin identity, bracket each alternating arctangent by successive sums.
    def atan(n):
        s = sum(Q((-1)**k, (2*k+1)*n**(2*k+1)) for k in range(36))
        return hull(num(s), num(s+Q(1, 73*n**73)))
    return 16*atan(5)-4*atan(239)


def quadrature():
    points = []
    t = IR
    while t < UV:
        points.append(t)
        t += min(Q(1 << (t.numerator.bit_length()-1), t.denominator*16), Q(1, 16 if t < 4 else 8), UV-t)
    points.append(t)
    panels = []
    for a, b in zip(points, points[1:]):
        m = (a+b)/2
        center, box = base(m, m), base(a, b)
        whole = [integrate(f, g, (b-a)/2) for f, g in zip(center[0], box[0])]
        half = [left_half(f, g, (b-a)/2) for f, g in zip(center[0], box[0])]
        panels.append((a, b, center, box, whole, half))
    # endpoints (see analytic tail estimates)
    A, T = hull(zero, num(4*IR**2)), hull(zero, num(2*IR**2))
    Htail = hull(zero, num(Q(1, 10**15)))
    L = hull(zero, num(Q(1, 10**42)))
    Lend = []
    for p in reversed(panels):
        Lend.append((L, Htail))
        Htail = Htail+p[4][0]
        L = L+p[4][2]
    h = A+Htail
    result = [zero]*3
    samples = []
    for (a, b, center, box, whole, half), (end, hh) in zip(panels, reversed(Lend)):
        lows = A, T, end+whole[2], hh+whole[0]
        highs = A+whole[0], T+whole[1], end, hh
        ranges = [hull(i,j) for i,j in zip(lows, highs)]
        mid = A+half[0], T+half[1], lows[2]-half[2], lows[3]-half[0]
        if a in (1, 3):
            samples.append((base(a,a), h, lows))
        pc = response(center, h, mid)
        pb = response(box, h, ranges)
        result = [r+integrate(f,g,(b-a)/2) for r,f,g in zip(result,pc,pb)]
        A, T = highs[:2]
    return h, result, len(panels), samples

# Spot tests of the formula against a separately assembled first-order system.
def adjoint(sample, flip=-1):
    pair, h, init = sample
    t, s, c, B, si, ri, wp, W, K = pair[1]
    p = list(response(pair, h, init, True))
    if flip >= 0:
        p[flip] = -p[flip]
    z, x, vf, vk, vF, vP, y = p
    D, u = 2/(3*wp), t*si
    e = s/(c+1)
    e = e*e
    fp, kp, Fp = -e*(1+u), (u-1)/e, W*si
    rhs = (4*K*ri, D*(z+3*x), -vF/2+(1+u)*ri,
           vF/2+(1-u)*ri, -e*vf+vk/e-2*Fp*ri,
           -fp*vf-kp*vk+Fp*vF, c*si*y-x*si-2*fp*vf+2*kp*vk)
    constraint = z*D/2+x*(3*D/2-c*si)+vf*fp+vk*kp+vF*Fp+y*si+K*ri
    for i in range(3):
        errors = [(i+1)*l.v[i+1]-r.v[i] for l,r in zip(p,rhs)]+[constraint.v[i]]
        for w in errors:
            check(w.l <= 0 <= w.h and w.h-w.l < S//1000, "adjoint and constraint")


def coefficient(h, parts, boundary=8):
    check(h.inside("0.86985536", "0.86985537"), "KS normalisation")
    pi = pi_bound()
    check(pi.inside("3.14159265358979", "3.14159265358980"), "Machin bounds")
    # e^(-32/3) < 1/42000, verified by the positive Taylor terms
    check(sum(Q(32,3)**k/factorial(k) for k in range(36)) > 42000, "tail exponential")
    check(48*32*10**15 < 42000**4 and 54*32*10**42 < 42000**10,
          "initial UV integrals")
    check(10000*32**2*10**10 < 42000**4, "UV density integral")
    eps = num(4096*IR+Q(1,10**10))
    total = sum(parts)+hull(-eps,eps)
    result = pi*(num(boundary)/3+total/(h*h*h))
    check(result.inside("18.661727", "18.661729"), "on-shell coefficient")
    return result


# Public data from the two tables identified in proof.md, in source order.
# gs, gsM, V dS, corrected CY volume dS, c uplift
DATA = """0.06569470261013641 1.0511152417621825 1.9371301133146932e-19 36459.422060021265 1.026289369671974e-15
0.057086432294056966 0.9133829167049115 1.6919524634086874e-20 44312.07705833885 1.9592253149086956e-16
0.04422587894796107 0.7960658210632992 4.983236298788388e-19 51265.300266328464 4.879987439171781e-15
0.04037614761995601 0.8075229523991202 2.340918167981054e-15 13401.37242750722 2.4224635513240344e-12
0.046594493520483754 0.7455118963277401 2.1127298999674523e-15 8266.123688742147 7.965173957283444e-13
0.040591802573254 0.8118360514650801 2.3826225616554487e-15 7298.805721464625 2.6738474068347435e-12
0.04058907069122918 0.8117814138245837 2.4091722397141934e-15 7366.121701415596 2.670512264205307e-12
0.04058805349668694 0.8117610699337388 2.418565255372502e-15 7388.995399397244 2.6692741390909878e-12
0.040587326075997056 0.8117465215199411 2.425099607625269e-15 7403.966286284613 2.6683907209882634e-12
0.04058568569710274 0.8117137139420548 2.439680325728517e-15 7441.517477965301 2.666395169130493e-12
0.040580931205189096 0.8116186241037819 2.47943116579345e-15 7570.524167733089 2.6605962735977177e-12
0.040566847645366826 0.8113369529073365 2.570694299093352e-15 7951.177176874779 2.6434976746096653e-12
0.04056510393740519 0.8113020787481039 2.57996041872977e-15 7994.06471038242 2.6413934160736697e-12
0.04056349528715586 0.8112699057431172 2.588306135675188e-15 8031.432394980317 2.639456133867949e-12
0.040558897956913954 0.8111779591382791 2.6103428219129743e-15 8139.494886815092 2.6339261253024198e-12
0.04055872727862828 0.8111745455725656 2.6111065456159392e-15 8143.613145926494 2.6337209284631378e-12
0.04054982880567365 0.810996576113473 2.646992798065879e-15 8350.984818327503 2.6230533265849327e-12
0.04054761003103689 0.8109522006207379 2.6543059137259213e-15 8405.913434055587 2.620396717175686e-12
0.040542493702899016 0.8108498740579804 2.6741954820683467e-15 8495.075557768547 2.6143218846918923e-12
0.04053564101307535 0.810712820261507 2.684815431148467e-15 8705.910960233385 2.6061089767895026e-12
0.04053115186262069 0.8106230372524138 2.693210950334079e-15 8816.532831094057 2.600772620148282e-12
0.04052794612437198 0.8105589224874397 2.6959156564517784e-15 8910.727657017167 2.5969526165640168e-12
0.040520180599442755 0.8104036119888551 2.6923048581992924e-15 9174.678395453868 2.587686045835272e-12
0.040504899223618294 0.8100979844723659 2.7065387475078214e-15 9505.232578707377 2.569743687800413e-12
0.04047644599347882 0.8095289198695764 2.649266835589701e-15 10400.814418213502 2.5363944117052014e-12
0.04046432779001168 0.8092865558002337 2.6200015921907725e-15 10761.46261611078 2.5223467009303247e-12
0.046851188973247374 0.749619023571958 2.6520892314268263e-15 6883.651676379887 8.878301946508119e-13
0.04683810052482555 0.7494096083972088 2.617186846074777e-15 6958.339058575857 8.829528765445633e-13
0.04673969941787474 0.7478351906859958 2.394772586283381e-15 7482.997780888017 8.470592418598065e-13
0.04670354389528155 0.7472567023245048 2.3199121387359946e-15 7676.730851569036 8.34208517255176e-13"""


def landscape(beta, rows, show=False):
    check(len(rows) == 30, "row count")
    records = []
    for i, line in enumerate(rows):
        g, gm, v, ve, d = map(num, line.split())
        M = (16,16,18,20,16)[i] if i < 5 else (20 if i < 26 else 16)
        check((gm/g-M).inside("-1e-10", "1e-10"), "flux")
        check(min(g.l, v.l, ve.l, d.l) > 0, "positive data")
        margin = v*g*g*ve*ve.cube_root()/d
        loss = beta/(g*M*M)
        gap = loss-margin
        check(margin.inside(0,1) and loss.inside("1.109","1.566"), "input scales")
        check(gap.inside("0.1247" if i == 0 else "0.60", "0.943"), "curvature demand")
        if i >= 5:
            check(gap.inside("0.64", "0.943"), "extra rows")
        records.append(gap)
        if show:
            name = "main-%d"%(i+1) if i < 5 else "extra-%02d"%(i-4)
            print(name, M, margin.show(6), loss.show(6), gap.show(6))
    check(records[0].inside("0.1247","0.1249"), "smallest gap")
    check(records[5].l > max(g.h for i,g in enumerate(records) if i != 5), "largest gap")


def main():
    h, parts, count, samples = quadrature()
    beta = coefficient(h, parts)
    print("PC-11321 | smeared KS response | exact outward dyadic intervals")
    print("Taylor order", N, "| panels", count, "| h", h.show(11))
    for label, v in zip(("metric+dilaton","three-form","warp"), parts):
        print("truncated integral", label, v.show(10))
    print("beta with both tails", beta.show(9))
    check(len(samples)==2, "adjoint sample count")
    for sample in samples:
        adjoint(sample)
    print("PASS adjoint and constraint jets through degree two at 1 and 3")
    print("row M V0/D beta/(gs M^2) gap")
    rows = DATA.splitlines()
    landscape(beta, rows, True)
    print("PASS 30 conditional gaps > 0.1247, 29 > 0.60, all extras > 0.64")

    def reject(label, test):
        try:
            test()
        except CheckError as e:
            print("REJECT", label, "|", e)
        else:
            raise CheckError("accepted mutation "+label)

    for j, name in enumerate(("Z", "X", "f", "k", "F", "Phi", "y")):
        reject("reverse "+name+" momentum", lambda: adjoint(samples[0], j))
    reject("drop UV term", lambda: coefficient(h, parts, 0))
    reject("reverse warp term", lambda: coefficient(h, parts[:2]+[-parts[2]]))
    reject("halve response", lambda: landscape(beta/2, rows))
    reject("exchange scalar columns", lambda: landscape(beta, [
        " ".join(line.split()[:2]+line.split()[2:4][::-1]+line.split()[4:]) for line in rows]))
    print("PASS 11 negative controls")
    print("Partial Result | no finite-charge or compact stability verdict")


if __name__ == "__main__":
    main()


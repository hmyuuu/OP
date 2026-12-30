"""PC-609. Deterministic interval certificate. See proof.md for the error ledger."""
from math import isqrt, factorial
from bisect import bisect_left


class Reject(Exception):
    pass


def require(ok, why):
    if not ok:
        raise Reject(why)


# Trial energy pi^2 * h / H. Fourier storage uses U, special functions use S.
H = 1 << 22
P = 368
U = 1 << P
Q = 512
S = 1 << Q
A = 48
B = 4096
TOP = 3584
CUT = 8192
STOP = 32768
D = 256
JMAX = 70


class Ball:
    """Integer midpoint and nonnegative radius in units of 1/S."""
    __slots__ = ("v", "e")

    def __init__(self, v, e=0):
        self.v, self.e = v, e

    def __neg__(self):
        return Ball(-self.v, self.e)

    def __add__(self, y):
        return Ball(self.v + y.v, self.e + y.e)

    def __sub__(self, y):
        return Ball(self.v - y.v, self.e + y.e)

    def times(self, i):
        return Ball(i*self.v, abs(i)*self.e)

    def div(self, i):
        require(i > 0, "integer divisor")
        return Ball(self.v//i, self.e//i+2)

    def __mul__(self, y):
        return Ball(self.v*y.v >> Q,
                    ((abs(self.v)*y.e + self.e*(abs(y.v)+y.e)) >> Q)+2)

    def __truediv__(self, y):
        den = abs(y.v)-y.e
        require(den > 0, "division through zero")
        w = (self.v << Q)//y.v
        return Ball(w, ((self.e << Q)+(abs(w)+1)*y.e)//den+2)

    def pad(self, d):
        return Ball(self.v, self.e+d)

    def sign(self):
        require(abs(self.v) > self.e, "unresolved sign")
        return 1 if self.v > 0 else -1


ONE = Ball(S)


def atan_inv(x):
    return Ball(sum((-1)**i * (S//((2*i+1)*x**(2*i+1)))
                    for i in range(128)), 130)


PI = atan_inv(5).times(16) - atan_inv(239).times(4)
PI2 = PI*PI
INVPI = ONE/PI


def log_small(x):
    y = (x-ONE)/(x+ONE)
    require(2*(abs(y.v)+y.e) <= S, "log range")
    z, p, s = y*y, y, Ball(0)
    for i in range(270):
        s = s + p.div(2*i+1)
        p = p*z
    return s.times(2).pad(1)


LN2 = log_small(ONE.times(2))


def euler():
    # Ein(512) - log 512, |E1(512)| < 2^-512
    w = 1 << 1408
    v, s = w, 0
    for i in range(1, 2049):
        v = v*512//i
        s += (1 if i & 1 else -1)*(v//i)
    return Ball(s >> (1408-Q), 4) - LN2.times(9)


CONST = log_small(ONE.times(512)/(PI2.times(A))) - LN2.times(5) - euler()


def modes(h):
    for m in range(1, JMAX//2+1):
        if any(((4*m+4)**2-p*p)*H*d*d >= 10*h*n*n
               for n, d, p in ((2,3,62), (3,4,44), (7,8,32))):
            return m
    raise Reject("angular budget")


def cylindrical(h, m):
    t = Ball(h*(S//H))
    z = PI * Ball(isqrt(t.v*S), 1).div(2)
    r = z*z
    # Simultaneous J0, derivative moment, harmonic sum, its moment.
    term, harm = ONE, Ball(0)
    a, b, c, d = ONE, Ball(0), Ball(0), Ball(0)
    for i in range(1, 273):
        term = -(term*r).div(4*i*i)
        harm = harm + ONE.div(i)
        aux = term*harm
        a = a + term
        b = b + term.times(i)
        c = c + aux
        d = d + aux.times(i)
    a, b, c, d = (x.pad(1) for x in (a,b,c,d))
    # exp(t/A) and sum of terms divided by their indices
    v, f, g = ONE, ONE, Ball(0)
    for i in range(1, 461):
        v = v.times(h).div(H*A*i)
        f = f + v
        g = g + v.div(i)
    coeff = CONST + g.pad(1)
    f = f.pad(1)*INVPI
    inv = ONE.times(2)/z
    j = [a, -(inv*b)]
    y = [coeff*a + c.times(2), coeff*j[1] + inv*(a-d.times(2))]
    for i in range(1,4*m):
        u = inv.times(i)
        j.append(u*j[i]-j[i-1])
        y.append(u*y[i]-y[i-1])
    changes = 0
    removed = 0
    sig = 1
    require((4*m+1)*S > z.v+z.e, "Sturm cutoff")
    for i in range(4*m,3,-1):
        s = j[i].sign()
        changes += int(s != sig)
        sig = s
        if i%4 == 0:
            removed += changes
    return f, j[4::4], y[4::4], removed


def make_table():
    # Weights exp(-n/A) to 2048 bits by powering exp(1/A)^(-1).
    w = 1 << 2048
    v, f = w, w
    for i in range(1, 301):
        v //= A*i
        f += v
    step = w*w//f
    weights = [w]
    for _ in range(STOP):
        weights.append(weights[-1]*step >> 2048)
    shells = {}
    free = []
    for x in range(isqrt(STOP)+1):
        for y in range(min(x, isqrt(STOP-x*x))+1):
            n = x*x+y*y
            if x > y > 0 and n <= TOP:
                free.append(n*H)
            mult = 1 if not x else 4 if not y or x == y else 8
            if n not in shells:
                shells[n] = [0]*(JMAX+1)
            row = shells[n]
            u = n*n-8*x*x*y*y
            # Real parts of (x+iy)^(4j) by the quadratic recurrence.
            prev, cur, norm = 1, u, n**4
            row[0] += mult
            for j in range(1, JMAX+1):
                row[j] += mult*cur
                prev, cur = cur, 2*u*cur - norm*prev
    near = [[] for _ in range(JMAX+1)]
    far = [[0]*D for _ in range(JMAX+1)]
    grid = []
    for n in sorted(shells):
        if n <= CUT:
            grid.append(n*H)
        for j, a in enumerate(shells[n]):
            b = a*weights[n] >> (2048-P+24*j)
            if n <= CUT:
                near[j].append(b)
            else:
                p = far[j]
                r = b//n
                for i in range(D):
                    if r == 0 or r == -1:
                        break
                    p[i] += r
                    r = (r << 12)//n
    return sorted(free), grid, near, far


def fourier(table, h, m, f):
    _, grid, near, far = table
    u = [(U*H)//(n-h) for n in grid]
    values = []
    factor = f
    for j in range(2*m+1):
        s = 0
        for b in reversed(far[j]):
            s = b + ((s*h) >> 34)
        s += sum(map(int.__mul__, near[j], u)) >> P
        values.append(factor*Ball(s << (Q-P), 1 << (Q-P+36)))
        factor = factor.times((B*H)**2).div(h*h)
    return values


def inertia(matrix):
    neg = 0
    for i, row in enumerate(matrix):
        pivot = row[i]
        neg += int(pivot.sign() < 0)
        for k in range(i+1, len(row)):
            target = matrix[k]
            c = row[k]/pivot
            for l in range(k, len(row)):
                target[l] = target[l] - c*row[l]
    return neg


def count(table, h):
    require(5*H < h < TOP*H and h%H, "energy or pole")
    m = modes(h)
    f, j, y, removed = cylindrical(h, m)
    a = fourier(table, h, m, f)
    mat = []
    for i in range(m):
        row = [None]*i
        for l in range(i,m):
            entry = j[i]*j[l]*(a[l-i]-a[l+i+2])
            if i == l:
                entry = entry + j[i]*y[i]
            row.append(entry.pad(S >> 180))
        mat.append(row)
    return bisect_left(table[0], h) - inertia(mat) - removed



def determinant(rows):
    result = ONE
    for k, row in enumerate(rows):
        p = row[k]
        p.sign()
        result = result*p
        for i in range(k+1, len(rows)):
            w = rows[i]
            u = w[k]/p
            for j in range(k+1, len(rows)):
                w[j] = w[j]-u*row[j]
    return result


RANK = 25


def goe(x):
    """Enclose 1 + E'(x/S) for the even sine kernel."""
    require(0 < x <= 5*S, "GOE domain")
    s = Ball(x)
    z = (s*PI).div(2)
    ratio = -(z*z)
    c = [ONE]
    for i in range(1, RANK):
        c.append((c[-1]*ratio).div(2*i*(2*i-1)))
    # Gram matrix G_ij=1/(2i+2j+1). Border uses c and c^T G.
    def gram(v):
        result = []
        for j in range(RANK):
            a = Ball(0)
            for i, t in enumerate(v):
                a = a + t.div(2*(i+j)+1)
            result.append(a)
        return result
    rows = []
    for i, t in enumerate(c):
        u = -(s*t)
        line = gram([(u*y).div(2*(i+j)+1) for j,y in enumerate(c)])
        line[i] = ONE + line[i]
        rows.append(line+[t])
    rows.append(gram(c)+[Ball(0)])
    out = (ONE+determinant(rows)).pad(S >> 45)
    require(out.e <= S >> 42, "GOE uncertainty")
    return out.v-out.e, out.v+out.e


def ks(gaps):
    # Enclose both one-sided suprema. Blocks are pruned by monotonicity.
    n = len(gaps)
    require(S % n == 0, "dyadic sample size")
    unit = S//n
    lows = sorted(x.v-x.e for x in gaps)
    highs = sorted(x.v+x.e for x in gaps)
    require(0 < lows[0] and highs[-1] <= 5*S, "gap range")
    cache = {}

    def ev(x):
        if x not in cache:
            cache[x] = goe(x)
        return cache[x]

    best = [0,0]
    upper = [0,0]
    todo = [(0,n-1)]
    while todo:
        i, j = todo.pop()
        if i > j:
            continue
        if j > i and ((j+1)*unit-ev(lows[i])[0] <= best[0] and
                      ev(highs[j])[1]-i*unit <= best[1]):
            continue
        k = (i+j)//2
        a, b = ev(lows[k])[0], ev(highs[k])[1]
        best[0] = max(best[0], (k+1)*unit-b)
        best[1] = max(best[1], a-k*unit)
        upper[0] = max(upper[0], (k+1)*unit-a)
        upper[1] = max(upper[1], b-k*unit)
        todo.extend(((k+1,j),(i,k-1)))
    return tuple(zip(best,upper)), len(cache)


def interval(lo, hi, places=8):
    def form(n):
        d = 10**places
        return f"{n//d}.{n%d:0{places}d}"
    return "["+form(lo*10**places//S)+", "+form(-((-hi)*10**places//S))+"]"


def show(x):
    return interval(x.v-x.e, x.v+x.e)


def lower_exp(x, d=600):
    # Lower bound on exp(x) by truncation, returned at scale S.
    v, total = S, S
    for i in range(1,d+1):
        v = v*x//i
        total += v
    return total


def ledger(rank=RANK, order=D):
    require(3141*S < 1000*(PI.v-PI.e) and 1000*(PI.v+PI.e) < 3142*S, "pi")
    require(2**512*5*273**2*2240**273 < factorial(273)**2, "Bessel tail")
    require(2**513*75**461 < factorial(461), "exponential tail")
    require(2**514*512**2049 < factorial(2049), "Ein tail")
    require(2**2049 < factorial(301)*48**301, "weight tail")
    require(2**513 < 5**257, "arctangent tail")
    require(2**65*55**(2*rank) < 7**(2*rank)*factorial(2*rank), "cosine tail")
    require(order >= 140 and
            2**(P+20+140)*7**order*S < lower_exp(170)*16**order,
            "far expansion")
    require(2**(P+30+420)*S < lower_exp(682,1000), "lattice tail")
    require(lower_exp(161) > S*2**200, "image exponential")
    for p,a,b in ((62,3,4),(44,2,3),(32,4,7)):
        require(2**50*a**(2*p) <= b**(2*p), "collar decay")
    # T is inside the unit square. Even a crude bound gives fewer than
    # 1600 free pairs with 0<y<x, n<=3584 by the explicit enumeration below.
    require(4*1600*35840*10**6 < 2**50, "min-max shift")


RADIUS = 6
N = 1024
AREA = ONE.div(2)-PI.div(32)
SCALE = AREA*INVPI.div(4)
DELTA = ONE.div(10**6)


def square_root(x):
    require(x.v > x.e, "nonpositive radicand")
    lo = isqrt((x.v-x.e)*S)
    return Ball(lo, isqrt((x.v+x.e)*S)-lo+1)


def check_rate_constant():
    perimeter = ONE + square_root(ONE.times(2)) + PI.div(8)
    bias = perimeter/(PI.times(4)*square_root(SCALE))
    max_coeff = PI.times(4)*square_root(PI.times(2))*square_root(SCALE*square_root(SCALE))
    rate = bias/max_coeff
    require(52442702*S < 10**8*(rate.v-rate.e) and
            10**8*(rate.v+rate.e) < 52442703*S, "asymptotic coefficient")


def endpoints(h):
    return h-RADIUS, h+RADIUS


def check_one(table, i, h):
    a,b = endpoints(h)
    require(count(table,a) == i, "left count")
    require(count(table,b) == i+1, "right count")


def eigen(h):
    return PI2*Ball(h*(S//H), RADIUS*(S//H)) + Ball(0,DELTA.v+DELTA.e)


def statistics(centers):
    levels = [eigen(h) for h in centers]
    gaps = [(b-a)*SCALE for a,b in zip(levels,levels[1:])]
    require(all(g.sign() == 1 for g in gaps), "simplicity")
    print("lambda_1",show(levels[0]))
    print("lambda_1025",show(levels[-1]))
    print("mean gap",show((levels[-1]-levels[0])*SCALE.div(N)))
    print("min gap", interval(min(x.v-x.e for x in gaps),min(x.v+x.e for x in gaps)))
    print("max gap", interval(max(x.v-x.e for x in gaps),max(x.v+x.e for x in gaps)))
    for j in (1,2,3,4,5,6,7,8,10,12):
        x = j*S//4
        n = sum(g.v+g.e <= x for g in gaps)
        require(n == sum(g.v-g.e <= x for g in gaps), "threshold unresolved")
        print(f"s={j}/4  count={n:4d}  GOE", interval(*goe(x)))
    d, evaluations = ks(gaps)
    require(4972802*S <= 10**8*max(a for a,b in d) and
            10**8*max(b for a,b in d) <= 4972934*S, "uniform CDF bound")
    print("sup(empirical-GOE)", interval(*d[0]))
    print("sup(GOE-empirical)", interval(*d[1]))
    print("Kolmogorov", interval(max(a for a,b in d),max(b for a,b in d)))
    print("GOE endpoint evaluations in supremum check",evaluations)
    return d


def control(name, fn, why):
    try:
        fn()
    except Reject as error:
        require(str(error) == why, "unexpected failure for "+name)
        print("REJECT", name, "("+why+")")
        return
    raise Reject("mutation passed: "+name)


def controls(table):
    free, grid, near, far = table
    def damaged(index, h):
        check_one(table, index, h)
    control("shift first bracket up", lambda: damaged(0,CENTERS[0]+H//20),
            "left count")
    control("shift first bracket down", lambda: damaged(0,CENTERS[0]-H//20),
            "right count")
    control("repeat first eigenvalue", lambda: damaged(1,CENTERS[0]),
            "left count")
    control("delete free ground state",
            lambda: check_one((free[1:],grid,near,far),0,CENTERS[0]),
            "left count")
    control("put endpoint on lattice pole", lambda: count(table,13*H),
            "energy or pole")
    control("shorten far series", lambda: ledger(order=145), "far expansion")
    control("lower GOE rank", lambda: ledger(rank=12), "cosine tail")
    control("erase pivot separation", lambda: inertia([[Ball(S,S)]]),
            "unresolved sign")


def main():
    ledger()
    check_rate_constant()
    require(len(CENTERS)==N+1, "missing levels")
    table = make_table()
    require(len(table[0]) <= 1600, "free dimension")
    print("PC-609 | finite spectral certificate")
    print("free pairs up to t=3584",len(table[0]))
    print("arithmetic and analytic tail checks passed")
    for i,h in enumerate(CENTERS):
        check_one(table,i,h)
    require(count(table, CENTERS[-1]+16) == N+1, "last multiplicity")
    print("certified 2050 endpoint counts and one final multiplicity check")
    print("angular constraints", min(modes(h) for h in CENTERS),
          "to",max(modes(h) for h in CENTERS))
    statistics(CENTERS)
    controls(table)
    print("PASS | 1024 consecutive gaps | 8 negative controls rejected")


# Candidate centers in units of pi^2 / H. Each is checked independently.
CENTERS = (
    23435641, 48971170, 65038866, 81439172, 107529503, 115772581, 130342719, 159543548,
    163574748, 183207973, 199182785, 217738830, 224745149, 255665851, 260219072, 280530673,
    285598229, 304422672, 333739114, 336422673, 353131952, 366832413, 383260016, 397271417,
    421952215, 426696613, 438383312, 463068481, 478791615, 481704382, 499970556, 519202964,
    531879908, 546803827, 567882069, 578247635, 589455420, 616019946, 618123756, 628373123,
    643648260, 658821493, 682814348, 705276082, 706113993, 724186596, 742019417, 756112791,
    763406130, 770774347, 785870653, 813908490, 834080938, 834969837, 851189669, 867409802,
    882966421, 903857253, 906178291, 932865530, 937524095, 953691424, 959214233, 974167701,
    997629396, 1007680750, 1026253127, 1043107209, 1058989315, 1079808660, 1086930081, 1101727394,
    1109357801, 1121496768, 1129271978, 1141035025, 1163067867, 1188945239, 1190583191, 1220329615,
    1225527336, 1244963110, 1252211947, 1275133606, 1277687626, 1297040706, 1314642048, 1319381146,
    1334996413, 1355767167, 1369460330, 1373869420, 1392949280, 1408351709, 1412042693, 1439574081,
    1450723972, 1475435913, 1484522428, 1495563348, 1516259308, 1526211145, 1539378990, 1551844767,
    1556699861, 1575041649, 1578630101, 1605216407, 1612107451, 1640314431, 1650642788, 1673086091,
    1688070782, 1690918037, 1705236338, 1716789607, 1736694817, 1742936957, 1764980145, 1778209170,
    1780019418, 1800337916, 1814631205, 1841512221, 1844678463, 1862424345, 1865231870, 1889700136,
    1905138383, 1914390022, 1936673581, 1939488808, 1956174937, 1967030248, 1979923839, 2022486593,
    2025611229, 2029271231, 2043249825, 2050648102, 2064776155, 2083553862, 2095103959, 2099025458,
    2111516889, 2144991256, 2164269029, 2167538711, 2178830595, 2197656303, 2219611140, 2233306086,
    2242139324, 2254571400, 2269398155, 2274705162, 2280205869, 2298505881, 2320503661, 2330161530,
    2345035931, 2362614733, 2388272961, 2396736884, 2421608789, 2424753779, 2434769072, 2441208070,
    2461598005, 2473383245, 2478529770, 2488922376, 2512319600, 2529674128, 2545356356, 2568292182,
    2580643847, 2584498788, 2600879674, 2623672146, 2629924833, 2637550605, 2644296148, 2666453274,
    2687358060, 2696088953, 2708169958, 2717181574, 2746849043, 2757105661, 2767662549, 2787898950,
    2795929799, 2804786882, 2831317434, 2846442169, 2853903085, 2862479263, 2878332646, 2882311229,
    2888697605, 2907852147, 2931372182, 2951608541, 2960696111, 2972296790, 2989971983, 3016319125,
    3020690210, 3037454022, 3041541492, 3064708904, 3072580167, 3095091440, 3097078673, 3111438655,
    3121504887, 3133975458, 3152850936, 3176241637, 3183503875, 3195066619, 3199062851, 3220434849,
    3244478921, 3250721418, 3266563743, 3284610515, 3299358203, 3311611021, 3317682109, 3338817503,
    3351351971, 3358912168, 3378145917, 3387328128, 3404383735, 3420489179, 3425453223, 3444796069,
    3458900076, 3479083400, 3489437717, 3506957616, 3518698463, 3536002159, 3541677690, 3554775551,
    3567226795, 3574549394, 3588591061, 3607598991, 3623322685, 3642551736, 3655593045, 3660770391,
    3679130654, 3699957442, 3703994876, 3728688431, 3742137536, 3765662549, 3772432507, 3786133743,
    3792895983, 3803057799, 3809402046, 3829056360, 3843112515, 3853021792, 3885104872, 3893637969,
    3898431955, 3904171651, 3915633889, 3925848983, 3959053666, 3970984717, 3987763697, 4004292814,
    4022050853, 4029967118, 4041152740, 4049283885, 4072040955, 4091062837, 4091518111, 4102827053,
    4121225342, 4132092598, 4150670474, 4163625581, 4179944059, 4189330442, 4204406530, 4219039370,
    4232117909, 4254879812, 4260518330, 4273631053, 4296072982, 4306854092, 4309731503, 4330400787,
    4338325232, 4347177503, 4365792028, 4382782200, 4386170525, 4414420259, 4423713049, 4433637041,
    4447823373, 4471432492, 4480793226, 4489914770, 4504331122, 4530880380, 4544104002, 4562886489,
    4567110276, 4582879733, 4587697564, 4613274223, 4629469283, 4632985014, 4644616199, 4647504969,
    4667327681, 4681093346, 4686164676, 4703429275, 4715158721, 4739445194, 4750895749, 4780281563,
    4784623176, 4799027401, 4810737014, 4826884841, 4853499907, 4861533802, 4870166553, 4875543483,
    4895704362, 4905113447, 4907885194, 4940762273, 4944029605, 4950011130, 4972798097, 4976152571,
    5000590403, 5022533580, 5038567633, 5048293663, 5069240041, 5072502369, 5081312399, 5102345140,
    5107063660, 5124070816, 5152989276, 5158211134, 5162317417, 5183148600, 5191585926, 5198332522,
    5205476353, 5232445963, 5248260326, 5266000543, 5279501656, 5289549385, 5305343301, 5307826560,
    5329134313, 5337341790, 5355149881, 5384339213, 5402200414, 5420997581, 5427067663, 5442649427,
    5447968694, 5458637848, 5463294133, 5478419099, 5492133512, 5502130213, 5519293118, 5535247539,
    5549633462, 5555488928, 5570053941, 5587864884, 5594431876, 5615619479, 5635002468, 5651104157,
    5659972359, 5668739709, 5699280762, 5707978523, 5719993792, 5730127226, 5749348435, 5759144159,
    5767506120, 5783567052, 5804867414, 5814475625, 5817280805, 5844087886, 5858203511, 5868423996,
    5875251503, 5892930379, 5904745002, 5916913154, 5932590999, 5950296640, 5959917237, 5979477323,
    5993883856, 6003277052, 6013967526, 6026054548, 6045657068, 6070680575, 6083846515, 6096259304,
    6105376682, 6111406722, 6119953283, 6131092466, 6151468426, 6159578671, 6173971166, 6186784182,
    6205732323, 6208215465, 6222666907, 6249180377, 6255854009, 6279949767, 6311953400, 6316123468,
    6318688541, 6347467673, 6359768924, 6373225413, 6379635669, 6389944697, 6398918446, 6408018598,
    6431618127, 6437653423, 6441756161, 6470392656, 6478310403, 6490033377, 6509732137, 6516836507,
    6531580253, 6537607693, 6560509220, 6571322174, 6586493843, 6603540367, 6615282397, 6630813689,
    6659728823, 6679155810, 6688961871, 6694732715, 6704995576, 6718678447, 6727001131, 6738477538,
    6764662727, 6775187678, 6784978431, 6799733389, 6806657775, 6821629396, 6829502729, 6835514121,
    6849679740, 6865565814, 6900437753, 6904969355, 6926436811, 6929029048, 6951947776, 6955185610,
    6979496731, 6989100809, 6995916420, 7023821030, 7046044615, 7056667759, 7068192104, 7076209510,
    7084332141, 7098871334, 7108262364, 7109498033, 7132537796, 7136463269, 7153992756, 7175577746,
    7180690425, 7202940243, 7227063424, 7229411115, 7254363224, 7271058777, 7279950215, 7296819588,
    7304334195, 7322962280, 7329918481, 7350794934, 7352656217, 7378994441, 7384198419, 7408558841,
    7415985071, 7419963519, 7440090746, 7451319578, 7466500851, 7477381597, 7480074872, 7495780140,
    7520002098, 7520878165, 7538993140, 7564026911, 7570933443, 7582104320, 7608546280, 7624370877,
    7632829761, 7638236768, 7668723766, 7674038645, 7684331884, 7687623810, 7725803532, 7738908460,
    7748015562, 7758134505, 7771148645, 7782748792, 7802704603, 7812434409, 7812691432, 7818878532,
    7838926349, 7867473760, 7878442885, 7881003939, 7893673389, 7909264549, 7923599925, 7927730698,
    7947656082, 7975437475, 7979948763, 8001557346, 8018012414, 8031426987, 8036052607, 8059249951,
    8080673161, 8086952363, 8101902363, 8127336030, 8131389332, 8136236178, 8146022912, 8154856465,
    8165651817, 8181531353, 8211602515, 8218674502, 8221430841, 8235383265, 8246598271, 8265575249,
    8287530777, 8300528713, 8313091561, 8328157244, 8341165935, 8347697137, 8362329312, 8375037640,
    8395565255, 8405499763, 8423930297, 8442417635, 8446245851, 8462560151, 8478085398, 8494040384,
    8504706859, 8509106800, 8530434151, 8546677457, 8550216893, 8560375087, 8588205244, 8605529100,
    8616755332, 8619270635, 8637480902, 8648592944, 8661793965, 8669721150, 8705026894, 8709537209,
    8718709090, 8730289551, 8754675279, 8758339818, 8773727840, 8798042105, 8807309267, 8830692917,
    8845419096, 8854727579, 8868308821, 8877935892, 8889955633, 8893291639, 8898196421, 8914403085,
    8929961835, 8941192415, 8960875120, 8979722134, 8984068599, 8993837285, 9007846049, 9032057803,
    9044063559, 9056631516, 9076587943, 9084055730, 9089340675, 9118772093, 9127956976, 9136780636,
    9168100415, 9181407088, 9186760791, 9203893386, 9210762151, 9224241587, 9256209187, 9265743265,
    9279311117, 9287790437, 9291938051, 9301091903, 9325080823, 9338150449, 9341755299, 9362834601,
    9369250631, 9383542431, 9405328993, 9414927983, 9425440721, 9434630699, 9465686339, 9470831529,
    9473945168, 9483989023, 9493683947, 9509603276, 9539653342, 9541237827, 9556199996, 9577171190,
    9585375110, 9609599598, 9624544783, 9634887262, 9661898002, 9676041106, 9684871485, 9690928278,
    9705864536, 9719388806, 9727005583, 9747305076, 9751707344, 9765532100, 9769494841, 9794963859,
    9803471052, 9821932589, 9833378399, 9843781727, 9856358277, 9883077588, 9899048855, 9905736943,
    9919991506, 9942834523, 9947537119, 9963963079, 9978528302, 9993049557, 9997384941, 10009408941,
    10016414121, 10046166662, 10061019638, 10078440177, 10084527621, 10100077637, 10104929809, 10126183281,
    10131865517, 10141601006, 10156943576, 10178014506, 10180523846, 10193427335, 10205333033, 10221573774,
    10237922499, 10250209732, 10261131356, 10287877565, 10297877179, 10306727069, 10324326668, 10350759136,
    10364549001, 10369334739, 10377725103, 10399403702, 10415846158, 10436326363, 10446037876, 10456540569,
    10481598694, 10489118753, 10498923589, 10515618332, 10520918204, 10536672682, 10546937798, 10553034136,
    10575799853, 10581844785, 10590533339, 10610573802, 10617346052, 10626788761, 10642550705, 10653064563,
    10659075843, 10691819387, 10700146253, 10708101419, 10719707662, 10738393041, 10743578215, 10769837626,
    10791054935, 10795128927, 10824382074, 10844020627, 10858453246, 10868847675, 10889435885, 10893347397,
    10905245176, 10920702645, 10924722848, 10931506109, 10951660540, 10965654969, 10968503846, 10991069834,
    11001750296, 11019258869, 11035233070, 11055329735, 11057360406, 11072600243, 11078495940, 11097194433,
    11114045091, 11141405217, 11147411192, 11155281057, 11166008185, 11186678552, 11191330729, 11203445099,
    11221202825, 11243051949, 11253758107, 11262191043, 11274663138, 11295254048, 11307085368, 11311740565,
    11336846997, 11354453196, 11369988397, 11370615841, 11392885721, 11396035862, 11406052093, 11423212979,
    11435546794, 11439147338, 11457368061, 11475646069, 11486916460, 11496031530, 11525624763, 11547437049,
    11552965088, 11555206290, 11570276115, 11576651106, 11608065414, 11615866864, 11623736059, 11651180830,
    11668086824, 11681673114, 11694166772, 11702838956, 11709240290, 11723255278, 11747250402, 11765911287,
    11794529818, 11796362936, 11804092633, 11812975291, 11824484475, 11835669983, 11842396755, 11866761189,
    11870700633, 11878321450, 11894631269, 11898542667, 11914157061, 11930580540, 11944627787, 11952714831,
    11980411091, 11995182503, 12000683014, 12018875252, 12031100584, 12043320004, 12063619959, 12083790484,
    12108311738, 12112140806, 12120183894, 12134833881, 12149046420, 12166522891, 12185096596, 12194213797,
    12212347947, 12219429237, 12227128979, 12238235567, 12245548135, 12279453583, 12283985148, 12296168085,
    12323644893, 12333181914, 12341076658, 12351836983, 12364357716, 12378375675, 12389613399, 12393646511,
    12405599993, 12433142128, 12443375270, 12453278161, 12457766500, 12470039548, 12479670377, 12506660371,
    12531403717, 12541163595, 12550378191, 12569548853, 12583231086, 12589084846, 12600785387, 12626905062,
    12645753992, 12666691541, 12675979428, 12692182318, 12702036583, 12706478067, 12719565428, 12726021041,
    12735201429, 12750675095, 12757666321, 12773688632, 12804653860, 12817632341, 12828407572, 12834821091,
    12842017131, 12858415019, 12872523813, 12893568620, 12905688841, 12908595199, 12923681731, 12940584322,
    12955251134, 12958073533, 12988900346, 13014682603, 13023639798, 13035610854, 13039894505, 13074573547,
    13076307279, 13101372987, 13102925510, 13114843384, 13127876622, 13141041678, 13159477556, 13169658162,
    13184982754, 13197475301, 13209126947, 13217092368, 13221356041, 13230374015, 13246145628, 13257341291,
    13271438014, 13280519735, 13299286732, 13319818679, 13345845279, 13352814480, 13372534455, 13388150889,
    13392344303, 13413942477, 13418205786, 13420844292, 13442826517, 13450840219, 13474822973, 13489380653,
    13511026333, 13523137529, 13524505183, 13554448390, 13562195248, 13572688708, 13590100703, 13614712684,
    13631434631, 13634384147, 13646101835, 13656037557, 13675905733, 13690617743, 13698694700, 13705733602,
    13715315632, 13730102179, 13745603697, 13752831165, 13763227148, 13774687895, 13775808170, 13782940308,
    13813135147, 13837393259, 13854579813, 13871865916, 13882903426, 13899011540, 13912205832, 13916795956,
    13929928592, 13945830123, 13971015736, 13976356682, 13994421187, 14007290970, 14015828814, 14034192468,
    14060093256, 14074406518, 14082391623, 14103232993, 14107102318, 14125943096, 14142871425, 14153418660,
    14155591093,
)


if __name__ == "__main__":
    main()

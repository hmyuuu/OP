"""Deterministic exact and outward-rounded checks for the PC-6568 partial result.

No files, network, random numbers, external packages or worker processes.
This checks the stated identities, constants and examples. It is not a
formalization of the asymptotic complexity arguments.
"""
from fractions import Fraction as F
from itertools import product
from math import isqrt


class Rejected(Exception):
    pass


def require(condition, reason):
    if not condition:
        raise Rejected(reason)


def negative(name, expected, run):
    try:
        run()
    except Rejected as exc:
        if str(exc) != expected:
            raise
        print("REJECT", name, "-", expected)
        return 1
    raise AssertionError("negative control survived: " + name)


def norm_sq(v):
    return sum(x*x for x in v)


def distance_sq(x, y):
    return norm_sq(a-b for a, b in zip(x, y))


def deletion_test():
    # Integer grid, with both vectors and eta scaled by 20.
    count = 0
    eta = 2
    for u in [(20, 0, 0, 0), (12, -16, 0, 0), (10, -10, -10, 10)]:
        require(norm_sq(u) == 400, "unit target")
        masses = sorted((x*x for x in u), reverse=True)
        for v in product((-10, -2, 0, 1, 2, 10), repeat=4):
            keep = [x if abs(x) > eta else 0 for x in v]
            gain = distance_sq(keep, u) - distance_sq(v, u)
            for r in range(1, 5):
                excess = max(0, gain-sum(masses[r:]))
                require(excess**2 <= 4*r*eta**2*400, "deletion bound")
                count += 1
    return count


def schedule_test(stride=8):
    # Rational tail charges, unrelated to the simulator's own deletion sizes.
    weights = [F(0)] * 31
    weights[0], weights[8], weights[2] = F(1, 4096), F(1, 8192), F(1, 8192)
    require(sum(weights) <= F(stride, 2**14), "insufficient schedule budget")
    costs = [sum(weights[j::stride]) for j in range(stride)]
    require(sum(costs) == sum(weights), "residue partition")
    require(4*sum(x > F(1, 4096) for x in costs) <= stride, "residue majority")
    for j in range(stride):
        points = [0] + list(range(1+j, len(weights)+1, stride)) + [len(weights)+1]
        require(all(0 < b-a <= stride for a,b in zip(points,points[1:])), "span length")


def constants():
    unit = F(1, 2**16)
    require(2*(2+unit)+unit < 5, "local defect factor")
    require(F(1, 4096)+7*unit < F(1, 1024), "accumulated error")
    require(F(3, 32) < F(1, 6), "decision margin")
    require(F(1, 2)+F(1, 8)+F(3, 4) <= 2, "top residual")
    require(F(1, 2)+1+F(1, 2) <= 2, "bottom residual")
    require(2*F(1, 2)+2 <= 3, "combined residual")
    require(2*F(5, 4)+2*3 <= 9 and 9+2*F(1, 2) <= 10, "telescoping")
    require(10+2+F(1, 8) < 16, "within-cycle bound")
    # x - x^3/6 is concave for x >= 0. Check both ends.
    for x in (F(2, 3), F(2)):
        require(x-x**3/6 >= F(1, 2), "sine gap")
    require(F(3, 4)-F(32, 1024) > F(2, 3), "compiled decision gap")
    require((F(5, 6)-F(10, 1024))**2 > F(2, 3), "rotation example gap")
    require(2*F(5, 6)-F(20, 1024) > 1, "hybrid lower bound")
    for beta in (F(0), F(1, 2), F(99, 100), F(9999, 10000)):
        d = max(1, -(-beta // (2*(1-beta))))
        require((2*d+1)*beta-2*d <= 0, "compilation exponent")


# Affine quadratic atoms. A phase term (mask, a) denotes a times the
# parity on mask modulo four. This includes 2xy = x+y-(x XOR y).
def bit(x):
    return bin(x).count("1") & 1


def compact(terms):
    table = {}
    for mask, a in terms:
        table[mask] = (table.get(mask, 0)+a) % 4
    return [(m, a) for m,a in table.items() if m and a]


def gauss(n, constraints, terms, wrong_odd=False):
    """Return the Gaussian integer sum as (real, imaginary)."""
    equations = list(constraints)
    phase = 0
    re, im = 1, 0
    free = (1 << n)-1
    while free or equations:
        terms = compact(terms)
        if equations:
            mask, rhs = equations.pop()
            if not mask:
                if rhs:
                    return (0, 0)
                continue
            pivot = mask & -mask
            free ^= pivot
            equations = [(m ^ mask, b ^ rhs) if m & pivot else (m,b)
                         for m,b in equations]
            rest = []
            for m, a in terms:
                if m & pivot:
                    m ^= mask
                    if rhs:
                        phase += a
                        a = -a
                rest.append((m, a))
            terms = rest
            continue
        pivot = free & -free
        free ^= pivot
        linear = a = 0
        rest = []
        for m, coeff in terms:
            if m & pivot:
                m ^= pivot
                a += coeff
                if coeff % 2:
                    linear ^= m
            rest.append((m, coeff))
        a %= 4
        if a % 2 == 0:
            re, im = 2*re, 2*im
            equations.append((linear, a//2))
        else:
            sign = 1 if a == 1 else -1
            re, im = re-sign*im, im+sign*re
            rest.append((linear, a if wrong_odd else -a))
        terms = rest
    for _ in range(phase % 4):
        re, im = -im, re
    return re, im


def check_gauss(wrong=False):
    count = 0
    for n in range(2, 6):
        full = (1 << n)-1
        for a,b,c in product(range(4), repeat=3):
            terms = [(full,a), (1,b), (2,c), (full ^ 1, 2), (3, -1)]
            for constraints in ([], [(full,1)], [(1,0),(3,1)], [(1,0),(1,1)]):
                counts = [0]*4
                for z in range(1 << n):
                    if all(bit(z&m) == r for m,r in constraints):
                        counts[sum(t*bit(z&m) for m,t in terms) % 4] += 1
                exact = (counts[0]-counts[2], counts[1]-counts[3])
                require(gauss(n, constraints, terms, wrong) == exact, "phase sum mismatch")
                count += 1
    return count


def real_gram(n, left, right, prefix=()):
    lc, lp = left
    rc, rp = right
    r, i = gauss(n, list(lc)+list(rc)+list(prefix), [(m,-a) for m,a in lp]+list(rp))
    require(i == 0, "real example")
    return r


def solve(matrix, rhs):
    # Exact Gauss-Jordan for the independent atom columns in the example.
    aug = [[F(v) for v in row]+[F(b)] for row,b in zip(matrix,rhs)]
    for j in range(len(aug)):
        pivot = next((k for k in range(j,len(aug)) if aug[k][j]), None)
        require(pivot is not None, "singular example Gram matrix")
        aug[pivot], aug[j] = aug[j], aug[pivot]
        scale = aug[j][j]
        aug[j] = [x/scale for x in aug[j]]
        for k in range(len(aug)):
            if k != j:
                aug[k] = [x-aug[k][j]*y for x,y in zip(aug[k],aug[j])]
    return [row[-1] for row in aug]


def certificate_test(omit=False, prefix_error=False):
    # A 100-bit dense column plus an interfering singleton, encoded using
    # a deliberately nonorthogonal basis. The source vector has norm < 2.
    n = 100
    z = (1 << 99)+13
    dense = ([], [(1, 2)])
    single = ([(1 << j, (z >> j) & 1) for j in range(n)], [])
    source = [(dense, F(1, 1 << 73)), (single, F(3, 4))]
    atoms = [dense] if omit else [dense, single]
    gram = [[real_gram(n,a,b) for b in atoms] for a in atoms]
    rhs = [sum(c*real_gram(n,a,b) for b,c in source) for a in atoms]
    coefs = solve(gram,rhs)
    total = sum(c*d*real_gram(n,a,b) for a,c in source for b,d in source)
    lost = total-sum(c*y for c,y in zip(coefs,rhs))
    T = 127
    delta = F(1, 65536*(T+1))
    require(0 <= lost <= delta**2, "projection defect")
    require(lost == 0, "exact projection")
    eta = delta/2
    leaves = {}
    stack = [(0, 0, [])]
    while stack:
        depth, value, prefix = stack.pop()
        mass = sum(c*d*real_gram(n,a,b,prefix)
                   for a,c in zip(atoms,coefs) for b,d in zip(atoms,coefs))
        if mass <= eta**2:
            continue
        if depth == n:
            leaves[value] = mass
        else:
            for b in (0, 1):
                stack.append((depth+1, value+(b << depth),
                              prefix+[(1 << depth,b ^ int(prefix_error))]))
    require(leaves == {z:(F(3,4)-F(1,1 << 73))**2}, "prefix decoding")


# A small polynomial ring for checking the two components of (6) as
# formal identities in s, c, lambda and a = <g,Bg> = 2 gamma.
class Poly:
    def __init__(self, obj):
        if isinstance(obj, Poly):
            self.d = obj.d
        elif isinstance(obj, dict):
            self.d = {k:v for k,v in obj.items() if v}
        elif isinstance(obj, str):
            self.d = {obj:F(1)}
        else:
            self.d = {"":F(obj)} if obj else {}

    def __add__(self, other):
        d = self.d.copy()
        for m, a in Poly(other).d.items():
            d[m] = d.get(m, 0)+a
        return Poly(d)

    __radd__ = __add__

    def __neg__(self):
        return self*(-1)

    def __sub__(self, other):
        return self+(-Poly(other))

    def __rsub__(self, other):
        return -self+other

    def __mul__(self, other):
        d = {}
        for m, a in self.d.items():
            for n, b in Poly(other).d.items():
                k = "".join(sorted(m+n))
                d[k] = d.get(k,0)+a*b
        return Poly(d)

    __rmul__ = __mul__


def residual_test(h_factor=F(1,2), sign=-1):
    s,c,lam,a = map(Poly,"scla")
    # In formal coordinates g,Bg, B sends (x,y) to (-y,x).
    def B(v):
        return [-v[1],v[0]]

    def D(v):
        return [v[0]+2*a*v[1],-v[1]]

    def comb(*pairs):
        return [sum(w*v[j] for w,v in pairs) for j in range(2)]

    g = [Poly(1),Poly(0)]
    w = [Poly(F(-1,2)),Poly(F(1,2))]
    h = comb((h_factor,w),(-h_factor*(a-1)*F(1,2),g))
    top, bot = comb((1,g),(s*s,h)), comb((s,w))
    lhs1 = comb((1,D(comb((c,top),(-s,bot)))),(-lam,top))
    lhs2 = comb((1,B(comb((s,top),(c,bot)))),(-lam,bot))
    rhs1 = comb((c-s*s*(a-1)*F(1,2)-lam,g),(s*s*(2-c-lam),h))
    rhs2 = comb((s*s*s,B(h)),(s*(c-1),B(w)),(s*(1-lam),w))
    require(all(not (x-y).d for x,y in zip(lhs1+lhs2,rhs1+rhs2)), "formal residual identity")
    # Independently substitute the second-order Taylor polynomials into
    # the original matrix equation. The scalar gamma is a/2.
    c2 = 1-s*s*F(1,2)
    l2 = 1+sign*a*s*s*F(1,2)
    r0 = comb((1,D(comb((c2,top),(-s,bot)))),(-l2,top))
    r1 = comb((1,B(comb((s,top),(c2,bot)))),(-l2,bot))
    for component, min_degree in zip(r0+r1, (4,4,3,3)):
        require(all(m.count("s") >= min_degree for m in component.d),
                "uncancelled low-order term")


# Outward-rounded fixed-point real intervals. Endpoints are integers in
# units of 2^-224. There are no machine floating-point conversions.
SCALE = 1 << 224


class I:
    __slots__ = ("lo", "hi")

    def __init__(self, a, b=None):
        if b is None:
            v = F(a)*SCALE
            self.lo = v.numerator//v.denominator
            self.hi = -(-v.numerator//v.denominator)
        else:
            self.lo, self.hi = a,b

    def __neg__(self):
        return I(-self.hi, -self.lo)

    def __add__(self, other):
        return I(self.lo+other.lo,self.hi+other.hi)

    def __mul__(self, other):
        p = (self.lo*other.lo, self.lo*other.hi, self.hi*other.lo, self.hi*other.hi)
        return I(min(p)//SCALE,-(-max(p)//SCALE))

    def inside(self, low, high):
        return low*SCALE <= self.lo <= self.hi <= high*SCALE


def sqrt_interval(x):
    x = F(x)*SCALE*SCALE
    lo = isqrt(x.numerator//x.denominator)
    return I(lo,lo+int(lo*lo != x))


def dot(x,y):
    return sum((a*b for a,b in zip(x,y)), I(0))


def square(matrix):
    cols = list(zip(*matrix))
    return [[dot(row,col) for col in cols] for row in matrix]


def controlled_reflection_test(wrong=False):
    # Every computational input of a five-bit OR circuit. Scratch is
    # returned to zero, and zero data never leaves the clean sector.
    for z, probe in product(range(32), range(2)):
        x = [(z >> j) & 1 for j in range(5)]+[0]*4
        gates = []
        for j in range(1,5):
            a,b,t = (0 if j == 1 else 3+j), j, 4+j
            gates.extend([(a,a,t), (b,b,t), (a,b,t)])
        for backwards in (False, True):
            for a,b,t in (reversed(gates) if backwards else gates):
                x[t] ^= x[a] & x[b]
                require(z or not any(x), "scratch disturbance")
            if not backwards:
                phase = x[-1] ^ (0 if wrong else probe & x[-1])
        require(not any(x[5:]) and phase == int(z != 0 and not probe),
                "controlled reflection")


def cycle_matrix(mu, k, protect=True, reverse=False):
    # Realification of the plus branch. A is the reflection
    # [[mu,nu],[nu,-mu]]. For real A the other branch is its conjugate.
    s = I(F(1,k))
    c = sqrt_interval(1-F(1,k*k))
    nu = sqrt_interval(1-mu*mu)
    A = [[I(mu),nu],[nu,I(-mu)]]
    cols = []
    for col in range(8):
        v = [I(int(j == col)) for j in range(8)]
        out = []
        for b in (0,4):
            u = [c*v[b+j]+(-s)*v[b+j+2] for j in range(2)]
            if protect:
                u[1] = -u[1]
            # Multiplication by i swaps the real and imaginary sectors.
            vals = [s*v[4-b+j]+c*v[4-b+j+2] for j in range(2)]
            w = [dot(row,vals) for row in A]
            if (b == 0) != reverse:
                w = [-x for x in w]
            out.extend(u+w)
        cols.append(out)
    return [list(row) for row in zip(*cols)]


def interval_run(mu, k=1024, protect=True, reverse=False, short=False):
    require(k >= 1024 and not (k & (k-1)), "power-of-two test parameter")
    cycles = 2*k*k if not short else k*k
    matrix = cycle_matrix(mu, k, protect, reverse)
    for j in range(cycles.bit_length()):
        v = [row[0] for row in matrix]
        total = dot(v,v)
        require(total.lo <= SCALE <= total.hi and total.hi-total.lo < SCALE >> 110,
                "interval norm check")
        outside = v[1:4]+v[5:8]
        require(dot(outside,outside).hi <= F(81,k*k)*SCALE, "work leakage")
        if 1 << j < cycles:
            matrix = square(matrix)
    a,b = v[:4],v[4:]
    # After S dagger and H the accepted work vector is (u+i conjugate(u))/2.
    # For u=a+ib its probability is ||a+b||^2/2 = 1/2 + a.b.
    plus = [x+y for x,y in zip(a,b)]
    direct = I(F(1,2))*dot(plus,plus)
    accept = I(F(1, 2))+dot(a,b)
    require(max(direct.lo,accept.lo) <= min(direct.hi,accept.hi), "readout convention")
    require(accept.hi-accept.lo < SCALE >> 110, "interval width")
    if mu >= F(1,3):
        require(accept.inside(0,F(1,3)), "NO readout gap")
    elif mu <= -F(1,3):
        require(accept.inside(F(2,3),1), "YES readout gap")
    elif not mu:
        require(accept.lo <= SCALE//2 <= accept.hi, "zero bias")
    if mu == 1:
        require(dot(b,b).inside(F(2,3),1), "coordinate-deletion example")
    return accept


def enclosure(x):
    # A decimal enclosure with six places, printed by floor/ceiling.
    unit = 10**6
    def fmt(y):
        return ("-" if y < 0 else "") + "%d.%06d" % divmod(abs(y),unit)
    return "["+fmt(x.lo*unit//SCALE)+", "+fmt(-(-x.hi*unit//SCALE))+"]"


def spread_test(recombine=True):
    # d=3. The active work branch goes through H^tensor d, masks,
    # controlled J and the inverse spreading circuit. Both factors 1/sqrt(8)
    # are deferred until the end. Enumerate all final forward masks.
    width = 8
    for mask in range(1 << width):
        amplitudes = [int(mask >> j & 1) for j in range(width)]
        if recombine:
            for step in (4,2,1):
                for j in range(width):
                    if not j & step:
                        a,b = amplitudes[j],amplitudes[j+step]
                        amplitudes[j],amplitudes[j+step] = a+b, a-b
        norm_denominator = width**2 if recombine else width
        require(F(norm_sq(amplitudes),norm_denominator) == F(bin(mask).count("1"),width),
                "spread projection norm")
        if mask == (1 << width)-1:
            require(amplitudes[0]**2 == norm_denominator and not any(amplitudes[1:]),
                    "clean recombination")


def mask_test(d=512):
    # One instance of the norm bound for the frozen-mask hybrid.
    k,b,K = 1024,32,2**48
    M = 2*k*k
    require(d > b and M*M*K*2**40 < 1 << (d-b), "mask hybrid bound")
    require(F(5,6)-F(10,k)-F(1,2**20) > F(4,5), "mask separation")


def main():
    print("PC-6568 | exact and interval verification")
    constants()
    schedule_test()
    print("PASS constants, shifted checkpoints, decision margins and exponents")
    print("PASS squared-error deletion inequality |", deletion_test(), "cases")
    print("PASS affine phase sums vs enumeration |", check_gauss(), "cases")
    certificate_test()
    print("PASS rational Gram projection and 100-qubit heavy-prefix recovery")
    residual_test()
    print("PASS symbolic residual (6) and cancellation through order two")
    controlled_reflection_test()
    print("PASS elementary reflection with clean scratch | 64 cases")
    print("Ideal cycles | k=1024 | M=2097152 | 224 fractional bits")
    for a in (-6,-5,-4,-3,-2,0,2,3,4,5,6):
        mu = F(a,6)
        print("  mu=%4s  acceptance %s" % (mu, enclosure(interval_run(mu))))
    print("PASS dyadic times and final readout gaps")
    spread_test()
    mask_test()
    print("PASS 256 spreading masks and coordinate-deletion bound")
    controls = [
        ("insufficient stride", "insufficient schedule budget", lambda: schedule_test(4)),
        ("odd elimination sign", "phase sum mismatch", lambda: check_gauss(True)),
        ("missing atom", "projection defect", lambda: certificate_test(omit=True)),
        ("flipped prefix", "prefix decoding", lambda: certificate_test(prefix_error=True)),
        ("wrong correction h", "formal residual identity", lambda: residual_test(F(1,3))),
        ("wrong eigenphase sign", "uncancelled low-order term", lambda: residual_test(sign=1)),
        ("missing flag CZ", "controlled reflection", lambda: controlled_reflection_test(True)),
        ("unprotected work", "work leakage", lambda: interval_run(F(1,3),protect=False)),
        ("reversed probe phase", "NO readout gap", lambda: interval_run(F(1,3),reverse=True)),
        ("half the cycles", "YES readout gap", lambda: interval_run(F(-1,3),short=True)),
        ("missing inverse spread", "clean recombination", lambda: spread_test(False)),
        ("too few spread bits", "mask hybrid bound", lambda: mask_test(96))
    ]
    count = sum(negative(*test) for test in controls)
    print("PASS | %d/%d negative controls rejected for the intended reason" % (count,len(controls)))


if __name__ == "__main__":
    main()

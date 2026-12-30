#!/usr/bin/env python3
"""Exact finite certificates and adversarial checks for PC-13043.

No network, files, subprocesses, random choices or floating-point arithmetic.
The analytic all-time comparisons are proved in proof.md.
"""
from collections import Counter
from itertools import product
from fractions import Fraction as Q


class Failure(Exception):
    pass


def check(condition, message):
    if not condition:
        raise Failure(message)


class Interval:
    """Closed rational interval with exact endpoint operations."""
    __slots__ = ("lo", "hi")

    def __init__(self, lo, hi=None):
        self.lo = Q(lo)
        self.hi = self.lo if hi is None else Q(hi)
        check(self.lo <= self.hi, "interval order")

    @staticmethod
    def wrap(x):
        return x if isinstance(x, Interval) else Interval(x)

    def __neg__(self):
        return Interval(-self.hi, -self.lo)

    def __add__(self, other):
        b = self.wrap(other)
        return Interval(self.lo+b.lo, self.hi+b.hi)

    __radd__ = __add__

    def __sub__(self, other):
        return self + (-self.wrap(other))

    def __rsub__(self, other):
        return -self + other

    def __mul__(self, other):
        b = self.wrap(other)
        v = [self.lo*b.lo, self.lo*b.hi, self.hi*b.lo, self.hi*b.hi]
        return Interval(min(v), max(v))

    __rmul__ = __mul__

    def __truediv__(self, other):
        b = self.wrap(other)
        check(b.lo*b.hi > 0, "divisor contains zero")
        return self * Interval(1/b.hi, 1/b.lo)

    def __pow__(self, n):
        check(type(n) is int and n >= 0, "power domain")
        ends = [self.lo**n, self.hi**n]
        if n and n % 2 == 0 and self.lo <= 0 <= self.hi:
            ends.append(Q(0))
        return Interval(min(ends), max(ends))

    def inside(self, left, right):
        return self.lo > Q(left) and self.hi < Q(right)


def cover(tag, left, right, predicate):
    """Exact bisection, including both endpoints of each subinterval."""
    stack = [(Q(left), Q(right), 0)]
    leaves = 0
    while stack:
        a, b, depth = stack.pop()
        if predicate(Interval(a, b)):
            leaves += 1
            continue
        check(depth < 16 and a < b, tag)
        mid = (a+b)/2
        stack.extend([(a, mid, depth+1), (mid, b, depth+1)])
    return leaves


class Map:
    def __init__(self, amplitude=Q(7, 10), power=101, d=Q(1, 100), linear=2):
        self.c, self.m, self.d, self.linear = amplitude, power, d, linear

    def rho(self, x):
        t = x**6
        D = self.d**6
        return Interval(t.lo/(t.lo+D), t.hi/(t.hi+D))

    def h(self, x):
        return self.c*(1-4*x)*(1+2*x**2)*(1-x**self.m)

    def derivatives(self, x):
        k = self.m
        a, b, c = 1-4*x, 1+2*x**2, 1-x**k
        cp, cpp = -k*x**(k-1), -k*(k-1)*x**(k-2)
        abp = -4*b+a*4*x
        abpp = -32*x+4*a
        return (self.c*(abp*c+a*b*cp),
                self.c*(abpp*c+2*abp*cp+a*b*cpp))

    def g(self, x):
        return self.rho(x)*self.h(x)

    def P(self, x):
        return self.linear*x+self.g(x)

    def slope(self, x):
        r = self.rho(x)
        return self.linear+r*self.derivatives(x)[0]+6*r*(1-r)*self.h(x)/x

    def convex(self, x):
        r, h = self.rho(x), self.h(x)
        hp, hpp = self.derivatives(x)
        first = x*hp+6*(1-r)*h
        second = x**2*hpp+12*x*(1-r)*hp+6*(1-r)*(5-12*r)*h
        return first.lo > 0 and second.lo > 0


def geometry(f):
    p = f.P
    check(p(Interval(1)).lo == p(Interval(1)).hi == 2, "saddle identity")
    check(p(Interval(".99")).hi < 0, "inverse branch coverage")
    check((p(Interval("-.15"))+Q(".15")).lo > 1
          and (p(Interval("-.13"))+Q(".13")).hi < Q(".99"), "crossing signs")
    check(f.g(Interval(".007")).lo > Q(".06"), "shooting endpoint")
    bounds = [
        ("expansion", ".99", "1", lambda x: f.slope(x).lo > 150),
        ("crossing slope", "-.15", "-.13", lambda x: f.slope(x).hi < Q("-1.3")),
        ("arc separation", "-.13", ".25", lambda x: (x+f.g(x)).hi < Q(".99")),
        ("inner square", "0", ".041", lambda x: p(x).hi < Q(".99")),
        ("window", ".04", ".041", lambda x: p(x).inside(".668", ".671")),
        ("first predecessor", ".65", ".68", lambda x: p(x).inside("-1.05", "-.72")),
        ("exterior", "-1.1", "-.75", lambda x: p(x).lo > 3),
        ("positive force factor", "0", ".01", lambda x: f.h(x).inside(".6", ".8")),
        ("scaled derivatives", "0", ".007", f.convex)
    ]
    counts = [cover(*row) for row in bounds]
    a = Interval(".668", ".671")-Interval("0", ".01")
    b = Interval("-1.05", "-.72")-Interval(".04", ".041")
    check(a.inside(".65", ".68") and b.inside("-1.1", "-.75") and
          3-a.hi > 1 and Q(".041") < Q(".99"), "two-step lobe inclusion")
    return counts


def window_orbit(shift=0):
    """Prove 100000 consecutive Q positions for an entire rational rectangle.

    Use integer endpoints in units 10^-45. The velocity update is monotone
    in both coordinates by the scaled derivative certificate on [0,e].
    """
    D = 10**45
    x0 = 405*D//10000
    X0 = x0+D//10**17
    x = (60535646394439735+shift)*(D//10**19)
    X = x+D//10**18
    check(40*D <= 1000*x0 <= 1000*X0 <= 41*D and
          0 < x <= X < D//100, "rectangle in W")
    check((X-x)*(X0-x0)*10**35 == D**2, "rectangle area")
    v, V = x-X0, X-x0
    D2 = D*D
    scale = (D//100)**6

    def scaled(k):
        # Floor of D*g(k/D) with (1 - (k/D)^101) replaced by 1.
        sixth = k**6
        return (7*(D-4*k)*(D2+2*k*k)*sixth)//(10*D2*(sixth+scale))

    check(D < 100**101, "wall rounding")
    inside = 0
    for i in range(1, 100001):
        check(0 < x <= X < 7*D//1000, "finite orbit in Q")
        # The omitted term of the scaled force is between 0 and 1.
        v += scaled(x)-1
        V += scaled(X)+1
        y, Y = x+v, X+V
        check(v <= V and 0 < y <= Y < 7*D//1000, "finite orbit in Q")
        if i >= 50000:
            check(400*max(X, Y) < D and 20**7*max(abs(v), abs(V)) < D,
                  "finite orbit in nested cut")
            inside += 1
        x, X = y, Y
    check(inside == 50001, "nested cut levels")
    check(9*9 < 100 and 1+Q(7,10)*3*3 < 8, "area comparison")
    return inside


def jet_product(a, b):
    return [sum(a[i]*b[k-i] for i in range(k+1)) for k in range(4)]


def jet_power(a, k):
    result = [Q(1), Q(0), Q(0), Q(0)]
    for _ in range(k):
        result = jet_product(result, a)
    return result


def elliptic(f, wrong_harmonic=False):
    """Truncate rational Taylor series after degree three, independently of intervals."""
    x = [Q(1, 4), Q(1), Q(0), Q(0)]
    x6 = jet_power(x, 6)
    denominator = x6.copy()
    denominator[0] += f.d**6
    a = [-4*u for u in x]
    b = [2*u for u in jet_power(x, 2)]
    c = [-u for u in jet_power(x, f.m)]
    for factor in (a, b, c):
        factor[0] += 1
    numerator = jet_product(jet_product(x6, a), jet_product(b, c))
    g = []
    for i in range(4):
        y = f.c*numerator[i]-sum(denominator[j]*g[i-j] for j in range(1, i+1))
        g.append(y/denominator[0])
    check(jet_product(denominator, g) == [f.c*q for q in numerator], "series division")
    t, A, B = f.linear+g[1], g[2], g[3]
    check(g[0] == 0 and Q("-1.16") < t < Q("-1.14") and
          Q("-2.81") < A < Q("-2.79") and Q("-5.61") < B < Q("-5.59"),
          "elliptic jet")
    a0 = A/(2*(2-t))
    a2 = A/(2*(t*t-2-t))
    if wrong_harmonic:
        a2 = -a2
    forcing = A*(2*a0+a2)+3*B/4
    check(6 < forcing < 7, "cubic harmonic")


def scales(m=6):
    # If x ~ n^-a, second differences and x^m have the same scaling.
    a = Q(2, m-1)
    spacing = a+1
    growth = -spacing + 1 + 2*spacing
    width = a+growth
    vpower = spacing/a
    area = 1+vpower
    flux = min(1+m, 2*vpower)
    check(2+a == m*a and growth-1 == spacing and
          width == 1+a+spacing == flux/(flux-area), "scale balance")
    check((a, spacing, growth, width, area, flux) ==
          (Q(2,5), Q(7,5), Q(12,5), Q(14,5), Q(9,2), Q(7)), "claimed exponents")


def variational(skip_entry=False, reverse_sign=False):
    """Exhaust every subdomain of three disjoint paths plus an invariant cycle.

    Units are equal atomic areas. Path endpoints abut the exterior. A subset
    maximum transform computes (1) for all domains at once.
    """
    lengths = [2, 4, 5]
    size = sum(lengths)
    total = size+2
    succ = list(range(1, total+1))
    ends = []
    s = 0
    for length in lengths:
        s += length
        ends.append(s-1)
        succ[s-1] = total  # zero boundary value at this dummy exterior
    succ[total-1] = size
    X = (1 << size)-1
    R = (1 << total)-1

    def bits(mask):
        while mask:
            one = mask & -mask
            yield one.bit_length()-1
            mask -= one

    vertices = [tuple(bits(mask)) for mask in range(R+1)]
    area = [len(v) for v in vertices]
    flux = [sum(1 for i in v if not ((mask >> succ[i]) & 1)
                and not (skip_entry and i in ends))
            for mask, v in enumerate(vertices)]
    # Three cells, with recrossings on the paths.
    labels = "ab" + "abca" + "bbcca"
    cells = [sum(1 << i for i, name in enumerate(labels) if name == c) for c in "abc"]
    phi = [flux[m] for m in cells]
    check(all(p > 0 for p in phi), "cell flux")
    profiles = []
    for t in range(8):
        optimum = [v-t*w for v, w in zip(area, flux)]
        for i in range(total):
            bit = 1 << i
            for mask in range(R+1):
                if mask & bit:
                    optimum[mask] = max(optimum[mask], optimum[mask ^ bit])
        check(optimum[X] == sum(max(l-t, 0) for l in lengths)
              and optimum[R] == 2+optimum[X], "tower optimum")
        profiles.append(optimum[R])
        for mask, v in enumerate(vertices):
            u = [0]*(total+1)
            for i in v:
                j = i
                while u[i] < t and ((mask >> j) & 1):
                    u[i] += 1
                    j = succ[j]
            sign = -1 if reverse_sign else 1
            bound = sum(max(0, 1+sign*(u[succ[i]]-u[i])) for i in v)
            check(bound == optimum[mask], "dual attainment")
        slow = sum(m for m,p in zip(cells, phi) if area[m] >= t*p)
        H = sum(p for m,p in zip(cells, phi) if area[m] >= t*p)
        H2 = sum(p for m,p in zip(cells, phi) if area[m] >= 2*t*p)
        E = optimum[X ^ slow]
        check(max(E, t*H2) <= optimum[X] <= E+area[slow]+t*H, "cut sandwich")
    check([profiles[i]-profiles[i+1] for i in range(7)] ==
          [sum(l > i for l in lengths) for i in range(7)], "survival difference")
    return (R+1)*len(profiles)


def packets(k, paired, h, perturb=False):
    m, ell = 4**k, 2**k
    delta = Q(1, 16**k * k*k)
    if paired:
        specs = [(m, ell, delta), (1, 1, m*delta)]
    else:
        specs = [(m, 1, delta), (1, ell+int(perturb), m*delta)]
    counts, hist, words = Counter(), Counter(), Counter()
    moment, total = Q(0), Q(0)
    for visits, duration, weight in specs:
        sequence = "O"+"B"*h+("A"*duration+"B"*h)*visits+"O#"
        total += weight*(len(sequence)-1)
        moment += weight*(visits*duration)**2
        # Compress individual contiguous blocks to determine the actual word.
        blocks = []
        for letter in sequence:
            if blocks and blocks[-1][0] == letter:
                blocks[-1][1] += 1
            else:
                blocks.append([letter, 1])
        words["".join(label for label, length in blocks)] += weight
        for label, length in blocks:
            hist[label, length] += weight
        extended = sequence+sequence[:h-1]
        for j in range(1, h+1):
            for key, count in Counter(extended[i:i+j] for i in range(len(sequence))).items():
                counts[key] += weight*count
    return (total, words, hist, counts), moment


def coupling(perturb=False):
    h = 4
    for k in range(1, 6):
        paired, high = packets(k, True, h)
        separate, low = packets(k, False, h, perturb)
        check(paired == separate, "packet marginals")
        check(high > low, "occupation moment separation")
        m, ell = 4**k, 2**k
        delta = Q(1, 16**k*k*k)
        check(delta*m*m == delta*m*ell**2 == Q(1,k*k), "moment accounting")
        check((m*ell)**4 == (16**k)**3 and (4**k)**3 == (8**k)**2,
              "packet powers")


def triples(ignore_stop=False):
    """Compare summed returns and direct tuple counts in every length-7 word.

    q = in Q and fast, b = slow (inside Q), o = outside Q and fast.
    """
    cases = 0
    for word in product("qob", repeat=7):
        N = len(word)
        for n in range(1, N+1):
            raw, kept = 0, 0
            for i, letter in enumerate(word):
                if letter == "b":
                    continue
                end = min(i+n, N)
                if not ignore_stop and "b" in word[i:end]:
                    end = word.index("b", i, end)
                same = word[i:end].count(letter)
                raw += same**2
                kept += same**2
                if letter == "q":
                    j = i
                    while j < end and word[j] == "q":
                        j += 1
                    kept -= (j-i)**2
            direct, remainder = 0, 0
            for i, letter in enumerate(word):
                for j in range(i, min(i+n, N)):
                    for k in range(i, min(i+n, N)):
                        if not (letter == word[j] == word[k]):
                            continue
                        path = word[i:max(j, k)+1]
                        if "b" in path:
                            continue
                        direct += 1
                        if letter == "o" or "o" in path:
                            remainder += 1
            check((raw, kept) == (direct, remainder), "stopped triple overlaps")
            check(raw <= N*min(n, N)**2, "window upper bound")
            if "b" not in word and N > n:
                check(n**3 <= 3*2**2*raw, "two-group lower bound")
            runs = "".join(word).replace("b", "q").split("o")
            check(raw-kept <= sum(len(w)*min(n, len(w))**2 for w in runs),
                  "single-run subtraction")
            cases += 1
    return cases


def main():
    print("PC-13043 | exact rational finite certificates")
    counts = geometry(Map())
    print("PASS section 5.1 interval leaves in table order:", *counts)
    print("PASS saddle, homoclinic crossing, inverse window, force and convexity")
    print("PASS area 10^-35: survival through 100002 steps,", window_orbit(), "levels in B(1/400)")
    elliptic(Map())
    print("PASS Taylor jet and resonant cosine forcing in (6,7)")
    scales()
    print("PASS exponents: position 2/5, spacing 7/5, growth 12/5, width 14/5")
    print("PASS accessible scale arithmetic: area 9/2, flux 7, clock 5/2")
    cases = variational()
    print("PASS variational identities and dual attainment:", cases, "domain/time pairs")
    print("PASS stopped triple overlaps and single-run subtraction:", triples(), "word/time pairs")
    coupling()
    print("PASS five paired/separated packets, cyclic word counts to length 4")
    mutations = [
        ("halve force", lambda: geometry(Map(amplitude=Q(7,20))), "inverse branch coverage"),
        ("even wall power", lambda: geometry(Map(power=100)), "exterior"),
        ("double smoothing length", lambda: geometry(Map(d=Q(1,50))), "shooting endpoint"),
        ("lower the window", lambda: window_orbit(-100000), "finite orbit in Q"),
        ("change trace", lambda: elliptic(Map(linear=3)), "elliptic jet"),
        ("reverse second harmonic", lambda: elliptic(Map(), True), "cubic harmonic"),
        ("change neutral order", lambda: scales(8), "claimed exponents"),
        ("omit exterior flux", lambda: variational(skip_entry=True), "tower optimum"),
        ("reverse dual sign", lambda: variational(reverse_sign=True), "dual attainment"),
        ("cross a slow barrier", lambda: triples(True), "stopped triple overlaps"),
        ("extend separated visits", lambda: coupling(True), "packet marginals")
    ]
    for name, trial, expected in mutations:
        try:
            trial()
        except Failure as exc:
            check(str(exc) == expected, "unexpected failure for "+name+": "+str(exc))
            print("REJECT", name, "|", exc)
        else:
            raise Failure("mutation survived: "+name)
    print("PASS all finite checks,", len(mutations), "negative controls rejected")
    print("Scope: no computed verdict on the full asymptotic exponent.")


if __name__ == "__main__":
    main()

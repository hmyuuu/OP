#!/usr/bin/env python3
"""PC-90134. Deterministic certificate checker. Python 3.8+, standard library."""
from functools import lru_cache
from itertools import product
from math import comb, isqrt

if not __debug__:
    raise SystemExit("Run without -O or -OO")


def check(test, msg):
    if not test:
        raise ValueError(msg)


# All intervals are closed. Endpoints are integers in units of 10^-60.
S = 10**60


def up(x, d):
    return -((-x)//d)


class I:
    __slots__ = ("lo", "hi")

    def __init__(self, l, h=None):
        if h is None:
            l = h = l*S
        check(type(l) is int and type(h) is int and l <= h, "interval")
        self.lo, self.hi = l, h

    def __add__(x, y):
        y = as_i(y)
        return I(x.lo+y.lo, x.hi+y.hi)

    __radd__ = __add__

    def __neg__(x):
        return I(-x.hi, -x.lo)

    def __sub__(x, y):
        return x + (-y)

    def __rsub__(x, y):
        return -x + y

    def __mul__(x, y):
        if type(y) is int:
            a, b = x.lo*y, x.hi*y
            return I(min(a, b), max(a, b))
        p = (x.lo*y.lo, x.lo*y.hi, x.hi*y.lo, x.hi*y.hi)
        return I(min(p)//S, up(max(p), S))

    __rmul__ = __mul__

    def __truediv__(x, y):
        if type(y) is int:
            check(y > 0, "integer divisor")
            return I(x.lo//y, up(x.hi, y))
        check(y.lo > 0, "interval divisor")
        return x*I(S*S//y.hi, up(S*S, y.lo))

    def __rtruediv__(x, y):
        return as_i(y)/x

    def __pow__(x, k):
        check(type(k) is int and k >= 0, "integer power")
        if k == 0:
            return I(1)
        p = x**(k//2)
        return p*p*x if k % 2 else p*p

    def sqrt(x):
        return I(isqrt(x.lo*S), isqrt(x.hi*S)+1)

    def encloses(x, k):
        return x.lo <= S*k <= x.hi

    def show(x, n=10):
        def fmt(k):
            a, b = divmod(k, 10**n)
            return str(a)+"."+str(b).zfill(n)
        check(x.lo >= 0, "nonnegative display")
        return "["+fmt(x.lo*10**n//S)+", "+fmt(up(x.hi*10**n, S))+"]"


def as_i(x):
    return x if isinstance(x, I) else I(x)


def log_small(x):
    # ln x on [1,2]. z <= 1/3, 2 sum_{j>=48} z^(2j+1)/(2j+1) <= 3/3^97.
    z = (x-1)/(x+1)
    zz, term, total = z*z, z, I(0)
    for j in range(48):
        total += term/(2*j+1)
        term *= zz
    return total*2 + I(0, up(3*S, 3**97))


LN2 = log_small(I(2))


@lru_cache(maxsize=16000)
def lg_point(k):
    check(k > 0, "log domain")
    a, b, shift = k, S, 0
    while a < b:
        a *= 2
        shift -= 1
    while a >= 2*b:
        b *= 2
        shift += 1
    return shift+log_small(I(a)/b)/LN2


def lg(x):
    return I(lg_point(x.lo).lo, lg_point(x.hi).hi)


def entropy(p):
    return -sum(x*lg(x) for x in p)


def best(items):
    # Choose one concrete operation by its certified lower endpoint.
    return max(items, key=lambda q: q.lo)


def normalize(p):
    m = sum(p)
    check(min(x.lo for x in p) > 0, "strictly positive masses")
    return m, [x/m for x in p]


# For eta = k/100 and n = 1 (n = 1/2 for k=50), the input vector
# is followed by the list of (two output rows, depth, use four-copy test).
DATA = {
    50: ([68008,14938,-19139,8483,66050,-18239,-3196,2832], [
        ([67497,71396,-18564,1415,97745,20996,-2203,57], 1, 1),
        ([33190,92158,-20100,1099,91973,39152,-2799,68], 2, 1)]),
    55: ([68905,18472,-13769,1714,67334,-13548,-953,101], [
        ([81047,58163,-6937,197,99983,1764,-267,2], 5, 1),
        ([41483,89618,-15728,426,99664,8166,-518,6], 5, 1)]),
    57: ([68340,19214,-12609,1310,68214,-12007,-1555,12], [
        ([83012,55416,-6143,208,99988,1445,-366,0], 4, 1),
        ([42698,88645,-17840,743,99570,9219,-780,4], 4, 1)]),
    59: ([65815,19764,-13720,1480,70036,-13410,-1588,8], [
        ([83163,55044,-7334,280,99979,1973,-328,0], 3, 1),
        ([44935,87731,-16834,709,99726,7351,-702,3], 4, 1)]),
    61: ([67683,18917,-12154,1125,68967,-12389,-1515,-48], [
        ([88076,47062,-5249,179,99989,-1413,-118,-1], 3, 1),
        ([47877,85879,-18210,948,99827,5827,-625,2], 3, 1)]),
    63: ([62894,15690,-27948,12127,65364,-22318,-9794,-1894], [
        ([87703,44217,-18740,1276,99358,11276,806,-284], 2, 1),
        ([48113,75430,-44621,2039,96924,24600,351,-456], 2, 1),
        ([25873,83445,-48653,481,88878,45447,5914,-350], 3, 1)]),
    65: ([58637,20595,-31844,12832,65966,-18690,-15491,-4239], [
        ([83148,52287,-18650,2121,97180,23487,1874,-763], 1, 1),
        ([43326,77410,-45565,7358,92403,38108,2822,-1122], 1, 1),
        ([24103,88060,-40796,96,80835,58247,8472,-1013], 2, 1)]),
    67: ([65095,24272,9962,751,70782,-7924,-329,810], [
        ([87429,47221,11231,43,95524,-29574,658,75], 1, 1),
        ([47708,77709,41048,370,94185,-33585,991,145], 1, 1)]),
    69: ([66812,22196,-1144,-842,70390,-9295,601,10], [
        ([90423,42674,1538,-137,98362,-18018,389,-19], 1, 1),
        ([56484,81677,11743,-645,99784,-6538,437,-9], 1, 1),
        ([31550,94769,4797,-442,95664,-28374,2580,-27], 2, 1)]),
    71: ([66796,22081,-1884,-549,70298,-10244,369,10], [
        ([91609,40088,788,-81,98543,-17002,245,-10], 1, 1),
        ([61958,78183,6954,-325,99867,-5139,205,-5], 1, 1),
        ([34709,93761,1971,-262,97387,-22609,2095,-16], 2, 1)]),
    73: ([61340,27198,17539,108,70791,-13097,-2393,1200], [
        ([87237,43387,22518,58,91261,-40875,712,116], 0, 1),
        ([64041,69435,32815,729,95845,-28521,371,108], 1, 1)]),
    75: ([62870,-26259,20507,-376,69020,12594,-2579,-2856], [
        ([88608,-40495,22552,-190,92625,37686,-238,-308], 0, 1),
        ([59982,-65349,46122,-2083,93480,35470,1719,-445], 1, 0),
        ([27683,-74224,60976,-2467,74481,66267,7632,-1669], 1, 1)]),
    77: ([63380,25835,19504,-886,68870,-13638,-1215,1950], [
        ([89905,38518,20815,-273,93498,-35451,-1051,137], 0, 1),
        ([66744,63650,38644,606,95714,-28924,1444,188], 1, 0),
        ([32060,76322,56094,535,79177,-60851,5215,876], 1, 1)]),
}

CLAIM = [6887, 103, 426, 1095, 2375, 4566, 9720, 15950, 25390,
         35751, 50483, 76321, 102545]  # millionths, strict
BP = [7, 25, 74, 169, 318, 627, 1134, 1868, 3001, 4469, 6582, 9355]


def channel(eta, bath):
    g = 1+(1-eta)*bath
    t = eta/g

    @lru_cache(None)
    def kernel(i, j, m, n):
        if i-j != m-n:
            return I(0)
        # Same loss l and same addition h in ket and bra.
        v = I(0)
        for l in range(max(0, i-m), min(i, j)+1):
            h = m-i+l
            c = comb(i, l)*comb(j, l)*comb(m, h)*comb(n, h)
            f = (1-t)**l * (g-1)**h
            # Take square roots separately to avoid loss of relative accuracy.
            v += I(c).sqrt()*t.sqrt()**(i+j-2*l)*f/g.sqrt()**(m+n+2)
        return v
    return kernel


def check_filter(b):
    check(len(b) == 8 and all(0 < sum(u*u for u in row) <= 10**10
          for row in [b[:4], b[4:]]), "invalid filter norm")


def bell(kernel, a, b, j):
    check_filter(b)
    norm = 2*sum(u*u for u in a)*10**10
    p = []
    for x, z in product(range(2), repeat=2):
        w = []
        for r, s, h in product(range(2), range(4), range(4)):
            y = r ^ x
            w.append((1+3*r+6*s, j+3*y+6*h,
                      (-1)**(r*z)*a[4*r+s]*b[4*y+h]))
        total = sum(kernel(i, l, m, n)*(u*v) for i, m, u in w
                    for l, n, v in w if i-l == m-n)
        p.append(total/norm)
    return normalize(p)


def pair(p):
    b, c, d, a = sorted(p, key=lambda x: x.lo)
    return normalize([a*a+b*b, 2*a*b, c*c+d*d, 2*c*d])


def bracket(x, y):
    # One-qubit commutator sign exponent.
    return int(x != y and x != 0 and y != 0)


def symp(i, j, count):
    if count == 1:
        return bracket(i, j)
    # In the four-copy quotient the two coordinate slots pair crosswise.
    return bracket(i//4, j % 4) ^ bracket(i % 4, j//4)


def saving(p, direction, count):
    # Conditional entropy of the erased Pauli coordinate in each class.
    mass, ambiguity = [I(0), I(0)], [I(0), I(0)]
    for i, a in enumerate(p):
        j = i ^ direction
        if j > i:
            b = p[j]
            s = symp(i, direction, count)
            check(s == symp(j, direction, count), "inconsistent parity")
            mass[s] += a+b
            ambiguity[s] += (a+b)*entropy([a/(a+b), b/(a+b)])
    u, v = mass
    saving_per_hit = (ambiguity[0]/u + ambiguity[1]/v)/2
    hits = I(0)
    for _ in range(4):
        hits += u*v/(u+v)
        den = 2*(u+v)
        u, v = u*u/den, v*v/den
    return hits*saving_per_hit


def finish(p, count):
    check(len(p) == 4**count and sum(p).encloses(1), "logical law")
    gain = best(saving(p, d, count) for d in range(1, len(p)))
    return best([I(0), count-entropy(p)+gain])


def block4(p):
    # Use exactly the same Pauli permutation for both syndrome branches.
    b, c, d, a = sorted(p, key=lambda x: x.lo)
    p = [a, b, c, d]
    s, q = normalize([a*a+b*b, 2*a*b, c*c+d*d, 2*c*d])
    law = [I(0)]*16
    for i, j, k in product(range(4), repeat=3):
        l = i ^ j ^ k
        law[4*(i ^ j)+(i ^ k)] += p[i]*p[j]*p[k]*p[l]
    v, r = normalize(law)
    check((1-v-2*s*(1-s)).lo >= 0, "syndrome mass")
    return (v*finish(r, 2)+2*s*(1-s)*finish(q, 1))/4


def protocol(k):
    a, branches = DATA[k]
    check(len(a) == 8 and len(branches) <= 3, "support layout")
    kernel = channel(I(k)/100, I(1)/2 if k == 50 else I(1))
    rate, prob = I(0), I(0)
    for j, (b, depth, four) in enumerate(branches):
        check(0 <= depth <= 5 and four in (0, 1), "protocol layout")
        w, p = bell(kernel, a, b, j)
        prob += w
        for _ in range(depth):
            s, p = pair(p)
            w *= s/2
        rate += w*(block4(p) if four else finish(p, 1))
    check(prob.hi <= S, "probability overflow")
    return rate


def calibration():
    t = channel(I(1)/2, I(1)/2)
    a = t(1,1,1,1)*t(0,0,0,0)
    b = t(1,1,0,0)*t(0,0,1,1)
    c = t(0,1,0,1)**2
    w, p = normalize([(a+c)/2, (a-c)/2, b/2, b/2])
    check((625*w).encloses(224), "dual-rail success")
    check(all((28*z).encloses(i) for z, i in zip(p, [19,3,3,3])), "Bell law")
    w /= 2
    for _ in range(3):
        s, p = pair(p)
        w *= s/2
    val = w*(1-entropy(p))
    check(val.lo*100000 > 303*S, "calibration")
    print("Proposal, three rounds and hashing:", val.show())

def exponent_check():
    a = ((4*I(2).sqrt()-2).sqrt()-I(2).sqrt())/2
    d = 1+a*a
    c = 2*a/d
    b = 1-a-c
    gamma = 2*lg(4/d)
    check(5*a.lo > S and a.hi < b.lo and b.hi < c.lo and 5*c.hi < 3*S,
          "error proportions")
    check(3826377*S < 10**6*gamma.lo < 10**6*gamma.hi < 3826378*S, "exponent")

    def step(r):
        s = (1+(a+(1-a)*r)**2)/2
        return s/2, r*(1-a+a*r)/s

    f, t = step(I(15)/100)
    check((lg(f)+gamma*lg(t*100/15)).lo > 0, "gain endpoint")
    check((lg(I(5)/9)+gamma*lg(I(6)/5)).lo > 0, "first gain")
    h = entropy([a,b,c])
    # Adjacent intervals [j/2000,(j+1)/2000]. Positive hashing yields,
    # fidelities and success probabilities increase with r.
    minimum = 10*S
    for j in range(300, 2000):
        r = I(j)/2000
        weight = I(1)
        options = []
        for _ in range(9):
            F = (1+r)/2
            if F.lo > 4*S//5:
                options.append(weight*(1-entropy([F, 1-F])-(1-F)*h))
            if r.lo >= 95*S//100:
                break
            f, r = step(r)
            weight *= f
        value = best(options)
        margin = lg(value*5/2)-gamma*lg(I(j+1)/2000)
        check(margin.lo > 0, "tail grid at "+str(j))
        minimum = min(minimum, margin.lo)
    check(minimum*1000 > 6*S, "tail slack")
    print("gamma:", gamma.show(12))
    print("1700 tail intervals certified, log2 slack above 0.4 >= %d/10000"
          % (minimum*10000//S))


def main():
    calibration()
    exponent_check()
    print("eta    n    qubits per use (outward enclosure)   strict floor")
    check(list(DATA) == [50]+list(range(55,78,2)) and len(DATA) == len(CLAIM),
          "coverage")
    for index, (k, floor) in enumerate(zip(DATA, CLAIM)):
        val = protocol(k)
        check(val.lo*10**6 > floor*S and val.hi-val.lo < S//10**12,
              "rate certificate at "+str(k)+" "+val.show())
        if index:
            check(floor > 10*BP[index-1]+5, "comparison including rounding")
        print("0.%02d   %s  %s         > 0.%06d" %
              (k, "1  " if index else "0.5", val.show(), floor))

    bad = list(DATA[50][1][0][0])
    bad[0] = 100001
    try:
        check_filter(bad)
    except ValueError as error:
        check(str(error) == "invalid filter norm", "wrong rejection")
        print("Negative control rejected:", error)
    else:
        raise ValueError("invalid filter passed")
    try:
        check(protocol(50).lo*1000 > 7*S, "inflated rate")
    except ValueError as error:
        check(str(error) == "inflated rate", "wrong rejection")
        print("Negative control rejected:", error)
    else:
        raise ValueError("inflated rate passed")
    print("PASS")


if __name__ == "__main__":
    main()

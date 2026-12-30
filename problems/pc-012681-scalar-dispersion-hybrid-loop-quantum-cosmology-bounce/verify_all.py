"""Offline certificate for the fixed cubic graph partial result in proof.md.

Only integer and outward-rounded interval arithmetic. A matrix is a list
of sparse columns. Bit i of a row or column labels the spinor at slot i.
"""
from itertools import permutations, product
from functools import lru_cache

SCALE = 10**52
AXES = tuple(permutations(range(3)))


class Rejected(Exception):
    pass


def check(ok, name):
    if not ok:
        raise Rejected(name)


def sign(p):
    a, b, c = p
    return (a-b)*(b-c)*(c-a)//2


def ceildiv(x, y):
    return -((-x)//y)


def lower_root(x, n):
    check(x >= 0, "real root")
    lo, hi = 0, 1 << ceildiv(x.bit_length(), n)
    while hi - lo > 1:
        mid = (hi+lo)//2
        if mid**n <= x:
            lo = mid
        else:
            hi = mid
    return lo


class I:
    """Closed bounds in units 1/SCALE."""
    __slots__ = ("l", "h")

    def __init__(self, l, h):
        self.l, self.h = l, h
        check(l <= h, "ordered interval")

    def __neg__(self):
        return I(-self.h, -self.l)

    def __add__(self, b):
        if isinstance(b, int):
            return I(self.l+b*SCALE, self.h+b*SCALE)
        return I(self.l+b.l, self.h+b.h)

    __radd__ = __add__

    def __sub__(self, b):
        return self+(-b)

    def __rsub__(self, b):
        return -self+b

    def __mul__(self, b):
        if isinstance(b, int):
            return I(self.l*b, self.h*b) if b >= 0 else I(self.h*b, self.l*b)
        p = self.l*b.l, self.h*b.l, self.l*b.h, self.h*b.h
        return I(min(p)//SCALE, ceildiv(max(p), SCALE))

    __rmul__ = __mul__

    def inv(self):
        check(self.l*self.h > 0, "reciprocal domain")
        return I(SCALE**2//self.h, ceildiv(SCALE**2, self.l))

    def __truediv__(self, b):
        return self*interval(b).inv()

    def __rtruediv__(self, b):
        return self.inv()*b

    def __pow__(self, n):
        check(n >= 0, "nonnegative power")
        z = interval(1)
        for _ in range(n):
            z *= self
        return z

    def root(self, n):
        d = SCALE**(n-1)
        a = lower_root(self.l*d, n)
        b = lower_root(self.h*d, n)
        return I(a, b+int(b**n < self.h*d))

    def inside(self, lo, hi, denom, name):
        check(lo*SCALE < self.l*denom and self.h*denom < hi*SCALE, name)

    def show(self, places=10):
        div = SCALE//10**places

        def fmt(k):
            a, b = divmod(abs(k), 10**places)
            return ("-" if k < 0 else "")+str(a)+"."+str(b).zfill(places)
        return "["+fmt(self.l//div)+", "+fmt(ceildiv(self.h, div))+"]"


def interval(a):
    if isinstance(a, I):
        return a
    check(isinstance(a, int), "integer input")
    return I(a*SCALE, a*SCALE)


def frac(a, b):
    return interval(a)/b


def addto(w, v, c):
    for t, b in v.items():
        w[t] = w.get(t, 0)+b*c


def clean(w):
    return {t: x for t, x in w.items() if x}


def act(M, v):
    w = {}
    for k, x in v.items():
        addto(w, M[k], x)
    return clean(w)


def dot(a, b):
    return sum(x*b.get(t, 0) for t, x in a.items())


def slots(n):
    # Active half spins. Empty edges still have a fundamental holonomy.
    return ((0, 1), (2, 3), (4, 5)) if n == 6 else ((0,), (1,), (2, 3))


def pauli(t, bit, a):
    # Matrix element with i stripped from sigma_y.
    return (t ^ (1 << bit) if a != 2 else t,
            -1 if a != 0 and (t >> bit) & 1 else 1)


@lru_cache(None)
def generator(n, axis=-1, s=0, bad_shift=False):
    # 8*T_shifted = i K. Each summand has exactly one sigma_y.
    edges = [list(zip(pair, (1, -1))) for pair in slots(n)]
    if s:
        edges[axis].append((n, s*(2 if bad_shift else 1)))
    out = []
    for t in range(1 << (n+bool(s))):
        v = {}
        for e in product(*edges):
            for p in AXES:
                u, z = t, sign(p)
                for (bit, weight), a in zip(e, p):
                    u, r = pauli(u, bit, a)
                    z *= r*weight
                v[u] = v.get(u, 0)+z
        out.append(clean(v))
    check(all(out[u].get(t, 0) == -x for t, v in enumerate(out)
              for u, x in v.items()), "skew generator")
    return out


def singlet(n):
    w = {0: 1}
    for bit in range(0, n, 2):
        w = {t+(k << bit): x*r for t, x in w.items()
             for k, r in [(1, 1), (2, -1)]}
    return w


def casimir(n, i, v):
    # 4 D_i^2 from unscaled Pauli matrices.
    out = {}
    for t, z in v.items():
        for m, j in enumerate(slots(n)[i]):
            for k, l in enumerate(slots(n)[i]):
                for a in range(3):
                    u, b = pauli(t, j, a)
                    u, c = pauli(u, l, a)
                    out[u] = out.get(u, 0)+z*b*c*(-1)**(m+k+(a == 1))
    return clean(out)


def local_basis(n, fault):
    S = singlet(n)
    K = generator(n)
    R = act(K, S)
    m = 384 if n == 6 else 48
    N = 1 << (n//2)
    check(dot(S, S) == N and dot(S, R) == 0 and dot(R, R) == N*m
          and act(K, R) == {t: -m*x for t, x in S.items()}, "volume block")
    ratios = [8]*3 if n == 6 else [3, 3, 8]
    if fault == "flux":
        ratios[2] = 7
    for i, r in enumerate(ratios):
        for j, v in enumerate((S, R)):
            expected = (12 if j == 0 else 4) if len(slots(n)[i]) == 2 else 3
            check(casimir(n, i, v) == {t: expected*x for t, x in v.items()},
                  "flux Casimir")
        check(dot(S, casimir(n, i, S))*m+dot(R, casimir(n, i, R))
              == 2*N*m*r, "flux ratio")
    return S, R, N, m


def multiply(p, q):
    a = [0]*(len(p)+len(q)-1)
    for i, x in enumerate(p):
        for j, y in enumerate(q):
            a[i+j] += x*y
    return a


def spectrum(n, i, s, fault):
    # Return an integer annihilator and distinct interpolation nodes for
    # H^2=-(K^2), where H=8*T_shifted.
    if n == 4:
        roots = [0, 12, 28, 76] if i == 2 else (
            [0, 48, 96] if s > 0 else [0, 16, 64, 96])
    else:
        roots = [16*j for j in (0, 1, 4, 6, 14, 38)]
    if fault == "spectrum":
        roots[-1] += 1
    poly = [1]
    for j in roots:
        poly = multiply(poly, [-j, 1])
    nodes = list(map(interval, roots))
    if n == 6:
        for b, c in [(21, 4), (21, 100)]:
            poly = multiply(poly, [256*c, -16*b, 1])
            for a in (-1, 1):
                nodes.append(8*(b+a*interval(b*b-4*c).root(2)))
    return poly, nodes


def interpolate(nodes, fault):
    c = [interval(0) for _ in nodes]
    for j, x in enumerate(nodes):
        if not x.h:
            continue
        p = [(x/64).root(6 if fault == "power" else 12)]
        for k, y in enumerate(nodes):
            if k != j:
                p = multiply(p, [-y, 1])
                p = [t/(x-y) for t in p]
        c = [a+b for a, b in zip(c, p)]
    return c


@lru_cache(None)
def powers(n, i, s, fault):
    K = generator(n, i, s, fault == "shift")
    M = [act(K, {k: -x for k, x in v.items()}) for v in K]
    poly, nodes = spectrum(n, i, s, fault)
    check(poly[-1] == 1, "monic")
    cols = []
    for t in range(len(M)):
        v = {t: 1}
        seq = []
        rem = {}
        for c in poly[:-1]:
            seq.append(v)
            addto(rem, v, c)
            v = act(M, v)
        addto(rem, v, 1)
        check(not clean(rem), "annihilator")
        cols.append(seq)
    return cols


def delta(n, i, projected, fault):
    length = 1 << n
    out = [{} for _ in range(2*length)]
    for s in (-1, 1):
        _, nodes = spectrum(n, i, s, fault)
        coef = interpolate(nodes, fault)
        seqs = powers(n, i, s, fault if fault in ("shift", "spectrum") else "")
        for col, seq in zip(out, seqs):
            for c, v in zip(coef, seq):
                addto(col, v, s*c)
    if projected:
        for t in range(length):
            a, b = out[t], out[t+length]
            for j in range(length):
                val = (interval(a.get(j, 0))-b.get(j+length, 0))/2
                a[j], b[j+length] = val, -val
    return out


def coupling(n, projected, fault=""):
    S, R, N, m = local_basis(n, fault)
    D = [delta(n, i, projected, fault) for i in range(3)]
    total = interval(0)
    for p in AXES:
        for bit in (0, 1 << n):
            v = {k+bit: x for k, x in S.items()}
            for i in reversed(p):
                v = act(D[i], v)
            total += sign(p)*dot({k+bit: x for k, x in R.items()}, v)
    d = -18*total/(N*interval(m).root(2))
    if fault == "orientation":
        d = -d
    edges = {(6, True): 392062850, (6, False): 373841624,
             (4, True): -709923118, (4, False): -1114475012}
    a = edges[n, projected]
    d.inside(a, a+1, 10**8, "signed inverse")
    return d


def bounce(fault=""):
    # y=(1+w^2)^(1/6) f(w^2/(1+w^2)). For f(1/2), all terms
    # after the constant are negative and ratios are below 1/2.
    term = acc = interval(1)
    for j in range(108):
        num = (6*j-1)*(3*j+2)
        den = 18*(2*j+1)*(j+1)
        check(abs(num)*2 < den, "series majorant")
        if fault == "mass" and j == 0:
            num *= 2
        term = term*frac(num, den)
        acc += term
    check(term.h < 0, "series sign")
    b = interval(2).root(6)
    y = b*(acc+I(term.l, 0))
    y.inside(9535689563, 9535689564, 10**10, "bounce value")
    return b, y**2


def link_symbol(independent=False):
    # Sum 8 signed link products in (5), after the cubic average.
    # A Laurent exponent labels a character exp(i q . exponent).
    origin = (0, 0, 0)
    got, want = {}, {origin: 48}
    for i in range(3):
        for j in (-1, 1):
            want[tuple(j*int(i == a) for a in range(3))] = -8
        for signs in product((-1, 1), repeat=3):
            s = signs[i]
            t = signs[(i+1) % 3] if independent else s
            for shift, weight in ((s-t, 1), (s, -1), (-t, -1), (0, 1)):
                key = tuple(shift*int(i == a) for a in range(3))
                got[key] = got.get(key, 0)+weight*s*t
    check(clean(got) == want, "Laurent coefficients")


def response(x2, fault=""):
    # r=2*(1-cos(x))/x^2. Tail is bounded by first omitted term.
    term = acc = interval(1)
    for j in range(1, 21):
        term = -term*x2/((2*j+1)*(2*j+2))
        acc += term
    if fault == "stencil":
        acc += x2/12
    return acc+I((-term*x2/(43*44)).l, 0)


def stencil(Y, fault=""):
    lo = response(interval(1), fault)
    hi = response(frac(1, 3))
    lo.inside(9193953882, 9193953883, 10**10, "axial response")
    hi.inside(9725290338, 9725290339, 10**10, "diagonal response")
    ratio = 1/Y**2
    ans = []
    for l, h, a in [(1, 1, 94801529), (lo, hi, 122559664),
                    (lo, 1, 136253872)]:
        err = (ratio*h-l)/(ratio*h+l)
        err.inside(a, a+1, 10**9, "minimax error")
        ans.append(err)
    return lo, hi, ans


def optimum(d, g, projected, b, Y, fault=""):
    u, v = frac(3, 4).root(4), interval(6).root(4)
    r = frac(7, 6) if fault != "average" else frac(5, 4)
    gap = 2-r
    cost = 1-u/v

    def w(x):
        return (x-2/x)/(g*gap)

    def F(x):
        return u*w(x)+v*(x-r/x)/(d*gap)

    def budget(x):
        L = b*F(x).root(4)
        return L**3/v+cost*w(Y*x)/L

    check(F(interval(2)).root(4).l > frac(94, 100).h and
          (b**3*F(interval(2)).root(4)**3/v).l > frac(3, 4).h,
          "feasible scale")
    check((budget(interval(2))-1).h < 0 and
          (budget(frac(5, 2))-1).l > 0, "root bracket")
    # Lower bound for dP/d log L along the saturating trajectory.
    base = frac(94, 100)
    loss = cost*(frac(5, 2)+frac(3, 2)*(frac(5, 2)+frac(10, 9)))/(base*g*gap)
    check((3*base**3/v-loss).l > 0, "interior probability")
    lo, hi = 2*SCALE, 5*SCALE//2
    for _ in range(72):
        m = (hi+lo)//2
        z = budget(I(m, m))-1
        if z.h < 0:
            lo = m
        elif z.l > 0:
            hi = m
        else:
            raise Rejected("ambiguous bisection")
    X = I(lo, hi)
    L0 = F(X).root(4)
    nu = (1-F(Y*X)/(b**(3 if fault == "volume" else 4)*F(X)))/2
    X.inside(2254125 if projected else 2342552,
             2254126 if projected else 2342553, 10**6, "optimizer")
    a = 235796197 if projected else 232312885
    nu.inside(a, a+1, 10**9, "orientation bound")
    # Reconstruct weights at both ends of the half-interval and check
    # all three moment equations with narrow enclosures of the residual.
    for x, L in [(X, L0), (X*Y, L0*b)]:
        W = w(x)/L
        D = (x-r/x)/(d*gap*L)
        H = (L**3-u*W)/v
        check(W.l > 0 and D.l > 0, "signed weights")
        for z in (L*(d*D-g*W)-1/x, L*(2*d*D-r*g*W)-x,
                  u*W+v*H-L**3, (H-D if x is X else H+W-1)):
            z.inside(-1, 1, 10**17, "moment residual")
    return X, L0, nu


def reject(label, f, reason):
    try:
        f()
    except Rejected as err:
        if str(err) != reason:
            raise
        print("REJECT", label, "->", reason)
    else:
        raise Rejected("surviving mutation "+label)


def main():
    print("PC-12681 | exact integer matrices and outward intervals")
    link_symbol()
    print("signed link sum -> seven Laurent coefficients OK")
    b, Y = bounce()
    print("y(1)", Y.root(2).show(), "Y", Y.show())
    lo, hi, errs = stencil(Y)
    print("r_axis(1)", lo.show(), "r_diag(1)", hi.show())
    print("six-edge minimax (IR, shell, ball)", *(e.show() for e in errs))
    for projected in (False, True):
        d = coupling(6, projected)
        g = -coupling(4, projected)
        print("traceless" if projected else "full matrix",
              "| annihilators OK | d6", d.show(), "d4", (-g).show())
        X, L0, nu = optimum(d, g, projected, b, Y)
        print("X*", X.show(), "L_B*", L0.show(), "min sup nu", nu.show())
    for label, why in [("shift", "annihilator"), ("spectrum", "annihilator"),
                       ("flux", "flux ratio"), ("orientation", "signed inverse"),
                       ("power", "signed inverse")]:
        reject(label, lambda: coupling(4, True, label), why)
    reject("mass", lambda: bounce("mass"), "bounce value")
    reject("independent signs", lambda: link_symbol(True), "Laurent coefficients")
    reject("stencil", lambda: stencil(Y, "stencil"), "axial response")
    reject("average", lambda: optimum(d, g, True, b, Y, "average"), "optimizer")
    reject("volume", lambda: optimum(d, g, True, b, Y, "volume"), "orientation bound")
    print("PASS | 10 negative controls rejected")


if __name__ == "__main__":
    main()

#!/usr/bin/env python3
"""Finite certificates for PC-009078. No input, network, floating point or workers."""
from fractions import Fraction as F
from itertools import combinations_with_replacement, permutations, product
from functools import lru_cache


def check(test, msg):
    if not test:
        raise AssertionError(msg)


class K:
    """Exact a+b*sqrt(5). Sign by squaring only opposite-sign terms."""
    def __init__(self, a=0, b=0):
        if isinstance(a, K):
            self.a, self.b = a.a, a.b
        else:
            self.a, self.b = F(a), F(b)

    def __add__(self, y):
        y = K(y)
        return K(self.a + y.a, self.b + y.b)

    __radd__ = __add__

    def __neg__(self):
        return K(-self.a, -self.b)

    def __sub__(self, y):
        return self + (-y)

    def __rsub__(self, y):
        return -self + y

    def __mul__(self, y):
        y = K(y)
        return K(self.a*y.a + 5*self.b*y.b, self.a*y.b + self.b*y.a)

    __rmul__ = __mul__

    def __truediv__(self, y):
        y = K(y)
        d = y.a**2 - 5*y.b**2
        return self * K(y.a/d, -y.b/d)

    def __rtruediv__(self, y):
        return K(y) / self

    def __eq__(self, y):
        y = K(y)
        return (self.a, self.b) == (y.a, y.b)

    def positive(self):
        a, b = self.a, self.b
        if b == 0:
            return a > 0
        if a == 0 or (a > 0) == (b > 0):
            return b > 0
        return (a > 0) == (a*a > 5*b*b)

    def __gt__(self, y):
        return (self - y).positive()

    def __ge__(self, y):
        return not (K(y) - self).positive()

    def __lt__(self, y):
        return (K(y) - self).positive()

    def __le__(self, y):
        return not (self - y).positive()


r = K(0, 1)
b = 34 + 15*r
yc, yd = b+2, b+F(7, 2)
t = b+F(11, 6)
g, a, e = 100/yd, 100/t, 99/b
p = (7+3*r)/2
s = p+F(11, 12)
# alpha X + beta Y <= L + m d + h d^2 on a word of excess d.
planes = [
    (0, 1, yd, yd/10, 0),
    (0, 1, t, s, F(1, 12)),
    (0, 1, b, p, 1),
    (1, g, 100, 10, 0),
    (1, a, 100, a*s, a/12),
    (1, e, 100, e*p+F(1, 2), e-F(1, 2)),
]
O, A, U, B, T, V = (0,0,0), (0,0,10), (3,3,3), (3,3,4), (3,4,4), (4,4,4)
contacts = [{O,V}, {O,U,V}, {U,B,T,V}, {O,A,V}, {O,A,U,V}, {A,U,B,T,V}]
cs = [K(1), (1+r)/4, (r-1)/4, (1-r)/4, (-1-r)/4, K(-1)]
cs += cs[4:0:-1]


def norm10(indices):
    # Autocorrelation against the real parts of the tenth roots.
    counts = [0]*10
    for i in indices:
        for j in indices:
            counts[(i-j) % 10] += 1
    return sum((n*c for n, c in zip(counts, cs) if n), K())


def arc(k):
    return tuple(i - ((k-1)//2) for i in range(k))


@lru_cache(None)
def row(v):
    total = sum(v)
    x = (3*sum(i*i for i in v) - total*total)//2
    y = norm10(sum((arc(i) for i in v), ()))
    return x, y, total-10


def slack(plane, v):
    al, be, const, m, h = plane
    x, y, d = row(v)
    return const + m*d + h*d*d - al*x - be*y


def facets():
    check(r*r == 5 and F(2236067,10**6) < r < F(2236068,10**6), "field order")
    check(all(2*cs[1]*cs[i] == cs[i-1]+cs[(i+1)%10] for i in range(10)), "cos recurrence")
    check(sum(cs) == 0 and cs[0] == 1 and cs[5] == -1, "cos initial conditions")
    check(F(1407637,10**6) < g < F(1407638,10**6), "gamma interval")
    check(F(710410,10**6) < yd/100 < F(710411,10**6), "Y ceiling")
    check(F(675410,10**6) < b/100 < F(675411,10**6), "D=0 ceiling")
    check(1 < g < a < e, "slope order")
    check((a-g)*yd == 20*a/12, "A-E boundary")
    check((e-a)*yc == 2*(e-F(1,2)-a/12), "A-C boundary")
    check(yd/20 < yc/2 and 2+t-F(11,6) == yc and t+F(20,12) == yd, "section order")
    check(row(B) == (1,b,0), "B coordinates")
    triples = list(combinations_with_replacement(range(11), 3))
    check(len(triples) == 286, "count triples")
    for i, pl in enumerate(planes):
        al, be, _, _, h = pl
        check(0 <= h <= al+be, "soft extension")
        zeros = set()
        for v in triples:
            delta = slack(pl, v)
            check(0 <= delta, "facet violation")
            if delta == 0:
                zeros.add(v)
        check(zeros == contacts[i], "contact set")
    print("PASS Q(sqrt(5)) | 286 count triples x 6 planes | contacts 2,3,4,3,4,5")
    print("PASS 0.710410 < Ymax/100 < 0.710411 | 0.675410 < Ymax(D=0)/100 < 0.675411")
    print("PASS 1.407637 < gamma < 1.407638 | envelope slopes and switches")


def word(v, step=3):
    return tuple(int((step*j) % 10 in {i % 10 for i in arc(v[j % 3])}) for j in range(30))


def word_scores(z):
    seq = [j for j, val in enumerate(z) if val]
    x2 = sum(2 if (j-k)%3 == 0 else -1 for j in seq for k in seq)
    return F(x2,2), norm10([3*j for j in seq]), len(seq)-10


def extremizers():
    check(len({(j%3, 3*j%10) for j in range(30)}) == 30, "CRT")
    for v in combinations_with_replacement(range(11), 3):
        check(word_scores(word(v)) == row(v), "explicit 30-site word")
    for v in (A,B,U,V,O):
        z = word(v)
        for j in range(30):
            check(word_scores(z[j:]+z[:j]) == row(v), "translation invariance")
    # Average the powers and squared contrasts of actual words, not amplitudes.
    for mix, expect in [
        ([(1,A)], (100,0,0)),
        ([(1,B)], (1,b,0)),
        ([(F(2,3),U),(F(1,3),V)], (0,yc,2)),
        ([(F(1,6),O),(F(5,6),V)], (0,yd,20))]:
        sums = [K() for _ in range(4)]
        for weight, v in mix:
            x,y,d = word_scores(word(v))
            sums = [val+weight*coord for val,coord in zip(sums,(x,y,d*d,d))]
        check(tuple(sums) == expect+(0,), "sharp stationary vertex")
    # Independently check every subset of one decagon for the shorter filter.
    ten = [norm10(arc(k)) for k in range(11)]
    for mask in range(1024):
        idx = [j for j in range(10) if mask >> j & 1]
        check(norm10(idx) <= ten[len(idx)], "ten-site support")
    check(all(30*y <= yd*k for k,y in enumerate(ten)), "ten-site bound")
    check([k for k,y in enumerate(ten) if 30*y == yd*k] == [0,4], "ten-site contacts")
    print("PASS direct DFTs of 286 extremizing words | translations | vertices A B C E")
    print("PASS all 1024 decagon subsets | short filter contacts 0,4")


perms = tuple(permutations(range(3)))
templates = tuple(tuple(int(j == perm[i]) for i in range(3) for j in range(3))
                  for perm in perms)


def tile(z, mult):
    # z counts ones by residue, each residue occurs mult times.
    n = 9*mult
    rs = [sum(z[3*i:3*i+3]) for i in range(3)]
    csums = [sum(z[i::3]) for i in range(3)]
    u = sum(z)
    q = 9*sum(x*x for x in z) - 3*sum(x*x for x in rs+csums) + u*u
    match = max(z[perm[0]]+z[3+perm[1]]+z[6+perm[2]] for perm in perms)
    hamming = u+3*mult-2*match
    defect = n*mult+(n//3)*u-q
    return q, match, hamming, defect


def tiles():
    axes = {tuple(int((i+sgn*j)%3 == k) for i in range(3) for j in range(3))
            for sgn in (-1,1) for k in range(3)}
    check(axes == set(templates) and len(axes) == 6, "UUD permutations")
    for mult in (1,2):
        n = 9*mult
        minimum = n*n
        number = good = 0
        tight = set()
        for z in product(range(mult+1), repeat=9):
            q, M, h, defect = tile(z,mult)
            number += 1
            check(q <= 2*mult*(sum(z)+2*M), "assignment inequality")
            check(3*defect >= 5*mult*h, "projection stability")
            if mult == 1:
                # Direct sum of the four character energies on the 3 x 3 torus.
                direct = sum((2 if i//3 == j//3 else -1)*(2 if i%3 == j%3 else -1)
                             for i in range(9) for j in range(9) if z[i]*z[j])
                check(q == direct, "projector")
                check(h == min(sum(abs(x-y) for x,y in zip(z,w)) for w in templates), "distance")
                if q == 2*(sum(z)+2*M):
                    tight.add((sum(z),h))
            if h:
                minimum = min(minimum,defect)
            else:
                good += 1
                check(defect == 0, "perfect tile")
        check(minimum == n-4 and good == 6, "binary gap")
        if mult == 1:
            check({(0,3),(3,0),(4,3)} <= tight, "sharp Hamming")
            z = (0,1,1, 1,0,0, 1,0,0)
            check(tile(z,1) == (16,2,3,5), "cross witness")
        print("PASS N=%d | %d residue arrays | 6 templates | min bad defect=%d" %
              (n, number, minimum))
    print("PASS four characters | assignment and 5/3 projection bounds | sharp witnesses")


def filters():
    # delta is a half-width in cycles per primitive step. pi^2 < 10.
    def lower(lengths, delta):
        return 1 - F(10,3)*sum(m*m-1 for m in lengths)*delta**2
    w = lower((3,3,2), F(1,200))
    eta = 1-w*F(99,100)
    check(w == F(11981,12000) and eta == F(4627,400000), "tile interval")
    check(F(36,7)*eta < F(3,50), "tile probability")
    short = lower((10,),F(1,200))
    long = lower((30,),F(1,200))
    check(short == F(3967,4000) and long == F(11101,12000), "axial windows")
    check(F(7163,10000) < yd/(100*short) < F(7164,10000), "short ceiling")
    check(F(9,10)+g*F(2,25) > 1, "excluded pair")
    check(2*F(1,200) < F(1,3)-F(3,10), "window separation")
    d = F(1,200)
    check(10*d*d/(4*(F(1,10)-d)**2) == F(5,722), "harmonic leakage")
    check([min((3*h)%10,(-3*h)%10) for h in range(1,6)] == [3,4,1,2,5], "folded indices")
    print("PASS finite windows | eta=%s | binary bad <= %s | short ceiling < 0.7164" %
          (eta,F(36,7)*eta))


u = (3-r)/(3+3*r)
lam = 1-(6+2*r)/(6+6*r)
v = 4/(12+4*r)
mu = (1+v)/2
cc = (1+r)/8


def harmonics(z):
    return tuple(norm10([h*i for i in z]) for h in range(1,6))


def harmonic_bounds():
    check(F(78689,10**6) < u < F(78690,10**6), "harmonic interval 1")
    check(F(190983,10**6) < v < F(190984,10**6), "harmonic interval 2")
    check(0 < lam < 1 and 0 < mu < 1, "dual convexity")
    for mask in range(1024):
        z = [j for j in range(10) if mask >> j & 1]
        k = len(z)
        j1,j2,j3,j4,_ = harmonics(z)
        check(lam*j2+(1-lam)*j3 >= u*j1, "harmonic 23")
        check(mu*j2+(1-mu)*j4 >= v*j1+cc*(10-3*k)-F((k-3)*(k-4),2), "harmonic 24")
    p4 = 3-r
    weight = 10/(3*(5-p4))
    check(0 < weight < 1 and 0 < p4 < 1, "decagon mixture")
    for mix, ratio, idx in [
        ([(weight*p4,range(4)),(weight*(1-p4),range(5)),(1-weight,())],u,2),
        ([(F(1,3),range(3)),(F(1,3),(0,1,3)),(F(1,3),range(4))],v,3)]:
        check(sum(f*len(z) for f,z in mix) == F(10,3), "decagon mean")
        powers = [sum(f*harmonics(z)[h] for f,z in mix) for h in range(5)]
        check(powers[0] > 0 and powers[1] == powers[idx] == ratio*powers[0], "minimax tie")
        check(max(powers[1:]) == powers[1], "other harmonics")
    print("PASS 1024 words x 2 harmonic inequalities | exact minimax mixtures")
    print("PASS 0.078689 < u < 0.078690 | 0.190983 < v < 0.190984")


def local_probe():
    # Degree <=4, hence five distinct values per argument suffice.
    for i,j,k,l in product(range(-2,3),repeat=4):
        x,y = (i,j,-i-j),(k,l,-k-l)
        vx = F(sum(h*h for h in x),3)
        vy = F(sum(h*h for h in y),3)
        m4 = F(sum((f+h)**4 for f in x for h in y),9)
        check(m4 == F(3,2)*(vx+vy)**2+3*vx*vy, "probe fourth moment")
        m3 = F(sum((f+h)**3 for f in x for h in y),9)
        res = F(sum(((f+h+2)*(f+h-1))**2 for f in x for h in y),9)
        check(res == m4+2*m3-3*(vx+vy)+4, "probe residual")
    # The discriminant is degree six and requires a separate grid.
    for i,j in product(range(-3,4), repeat=2):
        x = (i,j,-i-j)
        vx = F(sum(h*h for h in x),3)
        disc = ((x[0]-x[1])*(x[1]-x[2])*(x[2]-x[0]))**2
        check(disc == 27*(vx**3/2-(x[0]*x[1]*x[2])**2), "triple discriminant")
    check((1+F(22,5))*F(4,9) == F(12,5), "probe stability constant")
    print("PASS probe polynomial identities | 5^4 and 7^2 interpolation grids")


def mutations():
    # Each change must make the corresponding mathematical assertion fail.
    def expect_rejection(name, actual_claim):
        try:
            check(actual_claim, name)
        except AssertionError:
            print("REJECT " + name)
            return
        raise AssertionError("mutation survived: "+name)

    for j, v in enumerate((V,U,B,V,U,B)):
        al, be, c, m, h = planes[j]
        bad = (al, be+F(1,10000), c, m, h)
        expect_rejection("increase Y coefficient on plane %d" % (j+1), 0 <= slack(bad,v))
    expect_rejection("misindex 3/10 as 1/10", word_scores(word(B,1)) == row(B))
    expect_rejection("ignore body centering at 3/5", 5*3 % 10 == 0)
    z = (0,1,1,1,0,0,1,0,0)
    q,M,_,_ = tile(z,1)
    expect_rejection("strengthen assignment coefficient", 1001*q <= 2000*(sum(z)+2*M))
    _,_,h,j = tile(z,1)
    expect_rejection("strengthen projection gap", 3*j >= (5+F(1,1000))*h)
    one_flip = list(templates[0])
    one_flip[0] = 0
    expect_rejection("raise nine-site defect gap", tile(one_flip,1)[3] >= 6)
    expect_rejection("omit D penalty on plane 3", yc <= b)
    expect_rejection("average domain amplitudes", F(25,36)*row(V)[1] == yd)
    j1,j2,j3,_,_ = harmonics(range(5))
    expect_rejection("increase universal harmonic floor", lam*j2+(1-lam)*j3 >= (u+F(1,1000))*j1)
    expect_rejection("drop coherent product in fourth moment",
                     sum((f+h)**4 for f in (-2,1,1) for h in (-2,1,1)) == 9*24)


if __name__ == "__main__":
    facets()
    extremizers()
    tiles()
    filters()
    harmonic_bounds()
    local_probe()
    mutations()
    print("PASS all exact finite checks | 15 mutations rejected | no P diffraction data assumed")

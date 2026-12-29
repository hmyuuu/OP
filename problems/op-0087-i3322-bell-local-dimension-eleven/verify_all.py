#!/usr/bin/env python3
"""Exact checks for proof.md (OP-0087, I3322, states aligned with canonical bases).

Python 3.8+, standard library only, no input files, no floating point in any
accepted inequality.  Exit code 0 only if every check passes and every negative
control is refused.  Section and lemma numbers refer to proof.md.

usage: python3 verify_all.py
"""
from fractions import Fraction as Q
from itertools import product
import random
import sys


class Refused(Exception):
    pass


def need(ok, why):
    if not ok:
        raise Refused(why)


def refused(label, test, why):
    """A negative control: the test must fail, and for the expected reason."""
    try:
        test()
    except Refused as exc:
        need(str(exc) == why, "control '%s' failed for another reason: %s" % (label, exc))
        print("  control refused: %s [%s]" % (label, why))
        return
    raise SystemExit("FAIL: negative control was accepted: " + label)


# ---------------------------------------------------------------- Q(sqrt 3)
class R3:
    """a + b sqrt(3) with rational a, b"""
    __slots__ = ("a", "b")

    def __init__(self, a, b=0):
        self.a, self.b = Q(a), Q(b)

    @staticmethod
    def of(x):
        return x if isinstance(x, R3) else R3(x)

    def __add__(self, o):
        o = R3.of(o)
        return R3(self.a+o.a, self.b+o.b)
    __radd__ = __add__

    def __neg__(self):
        return R3(-self.a, -self.b)

    def __sub__(self, o):
        return self+(-R3.of(o))

    def __rsub__(self, o):
        return R3.of(o)-self

    def __mul__(self, o):
        o = R3.of(o)
        return R3(self.a*o.a+3*self.b*o.b, self.a*o.b+self.b*o.a)
    __rmul__ = __mul__

    def __eq__(self, o):
        o = R3.of(o)
        return self.a == o.a and self.b == o.b

    def sign(self):
        a, b = self.a, self.b
        big = a if a*a > 3*b*b else b
        return (big > 0)-(big < 0)


ROOT3 = R3(0, 1)

# ------------------------------------------------- the Bell functional (Section 1)
# rows: identity, A1, A2, A3;  columns: identity, B1, B2, B3
BELL = ((0, -1, -2, 0), (0, 1, 1, -1), (-1, 1, 1, 1), (0, -1, 1, 0))


def w(u, v):
    return u*v+(u-v)*Q(1, 2)


def check_operator_form():
    """1 + I3322 = Z Z' + (Z - Z')/2 + (X W' + W X')/2 as a bilinear form."""
    # coordinates of Z, X, W and 1 in the basis 1, M1, M2, M3 of one party
    one, z, x, t = (1, 0, 0, 0), (-1, 1, 1, 0), (0, -1, 1, 0), (-1, 0, 0, 2)
    terms = [(1, z, z), (Q(1, 2), z, one), (Q(-1, 2), one, z), (Q(1, 2), x, t), (Q(1, 2), t, x)]
    for i, j in product(range(4), repeat=2):
        need(sum(c*l[i]*r[j] for c, l, r in terms) == BELL[i][j]+(i == j == 0), "operator form")
    best = max(sum(BELL[i][j]*((1,)+a)[i]*((1,)+b)[j] for i in range(4) for j in range(4))
               for a in product((0, 1), repeat=3) for b in product((0, 1), repeat=3))
    need(best == 0, "local bound")
    print("Operator form (2): all 16 coefficients agree.  Local maximum 0.")


# ------------------------------------------------- full strategies, exact
def pair_strategy(m, c, closed, amp, sc, one=R3(1)):
    """The operators of an aligned strategy with m Schmidt vectors |r>|r>.

    c[0..m] are the labels, sc[r] = sqrt(1-c_r^2); closed: c[0] = c[m] is an edge too.
    Edge r joins r and r+1.  Odd edges belong to Bob, even edges to Alice.
    Returns the exact Bell value of the operators and the value of the chain form.
    """
    zero = one-one

    def mat():
        return [[zero]*m for _ in range(m)]
    ZA, XA, WA, ZB, XB, WB = (mat() for _ in range(6))
    pairs = [(r-1, r % m, r) for r in range(1, m+(1 if closed else 0))]
    for i, j, r in pairs:
        Z, X, W = (ZB, XB, WA) if r % 2 else (ZA, XA, WB)
        # Bob: c_r = v(r) = -v(r+1).  Alice: c_r = u(r+1) = -u(r).
        Z[i][i], Z[j][j] = (c[r], -c[r]) if r % 2 else (-c[r], c[r])
        X[i][j] = X[j][i] = sc[r]
        W[i][j] = W[j][i] = one
    if not closed:
        # vertex 1: Alice has the free index (label c_0); vertex m: the party without edge m-1
        def single(Z, X, W, k, label):
            Z[k][k] = label
            if label == zero:
                X[k][k] = one
            W[k][k] = one
        single(ZA, XA, WB, 0, c[0])
        if m == 1:
            single(ZB, XB, WA, 0, c[1])
        elif m % 2:                     # edge m-1 is Alice's: Bob is free, u = -.. , v = c_m
            single(ZB, XB, WA, m-1, c[m])
        else:                           # edge m-1 is Bob's: Alice is free, -u = c_m
            single(ZA, XA, WB, m-1, -c[m])
    ident = [[one if i == j else zero for j in range(m)] for i in range(m)]
    half = one*Q(1, 2)

    def comb(*terms):
        return [[sum((t*M[i][j] for t, M in terms), zero) for j in range(m)] for i in range(m)]

    def projectors(Z, X, W):
        ops = [ident, comb((half, ident), (half, Z), (-half, X)),
               comb((half, ident), (half, Z), (half, X)), comb((half, ident), (half, W))]
        for P in ops:
            need(all(P[i][j] == P[j][i] for i in range(m) for j in range(m)), "symmetry")
            need(all(sum((P[i][k]*P[k][j] for k in range(m)), zero) == P[i][j]
                     for i in range(m) for j in range(m)), "projector")
        return ops
    A, B = projectors(ZA, XA, WA), projectors(ZB, XB, WB)
    norm = sum((x*x for x in amp), zero)
    # <A x B> = sum_{ij} amp_i amp_j A_ij B_ij for the state sum amp_i |i i>
    bell = sum((BELL[a][b]*(amp[i]*amp[j]*A[a][i][j]*B[b][i][j])
                for a in range(4) for b in range(4) if BELL[a][b]
                for i in range(m) for j in range(m)), zero)
    chain = sum((amp[r-1]*amp[r-1]*(c[r-1]*c[r]+(c[r-1]-c[r])*Q(1, 2)-1) for r in range(1, m+1)), zero)
    chain += sum((sc[r]*amp[i]*amp[j] for i, j, r in pairs), zero)
    if not closed:
        chain += half*(amp[0]*amp[0]*(1 if c[0] == zero else 0)
                       + amp[m-1]*amp[m-1]*(1 if c[m] == zero else 0))
    need(bell == chain, "chain form")
    return bell, norm


def pythagoras(p, q):
    return Q(q*q-p*p, q*q+p*p), Q(2*p*q, q*q+p*p)


def check_chain_form():
    """The chain form (4) equals the Bell value of explicit projectors, exactly."""
    rng = random.Random(87)
    count = 0
    for m in range(1, 13):
        for closed in ((False, True) if m % 2 == 0 else (False,)):
            for _ in range(6):
                lab = [pythagoras(rng.randint(1, 9), rng.randint(1, 9)) for _ in range(m+1)]
                c = [rng.choice((-1, 1))*x for x, _ in lab]
                s = [y for _, y in lab]
                if closed:
                    c[0], s[0] = c[m], s[m]
                else:
                    c[0], c[m] = Q(rng.choice((-1, 0, 1))), Q(rng.choice((-1, 0, 1)))
                amp = [Q(rng.randint(-9, 9) or 1) for _ in range(m)]
                pair_strategy(m, c, closed, amp, s, Q(1))
                count += 1
    print("Chain form (4): equal to the full Bell value for %d explicit projective strategies." % count)


def check_examples():
    a = ROOT3*Q(1, 2)
    for m in range(2, 12, 2):
        num, den = pair_strategy(m, [a]*(m+1), True, [R3(1)]*m, [R3(Q(1, 2))]*(m+1))
        need(num*4 == den, "tie")
    print("Closed chains with all labels sqrt(3)/2: value exactly 1/4 for 2, 4, 6, 8, 10 vertices.")
    kappa = ((6, 31), (9, 41), (3, 13), (5, 21), (8, 33), (15, 61), (1, 4), (1, 4), (6, 23), (16, 53), (9, 19))
    lab = [pythagoras(p, q) for p, q in kappa]
    amp = [Q(x) for x in (196, 300, 396, 488, 579, 668, 757, 846, 931, 1000, 998, 891)]
    c, s = [Q(1)]+[x for x, _ in lab]+[Q(0)], [Q(0)]+[y for _, y in lab]+[Q(0)]
    num, den = pair_strategy(12, c, False, amp, s, Q(1))
    need(num/den == Q(168537926881665035081795643221209, 673986236299034595853419863330360)
         and num/den > Q(1, 4)+Q(6, 100000), "twelve")
    print("Open chain with 12 vertices (Falconi, Section 7.4): value > 1/4 + 6/100000.")


# ------------------------------------------------- Lemma 3: weights by hand
def poly(*c):
    return [R3.of(x) for x in c]


def pmul(p, q):
    out = [R3(0) for _ in range(len(p)+len(q)-1)]
    for i, x in enumerate(p):
        for j, y in enumerate(q):
            out[i+j] = out[i+j]+x*y
    return out


def padd(*ps):
    n = max(map(len, ps))
    return [sum((p[i] for p in ps if i < len(p)), R3(0)) for i in range(n)]


def check_hand_weights():
    """F(c) = 5/8 + k - c^2/2 - c/2,  G(c) = 5/8 - k - c^2/2 + c/2,  k = sign(c) sqrt3/4."""
    zero = R3(0)
    for sg in (1, -1):
        k = ROOT3*Q(sg, 4)
        F, G = poly(Q(5, 8)+k, Q(-1, 2), Q(-1, 2)), poly(Q(5, 8)-k, Q(1, 2), Q(-1, 2))
        a = ROOT3*Q(sg, 2)
        square = pmul(poly(-a, 1), poly(-a, 1))
        rhs = padd(poly(Q(1, 4), 0, Q(-1, 4)), pmul(poly(Q(1, 4)), pmul(square, poly(Q(-1, 4), ROOT3*sg, 1))))
        diff = padd(pmul(F, G), [-x for x in rhs])
        need(all(x == zero for x in diff), "product identity")
        # F and G are concave: positive on the interval if positive at both ends
        for P in (F, G):
            for t in (Q(33*sg, 50), Q(sg)):
                need((P[0]+P[1]*t+P[2]*t*t).sign() > 0, "positive weights")
    # x^2 + sqrt3 x - 1/4 > 0 for x >= 33/50 (increasing)
    t = Q(33, 50)
    need((ROOT3*t+t*t-Q(1, 4)).sign() > 0, "product sign")
    # w(c,c') + F(c) + G(c') = 5/4 + (k(c) - k(c')) - (c-c')^2/2, coefficientwise
    # c: from w: +1/2, from F: -1/2.   c': from w: -1/2, from G: +1/2.   c c': 1 = -(1/2)(-2)
    for x, y, sx, sy in product((Q(2, 3), Q(5, 7), Q(1)), (Q(2, 3), Q(7, 9), Q(1)), (1, -1), (1, -1)):
        c, d = sx*x, sy*y
        kc, kd = ROOT3*Q(sx, 4), ROOT3*Q(sy, 4)
        left = w(c, d)+(Q(5, 8)+kc-c*c/2-c/2)+(Q(5, 8)-kd-d*d/2+d/2)
        need(left-(Q(5, 4)+kc-kd-(c-d)**2/2) == zero, "cell identity")
    # opposite signs: (c-c')^2/2 >= 2 (33/50)^2 > sqrt3/2
    need((2*t*t-ROOT3*Q(1, 2)).sign() > 0, "label threshold")
    print("Lemma 3: product identity, positivity and threshold 33/50 hold in Q(sqrt 3).")


# ------------------------------------------------- Lemmas 4 and 5: transfer certificate
D = 1024                                   # labels are multiples of 1/D
UNIT = 1 << 20                             # weights are multiples of 1/(2 D^2 UNIT)
S = 2*D*D*UNIT
GRID = sorted(set(list(range(-1024, 1025, 8)) + [t*x for t in (1, -1) for x in
              list(range(768, 1000, 4))+list(range(1000, 1016, 2))+list(range(1016, 1025))]))
N = len(GRID)


def cost(x, y):
    """w(x/D, y/D) in units 1/S"""
    return UNIT*(2*x*y+D*(x-y))


def right_weights(G):
    """F with 4 F G >= 1 - c^2 for the piecewise affine functions through the grid values."""
    need(min(G) > 0, "nonpositive weight")
    F = [-(-(D*D-x*x)*S*S//(4*D*D*g)) for x, g in zip(GRID, G)]
    for k in range(N-1):
        lack = (D*D-GRID[k]*GRID[k+1])*S*S-2*D*D*(F[k]*G[k+1]+F[k+1]*G[k])
        if lack > 0:
            t = -(-lack//(2*D*D*(G[k]+G[k+1])))
            F[k] += t
            F[k+1] += t
    return F


def check_products(F, G):
    """Bernstein coefficients of 4 F G - (1 - c^2) on every grid interval, all nonnegative."""
    need(len(F) == len(G) == N and GRID[0] == -D and GRID[-1] == D and min(F) >= 0 and min(G) > 0,
         "nonpositive weight")
    for k in range(N):
        need(4*D*D*F[k]*G[k] >= (D*D-GRID[k]**2)*S*S, "weight product")
    for k in range(N-1):
        need(2*D*D*(F[k]*G[k+1]+F[k+1]*G[k]) >= (D*D-GRID[k]*GRID[k+1])*S*S, "weight product")


def check_cells(left, F, G, level):
    """w(x,y) + F(x) + G(y) <= level at all corners"""
    for x, f in zip(left, F):
        room, a, b = level-f-UNIT*D*x, UNIT*(2*x-D), G
        for y, g in zip(GRID, b):
            if a*y+g > room:
                raise Refused("cell")


def transfer(starts, ends, length, level, tamper=None):
    """Certify all chains with 2..length vertices.

    starts, ends: lists of (label numerator, end weight in units 1/S).
    G_r is charged to the vertex left of edge r and F_r to the vertex on its right.
    """
    left, F = [x for x, _ in starts], [e for _, e in starts]
    products = cells = 0
    for r in range(1, length):
        lines = [(level-f-UNIT*D*x, UNIT*(2*x-D)) for x, f in zip(left, F)]
        G = [min([h-a*y for h, a in lines]) for y in GRID]
        nxt = right_weights(G)
        if tamper:
            tamper(r, nxt, G)
        check_products(nxt, G)
        check_cells(left, F, G, level)
        products += 2*N-1
        cells += len(left)*N
        for z, e in ends:                  # the chain may stop at vertex r+1
            for x, f in zip(GRID, nxt):
                need(cost(x, z)+f+e <= level, "closing cell")
        cells += len(ends)*N
        left, F = GRID, nxt
    return products, cells


OPEN = 12499*S//10000
FIVE4 = 5*S//4
ENDS = [(-D, 0), (0, S//2), (D, 0)]


def check_open(length=11, level=OPEN, tamper=None):
    for (x, e), (y, f) in product(ENDS, repeat=2):
        need(cost(x, y)+e+f <= level, "single vertex")
    return transfer(ENDS, ENDS, length, level, tamper)


# tau(c) for the cut: a table of trial values, linearly interpolated; not trusted
TAU = [(0, 10000), (74, 10201), (148, 10401), (222, 10601), (296, 10792), (370, 10970),
       (444, 11120), (518, 11230), (600, 11263), (660, 11206), (700, 11120)]


def tau(c):
    t = 1000*c
    for (p, v), (q, u) in zip(TAU, TAU[1:]):
        if p <= t <= q:
            return (v+(u-v)*(t-p)/(q-p))/10000
    raise Refused("tau table")


def isqrt_up(q, bits=40):
    """rational upper bound of sqrt(q)"""
    n = (q.numerator << (2*bits))//q.denominator+1
    x = 1 << ((n.bit_length()+1)//2)
    while True:
        y = (x+n//x)//2
        if y >= x:
            break
        x = y
    return Q(x+1, 1 << bits)


def cut_weights(p, q):
    """end weights (alpha, beta) at the labels p/D and q/D, with 4 alpha beta >= 1-c^2 on [p,q]/D"""
    out = []
    for x in (p, q):
        c = Q(x, D)
        s, t = isqrt_up(1-c*c), tau(c)
        out.append([s*t/2, s/(2*t)])
    (a, b), (a1, b1) = out
    lack = (1-Q(p*q, D*D))/2-(a*b1+a1*b)
    if lack > 0:
        h = lack/(a+b+a1+b1)*Q(1001, 1000)
        out = [[u+h for u in row] for row in out]
    return [[-(-(u.numerator*S)//u.denominator) for u in row] for row in out]


def check_cut_weights(p, q, ends):
    (a, b), (a1, b1) = ends
    need(min(a, b, a1, b1) > 0, "cut weight")
    need(4*D*D*a*b >= (D*D-p*p)*S*S and 4*D*D*a1*b1 >= (D*D-q*q)*S*S
         and 2*D*D*(a*b1+a1*b) >= (D*D-p*q)*S*S, "cut weight")


def check_cut(p, q, length, level):
    """closed chains with a label in [p/D, q/D]: cut that edge"""
    ends = cut_weights(p, q)
    check_cut_weights(p, q, ends)
    # The end cells are affine in c, so the two ends of [p,q] suffice.
    starts = [(p, ends[0][0]), (q, ends[1][0])]
    stops = [(p, ends[0][1]), (q, ends[1][1])]
    return transfer(starts, stops, length, level)


CUT_TOP = 676                              # 676/1024 > 33/50


def check_closed(length, step):
    need(Q(CUT_TOP, D) >= Q(33, 50), "cut range")
    total = [0, 0, 0]
    for p in range(0, CUT_TOP, step):
        a, b = check_cut(p, min(p+step, CUT_TOP), length, FIVE4)
        total = [total[0]+1, total[1]+a, total[2]+b]
    return total


def main():
    check_operator_form()
    check_chain_form()
    check_examples()
    check_hand_weights()
    print("Transfer grid: %d labels in [-1,1]." % N)
    a, b = check_open()
    print("Lemma 4: open chains with 1..11 vertices, bound 1.2499 (%d products, %d cells)." % (a, b))
    n, a, b = check_closed(LENGTH, STEP)
    print("Lemma 5: closed chains with 2..%d vertices and a label |c| <= 33/50, bound 5/4\n"
          "         (%d label intervals, %d products, %d cells)." % (LENGTH, n, a, b))
    print("Negative controls:")
    # false statements
    refused("open chains with 12 vertices at 5/4", lambda: check_open(12, FIVE4), "closing cell")
    refused("closed chains cut at the label sqrt(3)/2, bound 1.2499",
            lambda: (TAU.append((900, 10000)), check_cut(880, 888, LENGTH, OPEN)), "closing cell")
    refused("closed chains with 16 vertices by the same cut (method limit)",
            lambda: check_cut(0, STEP, 16, FIVE4), "nonpositive weight")

    # damaged certificates
    def lower(r, F, G):
        if r == 5:
            F[N//2] -= S//1000

    def raise_g(r, F, G):
        if r == 5:
            G[N//2] += S//1000
    refused("lowered weight F_5(0)", lambda: check_open(tamper=lower), "weight product")
    refused("raised weight G_5(0)", lambda: check_open(tamper=raise_g), "cell")
    ends = cut_weights(0, STEP)
    ends[0][0] -= S//1000
    refused("lowered cut weight", lambda: check_cut_weights(0, STEP, ends), "cut weight")
    refused("operator that is not a projector",
            lambda: pair_strategy(2, [Q(3, 5)]*3, True, [Q(1)]*2, [Q(3, 5)]*3, Q(1)), "projector")
    print("PASS")
    print("Aligned states with at most 11 Schmidt coefficients: maximum of I3322 is exactly 1/4.")
    print("Not decided here: states that are not aligned.  beta_11 > 1/4 remains open in general.")


LENGTH, STEP = 12, 8

if __name__ == "__main__":
    try:
        main()
    except Refused as exc:
        sys.exit("FAIL: %s" % exc)

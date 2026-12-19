#!/usr/bin/env python3
"""Exact finite checks for PC-90005. Only Python's standard library is used.

The analytic and tensor-category theorems are proved or cited in proof.md.
A phase in the family checks is measured in turns, except in the final
elementary-abelian calculations, where the unit is one quarter turn.
"""
import os
import sys
from fractions import Fraction as Q
from itertools import product, combinations

for name in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "RAYON_NUM_THREADS"):
    os.environ[name] = "1"
if not __debug__:
    raise SystemExit("Refusing optimized execution. Run python3 verify_all.py.")


class FailedCheck(Exception):
    pass


def check(truth, message):
    if not truth:
        raise FailedCheck(message)


def reject(label, test, expected):
    try:
        test()
    except FailedCheck as exc:
        check(str(exc) == expected, "unexpected failure in " + label + ": " + str(exc))
        print("NEGATIVE CONTROL rejected", label, "(" + expected + ")")
        return
    raise FailedCheck("negative control accepted: " + label)


class C5:
    """Z[z]/(z^4+z^3+z^2+z+1), with z=exp(2*pi*i/5)."""
    def __init__(self, *coeffs):
        r = [0] * 5
        for i, value in enumerate(coeffs):
            r[i % 5] += value
        self.c = tuple(x - r[4] for x in r[:4])

    @staticmethod
    def lift(x):
        return x if isinstance(x, C5) else C5(x)

    def __eq__(self, other):
        return self.c == self.lift(other).c

    def __add__(self, other):
        return C5(*(x + y for x, y in zip(self.c, self.lift(other).c)))

    __radd__ = __add__

    def __neg__(self):
        return C5(*(-x for x in self.c))

    def __mul__(self, other):
        r = [0] * 7
        for i, x in enumerate(self.c):
            for j, y in enumerate(self.lift(other).c):
                r[i+j] += x*y
        return C5(*r)

    __rmul__ = __mul__

    def __pow__(self, n):
        check(isinstance(n, int) and n >= 0, "nonnegative power required")
        result = C5(1)
        for _ in range(n):
            result *= self
        return result


Z = C5(0, 1)
ONE = C5(1)
ZERO = C5(0)
D = -(Z + Z**4)
P = D + (-1)
U = -(Z**2)


def fusion(a, b):
    return (0, 1) if a == b == 1 else (a + b,)


def assoc(a, b, c, top, left, right):
    """Coefficient from ((ab)_left c)_top to (a (bc)_right)_top."""
    if not (left in fusion(a,b) and top in fusion(left,c) and
            right in fusion(b,c) and top in fusion(a,right)):
        return ZERO
    if a == b == c == top == 1:
        return ((P, ONE), (P, -P))[right][left]
    return ONE


def pentagons():
    count = 0
    for a,b,c,d in product(range(2), repeat=4):
        for e in fusion(a,b):
            for f in fusion(e,c):
                for top in fusion(f,d):
                    for m in fusion(c,d):
                        for ell in fusion(b,m):
                            if top not in fusion(a,ell):
                                continue
                            short = (assoc(e,c,d,top,f,m) *
                                     assoc(a,b,m,top,e,ell))
                            long = sum(assoc(a,b,c,f,e,k) *
                                       assoc(a,k,d,top,f,ell) *
                                       assoc(b,c,d,ell,k,m)
                                       for k in fusion(b,c))
                            check(short == long, "pentagon")
                            count += 1
    return count


def hexagons(flip=False):
    # First hexagon for c and for the reverse braiding is the two hexagons.
    count = 0
    for inverse in (False, True):
        def crossing(x, y, target):
            if x == 0 or y == 0:
                return ONE
            value = U if target == 1 else U**2
            if flip and target == 1:
                value = -value
            return value**9 if inverse else value

        for a,b,c in product(range(2), repeat=3):
            for i in fusion(a,b):
                for t in fusion(i,c):
                    for j in fusion(c,a):
                        if t not in fusion(b,j):
                            continue
                        direct = sum(assoc(a,b,c,t,i,k)*crossing(a,k,t)*
                                     assoc(b,c,a,t,k,j) for k in fusion(b,c))
                        split = crossing(a,b,i)*assoc(b,a,c,t,i,j)*crossing(a,c,j)
                        check(direct == split, "hexagon")
                        count += 1
    return count


def rank_two():
    check(Z**5 == 1 and Z != 1 and U**5 == -1, "cyclotomic convention")
    check(D*D == 1+D and P*D == 1 and P*P+P == 1, "fusion dimension")
    # D = -2 cos(2*pi/5) is negative, as 0 < 2*pi/5 < pi/2.
    check((1+(-2)*D)**2 == 5, "quadratic embedding")
    check(D * assoc(1,1,1,1,0,0) == 1, "dual triangle")
    check(Z * U**2 * D == D, "twisted trace")
    check(Z**2 * U**4 == 1 and Z**2 * U**2 == Z, "balancing")
    s11 = U**4 + D*U**2
    check(s11 == -1 and s11 + (-1)*D**2 != 0, "modularity")
    fp = -P
    check(s11 == D*fp and fp**2 == 1+fp, "positive dimension row")
    print("PASS reverse Yang-Lee | pentagon entries =", pentagons(),
          "hexagon entries =", hexagons())
    print("PASS duality, balancing, dimensions and Hopf-link data over Z[zeta_5]")
    reject("wrong sign on R^X_XX", lambda: hexagons(True), "hexagon")


def lifts(phase, low, high):
    """All rational x in [low,high] congruent to phase modulo one."""
    phase %= 1
    lo = -((phase-low)//1)
    hi = (high-phase)//1
    return [phase+n for n in range(lo, hi+1)]


def wronskian(b, a):
    # Orders in local coordinates including w=1/z, for the one-form.
    table = ((-2*b, a-2*b), (-2*b, a-2*b), (Q(0), a))
    return tuple(sum(pair)-1 for pair in table)


def weight_checks():
    # Affine inequalities for all negative lifts, not a bounded search.
    for b in (Q(-4,5), Q(-1,5), Q(-1,20)):
        a = Q(1,5) if b == Q(-1,20) else b
        orders = wronskian(b, a)
        check(sum(orders)+2 == 3*a-8*b-1, "one-form order")
        check((-2*b)+(-b)+b > 0, "rank-one evaluation")
        if a == b:
            check(sum(wronskian(b-1,a-1))-sum(orders) == 5, "lift slope")
        print("PASS b=%s a=%s | W orders >= (%s), excess over -2 = %s" %
              (b, a, ", ".join(map(str, orders)), sum(orders)+2))
    check(lifts(Q(1,5), Q(-1,5), Q(0)) == [], "reverse obstruction")
    check(lifts(Q(-1,5), Q(-1,5), Q(0)) == [Q(-1,5)], "sharp boundary")
    reject("ordinary Yang-Lee claimed excluded",
           lambda: check(not lifts(Q(-1,5), Q(-1,5), Q(0)), "allowed lift -1/5"),
           "allowed lift -1/5")
    # Distances between distinct quarter-turn classes are at least 1/4.
    for shift in (Q(1,4),Q(2,4),Q(3,4)):
        check(not lifts(shift, Q(-1,5), Q(1,5)), "quarter-turn uniqueness")
    # With q=2p+delta, b*=-(p+2 delta)/(4q). For each sign
    # the conditions 0<p+2 delta, 5(p+2 delta)<=4q are affine in p.
    for delta in (-1, 1):
        for intercept, slope in ((3+2*delta,1), (9-6*delta,3)):
            check(intercept > 0 and slope >= 0, "all-p interval")
        for residue in range(4):
            t4 = (residue-2)*(2*residue+delta-2) % 4
            check((t4 == 0) == (residue == 2), "twist residue")
            check(t4 == (delta*(residue-2)) % 4, "affine current twist")
    print("PASS all-p affine interval and all 8 parity/sign residues")

    # Mixed case in section 7. At h=-1/5 the order sum plus 2 is
    # affine in j. Values at 0 and 1 determine it for every j.
    h = -Q(1,5)
    for j in (0, 1):
        mixed = ((-2*h, -h), (-h, j-2*h), (h, j))
        check(sum(sum(row)-1 for row in mixed)+2 == 2*j, "mixed orders")

    # The extremal candidate in section 8 makes the lower bound on the
    # Wronskian order sum equal to the degree of a K-differential.
    prev = 1
    for r in range(1, 65):
        deg = r*(r-1)//2
        bmin = -Q(deg,r+3)
        intermediate = [Q(0)]+[bmin]*(r-1)
        finite = sum(t-2*bmin for t in intermediate)-deg
        infinity = sum(intermediate)-deg
        check(2*finite+infinity == -2*deg and bmin < prev, "general bound")
        prev = bmin
    print("PASS mixed Yang-Lee orders and general bound for evaluated ranks 1..64")


def kac(p, q, r, s):
    return Q((q*r-p*s)**2-(p-q)**2, 4*p*q)


def labels(m, a, b):
    return range(abs(a-b)+1, min(a+b, 2*m-a-b), 2)


def case(p, delta):
    q = 2*p + delta
    odd = range(1,q,2)
    x, y = q-2, 3
    b, a = kac(p,q,1,2), kac(p,q,1,y)
    check(b == Q(3*p-2*q,4*q) and -Q(1,5) <= b < 0, "allowed minimum")
    check(3*a == 8*b+1 and a >= b and sum(wronskian(b,a)) == -2, "saturation")
    check(list(labels(q,x,x)) == [1,y], "two channels")
    check(list(labels(q,q-1,x)) == [2], "minimum decomposition")
    t = kac(p,q,p-1,1) % 1
    hx = kac(p,q,1,x) % 1
    check(hx == (b-t) % 1 and hx != 0, "twist of X")
    check((t == 0) == (p % 4 == 2), "bare realization test")
    for sign in range(4):
        actual = lifts(hx+Q(sign,4), -Q(1,5), Q(0))
        check(actual == ([b] if sign == t*4 else []), "product criterion")
    for s in odd:
        if s > 1:
            check(y in labels(q,s,s) and s in labels(q,y,s), "generation")
        if s < x:
            check(s+2 in labels(q,y,s), "step by two")
    # Use the Kac numerator instead of rounded energies.
    hs = {s: kac(p,q,1,s) for s in odd}
    minimum = []
    for r in range(1,p):
        j = r-1
        hr = kac(p,q,r,1)
        affine = Q(delta*j*(j+2),4*p)
        check(hr == Q(r*(r-1),2)+affine, "affine phase")
        check((hr > 0) == bool(j), "first extension positive energy")
        check((kac(p,q,p-r,1)-hr-t) % 1 == Q(j % 2,2), "monodromy with J")
        for s in odd:
            value = kac(p,q,r,s)
            check(value >= b, "Kac minimum")
            if value == b:
                minimum.append((r,s))
            check(value == hr+hs[s]-((r-1)*(s-1)//2), "centralizer split")
    check(minimum == [(p-1,x)], "unique minimum")
    return t


def family():
    count, excluded, possible = 0, 0, 0
    for n in range(2,65):
        q = 2*n+1
        for p in (n, n+1):
            if p < 3:
                continue
            t = case(p, q-2*p)
            count += 1
            excluded += int(t != 0)
            possible += int(t == 0)
            if p % 2:
                check(t != 0, "odd-p counterexample")
    print("PASS minimal series, ranks 2..64 |", count,
          "pairs,", excluded, "excluded and", possible, "realizable without extra factor")


def paired_phase(a, b, theta):
    """Double braiding in quarter turns, addition in (Z/2)^r is XOR."""
    return (theta[a ^ b]-theta[a]-theta[b]) % 4


def check_quotient(theta, g, changed_k=False):
    # K labels 0, a, k, a+k use bits 1 and 2. The auxiliary pointed
    # factor has positive dimensions and twist theta. Target dims = eps.
    count = len(theta)
    t = theta[g]
    k_phase = (-t + int(changed_k)) % 4
    k_twist = (0, 0, k_phase, (k_phase + 2) % 4)
    full = tuple((k_twist[i % 4]+theta[i//4]) % 4 for i in range(4*count))
    h = 2+4*g
    check(full[h] == 0, "extension has nontrivial twist")
    perp = {z for z in range(4*count) if paired_phase(z,h,full) == 0}
    check(len(perp) == 2*count, "perpendicular group size")
    eps = [paired_phase(g,i,theta)//2 for i in range(count)]
    reps = [4*i+eps[i] for i in range(count)]
    check(set(reps).isdisjoint({r ^ h for r in reps}), "free induction")
    check(set(reps) | {r ^ h for r in reps} == perp, "exhaustion of local labels")
    for i,r in enumerate(reps):
        for u in (r,r ^ h):
            check(full[u] == theta[i] and u % 2 == eps[i], "lift twist and sign")
            check((full[u]+2*(u % 2)) % 4 == (theta[i]+2*eps[i]) % 4,
                  "lift self-braiding")
        for j,s in enumerate(reps):
            check(r ^ s == reps[i ^ j], "fusion in the quotient")
            check(paired_phase(r,s,full) == paired_phase(i,j,theta),
                  "monodromy in the quotient")


def pointed():
    # Every homogeneous quadratic twist on (Z/2)^r is specified by its
    # basis values mod 4 and off-diagonal polarization bits.
    totals = [0]*4
    for rank in range(4):
        group = range(1 << rank)
        pairs = tuple(combinations(range(rank),2))
        for diag in product(range(4),repeat=rank):
            for off in product(range(2),repeat=len(pairs)):
                def turn(x):
                    bits = [(x >> j) & 1 for j in range(rank)]
                    d = sum(b*v for b,v in zip(bits, diag))
                    mix = sum(bits[i]*bits[j]*v for (i,j),v in zip(pairs,off))
                    return (d+2*mix) % 4
                theta = tuple(map(turn,group))
                if any(all(paired_phase(x,1 << j,theta) == 0 for j in range(rank))
                       for x in group if x):
                    continue
                for g in group:
                    check_quotient(theta,g)
                    totals[theta[g]] += 1
    check(all(totals), "all four current twists must occur")
    print("PASS pointed quotient tests on (Z/2)^r, 0 <= r <= 3 |",
          sum(totals), "cases, counts by twist 1,i,-1,-i =", totals)
    reject("shift k twist by i", lambda: check_quotient((0,3),1,True),
           "extension has nontrivial twist")


if __name__ == "__main__":
    rank_two()
    weight_checks()
    family()
    pointed()
    print("PASS all exact checks. The VOA arguments are in the accompanying proof.")


"""Exact, offline checks for the finite calculations in proof.md.

All positive checks and all negative controls use the same predicates.
No geometric decision procedure is assumed. Run with Python 3.9 or newer.
"""
from fractions import Fraction
from itertools import permutations, product
from math import gcd, prod


class Rejected(Exception):
    """A failed mathematical predicate, identified by its name."""


def require(ok, label):
    if not ok:
        raise Rejected(label)


def reject_mutation(label, check, *args):
    try:
        check(*args)
    except Rejected as error:
        if str(error) != label:
            raise
        print("REJECTED  " + label)
        return
    raise RuntimeError("negative control accepted: " + label)


# Section 2. Unitriangular triples store entries 12, 23, 13, respectively.
N = 16


def multiply(x, y):
    a, b, c = x
    u, v, w = y
    return ((a + u) % N, (b + v) % N, (c + w + a * v) % N)


def inverse(x):
    a, b, c = x
    return (-a % N, -b % N, (a * b - c) % N)


def check_commutator(candidate):
    x, y = (1, 0, 0), (0, 1, 0)
    actual = multiply(multiply(x, y), multiply(inverse(x), inverse(y)))
    require(candidate == actual, "unitriangular commutator")
    value = (0, 0, 0)
    for i in range(1, N + 1):
        value = multiply(value, candidate)
        require((value == (0, 0, 0)) == (i == N), "boundary order")


def check_cover(g, b, d, bp, gp):
    require(g >= 0 and b >= 1 and 2*g+b > 2, "surface type")
    require(d >= N and d % N == 0 and N*bp == d*b, "boundary count")
    require(2-2*gp-bp == d*(2-2*g-b), "Euler characteristic")
    require(gp >= 5, "genus threshold")


def covers():
    check_commutator((0, 0, 1))
    # The two minimal types in the handle/boundary partial order.
    for g, b in [(0, 3), (1, 1)]:
        require(1 + Fraction(N, 2)*(2*g-2+b-Fraction(b, N)) >= 5,
                "universal genus lower bound")
    count = 0
    for g, b in product(range(9), range(1, 11)):
        if 2*g+b <= 2:
            continue
        if b == 1:
            d = N**3
        else:
            # Only the b-1 independent boundary coordinates are needed.
            d = N**(b-1)
            rows = [tuple(int(i == j) for j in range(b-1)) for i in range(b-1)]
            rows.append((-1,)*(b-1))
            require(all(sum(col) % N == 0 for col in zip(*rows)), "boundary relation")
            for row in rows:
                require(next(t for t in range(1, N+1)
                             if all(t*x % N == 0 for x in row)) == N, "boundary order")
        bp = d*b // N
        gp = 1 + (d*(2*g-2+b)-bp) // 2
        check_cover(g, b, d, bp, gp)
        count += 1
    print(f"PASS  cover degree, boundary orders and genus for {count} surface types")


# Section 3. Integers are winding values with oriented boundaries on the left.
def framing(k, g, residues):
    b = len(residues)
    other = tuple(1 + (r-1) % k for r in residues[1:])
    delta = -1-k
    first = 2-2*g-(b+1) - sum(other) - delta
    return (first,) + other + (delta,)


def check_framing(k, g, residues, w):
    b = len(residues)
    require(len(w) == b+1 and sum(w) == 2-2*g-(b+1), "framing boundary sum")
    require(tuple(x % k for x in w[:-1]) == residues and (w[-1]+1) % k == 0,
            "capped winding residues")
    require(-1-w[-1] == k, "push winding increment")
    require(all(1 <= v <= k for v in w[1:-1]), "relative boundary pivots")
    # The arc correction matrix is diagonal, with an entry per non-base boundary.
    index = abs(prod(w[1:]))
    require(0 < index*k**(2*g) <= (k+1)*k**(2*g+b-1), "relative index bound")


def check_pushes(k, difference, powers):
    # For each symplectic handle pair A,B the two intersection columns
    # <.,A> and <.,B> are (0,-1) and (1,0). Compute the two twist
    # contributions separately, leaving arbitrary winding on the minus curve.
    require(len(difference) == len(powers) and len(powers) % 2 == 0, "push dimensions")
    for i in range(0, len(powers), 2):
        left, right = powers[i:i+2]
        wm = 13-5*i
        wp = -1-(-1-k)+wm
        da = right*wp - right*wm
        db = -left*wp + left*wm
        require((difference[i]+da, difference[i+1]+db) == (0, 0),
                "handle correction")


def framings():
    signatures = pushes = 0
    for g, k in product((5, 6, 11), range(1, 11)):
        for b in range(1, 5):
            for rest in product(range(k), repeat=b-1):
                residues = ((2-2*g-b-sum(rest)) % k,) + rest
                w = framing(k, g, residues)
                check_framing(k, g, residues, w)
                signatures += 1
        for a, b in product(range(-6, 7), repeat=2):
            diff = tuple(k*(x+i) for i in range(g) for x in (a, b))
            powers = tuple(t for j in range(0, 2*g, 2)
                           for t in (diff[j+1]//k, -diff[j]//k))
            check_pushes(k, diff, powers)
            pushes += 1
    print(f"PASS  {signatures} framing signatures and {pushes} handle corrections")


# Section 6. Check a proposed slope without trusting its construction.
def check_slope(k, r, m, n):
    require(k > 0 and m > 0 and r*m+k*n == 0, "central displacement")
    require(gcd(m, abs(n)) == 1, "slope primitivity")
    least = next(t for t in range(1, k+1) if t*r % k == 0)
    require(m == least == Fraction(r, k).denominator, "minimal projection degree")
    require((m == 1) == (r % k == 0), "single twist criterion")


def slopes():
    count = single = 0
    for k in range(1, 65):
        for r in range(-2*k, 2*k+1):
            divisor = gcd(k, r)
            m, n = k//divisor, -r//divisor
            check_slope(k, r, m, n)
            count += 1
            single += int(m == 1)
    require(single == 5*64, "zero character count")
    print(f"PASS  {count} primitive slopes including {single} single twists")


# Section 7. D = S3 acts by permutation on the zero-sum integral lattice
# of triples and by sign on Z/4. Store (x,y,-x-y ; t) as (x,y,t).
D = tuple(permutations(range(3)))
M = len(D)
ZERO = (0, 0, 0)
TABLE = tuple(tuple(D.index(tuple(p[j] for j in q)) for q in D) for p in D)
SIGN = tuple((-1)**sum(p[i] > p[j] for i in range(3) for j in range(i+1, 3))
             for p in D)


def act(i, a):
    x, y, t = a
    out = [0, 0, 0]
    for j, value in enumerate((x, y, -x-y)):
        out[D[i][j]] = value
    return out[0], out[1], (SIGN[i]*t) % 4


def add(a, b):
    return a[0]+b[0], a[1]+b[1], (a[2]+b[2]) % 4


def scale(n, a):
    return n*a[0], n*a[1], (n*a[2]) % 4


def cob(i, w):
    return add(w, scale(-1, act(i, w)))


def translate(z, w):
    return tuple(add(a, cob(i, w)) for i, a in enumerate(z))


def total(z):
    v = ZERO
    for a in z:
        v = add(v, a)
    return v


def check_cocycle(z):
    require(len(z) == M and z[0] == ZERO, "cocycle identity element")
    for i, j in product(range(M), repeat=2):
        require(z[TABLE[i][j]] == add(z[i], act(i, z[j])), "deck cocycle law")


def check_sum(z, v):
    require(all(scale(M, z[i]) == cob(i, v) for i in range(M)),
            "cocycle summation identity")


def check_reduction(z, r, w, reduced):
    require(0 <= r[0] < M and 0 <= r[1] < M and 0 <= r[2] < gcd(M, 4),
            "residue representative")
    require(add(r, scale(M, w)) == total(z), "residue decomposition")
    require(reduced == translate(z, scale(-1, w)), "conjugation direction")
    check_cocycle(reduced)
    check_sum(reduced, r)


def reduce_cocycle(z):
    check_cocycle(z)
    v = total(z)
    check_sum(z, v)
    q, x = divmod(v[0], M)
    p, y = divmod(v[1], M)
    t = v[2] % gcd(M, 4)
    u = next(s for s in range(4) if (t+M*s) % 4 == v[2])
    r, w = (x, y, t), (q, p, u)
    reduced = translate(z, scale(-1, w))
    check_reduction(z, r, w, reduced)
    return reduced


def deck_actions():
    for i, j in product(range(M), repeat=2):
        for a in ((1, 0, 0), (0, 1, 0), (0, 0, 1)):
            require(act(i, act(j, a)) == act(TABLE[i][j], a), "module action")

    # The norm operator sum_d d is zero on this module. Consequently
    # a normalized cocycle's sum equals the chosen residue representative.
    for a in ((1, 0, 0), (0, 1, 0), (0, 0, 1)):
        require(total(tuple(act(i, a) for i in range(M))) == ZERO, "module norm")

    # Enumerate all torsion cocycles independently, assigning identity value 0.
    torsion = []
    for tail in product(range(4), repeat=M-1):
        z = (0,) + tail
        if all((z[TABLE[i][j]] - z[i] - SIGN[i]*z[j]) % 4 == 0
               for i, j in product(range(M), repeat=2)):
            torsion.append(z)
    require(len(torsion) == 4, "torsion cocycle count")

    # For each potential free residue there is at most one free cochain.
    normalized = set()
    candidates = set()
    for x, y in product(range(M), repeat=2):
        rhs = [cob(i, (x, y, 0)) for i in range(M)]
        if any(a % M or b % M for a, b, _ in rhs):
            continue
        for t in torsion:
            z = tuple((a//M, b//M, t[i]) for i, (a, b, _) in enumerate(rhs))
            check_cocycle(z)
            require(total(z)[:2] == (x, y), "normalized free sum in example")
            candidates.add(z)
            if total(z)[2] < gcd(M, 4):
                normalized.add(z)
    require(len(candidates) == 12 and len(normalized) == 6, "normalized cocycle count")

    # Two normalized sums can differ by M*w only for zero free part of w.
    # All four torsion translations therefore suffice to classify them.
    def orbit(z):
        return {translate(z, (0, 0, t)) for t in range(4)}

    classes = set()
    trials = 0
    for z in sorted(candidates):
        orbit_z = orbit(z)
        require(orbit_z <= candidates and len(orbit_z & normalized) == 1,
                "torsion orbit closure")
        classes.add(min(orbit_z))
        for a, b, t in product((-10**20, -1, 0, 3, 10**21), (-7, 0, 13), range(4)):
            translated = translate(z, (a, b, t))
            require(reduce_cocycle(translated) in (orbit_z & normalized),
                    "reduction preserves class")
            trials += 1
    require(len(classes) == 6, "deck cohomology count")
    print(f"PASS  S3 on A2 + Z/4, {len(normalized)} normalized cocycles, "
          f"{len(classes)} classes, {trials} conjugations")


def skew_actions():
    # Section 8. C2 acts by inversion on Z. Cocycles have arbitrary
    # generator value n and two such values differ by a coboundary iff
    # their difference is twice an integer. Compare all pairs in a box.
    values = range(-32, 33)
    for a, b in product(values, repeat=2):
        exists = any(a-2*w == b for w in values)
        require(exists == (a % 2 == b % 2), "skew sign action")
    print("PASS  skew sign action, 4225 pairs, 2 parity classes")


def controls():
    reject_mutation("unitriangular commutator", check_commutator, (0, 0, 2))
    reject_mutation("boundary count", check_cover, 0, 3, 256, 49, 105)
    reject_mutation("Euler characteristic", check_cover, 0, 3, 256, 48, 106)
    # g=5, b=2, k=3. The correct signature is (-8,1,-4).
    reject_mutation("framing boundary sum", check_framing, 3, 5, (1, 1), (-7, 1, -4))
    reject_mutation("push winding increment", check_framing, 3, 5, (1, 1), (-11, 1, -1))
    reject_mutation("handle correction", check_pushes, 3, (6, -3), (1, -2))
    reject_mutation("central displacement", check_slope, 6, 4, 3, 2)
    reject_mutation("slope primitivity", check_slope, 6, 4, 6, -4)
    zero = (ZERO,)*M
    z = translate(zero, (2, -3, 0))
    check_cocycle(z)
    corrupt = z[:-1] + (add(z[-1], (0, 0, 1)),)
    reject_mutation("deck cocycle law", check_cocycle, corrupt)
    reject_mutation("cocycle summation identity", check_sum, z, ZERO)
    reject_mutation("conjugation direction", check_reduction, z, ZERO, (2, -3, 0),
                    translate(z, (2, -3, 0)))


if __name__ == "__main__":
    print("PC-013032 | exact arithmetic checks | no geometric theorem verification")
    covers()
    framings()
    slopes()
    deck_actions()
    skew_actions()
    controls()
    print("PASS  all positive checks and negative controls")

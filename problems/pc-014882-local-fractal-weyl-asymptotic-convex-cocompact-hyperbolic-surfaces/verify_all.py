"""Exact finite certificate and consistency checks for PC-14882, proof.md.

All inputs are below. No files, floating point, network, or worker processes.
This checks a strict lower bound for one Poincare critical exponent, algebraic
identities and parameter inequalities. The analytic proof requires human review.
"""

from collections import defaultdict
from fractions import Fraction as F


class Rejected(Exception):
    pass


def require(ok, reason):
    if not ok:
        raise Rejected(reason)


def negative(label, check, reason):
    try:
        check()
    except Rejected as error:
        if str(error) != reason:
            raise RuntimeError("wrong rejection reason for " + label) from error
        print("REJECTED  " + label + "  [" + reason + "]")
        return
    raise RuntimeError("invalid mutation survived: " + label)


ONE = (1, 0, 0, 1)
A = (1, 2, 0, 1)
B = (1, 0, 2, 1)
LETTERS = (1, -1, 2, -2)
LENGTH = 10
BOUND = 10
STEPS = 16
SCALE = 1 << 40


def mul(x, y):
    a, b, c, d = x
    e, f, g, h = y
    return (a*e+b*g, a*f+b*h, c*e+d*g, c*f+d*h)


def inv(x):
    a, b, c, d = x
    return d, -b, -c, a


def det(x):
    return x[0]*x[3] - x[1]*x[2]


def trace(x):
    return x[0] + x[3]


def power_a(j):
    return 1, 2*j, 0, 1


MAT = {1: A, -1: inv(A), 2: B, -2: inv(B)}
CHI = {1: 1, -1: -1, 2: -1, -2: 1}


def group_checks(chi_b=-1, shift=1):
    require(all(det(g) == 1 for g in MAT.values()), "determinant")
    ts = mul((1, 1, 0, 1), (0, -1, 1, 0))
    ts2 = mul(ts, ts)
    cusp0 = mul(mul(ts2, A), inv(ts2))
    cusp1 = mul(mul(ts, A), inv(ts))
    require(cusp0 == inv(B) and mul(mul(A, cusp0), cusp1) ==
            tuple(-x for x in ONE), "peripheral matrices")
    require(all(abs(trace(g)) == 2 and g != ONE for g in (A, cusp0, cusp1)),
            "parabolic traces")
    require(all(v != 0 for v in (1, -chi_b, chi_b-1)), "peripheral character")
    gens = {}
    for j in range(1-BOUND, BOUND+1):
        require(j + chi_b + shift-j == 0, "generator height")
        gens[j] = mul(mul(power_a(j), B), power_a(shift-j))
        require(det(gens[j]) == 1 and trace(gens[j]) == 6, "generator matrices")
    require(mul(gens[0], gens[1]) != mul(gens[1], gens[0]), "noncommuting")
    for i in range(-BOUND, BOUND+1):
        for a in LETTERS:
            j = i + CHI[a]
            if abs(j) > BOUND:
                continue
            edge = mul(mul(power_a(i), MAT[a]), power_a(-j))
            expected = ONE if abs(a) == 1 else (gens[i] if a == 2 else inv(gens[j]))
            require(edge == expected, "telescoping edge")
    return len(gens)


def weight(norm2):
    # Largest u with u^6 norm2^5 <= SCALE^6. Predivide before bisection.
    limit = SCALE**6 // norm2**5
    lo, hi = 0, SCALE+1
    while hi-lo > 1:
        mid = (hi+lo)//2
        if mid**6 <= limit:
            lo = mid
        else:
            hi = mid
    require(lo**6 * norm2**5 <= SCALE**6 < (lo+1)**6 * norm2**5,
            "outward rounding")
    return lo


def blocks():
    # Only words with identical boundary and height data are combined.
    groups = defaultdict(int)
    counts = defaultdict(int)
    cache = {}
    total = 0

    def walk(depth, g, first, last, h, low, high):
        nonlocal total
        if depth == LENGTH:
            total += 1
            require(det(g) == 1, "word determinant")
            n = sum(a*a for a in g)
            if n not in cache:
                cache[n] = weight(n)
            key = (first, last, h, low, high)
            groups[key] += cache[n]
            counts[key] += 1
            return
        for a in LETTERS:
            if a != -last:
                hh = h + CHI[a]
                walk(depth+1, mul(g, MAT[a]), first or a, a, hh,
                     min(hh, low), max(hh, high))

    walk(0, ONE, 0, 0, 0, 0, 0)
    require(total == 4*3**(LENGTH-1) == sum(counts.values()), "word total")
    for (a, b, h, low, high), val in groups.items():
        # Exchange A and B by conjugation with the coordinate swap.
        swap = {1: 2, 2: 1, -1: -2, -2: -1}
        twin = (swap[a], swap[b], -h, -high, -low)
        require(groups.get(twin) == val, "swap symmetry")
    return groups, total, len(cache)


def transfer(groups, bound=BOUND):
    # Column convention. Store edges from each source state.
    edges = {}
    for height in range(-bound, bound+1, 2):
        for prev in LETTERS:
            targets = defaultdict(int)
            for (first, last, h, low, high), wt in groups.items():
                if first == -prev or height+low < -bound or height+high > bound:
                    continue
                targets[height+h, last] += wt
            edges[height, prev] = dict(targets)
    return edges


def direct_transfer():
    """Second construction using prefix pruning and a Gram matrix, no grouping."""
    matrix = {(i, a): defaultdict(int)
              for i in range(-BOUND, BOUND+1, 2) for a in LETTERS}
    cache = {}

    def visit(start, h, left, first, prev, xx, xy, yy):
        if not left:
            n = xx + yy
            if n not in cache:
                # Independent bit-by-bit construction of the rounded weight.
                s = 0
                for bit in range(SCALE.bit_length()-1, -1, -1):
                    candidate = s | (1 << bit)
                    if candidate**6 * n**5 <= SCALE**6:
                        s = candidate
                cache[n] = s
            for old in LETTERS:
                if old != -first:
                    matrix[start, old][h, prev] += cache[n]
            return
        for letter in LETTERS:
            step = 1 if letter in (1, -2) else -1
            if abs(h + step) > BOUND or letter == -prev:
                continue
            t = 2 if letter > 0 else -2
            if abs(letter) == 1:
                gram = xx, xy+t*xx, yy+2*t*xy+4*xx
            else:
                gram = xx+2*t*xy+4*yy, xy+t*yy, yy
            visit(start, h+step, left-1, first or letter, letter, *gram)

    for start in range(-BOUND, BOUND+1, 2):
        visit(start, start, LENGTH, 0, 0, 1, 0, 1)
    return matrix


def check_matrix(x, y):
    require(x == y, "independent transfer")


def loop_weight(edges, steps=STEPS):
    start = (0, 1)
    v = {start: 1}
    for _ in range(steps):
        out = defaultdict(int)
        for col, val in v.items():
            for row, wt in edges[col].items():
                out[row] += val * wt
        v = out
    return F(v.get(start, 0), SCALE**steps)


def certify(loop):
    require(loop > 1, "loop mass")


def inverse_pair_checks(constant=4):
    # Laurent polynomials with integer coefficients in x,y.
    def add(*terms):
        out = defaultdict(int)
        for term in terms:
            for index, a in term.items():
                out[index] += a
        return {k: v for k, v in out.items() if v}

    def times(left, right):
        out = defaultdict(int)
        for (i, j), a in left.items():
            for (r, s), b in right.items():
                out[i+r, j+s] += a*b
        return {k: v for k, v in out.items() if v}

    def pair(i, j):
        return {(i, j): 1, (-i, -j): 1}

    n, m, q, p = pair(1, 0), pair(0, 1), pair(1, 1), pair(1, -1)
    require(add(q, p) == times(n, m), "pair sum")
    require(times(q, p) == add(times(n, n), times(m, m), {(0, 0): -constant}),
            "pair product")
    # An actual repeated sum in the integer trace alphabet:
    # x*x^3 = x^2*x^2 where x + 1/x = 3. The small roots are 7 and 2.
    for n, m, small in ((3, 18, 7), (7, 7, 2)):
        require(47+small == n*m and 47*small == n*n+m*m-4, "common root")


def energy_check(cross=-2):
    # Coefficients in 4*(1/4+(t-i*nu)^2) for 1,t^2,nu^2,t*nu (imaginary).
    # Form the complex square from the branch sign independently.
    real = (1, 4*1**2, -4*(-1)**2)
    imag = 4*((1 * -1) + (-1 * 1))
    require(real == (1, 4, -4) and imag == 4*cross, "outgoing sign")
    # All R>=16 and 0<=nu<=2, |t-R|<=1/4, gamma=5.
    # The bounds after dividing by R decrease in R.
    require(F(1, 2) + (F(1, 16)+F(1, 4)+4)/16 <= 1, "real margin")
    require(2*2*(1+F(1, 64)) < 5, "imaginary margin")


def parameter_checks(gammas=(1, 2, 6), rho=F(4, 25), c0=F(1, 200)):
    # Extremize affine inequalities at both endpoints of [5/6,1].
    for delta in (F(5, 6), F(1)):
        p0 = 2*delta - F(3, 2)
        require(p0 >= F(1, 6) and p0/2 >= F(1, 12) and p0/6 >= F(1, 36),
                "example powers")
        require(gammas[0] > F(3, 2)-delta, "first moment depth")
        require(gammas[1] > 2*delta-p0, "narrow depth")
        require(gammas[2] > delta/rho-p0, "broad depth")
        require(2*(3*delta-1) > 3*delta, "mesoscopic range")
    require(0 < rho < F(1, 6) and 0 < c0 < 4*rho and 6*rho+4*c0 < 1,
            "pair spacing budget")
    # rho=4/25 is a sample admissible parameter. For q approaching p/6
    # the proof chooses rho closer to 1/6 and shrinks c0 accordingly.


def main():
    print("PC-14882 | exact finite certificate")
    print("subgroup generators =", group_checks())
    groups, count, norms = blocks()
    print("reduced blocks =", count, "| distinct squared norms =", norms)
    print("boundary and height classes =", len(groups))
    edges = transfer(groups)
    print("states =", len(edges), "| nonzero transitions =", sum(map(len, edges.values())))
    reference = direct_transfer()
    check_matrix(edges, reference)
    print("PASS independent Gram recurrence agrees in all 1936 matrix entries")
    mass = loop_weight(edges)
    certify(mass)
    millionths = (mass.numerator*10**6)//mass.denominator
    require(millionths == 1210805, "reference mass bracket")
    print("loop weight in [%d, %d) / 1000000" % (millionths, millionths+1))
    print("PASS strict mass > 1 at s = 5/6")
    inverse_pair_checks()
    energy_check()
    parameter_checks()
    print("PASS pair identities, repeated sum, energy map, exponent budgets")
    negative("character of B changed to +1", lambda: group_checks(chi_b=1),
             "peripheral character")
    negative("generator shift 1 changed to 0", lambda: group_checks(shift=0),
             "generator height")
    negative("height bound reduced to 2", lambda: certify(loop_weight(transfer(groups, 2))),
             "loop mass")
    negative("one block instead of sixteen", lambda: certify(loop_weight(edges, 1)),
             "loop mass")
    negative("pair product offset 4 changed to 3", lambda: inverse_pair_checks(3),
             "pair product")
    negative("incoming branch", lambda: energy_check(2), "outgoing sign")
    negative("insufficient broad depth", lambda: parameter_checks((1, 2, 5)),
             "broad depth")
    negative("excessive convolution width", lambda: parameter_checks(c0=F(1, 30)),
             "pair spacing budget")
    damaged = {col: dict(weights) for col, weights in edges.items()}
    damaged[0, 1][0, 1] -= 1
    negative("decrement one transition numerator", lambda: check_matrix(damaged, reference),
             "independent transfer")
    print("PASS 9 negative controls rejected")
    print("Analytic estimates and external theorems require mathematical review.")


if __name__ == "__main__":
    main()

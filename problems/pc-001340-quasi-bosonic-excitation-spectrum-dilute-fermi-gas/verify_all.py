"""Exact finite audits of the first-band proof for PC-1340. No file or network I/O."""
from collections import Counter, defaultdict
from fractions import Fraction as Q
from itertools import product
from math import isqrt


class Mismatch(Exception):
    pass


def require(ok, label):
    if not ok:
        raise Mismatch(label)


def powers(length=Q(47, 8)):
    """Exponents of R. Products add exponents and sums take a maximum."""
    g = -length
    m, shell, log = Q(1, 4), Q(17, 16), Q(1, 16)
    one = shell + log
    two = 2 * shell + 2 * log  # allows a second logarithm
    band = m + shell
    volume = 3
    S, target = g + 6, g - Q(3, 8)
    require(0 < S < m and 3 - 3*length == -Q(117, 8), "scale")
    require(3*band < 6 and g+3 < 0, "band or stability")
    # Columns of the table following (16), in j = 4, 3, 2, 1 order.
    rev = [4*m, 3*m, 2*m+volume, m+2*volume]
    fwd = [2*volume+one, m+2*volume, 2*m+volume, 3*m]
    near = max(x+y for x, y in zip(rev, fwd))
    high = 6+1+log
    require(max(near, high) <= Q(65, 8), "coarse response")
    field = g + 2*band
    vertex = 3*g + 2+6
    coarse = max(field, vertex, 2*g+max(near, high))
    require(coarse <= -Q(13, 4), "coarse compression")
    yx = 2*g + max(volume+one, volume+two)
    yz = 2*g + 6-1
    fine = {
        "contact": vertex,
        "boson rectangular": 2*g+3+shell,
        "eliminate": 2*coarse,
        "high changed": 2*g+max(3, 2*shell)+1+log,
        "high common": yz+m,
        "near mixed and blocked": 2*g+volume+one,
        "near off-diagonal": 2*g+2*shell+volume,
        "near threshold": yx+m,
        "high matching": 6+g+volume+2*(g+1+log),
        "other pairs": g+6+yz,
        "band trial": g+6+yx,
    }
    require(all(v <= target for v in fine.values()), "fine error")
    require(max(fine.values()) == -Q(25, 4) < g, "claimed rate")
    return S, coarse, max(fine.values()), len(fine)


def squares(wrong_sign=False, drop_w=False):
    # W_e evaluated using multiple nonorthogonal linear functionals.
    # P and Q each have rank two. No commutation with W is assumed.
    terms = [((1, -2, 3, 1), Q(5, 2), Q(1, 3)),
             ((2, 1, 1, -1), Q(7, 3), Q(3, 7)),
             ((1, 1, -3, -1), Q(1, 4), Q(1, 2))]
    count = 0
    for z in [Q(-2, 3), Q(0), Q(5, 4)]:
        d = [k-z for k in (0, 1, 4, 7)]
        for a, b, x, y in product(range(-1, 2), repeat=4):
            phi, xi = (a, b), (x, y)
            h = [Q(0), Q(0)]
            lhs = sum(di*t*t for di, t in zip(d, phi+xi))
            rhs = d[0]*a*a+d[1]*b*b
            for (i, j, k, l), W, w in terms:
                p, q = i*a+j*b, k*x+l*y
                G = W*(1-w)
                lhs += W*(p+q)**2
                rhs += G*(1+w)*p*p + W*(q+(0 if drop_w else w)*p)**2
                h[0] += k*G*p
                h[1] += l*G*p
            for t, u, v in zip(xi, h, d[2:]):
                rhs += v*(t+u/v)**2 + (1 if wrong_sign else -1)*u*u/v
            require(lhs == rhs, "square expansion")
            count += 1
    return count


def norm2(k):
    return sum(x*x for x in k)


def minus(p, h):
    return tuple(x-y for x, y in zip(p, h))


def plus(p, h):
    return tuple(x+y for x, y in zip(p, h))


def shell(n):
    r = isqrt(n)
    for x, y in product(range(-r, r+1), repeat=2):
        m = n-x*x-y*y
        if m >= 0 and isqrt(m)**2 == m:
            z = isqrt(m)
            yield (x, y, z)
            if z:
                yield (x, y, -z)


def shell_examples():
    rows = []
    for j in range(4):
        r = 5**j
        hset = set(shell(r*r))
        pset = set(shell(r*r+1))
        size = sum(plus(h, (0, 0, 1)) in pset for h in hset)
        require(size == 4*(2*j+1), "transfer multiplicity")
        rows.append(size)
    return rows


def kinetic(mutant=False):
    # Integer checks of d(t), for z at both ends of its allowed interval.
    count = 0
    r = 2
    vectors = list(product(range(-2, 3, 2), repeat=3))
    for m, n in product(vectors, repeat=2):
        for t in product((-22, -11, 0, 11, 22), repeat=3):
            p, k = plus(m, t), minus(n, t)
            if max(norm2(p), norm2(k)) <= 100*r*r:
                continue
            actual = norm2(p)+norm2(k)-norm2(m)-norm2(n)
            cross = sum(x*y for x, y in zip(t, minus(m, n)))
            d = 2*norm2(t)+(-2 if mutant else 2)*cross
            require(d == actual, "kinetic cross term")
            require(norm2(t) > (8*r)**2 and min(norm2(p), norm2(k)) > (2*r)**2,
                    "unique high pair")
            # M = 1. With s in [0,1] it suffices to test s-z = -1/2.
            require(2*d-1 >= norm2(t), "denominator lower bound")
            count += 1
    return count


# A spinful R=1 determinant model. All orbitals through squared radius 3.
# Bits 2*i, 2*i+1 are up, down at the same lattice point.
mom = [k for n in range(4) for k in sorted(shell(n))]
index = {k: i for i, k in enumerate(mom)}
inside = [i for i, k in enumerate(mom) if norm2(k) <= 1]
outside = [i for i, k in enumerate(mom) if norm2(k) > 1]
sea = (1 << (2*len(inside)))-1
first = [(p, a, h, b) for p in outside if norm2(mom[p]) == 2
         for h in inside if norm2(mom[h]) == 1 for a, b in product(range(2), repeat=2)]


def flip(bits, i):
    bit = 1 << i
    return bits ^ bit, (-1 if (bits & (bit-1)).bit_count() % 2 else 1)


def excite(bits, mode):
    p, a, h, b = mode
    hole, particle = 2*h+b, 2*p+a
    if bits >> particle & 1 or not bits >> hole & 1:
        return bits, 0
    bits, s = flip(bits, hole)
    bits, t = flip(bits, particle)
    return bits, s*t


def transfer(mode):
    p, _, h, _ = mode
    return minus(mom[p], mom[h])


def contact(bits):
    # Direct evaluation of sum a^*_p up a^*_q down a_k down a_h up
    # with p+q=h+k, independent of the predicted normal and anomalous blocks.
    out = defaultdict(int)
    up = [i for i in range(len(mom)) if bits >> (2*i) & 1]
    down = [i for i in range(len(mom)) if bits >> (2*i+1) & 1]
    for h, k in product(up, down):
        pair = plus(mom[h], mom[k])
        one, s = flip(bits, 2*h)
        two, t = flip(one, 2*k+1)
        for p, vec in enumerate(mom):
            if two >> (2*p) & 1:
                continue
            q = index.get(minus(pair, vec))
            if q is None or two >> (2*q+1) & 1:
                continue
            three, v = flip(two, 2*q+1)
            final, w = flip(three, 2*p)
            out[final] += s*t*v*w
    return {b: x for b, x in out.items() if x}


def energy(bits):
    d = sea ^ bits
    s = 0
    while d:
        bit = d & -d
        s += abs(norm2(mom[(bit.bit_length()-1)//2])-1)
        d ^= bit
    return s


def direct_columns():
    states = [excite(sea, i) for i in first]
    require(len(set(k for k, _ in states)) == len(first) == 6*12*4, "first space")
    vacuum = contact(sea)
    require(vacuum.pop(sea) == 49, "sea contact")
    require(all(k not in vacuum for k, _ in states), "momentum separation")
    cols, grams, rows = [], [], defaultdict(list)
    for j, (v, sign) in enumerate(states):
        raw = contact(v)
        require(sea not in raw, "sea coupling")
        col = [raw.get(k, 0)*s*sign - (49 if i == j else 0)
               for i, (k, s) in enumerate(states)]
        cols.append(col)
        # Keep all four-creation columns. Their threshold is applied later.
        column = {}
        for k, amp in raw.items():
            if (k ^ sea).bit_count() == 6:
                require((v ^ k).bit_count() == 4, "four creations")
                column[k] = amp*sign
                rows[k].append(j)
        grams.append(column)
    return vacuum, cols, grams, rows


def normal(cols, exchange=-1):
    for i, j in product(range(len(first)), repeat=2):
        a, b = first[i][1::2]
        c, d = first[j][1::2]
        value = (transfer(first[i]) == transfer(first[j])) * (
            (a == b and c == d) + exchange*(a == c and b == d))
        require(cols[j][i] == value, "normal exchange")


def eigenbasis(cols, wrong_triplet=False):
    groups = defaultdict(list)
    for i, mode in enumerate(first):
        groups[transfer(mode)].append(i)
    nvec = 0
    for indices in groups.values():
        # At each spatial pair order spin entries 00,01,10,11.
        d = len(indices)//4
        tests = [([1, 0, 0, 1], d), ([1, 0, 0, -1], -d),
                 ([0, 1, 0, 0], d if wrong_triplet else -d), ([0, 0, 1, 0], -d)]
        eig = [(v*d, lam) for v, lam in tests]
        for a in range(4):
            for j in range(1, d):
                v = [0]*(4*d)
                v[a], v[4*j+a] = 1, -1
                eig.append((v, 0))
        require(len(eig) == 4*d, "basis size")
        for v, lam in eig:
            for k, i in enumerate(indices):
                require(sum(cols[j][i]*t for j, t in zip(indices, v)) == lam*v[k],
                        "spin eigenvalue")
            nvec += 1
    return len(groups), nvec


def anomalous(vacuum, balanced, denominator=None):
    # The 1/2 in (1) and the antisymmetrized hole assignments both matter.
    modes = defaultdict(list)
    for p, h, a, b in product(outside, inside, range(2), range(2)):
        if not balanced or a == b:
            mode = (p, a, h, b)
            modes[transfer(mode)].append(mode)
    terms = Counter()
    for q, left in modes.items():
        right = modes.get(tuple(-x for x in q), [])
        for i, j in product(left, right):
            a, b = i[1::2]
            c, d = j[1::2]
            coef = (a == b and c == d)-(a == d and c == b)
            if coef:
                bits, x = excite(sea, j)
                bits, y = excite(bits, i)
                terms[bits] += coef*x*y
    scale = denominator or (2 if balanced else 4)
    require({v: n for v, n in terms.items() if n} ==
            {v: amp*scale for v, amp in vacuum.items()}, "anomalous normalization")


def pair_kinetics(vacuum, naive=False):
    # Actual CAR pair lowering on each two-pair determinant. Sum the squared
    # norms weighted by epsilon and compare with the free commutator law.
    pairs = [(p, a, h, b) for p, h, a, b in product(outside, inside, range(2), range(2))]
    count = 0
    for bits in vacuum:
        cost = energy(bits)
        multiplicity, weighted = 0, 0
        for p, a, h, b in pairs:
            lowered, sign = excite(bits, (h, b, p, a))
            if sign:
                freq = norm2(mom[p])-norm2(mom[h])
                require(energy(lowered)+freq == cost, "pair commutator")
                require(excite(lowered, (p, a, h, b)) == (bits, sign), "adjoint pair")
                multiplicity += 1
                weighted += freq*sign*sign
                count += 1
        require(multiplicity == 4 and weighted == (1 if naive else 2)*cost,
                "CAR overcount")
    return count


def threshold(vacuum, grams, rows, blocked=True, shift=True):
    # M=2 here deliberately exercises a moving boundary e=M in (19).
    M = 2
    z = Q(1, 2)
    sets = [(k ^ sea, energy(k), a*a) for k, a in vacuum.items()]
    edges, deleted, overlaps = 0, 0, 0
    cache = {k: energy(k) for k in rows}
    for j, col in enumerate(grams):
        defects = excite(sea, first[j])[0] ^ sea
        counts = Counter()
        for mask, e, amp2 in sets:
            if mask & defects:
                deleted += 1
                if blocked:
                    continue
            if e == M:
                edges += 1
            if e + int(shift) > M:
                counts[e+1] += amp2
        actual = Counter()
        for k, amp in col.items():
            if cache[k] > M:
                actual[cache[k]] += amp*amp
        for b in (1, 2):
            lhs = sum(a/(k-z)**b for k, a in actual.items())
            rhs = sum(a/(k-z)**b for k, a in counts.items())
            require(lhs == rhs, "blocked or moving cutoff")
    for k, sources in rows.items():
        for u in range(len(sources)):
            i = first[sources[u]]
            for v in sources[u+1:]:
                j = first[v]
                require(transfer(i) == transfer(j) and i[1]-i[3] == j[1]-j[3],
                        "conserved labels")
                require(i[:2] != j[:2] and i[2:] != j[2:], "shared defect")
                overlaps += 1
    require(min(edges, deleted, overlaps) > 0, "nonvacuous counting")
    return edges, deleted, overlaps


def inertia(a):
    """Negative index of a nonsingular symmetric matrix with nonzero LDL pivots."""
    mat = [list(map(Q, row)) for row in a]
    count = 0
    for i in range(len(mat)):
        pivot = mat[i][i]
        require(pivot != 0, "zero pivot")
        count += pivot < 0
        for j in range(i+1, len(mat)):
            if mat[j][i]:
                factor = mat[j][i]/pivot
                for k in range(i+1, len(mat)):
                    mat[j][k] -= factor*mat[i][k]
    return count


def frequency_checks():
    # One nontrivial q,-q block with a resonant shell and higher energies.
    # At fixed q take positive indices with q and negative ones with -q.
    # The model here uses |p|^2<=3 rather than the larger theorem cutoff.
    q = (1, 1, 1)
    coupling = Q(1, 10000)
    count = 0
    for balanced in (False, True):
        modes = []
        for p, h, a, b in product(outside, inside, range(2), range(2)):
            if balanced and a != b:
                continue
            mode = (p, a, h, b)
            if transfer(mode) in (q, (-1, -1, -1)):
                modes.append((1 if transfer(mode) == q else -1, mode))
        mult = 1 if balanced else 3
        d = sum(transfer(i) == q and i[1] == i[3] == 0 for i in first)
        dim = d*(mult+1)
        require(d == 3 and len(modes) > 2*dim, "frequency sample")
        mat = []
        for i, (s, (p, a, h, b)) in enumerate(modes):
            row = []
            for j, (t, (_, c, _, e)) in enumerate(modes):
                direct = a == b and c == e
                if s == t:
                    v = coupling*(direct-(a == c and b == e))
                else:
                    v = coupling*(direct-(a == e and b == c))/(1 if balanced else 2)
                row.append(v+(norm2(mom[p])-norm2(mom[h]) if i == j else 0))
            mat.append(row)
        for shift, expected in [(-4, 0), (-2, mult), (-1, mult),
                                (1, dim-1), (2, dim-1), (4, dim)]:
            pencil = [row[:] for row in mat]
            for j, (s, _) in enumerate(modes):
                pencil[j][j] -= s*(1+shift*coupling)
            require(inertia(pencil) == expected, "bosonic pencil inertia")
            count += 1
    return count


def negative(name, expected, check):
    # Only a failure of the targeted invariant counts as detection.
    try:
        check()
    except Mismatch as exc:
        if str(exc) != expected:
            raise
        print("DETECTED", name)
        return
    raise Mismatch("undetected mutation: "+name)


def main():
    print("PC-1340 | exact arithmetic | finite audits of the analytic proof")
    s, coarse, fine, n = powers()
    print("R exponents: sea", s, "coarse", coarse, "fine", fine, "terms", n)
    print("square identities:", squares())
    print("high transfer tests:", kinetic())
    print("axial d_q for R=1,5,25,125:", *shell_examples())
    vac, cols, grams, rows = direct_columns()
    normal(cols)
    ng, nv = eigenbasis(cols)
    print("R=1 contact entries:", len(cols)**2, "transfers:", ng, "eigenvectors:", nv)
    anomalous(vac, False)
    anomalous(vac, True)
    print("two-pair amplitudes in each spin convention:", len(vac))
    print("CAR kinetic and adjoint tests:", pair_kinetics(vac))
    edges, deleted, overlaps = threshold(vac, grams, rows)
    print("boundary sets:", edges, "blocked:", deleted, "shared-output pairs:", overlaps)
    print("exact bosonic inertia tests:", frequency_checks())
    negative("box too large", "scale", lambda: powers(Q(25, 4)))
    negative("reverse response sign", "square expansion", lambda: squares(wrong_sign=True))
    negative("remove scattering correction", "square expansion", lambda: squares(drop_w=True))
    negative("reverse transfer cross term", "kinetic cross term", lambda: kinetic(True))
    negative("reverse exchange sign", "normal exchange", lambda: normal(cols, 1))
    negative("raise a triplet branch", "spin eigenvalue", lambda: eigenbasis(cols, True))
    negative("double full anomalous vertex", "anomalous normalization",
             lambda: anomalous(vac, False, 2))
    negative("halve balanced anomalous vertex", "anomalous normalization",
             lambda: anomalous(vac, True, 4))
    negative("ignore Pauli blocking", "blocked or moving cutoff",
             lambda: threshold(vac, grams, rows, blocked=False))
    negative("freeze cutoff", "blocked or moving cutoff",
             lambda: threshold(vac, grams, rows, shift=False))
    negative("use naive CAR pair number for kinetics", "CAR overcount",
             lambda: pair_kinetics(vac, True))
    print("PASS | 11/11 mutations rejected | continuum and asymptotic arguments in proof.md")


if __name__ == "__main__":
    main()

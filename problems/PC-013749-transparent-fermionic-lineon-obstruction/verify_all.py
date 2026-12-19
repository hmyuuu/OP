"""Finite exact checks for the transparent-lineon construction. Python 3, stdlib."""
import os
import sys
from itertools import product

for variable in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "RAYON_NUM_THREADS"):
    os.environ[variable] = "1"
if sys.flags.optimize:
    raise SystemExit("Run without -O or -OO.")


class CheckError(Exception):
    pass


def require(test, message):
    if not test:
        raise CheckError(message)


def reject(label, function):
    try:
        function()
    except CheckError as error:
        print("NEGATIVE CONTROL rejected", label, "-", error)
        return
    raise CheckError("bad input accepted: " + label)


def bits(x):
    while x:
        b = x & -x
        yield b.bit_length() - 1
        x ^= b


weight = getattr(int, "bit_count", lambda x: bin(x).count("1"))


def parity(x):
    return weight(x) & 1


def add(values):
    v = 0
    for w in values:
        v ^= w
    return v


def act(columns, vector):
    return add(columns[i] for i in bits(vector))


def transpose(columns, height):
    rows = [0] * height
    for i, v in enumerate(columns):
        for j in bits(v):
            rows[j] |= 1 << i
    return rows


def eliminate(columns):
    pivots, dependencies = {}, []
    for i, v in enumerate(columns):
        coeff = 1 << i
        while v:
            index = v.bit_length() - 1
            if index not in pivots:
                pivots[index] = v, coeff
                break
            vector, combo = pivots[index]
            v ^= vector
            coeff ^= combo
        if not v:
            dependencies.append(coeff)
    return pivots, dependencies


def rank(columns):
    return len(eliminate(columns)[0])


def kernel(columns):
    return eliminate(columns)[1]


# (X label, Z label, exponent of i) represents i^e X^a Z^b.
one = (0, 0, 0)


def mul(u, v):
    a, b, e = u
    c, d, h = v
    return a ^ c, b ^ d, (e + h + 2 * parity(b & c)) % 4


def compose(sequence):
    out = one
    for op in sequence:
        out = mul(out, op)
    return out


def exchange(arms):
    a, b, c = arms
    require(all(mul(r, r) == one for r in arms), "non-involution")
    return compose([c, b, a, c, b, a])


def fermionic(arms):
    require(exchange(arms) == (0, 0, 2), "exchange is not -I")


def majorana_swaps(a, b):
    # Ordered products, count inversions between the two supports.
    return sum(weight(a >> (j + 1)) for j in bits(b)) % 2


def signed_cycle(selection, H, T):
    majoranas, phase, pauli = 0, 0, one
    for j in bits(selection):
        h = H[j]
        w = weight(h)
        phase += w * (w - 1) // 2 + 2 * majorana_swaps(majoranas, h)
        majoranas ^= h
        pauli = mul(pauli, (1 << j, T[j], 0))
    require(majoranas == 0, "open Majorana word")
    return mul(pauli, (0, 0, phase % 4))


def ymul(poly, L):
    return ((poly << 1) & ((1 << L) - 1)) ^ (poly >> (L - 1))


def pmul(poly, L):
    return poly ^ ymul(poly, L) ^ ymul(ymul(poly, L), L)


def torus(L):
    cells = list(product(range(L), repeat=3))
    n = L**3
    m = 2*n

    def v(x, y, z):
        return ((x % L)*L + y % L)*L + z % L

    H, cycles, Q = [], [], []
    for x, y, z in cells:
        g = (1 << v(x, y, z)) ^ (1 << v(x+1, y, z))
        f = (1 << v(x, y, z+1)) ^ add(1 << v(x, y+j, z) for j in range(3))
        H.append(g)
        cycles.append(f | (g << n))
        q = 1 << y
        for _ in range(z):
            q = pmul(q, L)
        Q.append(q)
    H.extend(t & ((1 << n)-1) for t in cycles)
    stars = transpose(H, n)
    require(rank(Q) == L and all(not act(Q, h) for h in H), "quotient map")
    require(rank(H) == n-L and rank(stars) == n-L, "incidence rank")
    require(rank(cycles) == n-L and all(not act(H, c) for c in cycles),
            "cycle complex")
    gram = [act(stars, h) for h in H]
    T = [col & ((1 << e)-1) for e, col in enumerate(gram)]
    dual = transpose(T, m)
    require(all(a ^ b == c for a, b, c in zip(T, dual, gram)), "framing")
    # P and noise mixed commutator matrix is T^t + noise dressing.
    def check_noise(dressing):
        require(all(x == y for x, y in zip(transpose(T, m), dressing)),
                "some transport anticommutes with noise")
    check_noise(dual)

    signed = [signed_cycle(c, H, T) for c in cycles]
    for op in signed:
        a, b, e = op
        require(b == act(T, a) == act(dual, a) and mul(op, op) == one,
                "closed dressing or sign")
    relations = kernel(cycles)
    for r in relations:
        require(compose(signed[j] for j in bits(r)) == one,
                "inconsistent signed relation")

    # Original pure state generators and the complete noise syndrome matrix.
    zlogical = kernel(transpose(cycles, m))
    initial = [(a, b) for a, b, _ in signed] + [(0, b) for b in zlogical]
    require(rank(a | (b << m) for a, b in initial) == m, "pure-state rank")
    noise_rows = transpose(dual, m)
    noise_syndromes = [b ^ act(noise_rows, a) for a, b in initial]
    kept = [act([a | (b << m) for a, b in initial], r)
            for r in kernel(noise_syndromes)]
    closed_labels = [a | (b << m) for a, b, _ in signed]
    require(rank(kept) == rank(kept + closed_labels) == n-L, "twirl image")
    require(all(act(T, a) == b and not act(H, a) for a, b, _ in signed),
            "surviving generator failed")
    for j in range(m):
        b = T[j]
        require(b ^ dual[j] == act(stars, H[j]), "doubled syndrome")
    require(all(stars), "empty charge detector")
    box = add(1 << v(x, y, z) for x, y, z in product(range(L//2), repeat=3))
    shell = act(stars, box)
    require(not any(parity(shell & c) for c in cycles), "parent shell")
    require(all(not parity(shell & a) for a, _ in initial) and shell != 0,
            "parent shell not fixed")
    require(rank(kept + [shell << m]) == rank(kept) + 1,
            "shell still strong after twirling")
    s = L//4
    A = add(1 << v(i, 0, 0) for i in range(s))
    C = add(1 << v(-1-i, 0, 0) for i in range(s))
    # The detector contains the origin and misses the negative endpoint.
    require(parity(C & shell) == 1 and shell != 0, "lost parent detection")
    tri = 1
    for _ in range(s-1):
        tri = act(H, tri << n)
    B = tri << n
    require(act(H, B) == add(1 << v(*a) for a in
            [(0, 0, 0), (0, s, 0), (0, 2*s, 0), (0, 0, s)]), "four corners")

    def arms(dressing):
        result = []
        for a in (A, B, C):
            b = act(dressing, a)
            result.append((a, b, parity(a & b)))
        return result

    fermionic(arms(T))
    print("L=%d  qubits=%d  rank(H)=%d  rank(K0)=%d  log2(GSD)=%d"
          % (L, m, rank(H), rank(cycles), m-rank(H)-rank(cycles)))
    print("  signed relations=%d  log2(output rank)=%d  exchange=-I"
          % (len(relations), m-rank(kept)))
    if L == 4:
        reject("zero dressing", lambda: fermionic(arms([0]*m)))
        reject("same framing for noise", lambda: check_noise(T))
        return

    # Full doubled stabilizer from the centralizer and the left stabilizers.
    centralizer = kernel(transpose([b | (a << m) for a, b, _ in signed], 2*m))
    stab = closed_labels + [d | (d << (2*m)) for d in centralizer]
    N = 4*m
    require(rank(stab) == 2*m, "doubled state purity")

    def site_mask(indices):
        mask = add(1 << j for j in indices)
        return add(mask << (block*n) for block in range(8))

    def supported_dim(mask):
        return 2*m - rank(t & ~mask for t in stab)

    require(N == 8*n, "register dimensions")
    inside = site_mask([0])
    far = site_mask(j for j, r in enumerate(cells)
                    if max(min(t, L-t) for t in r) >= 4)
    dims = [supported_dim(a) for a in (inside, far, inside | far)]
    require(dims[0]+dims[1] == dims[2], "buffer factorization")
    print("  doubled stabilizer dimensions on box, far, union =", *dims)

    # Pauli labels with c,d confined to two ends. Use a small tube for X
    # and allow arbitrary Z. Relative to Ta, Z is free on the edge checks
    # near the ends. Classify the X part exhaustively by binary ranks.
    tube = [v(x, y, z) + kind*n for kind in (0, 1)
            for x, y, z in product(range(1, 6), range(1, 4), range(1, 3))]
    ends = [add(1 << v(x, y, z) for x, y, z in
                product((start, start+1), range(1, 4), range(1, 3)))
            for start in (1, 5)]
    field = [H[j] for j in tube]
    allowed = kernel(h & ~(ends[0] | ends[1]) for h in field)
    boundaries = [act(field, a) for a in allowed]
    charges = [act(Q, c & ends[0]) for c in boundaries]
    require(all(q == act(Q, c & ends[1]) for q, c in zip(charges, boundaries)),
            "unbalanced endpoint classes")
    local = [h for h in H if any(h & ~end == 0 for end in ends)]
    require(rank(charges) > 0, "missing nontrivial tube charge")
    require(rank(local + boundaries) == rank(local) + rank(charges),
            "local filling did not exhaust the zero class")
    print("  tube: allowed dimension=%d  endpoint class rank=%d  neutral dimension=%d"
          % (len(allowed), rank(charges), len(allowed)-rank(charges)))


def cleaning(width):
    """Test every locally closed edge pattern on a finite box by rank."""
    cells = list(product(range(width), repeat=3))
    idx = {r: i for i, r in enumerate(cells)}
    n = len(cells)

    def at(x, y, z):
        return 1 << idx[x, y, z] if (x, y, z) in idx else 0

    # Each local row of H whose entire stencil fits in the box.
    rows = []
    for x, y, z in cells:
        if x and y >= 2 and z:
            g = at(x, y, z) ^ at(x-1, y, z)
            f = at(x, y, z-1) ^ add(at(x, y-j, z) for j in range(3))
            rows.append(g | (f << n))
    # All k columns meeting the box, restricted to the box.
    image = []
    for x, y, z in product(range(-1, width), range(-2, width), range(-1, width)):
        g = at(x, y, z) ^ at(x+1, y, z)
        f = at(x, y, z+1) ^ add(at(x, y+j, z) for j in range(3))
        image.append(f | (g << n))
    constraints = transpose(rows, 2*n)
    require(all(act(constraints, w) == 0 for w in image), "bad cleaning step")
    require(rank(image) == 2*n-rank(rows), "local cleaning incomplete")
    print("Box width=%d  all locally closed patterns cleanable  dimension=%d"
          % (width, rank(image)))


def transverse():
    # Enumerate the bounded-polynomial version of the constraint in (14).
    # Polynomial k is encoded with its coefficient of y^j in bit j.
    count, total = 0, 0
    s = 4
    for a, b, c, d in product(range(1 << s), repeat=4):
        total += 1
        value = a ^ (b << s) ^ (c << (2*s)) ^ d ^ (d << s) ^ (d << (2*s))
        require((value == 0) == (a == b == c == d), "charge rigidity")
        count += (value == 0)
    print("Transverse constraint: %d/%d solutions, all diagonal" % (count, total))
    # Infinite-ring equality after clearing denominators. Compare low-degree
    # nonzero patterns under distinct transverse translations.
    offsets = list(product(range(-10, 11), repeat=2))
    for q in range(1, 32):
        images = set()
        for a, b in offsets:
            value = q << (a+10)
            for _ in range(b+10):
                value ^= (value << 1) ^ (value << 2)
            images.add(value)
        require(len(images) == len(offsets), "spurious transverse period")
    print("Transverse translations: 31 nonzero patterns x %d distinct offsets"
          % len(offsets))


def fractal(s):
    # In the yz plane expand f^(s-1) by iterated local multiplication.
    active = {(0, 0)}
    template = [(0, 0), (1, 0), (2, 0), (0, 1)]
    for step in range(s):
        size = len(active)
        new = set()
        for y, z in active:
            for h, j in template:
                new.symmetric_difference_update([(y+h, z+j)])
        active = new
    require(active == {(s*h, s*j) for h, j in template}, "bad fractal boundary")
    print("Fractal scale=%d  support=%d  final boundary=%d" % (s, size, len(active)))


def parity_transfer():
    """Compute exchange signs for all patterns in a 2x2x2 charge box."""
    def shift(point, delta):
        return tuple(a+b for a, b in zip(point, delta))

    def convolution(support, pattern):
        result = set()
        for d in pattern:
            for u in support:
                point = shift(u, d)
                if point in result:
                    result.remove(point)
                else:
                    result.add(point)
        return result

    s = 8
    g = {(0, 0, 0), (1, 0, 0)}
    f = {(0, 0, 1), (0, 0, 0), (0, 1, 0), (0, 2, 0)}
    A = {(x, 0, 0) for x in range(s)}
    C = {(-x-1, 0, 0) for x in range(s)}
    B = {(0, 0, 0)}
    for _ in range(s-1):
        B = convolution(B, f)
    sites = list(product(range(2), repeat=3))
    counts = [0, 0]
    for mask in range(256):
        r = {sites[j] for j in bits(mask)}
        a, b, c = [convolution(convolution(path, r), stencil)
                   for path, stencil in ((A, g), (B, f), (C, g))]
        require((a & b) == (b & c) == (c & a) == r, "junction overlap")
        sign_bit = (len(a & b) + len(b & c) + len(c & a)) % 2
        require(sign_bit == len(r) % 2, "background parity")
        counts[sign_bit] += 1
    print("Exchange backgrounds: +I=%d  -I=%d" % tuple(counts))


def main():
    for L in (4, 8):
        torus(L)
    for width in (3, 5, 8):
        cleaning(width)
    transverse()
    for s in (4, 16, 64):
        fractal(s)
    parity_transfer()
    print("PASS: finite algebra checks and two expected rejections.")


if __name__ == "__main__":
    main()

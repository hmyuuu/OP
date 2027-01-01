"""Exact finite certificates for PC-90604. See proof.md for the categorical inputs."""
from fractions import Fraction
from itertools import combinations
from math import comb, gcd, isqrt


class Rejected(Exception):
    pass


def require(condition, label):
    if not condition:
        raise Rejected(label)


def inverse_and_det(rows):
    n = len(rows)
    a = [[Fraction(v) for v in row] + [Fraction(i == j) for j in range(n)]
         for i, row in enumerate(rows)]
    det = 1
    for i in range(n):
        k = next((k for k in range(i, n) if a[k][i]), None)
        require(k is not None, "singular")
        if k != i:
            a[k], a[i] = a[i], a[k]
            det = -det
        det *= a[i][i]
        a[i] = [x / a[i][i] for x in a[i]]
        for j in range(n):
            if i != j:
                a[j] = [x - a[j][i]*y for x, y in zip(a[j], a[i])]
    return [row[n:] for row in a], det


def dot(a, b):
    return sum(x*y for x, y in zip(a, b))


ROWS = ("01000000000", "11101110010", "01000010111", "00010001111",
        "01001110111", "01001111111", "01101111111", "00010111112",
        "00111111111", "01111111122", "00111112122")
TWISTS = (0, 3, 13, 33, 28, 0, 5, 10, 20, 14, 28)


def fusion(rows=ROWS, twists=TWISTS):
    require([i for i, t in enumerate(twists) if t % 35 == 0] == [0, 5], "twist support")
    n = [list(map(int, v)) for v in rows]
    require(n == list(map(list, zip(*n))), "symmetry")
    def krylov(i):
        col = [int(j == i) for j in range(11)]
        cols = [col]
        for _ in range(10):
            col = [dot(row, col) for row in n]
            cols.append(col)
        return list(zip(*cols))
    inv, det = inverse_and_det(krylov(0))
    require(det == -38269, "Krylov determinant")
    for i in range(1, 11):
        ni = [[dot(v, w) for w in zip(*inv)] for v in krylov(i)]
        require(all(x >= 0 and x.denominator == 1 for row in ni for x in row), "fusion entries")
        require(ni[0][i] == 1 and sum(v[i] > 0 for v in ni) > 1, "noninvertible")
        seen = {0}
        for _ in range(10):
            seen.update([j for j in range(11) if any(ni[j][l] for l in seen)])
        require(len(seen) == 11, "generation")


def phi35():
    # (1-X^35)(1-X) / ((1-X^5)(1-X^7))
    a = [1, -1] + [0]*33 + [-1, 1]
    for d in (5, 7):
        for i in range(d, len(a)):
            a[i] += a[i-d]
        require(not any(a[-d:]), "cyclotomic division")
        a = a[:-d]
    return a


def quartic(coeff=-4, poly=(1, -11, -29, -11, 1)):
    phi = phi35()
    def reduce(v):
        while len(v) > 24:
            c = v.pop()
            for i in range(24):
                v[len(v)-24+i] -= c*phi[i]
        return tuple(v)
    def mul(x, y):
        v = [0]*47
        for i, a in enumerate(x):
            for j, b in enumerate(y):
                v[i+j] += a*b
        return reduce(v)
    def conj(u):
        v = [0]*35
        for i, a in [(2, 2), (3, 2), (4, 1), (6, 1), (9, 1), (13, 2), (14, coeff)]:
            v[(u*i) % 35] += a
            v[(-u*i) % 35] += a
        return reduce(v)
    x = conj(1)
    require(len({conj(i) for i in range(35) if gcd(i, 35) == 1}) == 4, "orbit")
    require(conj(6) != x and conj(8) != x, "conductor witnesses")
    v = (0,)*24
    for c in poly:
        t = mul(v, x)
        v = (t[0]+c,) + t[1:]
    require(not any(v) and poly[2] < 0, "quartic equation")


# Compact rank coverage. The small-Lie-rank input from Gannon is stated in proof.md.
BOUND = 71952364


def orth_rank(n, k):
    b = 2 if n % 2 else 3
    return sum(comb(i+n//2-b-1, i)*comb(k-2*i+b, b) for i in range(k//2+1))


def alcove_rank(marks, k):
    a = [1] + [0]*k
    for d in marks:
        for j in range(d, k+1):
            a[j] += a[j-d]
    return sum(a)


def cartan(n):
    # n=4 is F4, long nodes first. E_n is a chain of n-1 with a leaf at node 3.
    if n == 4:
        return [[2,-1,0,0], [-1,2,-1,0], [0,-2,2,-1], [0,0,-1,2]]
    return [[2 if i == j else -int({i, j} == {2, n-1} or
            (abs(i-j) == 1 and max(i, j) < n-1)) for j in range(n)] for i in range(n)]


def exceptional_data(n):
    c = cartan(n)
    scales = [2, 2, 1, 1] if n == 4 else [1]*n
    s = scales[0]
    inv, determinant = inverse_and_det(c)
    factor = s*int(determinant)
    gram = [[x*factor*scales[i]/s for x in row] for i, row in enumerate(inv)]
    require(all(a.denominator == 1 for row in gram for a in row), "integral Gram")
    gram = [list(map(int, v)) for v in gram]
    require(gram == list(map(list, zip(*gram))), "Gram symmetry")
    roots = [tuple(int(i == j) for j in range(n)) for i in range(n)]
    # Close the simple roots under all simple reflections, up to sign.
    for v in roots:
        for i, row in enumerate(c):
            t = v[:i] + (v[i]-dot(row, v),) + v[i+1:]
            if min(t) < 0:
                t = tuple(-x for x in t)
            require(min(t) >= 0, "mixed root signs")
            if t not in roots:
                roots.append(t)
    roots.sort(key=sum)
    roots = [tuple(x*y for x, y in zip(t, scales)) for t in roots]
    marks = [v//s for v in roots[-1]]
    require([s*v for v in marks] == list(roots[-1]), "comarks")
    require((len(roots), sum(marks)+1) == {4:(24,9), 6:(36,12), 7:(63,18), 8:(120,30)}[n],
            "root data")
    return roots, marks, gram, factor, s


def coverage(limit=BOUND):
    require(comb(34, 10) >= limit and comb(69, 7) >= limit, "A,C lower bounds")
    require(comb(104, 6) >= limit and min(orth_rank(12,200), orth_rank(200,12)) >= limit,
            "small-rank high levels")
    require(comb(34, 9) == 52451256, "symplectic rank")
    require(7*2*69*orth_rank(66,6)*comb(34,9) == 544376060452224, "D.4 product")
    for h, expected in [(35, set(range(14, 19))), (70, {14, 15}), (105, set()), (106, set())]:
        pairs = [(orth_rank(n, h+2-n), n, h+2-n) for n in range(14, h+2-14+1)]
        require({min(n,k) for size,n,k in pairs if size < limit} == expected, "orthogonal frontier")
        if h == 70:
            require(min(pair for pair in pairs if min(pair[1:]) >= 16) == (BOUND,56,16),
                    "boundary value")
    for n, height in [(6, 210), (7, 140), (8, 140)]:
        marks = exceptional_data(n)[1]
        require(alcove_rank(marks, height-1-sum(marks)) >= limit, "exceptional frontier")


def masks(size):
    # Bit a is the sign exponent for the sine at Galois multiplier a.
    units = [a for a in range(1, 2*size, 2) if gcd(a, size) == 1]
    return [sum(((a*i//size) % 2) << j for j, a in enumerate(units)) for i in range(size)]


def xor(items):
    result = 0
    for t in items:
        result ^= t
    return result


def folded(t, size):
    return tuple(sorted(min(x, size-x) for x in t))


def symplectic(r, H=35):
    # Split increasing r-tuples into a prefix and a final four-tuple.
    sig = masks(2*H)
    diag = [sig[2*i] for i in range(H)]
    pair = [[sig[y-x] ^ sig[y+x] for x in range(y)] for y in range(H)]
    def parity(t):
        a = 0
        for i, y in enumerate(t):
            a ^= diag[y]
            for x in t[:i]:
                a ^= pair[y][x]
        return a
    vac = tuple(range(1, r+1))
    norm, target = dot(vac, vac), parity(vac)
    tails = [[] for _ in range(4*H)]
    for t in combinations(range(r-3, H), 4):
        tails[dot(t,t) % (4*H)].append((t, parity(t)))
    for q in combinations(range(1, H-4), r-4):
        diff = norm-dot(q,q)
        a = target ^ parity(q)
        b = [0]*H
        for y in range(q[-1]+1, H):
            b[y] = xor(pair[y][i] for i in q)
        for t, d in tails[diff % (4*H)]:
            if t[0] > q[-1] and a ^ d ^ b[t[0]] ^ b[t[1]] ^ b[t[2]] ^ b[t[3]] == 0:
                yield q+t, (dot(t,t)-diff)//(4*H)


def type_a(n, H=35):
    # Shifted coordinates 0=t0<...<t_{n-1}<H. The root lattice fixes the sum modulo n.
    vac = tuple(range(n))
    total, norm = sum(vac), dot(vac,vac)
    sig = masks(H)
    def roots(t):
        return [y-x for j, y in enumerate(t) for x in t[:j]]
    goal = xor(sig[x] for x in roots(vac))
    tails = {}
    for t in combinations(range(n-3, H), 3):
        tails.setdefault(sum(t) % n, []).append((t, sum(t), dot(t,t)))
    for q in combinations(range(1, H-3), n-4):
        sq, diff = sum(q), dot(q,q)-norm
        for t, st, normt in tails[(total-sq) % n]:
            if t[0] <= q[-1]:
                continue
            d = diff+normt-((sq+st)**2-total**2)//n
            if d % (2*H):
                continue
            values = roots((0,)+q+t)
            if xor(sig[x] for x in values) == goal:
                yield folded(values,H), d//(2*H)


def orthogonal(n, H):
    # Absolute doubled coordinates. Opposite signs at the last D node give the same data.
    odd = n % 2
    r = n//2
    vac = tuple(2*i+odd for i in range(r))
    norm, total = dot(vac,vac), sum(vac)
    sig = masks(2*H)
    def roots(t):
        return [z for i,y in enumerate(t) for x in t[:i] for z in (y-x, y+x)] + (list(t) if odd else [])
    goal = xor(sig[x] for x in roots(vac))
    # Solve the last square by residue instead of scanning all possible coordinates.
    poss = [[] for _ in range(8*H)]
    for u in range(odd, 2*H, 2):
        poss[u*u % (8*H)].append(u)
    for q in combinations(range(odd, H, 2), r-1):
        diff = norm-dot(q,q)
        for u in poss[diff % (8*H)]:
            if not q[-1] < u < 2*H-q[-1]:
                continue
            if not odd and (sum(q)+u-total) % 4:
                continue
            values = roots(q+(u,))
            if xor(sig[x] for x in values) == goal:
                yield folded(values,2*H), (u*u-diff)//(8*H)


def exceptional(n,H):
    roots, marks, gram, factor, s = exceptional_data(n)
    k = H-1-sum(marks)
    mod = 2*H*factor
    sig = masks(s*H)
    goal = xor(sig[sum(v)] for v in roots)
    order = sorted(range(n), key=marks.__getitem__)
    first = order[0]
    # Solve the last quadratic congruence. Linear term L initially equals 2 G rho.
    residues = []
    for m in range(mod):
        b = {}
        for z in range(1+k//marks[first]):
            b.setdefault((-z*(m+z*gram[first][first])) % mod, []).append(z)
        residues.append(b)
    t = [1]*n
    def scan(j, left, d, L):
        f = order[j]
        for i in range(1+left//marks[f]):
            t[f] = i+1
            d1 = d+i*(L[f]+gram[f][f]*i)
            if j == 1:
                l1 = L[first]+2*i*gram[f][first]
                for z in residues[l1 % mod].get(d1 % mod, ()):
                    if z*marks[first] > left-i*marks[f]:
                        break
                    t[first] = 1+z
                    vals = [sum(map(int.__mul__, v, t)) for v in roots]
                    if xor(sig[x] for x in vals) == goal:
                        yield folded(vals,s*H), (d1+z*(l1+z*gram[first][first]))//mod
            else:
                yield from scan(j-1, left-i*marks[f], d1, [x+2*i*y for x,y in zip(L,gram[f])])
    yield from scan(n-1,k,0,[2*sum(row) for row in gram])


P = 281


def check_prime(p):
    require(p > 1 and all(p % j for j in range(2, isqrt(p)+1)), "prime")


def powers(order, z=None):
    if z is None:
        z = {70: 2, 140: 5, 280: 3}[order]
    w = [pow(z, j, P) for j in range(order)]
    require(pow(z, order, P) == 1 and len(set(w)) == order, "primitive root")
    return w


def add_equation(echelon, row):
    for i, a in enumerate(row):
        if not a:
            continue
        if i not in echelon:
            x = pow(a, -1, P)
            echelon[i] = [v*x % P for v in row]
            return
        base = echelon[i]
        for j in range(i+1, len(row)):
            row[j] = (row[j]-a*base[j]) % P


def det_mod(a):
    n = len(a)
    value = 1
    for i in range(n):
        k = next((j for j in range(i, n) if a[j][i]), None)
        if k is None:
            return 0
        if k != i:
            a[k], a[i] = a[i], a[k]
            value = -value
        base = a[i]
        value = value*base[i] % P
        scale = pow(base[i], -1, P)
        for j in range(i+1,n):
            row = a[j]
            c = scale*row[i] % P
            if c:
                for l in range(i+1,n):
                    row[l] = (row[l]-c*base[l]) % P
    return value % P


def low_rows(r, H, h):
    def extend(t, budget):
        i = len(t)+1
        if i > r:
            if t[-1] > r:
                yield t
            return
        for j in range(t[-1]+1 if t else 1, H-r+i):
            cost = j*(j-i)
            if cost >= budget:
                break
            yield from extend(t+(j,), budget-cost)
    return sorted(extend((), H*h), key=lambda t: (sum(t), t))


def check_low(t, H, h):
    r = len(t)
    require(0 < t[0] and t[-1] < H and all(a < b for a,b in zip(t,t[1:])), "alcove")
    require(r < t[-1] and t[0] < H-r, "non-current")
    require(sum(j*(j-i) for i,j in enumerate(t,1)) < H*h, "Ocneanu bound")


def full(echelon, count):
    require(len(echelon) == count, "column rank")


def c_certificate(r, labels, h, row_count):
    H = 35
    w = powers(2*H)
    echelon = {}
    rows = low_rows(r, H, h)[:row_count]
    for t in rows:
        check_low(t,H,h)
        for a in range(1,H,2):
            if gcd(a,H) != 1:
                continue
            mat = [[(w[a*i*j % (2*H)]-w[-a*i*j % (2*H)]) % P for i in t] for j in range(H)]
            row = [det_mod([mat[j][:] for j in u]) for u in labels]
            add_equation(echelon,row)
    full(echelon,len(labels))
    return len(echelon)


def root_certificate(groups, r, H, s, hv, h, harmonics):
    # The groups key is the multiset of folded positive-root pairings.
    order = 2*s*H
    w = powers(order)
    basis = {}
    require(harmonics == 1 or (r,H,hv,s) == (7,70,12,2), "extra rows only for D7")
    for m in range(1,harmonics+1):
        require(2*m < H-hv and 8*m*m+4*m*(hv-1) < 2*H*h, "adjoint bound")
        const = r if m == 1 else sum(x == s*m for x in groups[0])
        for a in range(1,order//2,2):
            if gcd(a,order) != 1:
                continue
            row = []
            for g in groups:
                d, t = 1, const
                for x in g:
                    y = a*x
                    d = d*(w[y % order]-w[-y % order]) % P
                    t += w[2*m*y % order]+w[-2*m*y % order]
                row.append(d*t % P)
            add_equation(basis, row)
    full(basis,len(groups))
    return len(basis)


# (family, parameter, height) -> (tuple count, least positive h, grouped columns).
# A uses SU size and O uses vector size. E4 denotes F4 in the root constructor.
CASES = {
    ('A',8,35):(19,6,10), ('A',9,35):(23,6,12), ('A',10,35):(55,8,6),
    ('O',12,35):(2,10,2), ('O',13,35):(4,7,2), ('O',14,35):(1,0,1),
    ('O',15,35):(2,11,1), ('O',16,35):(1,0,1), ('O',17,35):(12,6,7),
    ('O',18,35):(1,0,1), ('O',10,70):(5,30,3), ('O',12,70):(33,8,9),
    ('O',14,70):(96,6,51), ('O',15,70):(1,0,1),
    ('E',4,35):(2,6,2), ('E',6,70):(14,13,9), ('E',7,35):(1,0,1),
    ('E',7,70):(20,6,10), ('E',7,105):(1,0,1),
    ('E',8,35):(1,0,1), ('E',8,70):(2,18,2), ('E',8,105):(1,0,1)
}
C_CASES = {6:(12,8,2), 7:(31,6,3), 8:(106,7,12), 9:(202,7,17)}


def check_list(cases):
    # Conservative intersection of Gannon Table 1.1 with 35 | H.
    # The D5 check is included even under a wider reading of the printed range.
    sieve = [('O',13,24), ('O',10,62), ('O',12,25), ('O',12,60), ('O',12,200),
             ('C',6,28), ('C',6,98), ('E',4,26), ('E',6,58), ('E',6,198)]
    small = set()
    for f,n,k in sieve:
        if f == 'O':
            H, size = k+n-2, min(orth_rank(n,k), orth_rank(k,n))
        elif f == 'C':
            H, size = n+k+1, comb(n+k,n)
        else:
            marks = exceptional_data(n)[1]
            H, size = k+1+sum(marks), alcove_rank(marks,k)
        require(H % 35 == 0, "height")
        if size < BOUND:
            small.add((f,n,H))
    large = {('A',n,35) for n in range(8,11)}
    large |= {('O',n,35) for n in range(14,19)} | {('O',n,70) for n in (14,15)}
    large |= {('E',n,H) for n in (7,8) for H in (35,70,105)}
    large |= {('C',n,35) for n in (7,8,9)}
    require(set(cases) | {('C',n,35) for n in C_CASES} == small | large, "case list")


def check_support(labels, signature):
    require(sum(h == 0 for t,h in labels) == 1 and labels[0][1] == 0, "vacuum")
    hmin = min((h for t,h in labels if h), default=0)
    groups = list(dict.fromkeys(t for t,h in labels))
    require((len(labels), hmin, len(groups)) == signature, "support profile")
    return groups, hmin


def run_case(key):
    family, n, H = key
    if family == 'A':
        name, r, hv, s = 'A'+str(n-1), n-1, n, 1
        labels = list(type_a(n,H))
    elif family == 'O':
        name, r, hv, s = ('B' if n % 2 else 'D')+str(n//2), n//2, n-2, 2
        labels = list(orthogonal(n,H))
    else:
        name, r = ('F4' if n == 4 else 'E'+str(n)), n
        _, marks, _, _, s = exceptional_data(n)
        hv = 1+sum(marks)
        labels = list(exceptional(n,H))
    groups, hmin = check_support(labels, CASES[key])
    m = 5 if name == 'D7' and H == 70 else 1
    rank = root_certificate(groups,r,H,s,hv,hmin,m) if hmin else 'vacuum only'
    print(f"{name} k={H-hv} tuples={len(labels)} h_min={hmin or '-'} columns={len(groups)} rank={rank}")


def negative_controls():
    altered = list(ROWS)
    altered[1] = "10101110010"
    tests = [
        ("new boson", lambda: fusion(twists=TWISTS[:1]+(0,)+TWISTS[2:]), "twist support"),
        ("changed fusion entry", lambda: fusion(rows=altered), "fusion entries"),
        ("wrong dimension expression", lambda: quartic(coeff=-3), "quartic equation"),
        ("wrong constant coefficient", lambda: quartic(poly=(1,-11,-29,-11,2)), "quartic equation"),
        ("overstated cutoff", lambda: coverage(BOUND+1), "orthogonal frontier"),
        ("missing D7", lambda: check_list(set(CASES)-{('O',14,70)}), "case list"),
        ("composite modulus", lambda: check_prime(279), "prime"),
        ("root of smaller order", lambda: powers(70,4), "primitive root"),
        ("current used as probe", lambda: check_low(tuple(range(26,35)),35,7), "non-current"),
        ("excess probe norm", lambda: check_low((1,2,3,4,5,6,7,8,34),35,7), "Ocneanu bound"),
        ("deleted vacuum", lambda: check_support(list(symplectic(6))[1:],(12,8,12)), "vacuum"),
        ("insufficient equations", lambda: c_certificate(6,[t for t,h in symplectic(6)],8,1), "column rank"),
        ("lost D7 harmonic", lambda: root_certificate(
            list(dict.fromkeys(t for t,h in orthogonal(14,70))),7,70,2,12,6,4), "column rank"),
    ]
    for name, test, expected in tests:
        try:
            test()
        except Rejected as e:
            require(str(e) == expected, name+" failed for unexpected reason: "+str(e))
            print("REJECT", name)
        else:
            raise Rejected("undetected mutation "+name)
    print(f"PASS {len(tests)} negative controls")


def main():
    fusion()
    quartic()
    print("PASS PC-90604 fusion generation, twist support, quartic dimension and conductor 35")
    check_prime(P)
    coverage()
    check_list(CASES)
    print(f"PASS rank frontier {BOUND} at so(56) level 16, with published sieve as input")
    print("PASS Atlas D.4 at t=0: product rank 544376060452224, maximum Lie factor rank 52451256")
    print(f"Exact column certificates modulo {P}")
    for r,(count,hmin,probes) in C_CASES.items():
        labels, h = check_support(list(symplectic(r)),(count,hmin,count))
        rank = c_certificate(r,labels,h,probes)
        print(f"C{r} k={34-r} tuples={count} h_min={h} probes={probes} rank={rank}")
    for key in CASES:
        run_case(key)
    negative_controls()
    print("PASS all finite checks for the partial result")


if __name__ == '__main__':
    main()

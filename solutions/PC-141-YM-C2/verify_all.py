"""Finite audits for YM-C2. Standard-library integer and rational arithmetic."""
import sys

if sys.flags.optimize or not __debug__:
    raise SystemExit("REFUSED: optimization (-O or -OO) is disallowed")

import os
for key in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "RAYON_NUM_THREADS",
            "VECLIB_MAXIMUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ[key] = "1"

from fractions import Fraction as F
from itertools import product
from math import comb
from collections import Counter


class Invalid(Exception):
    pass


def require(ok, label):
    if not ok:
        raise Invalid(label)


def reject(name, test, expected):
    try:
        test()
    except Invalid as e:
        require(str(e) == expected, "unintended failure for " + name + " - " + str(e))
        print("  REJECTED", name, "-", e)
    else:
        raise Invalid("survived mutation: " + name)


def dot(a, b):
    return sum(i*j for i, j in zip(a, b))


def scale(c, a):
    return tuple(c*v for v in a)


def add(a, b):
    return tuple(x+y for x, y in zip(a, b))


def mul(p, q):
    w, x, y, z = p
    a, b, c, d = q
    return (w*a-x*b-y*c-z*d, w*b+x*a+y*d-z*c,
            w*c-x*d+y*a+z*b, w*d+x*c-y*b+z*a)


def star(p):
    w, x, y, z = p
    return w, -x, -y, -z


one = (1, 0, 0, 0)
zero = (0, 0, 0, 0)
basis = ((0, 1, 0, 0), (0, 0, 1, 0), (0, 0, 0, 1))


def unit(i):
    # Rational stereographic coordinates.
    u = ((i*5+3) % 11 - 5, (i*7+2) % 13 - 6, (i*3+1) % 7 - 3)
    z = dot(u, u)
    a = scale(F(1, 1+z), (1-z,) + scale(2, u))
    require(dot(a, a) == 1, "unit quaternion")
    return a


def rotate(g, a):
    return mul(mul(g, a), star(g))


def derivative(drop=False):
    nonzero = 0
    for i in range(1, 31):
        q, b = unit(i), unit(i+43)
        frame = tuple(mul(a, q) for a in basis)
        require([[dot(a, c) for a in frame] for c in frame] ==
                [[int(i == j) for i in range(3)] for j in range(3)], "score projections")
        for a in basis:
            left = scale(F(i, i+2), a)
            right = rotate(b, scale(F(2, i+1), a))
            # Coefficient of t^2 in exp(tL) Q exp(-tJ), in that order.
            l = (one, left, scale(F(1, 2), mul(left, left)))
            r = (one, star(right), scale(F(1, 2), mul(right, right)))
            second = -2*sum(mul(mul(l[k], q), r[2-k])[0] for k in range(3))
            delta = add(left, star(right))
            comm = 2*mul(q, (0,)+mul(right, left)[1:])[0]
            nonzero += int(comm != 0)
            require(second == q[0]*dot(delta, delta) + (0 if drop else comm),
                    "quaternion mixed derivative")
            err = add(a, star(rotate(b, a)))
            chord = add(one, scale(-1, b))
            require(dot(err, err) <= 4*dot(chord, chord), "transport chord")
    require(nonzero > 70, "missing noncommuting examples")
    return nonzero


def step(x, i, sign=1):
    return x[:i]+(x[i]+sign,)+x[i+1:]


def l1(p):
    return sum(map(abs, p))


def inf(p):
    return max(map(abs, p))


def stencil(seed, omit_projection=False, a=F(12, 41)):
    b, c = a/4, a/2
    center = (0, 0)
    disk = {p for p in product(range(-2, 3), repeat=2) if l1(p) <= 2}
    bonds = sorted({tuple(sorted((p, step(p, d, t)))) for p in disk
                    for d in (0, 1) for t in (-1, 1)})
    lower = {e: (one if seed is None else unit(seed+7*i)) for i, e in enumerate(bonds)}

    def out(p, q):
        return star(lower[p, q]) if p < q else lower[q, p]

    def transfer(p):
        if p == center:
            return basis
        if l1(p) == 1:
            return tuple(scale(a, rotate(out(center, p), i)) for i in basis)
        parents = [step(p, d, -1 if p[d] > 0 else 1) for d in (0, 1) if p[d]]
        paths = [mul(out(x, p), out(center, x)) for x in parents]
        if len(paths) == 1:
            return tuple(scale(b, rotate(paths[0], i)) for i in basis)
        rotation = mul(star(paths[1]), paths[0])
        n = (0,) + rotation[1:]
        if n == zero:
            n = basis[0]
        result = []
        for i in basis:
            proj = i if omit_projection else scale(F(dot(n, i), dot(n, n)), n)
            vec = rotate(paths[0], proj)
            require(vec == rotate(paths[1], proj), "two-path axis")
            result.append(scale(c, vec))
        return tuple(result)

    fields = {p: transfer(p) for p in sorted(disk)}
    total = 0
    for p, q in bonds:
        coeff = zero
        for x, y in zip(fields.get(p, (zero,)*3), fields.get(q, (zero,)*3)):
            y = rotate(lower[p, q], y)
            term = add(scale(dot(x, x)+dot(y, y), one), scale(2, mul(y, x)))
            coeff = add(coeff, term)
        require(coeff[1:] == zero[1:] and coeff[0] >= 0, "three-axis cancellation")
        total += coeff[0]
    form = 4+16*a*a+16*b*b+F(16, 3)*c*c-8*a-8*a*b-F(16, 3)*a*c
    require(len(disk) == 13 and len(bonds) == 36, "stencil graph")
    require(total == 3*form, "stencil form")
    require(form == F(116, 41) and 3/form == F(123, 116), "stencil optimum")
    require(32*a-8-8*b-F(16, 3)*c == 32*b-8*a == 2*c-a == 0, "stationarity")
    return len(bonds)


def faces_of(link):
    x, i = link
    for j in range(3):
        if i != j:
            for base in (x, step(x, j, -1)):
                yield (base, min(i, j), max(i, j))


def rectangles(r, t, n=None, margin=3):
    sides = [(0, 0, r), (0, t, r), (1, 0, t), (1, r, t)]
    loop, active = set(), []
    for i, transverse, size in sides:
        for j in range(size):
            x = (j, transverse, 0) if i == 0 else (transverse, j, 0)
            key = (x, i)
            loop.add(key)
            if n is None:
                if min(j, size-1-j) < margin:
                    continue
                radius = 2
            else:
                k = min(j, size-1-j, n)//8
                if k < 2:
                    continue
                radius = k-1
            active.append((key, radius))
    faces, links = {}, set()
    for key, radius in active:
        x, i = key
        for a, b in product(range(-radius, radius+1), repeat=2):
            if n is None and abs(a)+abs(b) > 2:
                continue
            z = step(step(x, 1-i, a), 2, b)
            e = (z, i)
            require(e not in links and (e == key or e not in loop), "loop intersection")
            links.add(e)
            for face in faces_of(e):
                require(faces.setdefault(face, key) == key, "shared slab plaquette")
    if n is None:
        require(len(active) == 2*(max(0, r-6)+max(0, t-6)), "edge count")
    return len(links)


def corner_loss(n, size):
    # Product form of exp(sum(log n - log k_j)), with skipped k_j replaced by 1.
    prod = 1
    for j in range(size):
        prod *= max(1, min(n, j, size-1-j)//8)
    require(n**size <= 256**size * prod, "corner cost sample")


def log_interval(x):
    # Enclose log(x), x>=1, by the positive atanh series and geometric tail.
    def core(y):
        z = (y-1)/(y+1)
        s = sum(2*z**(2*j+1)/(2*j+1) for j in range(10))
        return s, s+2*z**21/(21*(1-z*z))
    k = 0
    while x >= 2:
        k += 1
        x /= 2
    l, u = core(x)
    h, v = core(F(2))
    return l+k*h, u+k*v


def profile(radius, twice=False):
    values = {}
    for p in product(range(-radius, radius+1), repeat=2):
        r2 = max(1, dot(p, p))
        if r2 not in values:
            # Round outward to a common rational grid before summing squares.
            a, b = log_interval(max(F(1), F(radius**2, r2)))
            values[r2] = (a*10**10//2, b*10**10//2+1)

    def bounds(p):
        return values.get(max(1, dot(p, p)), (0, 0))
    energy = 0
    for p in product(range(-radius, radius+1), repeat=2):
        for d in (0, 1):
            x, y = bounds(p), bounds(step(p, d))
            energy += max(x[1]-y[0], y[1]-x[0])**2
    low = log_interval(F(radius))[0]
    require(F(energy*(2 if twice else 1), 10**20) <= F(628, 100)*low+8,
            "unoriented profile energy sample")
    return energy//10**17


def partition(r, s):
    count = 2*r//s
    lengths = [2*r//count + (i < 2*r % count) for i in range(count)]
    require(sum(lengths) == 2*r and min(lengths) >= s and max(lengths) <= 2*s,
            "grid lengths")
    return sorted(set(lengths))


def splitting(w, h, halt=4):
    u = max(w, h)
    require(abs(w-h) <= 1 and min(w, h) >= 1, "aspect")
    children = list(product((w//2, w-w//2), (h//2, h-h//2)))
    if u >= halt:
        require(all(min(a, b)*4 >= u and 4*max(a, b) <= 3*u for a, b in children),
                "scale decrease")
        require(sum(a*b for a, b in children) == w*h, "split area")
        require(sum(F(1, max(a, b)**2) for a, b in children) <= F(64, u*u),
                "leaf charge")
    return children


def subdivision(w, h, seed):
    """Exact toy deficits. Check that the terminal-split cost pays for the leaves."""
    p = [[F(((17*i+31*j+seed) % 13 == 1)*(1+seed), 37)
          for j in range(h)] for i in range(w)]
    leaves, terminal, internal = [], [], []

    def visit(x, y, a, b):
        e = sum(sum(row[y:y+b]) for row in p[x:x+a])
        u = max(a, b)
        if u < 4 or e*u*u <= 1:
            leaves.append((u, a*b))
            return False
        internal.append(u)
        further = []
        for (i, j), (c, d) in zip(product((0, a//2), (0, b//2)), splitting(a, b)):
            further.append(visit(x+i, y+j, c, d))
        if not any(further):
            terminal.append((u, e))
        return True

    visit(0, 0, w, h)
    require(sum(a for _, a in leaves) == w*h, "leaf tiling")
    cost = sum(F(1, u*u) for u in internal)
    require(cost <= F(16, 7)*sum(F(1, u*u) for u, e in terminal),
            "last split charging")
    require(sum(e for u, e in terminal) <= sum(map(sum, p)), "disjoint last splits")
    require(sum(F(1, u*u) for u, a in leaves) <= F(1, max(w, h)**2)+64*cost,
            "leaf accounting")
    return len(terminal)


def shell_map(x, r, miss=False):
    rho = inf(x)
    # Round to nearest, ties towards + infinity.
    z = tuple((2*r*i+rho)//(2*rho) for i in x) if not miss else x
    require(inf(z) == r, "surface image")
    return z+(r-rho,)


def path(p, q, r, wrong=False):
    # Move between product vertices, preserving a saturated coordinate.
    order = [3]+sorted(range(3), key=lambda i: (abs(q[i]) != r, i))
    if wrong:
        order = [3, 0, 1, 2]
    result = [p]
    for i in order:
        while result[-1][i] != q[i]:
            a = result[-1]
            b = step(a, i, 1 if q[i] > a[i] else -1)
            require(inf(b[:3]) == r, "surface path")
            require(any(abs(a[j]) == r and a[j] == b[j] for j in range(3)),
                    "surface bond")
            result.append(b)
    require(result[-1] == q and len(result) <= 14, "path length")
    return result


def radial(r, s):
    counts, edges, longest = Counter(), 0, 0
    for x in product(range(-r, r+1), repeat=3):
        if inf(x) < r-s:
            continue
        p = shell_map(x, r)
        counts[p] += 1
        require(all(2*abs(r*x[i]-(r-p[3])*p[i]) <= r for i in range(3)),
                "radial inverse error")
        for i in range(3):
            y = step(x, i)
            if inf(y) > r or inf(y) < r-s:
                continue
            q = shell_map(y, r)
            line = path(p, q, r)
            longest = max(longest, len(line)-1)
            edges += 1
            if p[3] == q[3] == 0:
                require(line == [x+(0,), y+(0,)], "outer trace")
            if p[3] == q[3] == s:
                require(all(z[3] == s for z in line), "inner trace")
    return edges, longest, max(counts.values())


def cube_accounting(r, wrong=False):
    n = 2*r+1
    outer, inside = set(), set()
    for x in product(range(-r, r+1), repeat=3):
        (inside if inf(x) < r else outer).add(x)
    edges, interior, forest, boundary = set(), set(), set(), set()
    for x in outer | inside:
        for i in range(3):
            y = step(x, i)
            if inf(y) > r:
                continue
            e = (x, i)
            if x in outer and y in outer:
                boundary.add(e)
                continue
            edges.add(e)
            for z, a, b in faces_of(e):
                require(inf(z) <= r and inf(step(step(z, a), b)) <= r,
                        "pinned surface isolates interior")
            if x in inside and y in inside:
                interior.add(e)
            if i == 0 and y in inside:
                forest.add(e)
    require(len(forest) == len(inside) and forest <= edges, "forest count")
    require(len(edges)+len(boundary) == 3*n*n*(n-1), "edge count")
    # Remove a spanning tree in the strict interior. Count each predecessor square.
    pred, tree = set(), set()
    low = 1-r
    for x, i in interior:
        if i == 2 or (x[2] == low and (i == 1 or x[1] == low)):
            tree.add((x, i))
        else:
            j = 2 if x[2] > low else 1
            z = step(x, j, -1)
            require((z, i) in interior, "predecessor edge")
            pred.add((z, i, j))
    require(len(tree) == len(inside)-1, "axial tree")
    k = len(interior)-len(inside)+(0 if wrong else 1)
    require(k == len(pred), "Haar exponent")
    require(len(edges)-len(forest)-k == 6*(n-2)**2-1, "surface mismatch")
    return len(edges), len(forest), k


def shell_iteration(r, q=F(1, 256)):
    j = (r-1).bit_length()
    require(2**j*r <= 2*r*r, "exterior radius")
    require(r**3*(8*q)**j <= F(1, r), "terminal term")
    require(sum((i+1)*q**i for i in range(j)) <= 2, "tail series")
    require(sum((8*q)**i for i in range(j)) <= 2, "volume series")
    require(sum((q/2)**i for i in range(j)) <= 2, "surface series")


def colors(n, offset=4):
    r, b = 2*n, n**4
    L = 16*n+offset
    require(n*L > 2*(2*r*r)+1, "conditional separation")
    require(4*L <= 80*n, "color count")
    require(F(1, r)+F(r**3, b) <= F(9, n), "cube scaling")
    require(2*(F(1, r)+F(r**3, b))*n <= 18, "tube cost")


def harmonic_audit(shift=2, cap=4):
    # Sum squares of (I_a x).grad on arbitrary degree-l polynomials.
    # The expected operator includes |x|^2 times the Euclidean Laplacian.
    tests = 0
    for ell in range(1, 10):
        dim = comb(ell+3, 3) - comb(ell+1, 3)
        cas = ell*(ell+shift)
        require(dim == (ell+1)**2, "harmonic dimension")
        for i, j, k in product(range(ell+1), repeat=3):
            if i+j+k > ell:
                continue
            p = (i, j, k, ell-i-j-k)
            x = (2, -3, 4, 5)
            value = 1
            for y, power in zip(x, p):
                value *= y**power
            grad = [value*e//z for e, z in zip(p, x)]
            hessian = [[value*p[m]*(p[n]-int(m == n))//(x[m]*x[n])
                        for n in range(4)] for m in range(4)]
            lap = sum(hessian[d][d] for d in range(4))
            actual = 0
            for a in basis:
                direction = mul(a, x)
                actual += dot(mul(a, direction), grad)
                actual += sum(t*dot(direction, row) for t, row in zip(direction, hessian))
            require(actual == dot(x, x)*lap - cas*value, "spherical eigenvalue")
            tests += 1
        for j in range(13):
            lam = F(j, 12)
            ratio = (1+cas*lam)/(1+3*lam)
            linear = 1+F(cas-3, cap)*lam
            require(ratio >= linear, "frequency ratio")
            require(linear**12 >= F(dim, 4)**j, "concave interpolation")
    require(sum(F(16, (ell+1)**2) for ell in range(1, 257)) < 16, "harmonic sum")
    return tests


def main():
    print("PC-141 / YM-C2 | exact finite checks | single-threaded Python")
    print("Analytic bounds and uniformity require expert review.")
    print("PASS quaternion mixed derivative, nonzero commutators =", derivative(), "of 90")
    counts = [stencil(None)] + [stencil(i) for i in range(12)]
    print("PASS 13-site frames, environments =", len(counts), "bonds each =", counts[0])
    print("PASS D0 = 116/41, coefficient = 123/116")
    small = sum(rectangles(r, t) for r, t in product(range(6, 15), repeat=2))
    print("PASS finite stencils, 81 rectangles, links =", small)
    cases = [(33, 40, 33), (48, 99, 48), (66, 73, 55), (128, 81, 81), (181, 43, 25)]
    print("PASS tapered slabs, link counts =", [rectangles(*c) for c in cases])
    for n in range(1, 401):
        for size in (n, n+1, 3*n+5):
            corner_loss(n, size)
    print("PASS taper products, 1200 side lengths")
    print("PASS log profiles, floor(1000 times rational energy upper estimate) =",
          [(r, profile(r)) for r in (4, 8, 16, 32, 48)])
    for r in range(4, 103):
        for s in range(1, r//4+1):
            vals = partition(r, s)
            for a, b in product(vals, repeat=2):
                splitting(a, b)
    for u in range(4, 513):
        splitting(u, u-1)
    print("PASS grid, bisection and terminal splits =",
          [subdivision(n, n-1, 2) for n in (13, 27, 52, 71)])
    for r, s in ((4, 1), (8, 2), (11, 2), (13, 3)):
        print("PASS collar", (r, s), "edges, max path, max vertex multiplicity =", radial(r, s))
    for r in (1, 2, 4, 6, 9):
        print("PASS cube radius", r, "(M, I, K) =", cube_accounting(r))
    for r in list(range(1, 401))+[2**i+1 for i in range(10, 25)]:
        shell_iteration(r)
        colors(r)
    print("PASS shell iteration and color scales, 415 integer samples")
    print("PASS spherical generator identity, monomials =", harmonic_audit())
    print("PASS total variation estimates, 117 frequency-ratio samples")
    print("Negative controls (intended failures)")
    tests = [
        ("discard commutator", lambda: derivative(True), "quaternion mixed derivative"),
        ("full diagonal frame", lambda: stencil(2, True), "two-path axis"),
        ("alter amplitude", lambda: stencil(3, a=F(1, 4)), "stencil optimum"),
        ("reduce corner margin", lambda: rectangles(8, 8, margin=2), "shared slab plaquette"),
        ("count oriented twice", lambda: profile(24, True), "unoriented profile energy sample"),
        ("split thin cell", lambda: splitting(2, 1, 2), "scale decrease"),
        ("omit projection", lambda: shell_map((5, 3, 5), 6, True), "surface image"),
        ("lose saturation", lambda: path((8, 7, 0, 0), (7, 8, 0, 0), 8, True),
         "surface path"),
        ("omit tree root", lambda: cube_accounting(3, True), "Haar exponent"),
        ("weak contraction", lambda: shell_iteration(64, F(1, 16)), "terminal term"),
        ("touching buffers", lambda: colors(23, 0), "conditional separation"),
        ("wrong Casimir", lambda: harmonic_audit(shift=1), "spherical eigenvalue"),
        ("smaller ratio denominator", lambda: harmonic_audit(cap=3), "frequency ratio"),
    ]
    for name, test, wanted in tests:
        reject(name, test, wanted)
    print("PASS all finite checks and", len(tests), "negative controls")
    print("The logarithmic gain stops at b^(1/4). The area law remains open.")


if __name__ == "__main__":
    main()


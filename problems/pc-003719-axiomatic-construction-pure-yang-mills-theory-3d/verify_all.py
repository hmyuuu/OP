"""Finite exact checks for the PC-003719 partial result.

Run with python3 -I -B. No file input, randomization, numerical libraries,
threads, web access, or reliance on assert statements. Analytic arguments
in proof.md, including the estimates uniform in size, require human review.
"""
from fractions import Fraction as Q
from itertools import product, combinations
from math import factorial, prod


class Mismatch(Exception):
    pass


def check(ok, reason):
    if not ok:
        raise Mismatch(reason)


def sites(shape):
    return product(*(range(n) for n in shape))


def step(x, i, shape=None):
    y = list(x)
    y[i] += 1
    if shape:
        y[i] %= shape[i]
    return tuple(y)


def grid(shape, periodic=False):
    bonds, faces = [], []
    for x in sites(shape):
        dirs = [i for i, n in enumerate(shape) if periodic or x[i]+1 < n]
        bonds.extend((x, i) for i in dirs)
        faces.extend((x, i, j) for i, j in combinations(dirs, 2))
    return bonds, faces


def boundary(f, shape=None):
    x, i, j = f
    return [((x, i), 1), ((step(x, i, shape), j), 1),
            ((step(x, j, shape), i), -1), ((x, j), -1)]


def ordered(x):
    return tuple(i for i, n in enumerate(x) for _ in range(n))


def tree_path(x, r):
    return ordered(tuple(a-a % r for a in x)) + ordered(tuple(a % r for a in x))


def swaps_to(source, target):
    """Adjacent positive-axis interchanges give a noncommutative filling."""
    word = list(source)
    cost = 0
    for k, axis in enumerate(target):
        place = word.index(axis, k)
        while place > k:
            word[place-1], word[place] = word[place], word[place-1]
            place -= 1
            cost += 1
    check(tuple(word) == target, "path endpoints")
    return cost


def geometry(bad=None):
    checked = 0
    for shape, r in [((11, 8), 3), ((8, 7, 6), 3), ((6, 5, 4), 1),
                     ((5, 4, 3, 5), 2), ((9, 10, 11), 4)]:
        bonds, faces = grid(shape)
        d, v, width = len(shape), prod(shape), max(shape)
        rank = (d-1)*v - sum(v//m for m in shape) + 1
        paths = {x: tree_path(x, r) for x in sites(shape)}
        tree = set()
        for x, path in paths.items():
            y = (0,)*d
            for k, i in enumerate(path):
                tree.add((y, i))
                y = step(y, i)
                check(paths[y] == path[:k+1], "tree path prefix")
            check(y == x, "tree endpoint")
        check(len(tree) == v-1 and len(bonds)-len(tree) == rank, "tree rank")
        crossings = set()
        for e in bonds:
            x, i = e
            y = step(x, i)
            crossing = y[i] % r == 0
            if crossing:
                crossings.add(e)
            count = swaps_to(paths[x]+(i,), paths[y])
            limit = d*r if not crossing else d*width*r + (2*d*r)**2
            check(count <= limit, "tree filling")
            if not crossing:
                check((e in tree) == (not any(a % r for a in x[i+1:])),
                      "cell tree restriction")
            checked += 1
        cut_faces = sum(any(e in crossings for e, _ in boundary(f)) for f in faces)
        check(r*cut_faces <= 2*d*(d-1)*v, "cell interface count")

        # The triangular face family in the OPEN axial box of section 3.
        selected = set()
        for x, j in bonds:
            later = [i for i in range(j+1, d) if x[i]]
            if not later:
                continue
            i = max(later)
            z = list(x)
            z[i] -= 1
            z = tuple(z)
            check(not any(z[i+1:]), "transverse tree edges")
            selected.add((z, j, i))
        check(len(selected) == rank and selected <= set(faces), "axial family")
        defect = rank-Q(2, d)*len(faces)
        check(0 <= defect <= Q(2*d*v, min(shape)), "trace surface order")
        # Verify periodic dissemination multiplicity, including d=4.
        mult = {}
        for x in sites(shape):
            for i, j in combinations(range(d), 2):
                for t in product((0, 1), repeat=d-2):
                    y = list(x)
                    for k, a in zip((l for l in range(d) if l not in (i, j)), t):
                        y[k] = (y[k]+a) % shape[k]
                    key = (tuple(y), i, j)
                    mult[key] = mult.get(key, 0)+1
        scale = Q(1, 2**(d-1)) * (2 if bad == "double cube weight" else 1)
        check(all(n*scale == Q(1, 2) for n in mult.values()), "cube exponent")
    return checked


def trans(a):
    return list(map(list, zip(*a)))


def dot(x, y):
    return sum(i*j for i, j in zip(x, y))


def mm(a, b):
    bt = trans(b)
    return [[dot(x, y) for y in bt] for x in a]


def add(a, b, coeff=1):
    return [[x+coeff*y for x, y in zip(u, v)] for u, v in zip(a, b)]


def scale(a, coeff):
    return [[coeff*x for x in row] for row in a]


def eye(n):
    return [[int(i == j) for i in range(n)] for j in range(n)]


def trace(a):
    return sum(a[i][i] for i in range(len(a)))


def inverse(a):
    n = len(a)
    rows = [list(map(Q, x+y)) for x, y in zip(a, eye(n))]
    for j in range(n):
        k = next(i for i in range(j, n) if rows[i][j])
        rows[k], rows[j] = rows[j], rows[k]
        t = rows[j][j]
        rows[j] = [x/t for x in rows[j]]
        for i in range(n):
            if i != j and rows[i][j]:
                t = rows[i][j]
                rows[i] = [x-t*y for x, y in zip(rows[i], rows[j])]
    return [row[n:] for row in rows]


def psd(a):
    """Exact no-pivot Schur complements, testing zero rows as needed."""
    if a != trans(a):
        return False
    while a:
        t, v = a[0][0], a[0][1:]
        if t < 0 or (not t and any(v)):
            return False
        a = [r[1:] for r in a[1:]]
        if t:
            a = [[x-Q(s*y, t) for x, y in zip(row, v)] for row, s in zip(a, v)]
    return True


def curls(shape, periodic=False, bad=None):
    edges, fs = grid(shape, periodic)
    labels = {e: i for i, e in enumerate(edges)}
    rows = []
    for f in fs:
        row = [0]*len(edges)
        for k, (e, sign) in enumerate(boundary(f, shape if periodic else None)):
            row[labels[e]] = -sign if k == 3 and bad == "flip curl edge" else sign
        rows.append(row)
    gradients = [[int(step(x, i, shape if periodic else None) == y)-int(x == y)
                  for y in sites(shape)] for x, i in edges]
    check(not any(map(any, mm(rows, gradients))), "curl of gradient")
    return edges, fs, rows


def free_projection(shape, r):
    edges, fs, a = curls(shape)
    cols = [k for k, (x, i) in enumerate(edges)
            if tree_path(x, r)+(i,) != tree_path(step(x, i), r)]
    m = [[row[k] for k in cols] for row in a]
    t = trans(m)
    g = inverse(mm(t, m))
    check(mm(g, mm(t, m)) == eye(len(cols)), "tree Gaussian covariance")
    p = mm(m, mm(g, t))
    check(p == trans(p) and mm(p, p) == p and mm(p, a) == a, "free projection")
    return fs, p


def periodic_three(bad=None):
    # On a 3-cycle each nonconstant mode has scalar Laplacian 3.
    # The full curl projection is D D* times the scalar Green on faces.
    shape = (3, 3, 3)
    edges, fs, a = curls(shape, True, bad)
    green = {}
    for x in sites(shape):
        for y in sites(shape):
            v = Q(0)
            for flags in product((0, 1), repeat=3):
                if not sum(flags):
                    continue
                num = prod(3*int(x[i] == y[i])-1 if b else 1
                           for i, b in enumerate(flags))
                v += Q(num, 27*3*sum(flags))
            green[x, y] = v
    lap = mm(a, trans(a))
    p = [[sum(lap[j][k]*green[x, z] for k, (z, b, c) in enumerate(fs)
              if (i, l) == (b, c) and lap[j][k])
          for x, i, l in fs] for j in range(len(fs))]
    if bad == "keep zero mode":
        p = [[t+Q(int(f[1:] == g[1:]), 27) for t, g in zip(row, fs)]
             for row, f in zip(p, fs)]
    check(trace(p) == 2*(27-1), "periodic rank")
    check(all(row[i] == Q(52, 81) for i, row in enumerate(p)), "periodic diagonal")
    check(p == trans(p) and mm(p, p) == p and mm(p, a) == a, "periodic projection")
    return fs, p


def sub(a, indices):
    return [[a[i][j] for j in indices] for i in indices]


def covariance_checks():
    fs, p = free_projection((3, 3, 3), 1)
    _, nested = free_projection((3, 3, 3), 2)
    check(p == nested and trace(p) == 28, "tree independence")
    ts, torus = periodic_three()
    restricted = sub(torus, [ts.index(f) for f in fs])
    delta = add(p, restricted, -1)
    check(psd(delta) and trace(delta) == Q(44, 9), "finite trace defect")
    # Each 2^3 window sees the same rank-five curl subspace.
    ws, small = free_projection((2, 2, 2), 1)
    check(trace(small) == 5, "one Bianchi constraint")
    sum_trace = Q(0)
    counts = [0]*len(fs)
    for offset in sites((2, 2, 2)):
        idx = [fs.index((tuple(x+y for x, y in zip(v, offset)), i, j))
               for v, i, j in ws]
        for k in idx:
            counts[k] += 1
        b, c = sub(p, idx), sub(restricted, idx)
        check(psd(add(small, b, -1)) and psd(add(b, c, -1)), "covariance order")
        check(psd(add(c, small, -Q(1, 4))), "window lower bound")
        sum_trace += trace(add(b, c, -1))
    check(max(counts) == 2 and 0 < sum_trace <= 2*trace(delta), "overlap trace")
    return trace(delta), sum_trace


def qmul(x, y):
    a, b, c, d = x
    e, f, g, h = y
    return (a*e-b*f-c*g-d*h, a*f+b*e+c*h-d*g,
            a*g-b*h+c*e+d*f, a*h+b*g-c*f+d*e)


def conj(x):
    return (x[0], -x[1], -x[2], -x[3])


def qprod(seq):
    ans = (1, 0, 0, 0)
    for x in seq:
        ans = qmul(ans, x)
    return ans


def quaternions(bad=None):
    # Stereographic parameters give arbitrary-looking rational SU(2) links.
    def element(k):
        xyz = (k % 7-3, (k*k+1) % 5-2, (11*k+1) % 13-6)
        n = dot(xyz, xyz)
        return tuple(Q(t, 25+n) for t in (25-n, *(10*z for z in xyz)))

    shape = (4, 4, 4)
    edges, faces = grid(shape)
    u = {e: element(k) for k, e in enumerate(edges)}
    g = {x: element(11+k) for k, x in enumerate(sites(shape))}
    check(all(dot(q, q) == 1 for q in u.values()), "quaternion norm")
    v = {(x, i): qprod([g[x], q, conj(g[step(x, i)])]) for (x, i), q in u.items()}

    def walk(links, root, path):
        y, word = root, []
        for i in path:
            word.append(links[y, i])
            y = step(y, i)
        return qprod(word)

    def record(links, e, base):
        x, i = e
        y = step(x, i)
        ax = ordered(tuple(t-b for t, b in zip(x, base)))
        ay = ordered(tuple(t-b for t, b in zip(y, base)))
        return qprod([walk(links, base, ax), links[e], conj(walk(links, base, ay))])

    zero = (0, 0, 0)
    tested = 0
    for f in faces:
        def hol(links):
            return qprod(links[e] if sign == 1 else conj(links[e])
                         for e, sign in boundary(f))
        w = hol(u)
        diff = (w[0]-1, *w[1:])
        check(dot(diff, diff) == 2*(1-w[0]), "chord normalization")
        check(hol(v) == qprod([g[f[0]], w, conj(g[f[0]])]), "gauge action")
    for x, i in edges:
        if x[i] % 2:
            continue
        base = tuple(a-a % 2 for a in x)
        root = walk(u, zero, ordered(base))
        z = record(u, (x, i), base)
        check(record(v, (x, i), base) == qprod([g[base], z, conj(g[base])]),
              "local conjugation")
        left = walk(u, zero, tree_path(x, 2))
        right = walk(u, zero, tree_path(step(x, i), 2))
        actual = qprod([left, u[x, i], conj(right)])
        predicted = z if bad == "drop corner rotation" else qprod([root, z, conj(root)])
        check(actual == predicted, "nested rotation")
        tested += 1
    return tested


def scales(bad=None):
    # Exact monomial bookkeeping for (15): take L=beta^a and r=beta^u.
    # Check linear inequalities at the two vertices of 3a+u=1/2, 0<=u<=a.
    for u in [Q(0), Q(1, 8)]:
        a = (Q(1, 2)-u)/3
        for power in (2, 4):
            interface = power*(a+u)-Q(power, 4)
            if bad != "omit interface fraction":
                interface -= u
            interior = power*u-Q(power, 4)
            check(max(interface, interior) <= -a, "Taylor budget")
        check(2*(a+u)-1 <= -a, "Haar cost")
    for d in [2, 3, 4, 8]:
        threshold = Q(1, 6*d+2)
        check(d*threshold == (Q(1, 2)-threshold)/3, "window threshold")
    check(Q(7, 2)*Q(1, 20) < Q(1, 2), "smeared error")
    endpoint = Q(1, 71 if bad == "enlarge spectral range" else 72)
    check(6*endpoint == Q(1, 12), "spectral threshold")
    for l, r in [(16, 2), (32, 3), (35, 4), (80, 10)]:
        b = (l**3*r)**2
        check(Q(l*l*r, l**3*r) + Q(l**4*r**3, b) <= Q(2, l),
              "two Taylor contributions")
        for d in [2, 3, 4]:
            for m in range(l, 2*l+1):
                check(2*(m//r)*r >= m, "cell packing")


def residue_check(bad=None):
    # A one-dimensional Green recurrence at rational decays. b=2(cosh w-1).
    for z in [Q(1, 2), Q(3, 5), Q(4, 5), Q(11, 12)]:
        b = z+1/z-2
        def g(m):
            return z**abs(m)/(1/z-z)
        for m in range(-7, 8):
            check((b+2)*g(m)-g(m-1)-g(m+1) == int(m == 0), "Green recurrence")
            second = g(m+1)+g(m-1)-2*g(m)
            sign = -1 if bad == "reverse time derivative" else 1
            check(int(m == 0)+sign*second == b*g(m), "spatial plaquette kernel")


def wick(legs):
    # Each entry is (site, color). Every allowed covariance is set to 1.
    if not legs:
        return 1
    site, color = legs[0]
    return sum(wick(legs[1:j]+legs[j+1:])
               for j, (s, c) in enumerate(legs) if s != site and c == color)


def cone(bad=None):
    # Rational points of the confocal ellipses used in (24).
    for s, r, w in ((5, 3, 4), (5, 4, 3), (13, 12, 5), (7, 0, 7)):
        for c, t in [(Q(3, 5), Q(4, 5)), (Q(-5, 13), Q(12, 13)),
                     (Q(1), Q(0)), (Q(0), Q(-1))]:
            x, y = (r+s*c)/2, w*t/2
            p, q = (s+r*c)/2, (s-r*c)/2
            check(x*x+y*y == p*p and (x-r)**2+y*y == q*q, "ellipse foci")
            jac = c/2*w*c/2 + s*t/2*Q(s, 2*w)*t
            check(jac*w == p*q, "ellipse Jacobian")
    # Angular averages by integration by parts, then substitute v=sqrt(1-u^2).
    moment2 = Q(1, 2)
    moment4 = moment2*Q(3, 4)
    if bad == "flatten angular fourth moment":
        moment4 = moment2**2
    coeff = (Q(1), -2*moment2, moment4)
    radial = coeff[0]+coeff[1]*(1-Q(1, 3))+coeff[2]*(1-Q(2, 3)+Q(1, 5))
    joint = Q(3, 2)*Q(1, 8)**2*Q(2, 16)
    check(joint == Q(3, 1024) and 2*joint*radial == Q(1, 320), "cone marginal")


def constants(bad=None):
    color_factor = {}
    for n in (2, 3):
        terms = 0
        for colors in product(range(3), repeat=n):
            legs = [(i, c) for i, c in enumerate(colors) for _ in range(2)]
            terms += wick(legs)
        color_factor[n] = Q(terms, 2**n)
    check(color_factor == {2: Q(3, 2), 3: Q(3)}, "Wick counting")
    # Hessian in units of (4*pi*radius^3)^(-1).
    for z in [(0, 0, 2), (3, 4, 12), (1, -2, 5), (-3, 8, 6)]:
        h = [[Q(3*x*y, dot(z, z))-int(i == j) for j, y in enumerate(z)]
             for i, x in enumerate(z)]
        check(trace(h) == 0 and trace(mm(h, h)) == 6, "Hessian invariants")
        check([dot(row, z) for row in h] == [2*t for t in z], "radial eigenvalue")
        check(trace(mm(h, h))*color_factor[2]/16 == Q(9, 16), "scalar coefficient")

    # Strip one inverse pi from each radial density and two from the convolution.
    # d rho_radial = r^2 dr/(4*pi), using the angular integral in two dimensions.
    angular = Q(2, 2*2**2)
    wick2 = color_factor[2] if bad != "lose second pairing" else Q(3, 4)
    beta_integral = Q(1, 3)-Q(2, 4)+Q(1, 5)  # integral u^2(1-u)^2
    density = wick2 * angular**2 * beta_integral
    time = color_factor[2] * (angular*factorial(2))**2
    check(density*factorial(5) == time == Q(3, 8), "Laplace normalization")
    check(density == Q(1, 320) and density/6 == Q(1, 1920), "spectral mass")
    # Exact unit-circle samples for the geometric sum used for momentum tightness.
    for m in (1, 2, 13, 19):
        for x, y, c in [(3, 4, 5), (-5, 12, 13), (7, -24, 25)]:
            z = (Q(x, c), Q(y, c))
            a, b = Q(1), Q(0)
            u, v = Q(0), Q(0)
            for _ in range(m):
                a, b = a*z[0]-b*z[1], a*z[1]+b*z[0]
                u, v = u+a, v+b
            check((u*u+v*v)*(2-2*z[0]) == 2-2*a <= 4, "character sum")
    return time, density, density/6


def main():
    print("PC-003719 | finite exact checks | integers and rational arithmetic")
    print("PASS tree paths, fills, packing geometry, cube weights | bonds", geometry())
    print("PASS SU(2) chord, gauge transformations, nested records | bonds", quaternions())
    defect, localized = covariance_checks()
    print("PASS free and periodic curl projections | ranks 28, 52")
    print("PASS covariance order and overlap | defect", defect, "| window sum", localized)
    scales()
    print("PASS Taylor and Haar scales | 3D cube exponent < 1/20 | spectral exponent < 1/72")
    residue_check()
    print("PASS Green recurrence and spatial kernel | 4 rational decays")
    cone()
    print("PASS joint cone density, elliptic coordinates and energy marginal")
    time, density, mass = constants()
    print("PASS Wick, Hessian, radial convolution and character sums")
    print("     coefficients times pi^2 | time", time, "| density", density, "| mass", mass)
    controls = [
        (geometry, "double cube weight", "cube exponent"),
        (quaternions, "drop corner rotation", "nested rotation"),
        (periodic_three, "flip curl edge", "curl of gradient"),
        (periodic_three, "keep zero mode", "periodic rank"),
        (scales, "omit interface fraction", "Taylor budget"),
        (scales, "enlarge spectral range", "spectral threshold"),
        (residue_check, "reverse time derivative", "spatial plaquette kernel"),
        (constants, "lose second pairing", "Laplace normalization"),
        (cone, "flatten angular fourth moment", "cone marginal"),
    ]
    for fn, mutation, expected in controls:
        try:
            fn(mutation)
        except Mismatch as err:
            check(str(err) == expected, "unexpected failure for "+mutation)
            print("REJECTED", mutation, "|", err)
        else:
            raise Mismatch("mutation survived: "+mutation)
    print("PASS all", len(controls), "negative controls failed as intended")
    print("Finite checks only. The uniform estimates and limits are proved in proof.md.")


if __name__ == "__main__":
    main()


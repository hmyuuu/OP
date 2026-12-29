"""Exact, bounded-size checks of the static bounds for PC-15802.

No files, shell, network, stochastic samples or floating point operations.
An exception in a positive check or an undetected mutation is fatal.
"""
from collections import defaultdict, Counter
from fractions import Fraction as Q
from itertools import combinations, product
from math import factorial


class Failure(Exception):
    pass


def check(ok, name):
    if not ok:
        raise Failure(name)


O = (0, 0, 0)
E = (O, (1, 0, 0), (0, 1, 0), (0, 0, 1))
TRIPLES = tuple(combinations(range(4), 3))


def move(x, i, sign=1, box=None):
    y = tuple(a + sign*b for a, b in zip(x, E[i]))
    if box:
        return tuple(a % n for a, n in zip(y, box))
    return y


def cells(box):
    return product(*(range(n) for n in box))


def face(x, triple, box=None):
    y = x
    edges = {}
    for j, i in enumerate(triple*2):
        sign = 1 if j % 2 == 0 else -1
        if sign < 0:
            y = move(y, i, -1, box)
        edges[y, i] = sign
        if sign > 0:
            y = move(y, i, 1, box)
    check(y == x and len(edges) == 6, "simple face")
    return edges


def div(h, box=None):
    d = Counter()
    for (x, i), a in h.items():
        d[0, x] += a
        d[1, move(x, i, 1, box)] -= a
    return clean(d)


def clean(d):
    return {k: v for k, v in d.items() if v}


def add(a, b, factor=1):
    for e, c in b.items():
        a[e] += factor*c


def dot(a, b):
    return sum(v*b.get(k, 0) for k, v in a.items())


def geometry(box, flip=False):
    F = []
    inc = defaultdict(list)
    pairs = Counter()
    for x in cells(box):
        for t in TRIPLES:
            p = face(x, t, box)
            if flip and not F:
                p[next(iter(p))] *= -1
            check(not div(p, box), "hexagon divergence")
            for e in p:
                inc[e].append(len(F))
            for a, b in combinations(p, 2):
                pairs[tuple(sorted((a, b)))] += 1
            F.append(p)
    check(len(F) == len(inc), "number of faces")
    check(all(len(v) == 6 for v in inc.values()), "edge degree")
    check(len({frozenset(p) for p in F}) == len(F), "face duplicates")
    for x in cells(box):
        for a, b in combinations(range(4), 2):
            for sg in (0, -1):
                k = tuple(sorted(((move(x, a, sg, box), a),
                                  (move(x, b, sg, box), b))))
                check(pairs[k] == 2, "corner multiplicity")
    check(max(len(set().union(*(inc[e] for e in p))) for p in F) <= 31,
          "packing exclusion")
    return F, inc


def symbol(box, F, inc, diagonal=16):
    # Test M^2 = (16 - |sum z_i|^2) M in real space, M = C^t C.
    # Translation invariance leaves four columns. Stencil radius <= 2.
    def gram(h):
        out = Counter()
        for e, v in h.items():
            for j in inc[e]:
                add(out, F[j], v*F[j][e])
        return clean(out)
    for i in range(4):
        h = gram({(O, i): 1})
        rhs = Counter()
        add(rhs, h, diagonal)
        for (x, j), a in h.items():
            for k, l in product(range(4), repeat=2):
                y = move(move(x, k, 1, box), l, -1, box)
                rhs[y, j] -= a
        check(gram(h) == clean(rhs), "curl Gram polynomial")


def geodesics(box, F, inc, length=7):
    # Infinite-grid distance via zero-sum coordinates, then embed in large box.
    n = 0
    for types in product(range(4), repeat=length):
        if set(types[::2]) & set(types[1::2]):
            continue
        # Each pair contributes +1,-1 with no cancellation.
        # For odd length the terminal sublattice requires one extra + step.
        x = O
        h = {}
        for j, i in enumerate(types):
            if j % 2:
                x = move(x, i, -1, box)
                h[x, i] = -1
            else:
                h[x, i] = 1
                x = move(x, i, 1, box)
        touched = set().union(*(inc[e] for e in h))
        check(sum(dot(F[k], h)**2 for k in touched) >= 10*length-4,
              "shortest-path curl")
        n += 1
    return n


def run(x, i, n=1):
    d = Counter()
    for _ in range(n):
        d[x, i] += 1
        x = move(x, i)
        d[x, 0] -= 1
    return d


def strip(M, n, reverse=False):
    mass = defaultdict(Q)
    mass[0, 0] = Q(1)
    T = M*(M+1)//2
    average = Counter()
    caps = Counter()
    residual = run(O, 1, n)
    energy = Q(0)
    H = sum(Q(1, j) for j in range(1, M+1))
    for r in range(M):
        check(len({mass[a, r-a] for a in range(r+1)}) == 1, "radial mass")
        for a in range(r+1):
            b = r-a
            x = (0, a, b)
            add(average, run(x, 1, n), Q(1, T))
            rem = mass[a, b] - Q(1, T)
            check(rem >= 0 and (r < M-1 or rem == 0), "outgoing mass")
            for j, numer in ((2, a+1), (3, b+1)):
                f = rem*Q(numer, r+2)
                if not f:
                    continue
                mass[a+(j == 2), b+(j == 3)] += f
                add(caps, run(x, j), f)
                add(caps, run((n, a, b), j), -f)
                energy += n*f*f
                for k in range(1, n+1):
                    p = face((k, a, b), (0, 1, j))
                    add(residual, p, -f if reverse else f)
    expected = Counter(average)
    add(expected, caps)
    check(clean(expected) == clean(residual), "strip boundary")
    check(div(residual) == div(run(O, 1, n)), "strip charges")
    check(energy <= n*H and dot(average, average) == Q(2*n, T)
          and dot(caps, caps) <= 6*H, "strip norms")
    check(dot(residual, residual) <= Q(4*n, T)+12*H, "residual norm")


def trial_checks(box, color_sign=-1, mult=4):
    packed = [set() for _ in range(3)]
    for x in cells(box):
        if x[0] == box[0]-1 or x[1] == box[1]-1:
            continue
        p = face(x, (0, 1, 2), box)
        group = packed[(x[0]+color_sign*x[1]) % 3]
        check(group.isdisjoint(p), "disjoint colored faces")
        group.update(p)
    check(max(map(len, packed)) >= 2*(box[0]-1)*(box[1]-1)*box[2], "packing size")

    def coeff(k, n):
        if n < k or (n-k) % 2:
            return Q(0)
        j = (n-k)//2
        return Q(1, factorial(j)*factorial(j+k))
    for n in range(41):
        for k in range(13):
            check((n*n-k*k)*coeff(k, n) == mult*coeff(k, n-2), "series ODE")
        check(coeff(0, n) == coeff(1, n+1)+coeff(2, n), "cosine recurrence")
        check((n+1)*coeff(0, n+1) == 2*coeff(1, n), "zeroth derivative")
        check(2*coeff(2, n) <= coeff(1, n-1), "series domination")
    for u, c, m in [(1, Q(1, 6), Q(6, 73)), (Q(1, 10), Q(4, 5), Q(76, 165))]:
        check((1-3*c*u)*c/(1+c*c/2) == m, "trial bound")
    check(Q(5, 8)*Q(6, 73)**2 == Q(45, 10658), "unit ratio")


def oscillator(coef=27):
    # (sqrt(3)+sqrt(23/2))^2 < coef, after isolating the radical.
    diff = coef - 3 - Q(23, 2)
    check(diff > 0 and diff**2 > 4*3*Q(23, 2), "oscillator remainder")
    check(Q(16, 4)+Q(1, 4) == Q(17, 4), "cutoff cost")
    check(3*4//2 == 6 and 3*32*coef//2 == 1296, "weak coefficients")
    # Gram bound and oscillator trace bound from six incidences.
    check(Q(6, 2) == 3 and Q(10, 16*62**2) > 0, "trace and slope")


def history(box, F, bad_sign=False):
    # Piecewise-constant doubled fluxes, with seven actual face jumps.
    h = run(O, 1, 4)
    B = Counter({(x, i): (1 if i < 2 else -1)
                 for x in cells(box) for i in range(4)})
    time = (1, 3, 7, 4, 1, 5, 6, 2)
    avg = Counter()
    change = Q(0)
    marked = set()
    for k, dt in enumerate(time):
        if k:
            j = (0, 1, 4, 7, 0, 3, 5)[k-1]
            add(B, F[j], 2*(-1)**k)
            marked.update(F[j])
        check(not div(B, box), "history Gauss")
        shifted = Counter(B)
        add(shifted, h, -2)
        check(div(shifted, box) == {v: -2*d for v, d in div(h).items()},
              "charged history")
        change += Q(dt, 4*sum(time))*(dot(shifted, shifted)-dot(B, B))
        add(avg, B, Q(dt, sum(time)))
    check(all(abs(w) >= 1 for e, w in avg.items() if e not in marked),
          "unmarked odd flow")
    check(change == len(h)+(1 if bad_sign else -1)*dot(h, avg),
          "history energy ratio")
    check(dot(h, avg) != 0, "nontrivial history")


def stationary(box, F, bad=False):
    # An exact periodic example with both a nonzero tilt and nonconstant flow.
    w, g = {}, {}
    slope = [2, -3, 1, 0]
    def f(a, x):
        i, j, k = x
        return (i*j+2*j*k+4*a*i+k*k+7*a) % 11
    for x in cells(box):
        for i in range(4):
            w[x, i] = (1, -1, 1, -1)[i]
            g[x, i] = slope[i]+f(1, move(x, i, 1, box))-f(0, x)
    w = Counter(w)
    for j, p in enumerate(F):
        if j % 5 == 0:
            add(w, p, 2*(j % 7-3))
    check(not div(w, box) and all(dot(p, g) == 0 for p in F), "closed pairing")
    ng = len(g)//4
    sw, sg = Counter(), Counter()
    for e in g:
        sw[e[1]] += w[e]
        sg[e[1]] += g[e]
    check(ng*dot(w, g) == dot(sw, sg), "stationary projection")
    # A single D-site island has equal type sums, not necessarily zero.
    l = [Q(1, 3), -Q(2, 3), Q(1, 3), int(bad)]
    grad = {(move(O, i, -1, box), i): 1 for i in range(4)}
    check(dot(grad, w)+sum(l[i] for x, i in grad) == 0, "island cancellation")


def cut_algebra():
    # Signed weights grouped by allowed, unmarked other, marked other.
    # In each case choose the largest permitted coefficient a0 on every edge.
    a0 = 1-Q(1, 52)
    eps = Q(1, 104)
    check(1-a0 == 2*eps, "cut margin")
    cases = 0
    for total in (4, 31, 2047, 2048, 4099):
        for yes in range(total+1):
            for marked in {0, min(total-yes, int(eps*total))}:
                signed_upper = yes - (total-yes-marked) + marked
                check(signed_upper + a0*total <= 2*yes, "oriented level set")
                cases += 1
            other_marked = min(total-yes, total//4)
            least = max(yes, total-yes-2*other_marked)
            check(4*least >= total, "ball flux")
    for j in range(1, 129):
        b = 1+Q(j, 31)
        check(2+2*(1-b) <= 2/b, "directed step cost")
    return cases


def constants(power=12288, t=Q(1, 12), torus_power=1536):
    e_lower = sum(Q(1, factorial(k)) for k in range(6))
    check(4/(e_lower**2-4) < 2, "entropy sum")
    # Log base two upper bounds, with 6 < 8 and 30^2 < 2^10.
    check(30**2 < 1024 and 11+(3-Q(power, 6))/104 <= -8,
          "stationary mark tail")
    # The finite cut series is bounded by 2^(-8) times a geometric series.
    exponent = 12+1+(3-Q(torus_power, 6))/4
    check(42+exponent <= -8 and exponent+6 <= -1, "torus mark tail")
    check(8*(2*512+3)**3 <= 2**40, "anchor count")
    check(Q(7, 8) < Q(23, 24)**3 and 24**3*4 <= 64**3, "isoperimetry")
    check(Q(5, 4)**3 <= 2 and 2*2048*5 <= 2**15, "dyadic time")
    check(torus_power+1 <= 1537 and torus_power+17 <= 1560, "box exponent")
    U0 = 2**26
    check(power >= 32 and Q(1, 12)-Q(8, 8192)-Q(36, 2**32) > Q(1, 13),
          "frozen loop")
    check(Q(1, 13)-Q(1, 16) > Q(16*2048, U0), "invariant event")
    a0, excess = 1-Q(1, 52), Q(1, 2048)
    check(max(1+excess-t/4, t/2, 1-Q(1, 16)+excess+t/2) <= a0,
          "direction polytope")
    check(power <= 12288 and 36/t <= 2**9, "slope exponent")


def twist(box, F, seam=True, shift=True):
    L, M, R = box
    check(L % 2 == M % 2 == 0 and R % 2 == 1, "parity")
    a, B = {}, Counter()
    for x in cells(box):
        i, j, k = x
        for u in range(4):
            # a is in turns and B is the doubled flux.
            a[x, u] = (Q(i, L*M) if u == 2 else
                       -Q(j, M) if u == 1 and i == L-1 and seam else Q(0))
            B[x, u] = (-1)**((j if u < 2 else i)+u) if shift else 0
    nonzero = 0
    for p in F:
        r = dot(p, a) % 1
        types = {i for x, i in p}
        if {1, 2} <= types:
            check(min(r, 1-r) == Q(1, L*M), "distributed twist")
            nonzero += 1
        else:
            check(not r, "unthreaded face")
    check(nonzero == 2*L*M*R, "twisted face count")
    for k in range(3):
        if k:
            for j in range(k, len(F), 23):
                add(B, F[j], 2*(-1)**j)
        check(not div(B, box), "twist Gauss")
        for u in (1, 2, 3):
            check(sum(b for (x, i), b in B.items() if u == i and x[i-1] == 0)
                  == 0, "zero flux")
        delta = sum((a[move(x, 2, -1, box), i]-v)*B[x, i]
                    for (x, i), v in a.items())
        check((delta/2) % 1 == Q(1, 2), "odd translation phase")
    return nonzero


def reject(name, error, fn, *args):
    try:
        fn(*args)
    except Failure as f:
        if str(f) != error:
            raise
        print("REJECT", name, "-", error)
        return
    raise Failure("undetected mutation: "+name)


def main():
    print("PC-15802 | Partial Result | exact finite checks")
    box = (8, 8, 7)
    F, inc = geometry(box)
    print("PASS torus", box, "| links", len(inc), "| hexagons", len(F))
    symbol(box, F, inc)
    n = sum(geodesics(box, F, inc, j) for j in range(1, 8))
    print("PASS curl Gram stencil | shortest walks of lengths 1..7:", n)
    trial_checks(box)
    print("PASS colored packing | series through degree 40 | two trial bounds")
    oscillator()
    for M, length in product(range(1, 12), (1, 2, 5, 9)):
        strip(M, length)
    print("PASS oscillator inequalities | 44 exact strip flows and boundaries")
    history(box, F)
    stationary(box, F)
    print("PASS jump translation | stationary pairing | finite island")
    count = cut_algebra()
    constants()
    print("PASS cut classes:", count, "| mark tails, direction and time constants")
    print("PASS twist | threaded faces:", twist(box, F), "| momentum in turns: 1/2")
    mutations = [
        ("flip one face incidence", "hexagon divergence", geometry, box, True),
        ("replace Gram diagonal", "curl Gram polynomial", symbol, box, F, inc, 15),
        ("change face coloring", "disjoint colored faces", trial_checks, box, 1),
        ("change series coefficient", "series ODE", trial_checks, box, -1, 3),
        ("reverse strip orientation", "strip boundary", strip, 5, 3, True),
        ("tighten variance to 26u", "oscillator remainder", oscillator, 26),
        ("invert work sign", "history energy ratio", history, box, F, True),
        ("allow nonzero type sum", "island cancellation", stationary, box, F, True),
        ("lengthen stationary window", "stationary mark tail", constants, 4096),
        ("overshift direction", "direction polytope", constants, 12288, Q(1, 5)),
        ("lengthen torus window", "torus mark tail", constants, 12288, Q(1, 12), 512),
        ("remove twist seam", "distributed twist", twist, box, F, False),
        ("integer flux instead of odd", "odd translation phase", twist, box, F, True, False),
    ]
    for case in mutations:
        reject(*case)
    print("PASS negative controls:", len(mutations), "of", len(mutations))
    print("Analytic limits and phase identification are outside these finite checks.")


if __name__ == "__main__":
    main()

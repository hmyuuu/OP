#!/usr/bin/env python3
"""Finite checks for PC-11600. Python 3, stdlib, deterministic, single-threaded.

Field, character-sum, likelihood, correlation and exponent tests use integers
or fractions. The final unitary and integral checks are explicitly numerical.
"""
if not __debug__:
    raise SystemExit("Run without -O or -OO.")
import os
for name in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "RAYON_NUM_THREADS"):
    os.environ[name] = "1"

from collections import Counter
from fractions import Fraction as F
from itertools import product
import cmath
import math


class FailedCheck(Exception):
    pass


def require(ok, message):
    if not ok:
        raise FailedCheck(message)


def must_fail(name, task):
    try:
        task()
    except FailedCheck as ex:
        print("REJECTED negative control:", name, "-", ex)
    else:
        raise FailedCheck("negative control was accepted: " + name)


def mul(h, g, p):
    z, y, x = h
    zz, yy, xx = g
    return ((z + zz + x * yy) % p, (y + yy) % p, (x + xx) % p)


def generated(p, gens):
    identity = (0, 0, 0)
    todo, found = [identity], {identity}
    while todo:
        h = todo.pop()
        for g in gens:
            k = mul(h, g, p)
            if k not in found:
                found.add(k)
                todo.append(k)
    return frozenset(found)


def all_subgroups(p):
    # BFS by adjoining one generator, without assuming the classification.
    group = tuple(product(range(p), repeat=3))
    trivial = generated(p, ())
    todo, known = [(trivial, ())], {trivial}
    while todo:
        h, gens = todo.pop()
        for g in group:
            if g in h:
                continue
            nxt = generated(p, gens + (g,))
            if nxt not in known:
                known.add(nxt)
                todo.append((nxt, gens + (g,)))
    center = {(z, 0, 0) for z in range(p)}
    if p == 2:
        require(len(known) == 10, "order-eight subgroup count")
        for h in known:
            for g in group:
                shift = {mul(x, g, p) for x in h}
                require(len(h & shift) == len(h) * (g in h), "membership test")
    else:
        half = (p + 1) // 2
        expected = {trivial}
        for b in list(range(p)) + [None]:
            vx, vy = (0, 1) if b is None else (1, b)
            for a in range(p):
                line = frozenset(((a*u + half*vx*vy*u*u) % p, vy*u % p, vx*u % p)
                                 for u in range(p))
                expected.add(line)
        for h in known:
            if center <= h:
                proj = {(y, x) for _, y, x in h}
                require(len(h) == len(proj) * p, "center lift")
                expected.add(h)
        require(known == expected and len(known) == p*p + 2*p + 4, "classification")
    print("Exact subgroup enumeration p=%d: %s" %
          (p, sorted(Counter(map(len, known)).items())))


def phases(p, bad_shift=False):
    half = (p+1)//2
    field = range(p)
    for a, b in product(field, repeat=2):
        gen = ((a + half*b) % p, b, 1)
        powers = [(0, 0, 0)]
        for _ in range(1, p):
            powers.append(mul(powers[-1], gen, p))
        require(mul(powers[-1], gen, p) == (0, 0, 0), "generator order")
        covered = set()
        for ell, m in product(field, repeat=2):
            for x, h in enumerate(powers):
                obs = mul((ell, m, 0), h, p)
                require(obs == ((ell+a*x+half*b*x*x) % p, (m+b*x) % p, x),
                        "left coset formula")
                covered.add(obs)
        require(len(covered) == p**3, "transversal")
        for s, t in product(range(1, p), field):
            shift = (1 - 2*int(bad_shift))*t*pow(s, p-2, p) % p
            errors = set()
            for z, y, x in powers:
                u = (x + shift) % p
                errors.add((s*z+t*y - s*(a*u+half*b*u*u)) % p)
            require(len(errors) == 1, "shift leaves a nonconstant phase")
    for s, t in product(field, repeat=2):
        terms = Counter((s*x+t*y) % p for x, y in product(field, repeat=2))
        if s or t:
            require(all(terms[i] == p for i in field), "block dephasing")
    print("Exact cosets, dephasing and phase translation p=%d: PASS" % p)


def fixed_spacing(p, bad_shear=False):
    half = (p+1)//2
    field = range(p)
    nonzero = range(1, p)
    for s in nonzero:
        delta = pow(s, p-2, p)
        require({(u+half*delta) % p for u in field} == set(field), "midpoint law")
        for u, a, b in product(field, repeat=3):
            def exponent(x):
                return s*(a*x+half*b*x*x)
            phase = exponent(u+delta) - exponent(u)
            require((phase-a-b*(u+half*delta)) % p == 0, "fixed spacing phase")
    # Verify vanishing of the nonconstant part of the wrong-slope score
    # at every grid offset in field units. Any other offset multiplies
    # the complex sum by an overall scalar.
    for diff, offset in product(nonzero, field):
        histogram = Counter((offset+diff*j) % p for j in field)
        require(all(histogram[j] == 1 for j in field), "false slope average")
    for a, b in product(field, repeat=2):
        def transform(g):
            z, y, x = g
            w = z-half*x*y
            xx, yy = y-b*x, x
            ww = w if bad_shear else -w
            return ((ww+half*xx*yy) % p, yy, xx % p)
        for u in field:
            h = ((a*u+half*b*u*u) % p, b*u % p, u)
            require(transform(h) == (-a*u % p, u, 0), "incorrect vertical image")
            for x0 in field:
                g = (1, x0, 0)
                require(transform(mul(g, h, p)) == mul(transform(g), transform(h), p),
                        "inconsistent shear on a coset")
        for x0, s in product(field, nonzero):
            # Compute the primitive-root sum for each possible Fourier label.
            vertical = [mul((0, 0, x0), (-a*u % p, u, 0), p) for u in field]
            for t in field:
                hist = Counter((s*z+t*y) % p for z, y, x in vertical)
                if hist[0] == p:
                    require((x0+t*pow(s, p-2, p)) % p == a, "vertical readout")
                else:
                    require(all(hist[j] == 1 for j in field) and
                            (x0+t*pow(s, p-2, p)) % p != a, "Fourier support")
    print("Exact fixed spacing, false slopes and final rotation p=%d: PASS" % p)


def check_integer_at_root(coefficients, target, label):
    # For prime p, 1+X+...+X^(p-1) is the minimal polynomial.
    reduced = list(coefficients)
    reduced[0] -= target
    require(len(set(reduced)) == 1, label)


def convolve(a, b):
    p = len(a)
    return [sum(a[i]*b[(j-i) % p] for i in range(p)) for j in range(p)]


def moment_identities(p, bad_quadratic=False):
    half = (p+1)//2
    field = range(p)
    for s in range(1, p):
        freq = {(s*(u-v) % p, s*half*(u*u-v*v)*(not bad_quadratic) % p)
                for u, v in product(field, repeat=2) if u != v}
        require(freq == set(product(range(1, p), field)), "frequency collision")
        for c, u, a, b in product((0, 1), range(1, p), field, field):
            def exponent(x):
                return s*(a*x+b*half*x*x)
            require((exponent(c+u)-exponent(c-u)-2*s*u*(a+b*c)) % p == 0,
                    "pair cancellation")
    # Evaluate the actual first and second moments at a primitive root.
    for v in ([1]*p, [int(i == 0) for i in field], [(i*i+3*i+1) % 7-3 for i in field]):
        norm = sum(x*x for x in v)
        off = norm**2 - sum(x**4 for x in v)
        total1, total2 = [0]*p, [0]*p
        for a, b in product(field, repeat=2):
            exps = [(a*x+b*half*x*x) % p for x in field]
            coeffs = [0]*p
            for i, j in product(field, repeat=2):
                coeffs[(exps[i]-exps[j]) % p] += v[i]*v[j]
            total1 = [x+y for x, y in zip(total1, coeffs)]
            total2 = [x+y for x, y in zip(total2, convolve(coeffs, coeffs))]
        check_integer_at_root(total1, p*p*norm, "first moment")
        check_integer_at_root(total2, p*p*(norm**2+off), "second moment")
        require(p*off <= (p-1)*norm**2, "purity bound")
    # The rank p-1 Fourier-basis channel attains the contraction bound
    # on functions supported at b=0 and centered over a.
    for a, b in product(field, repeat=2):
        coeffs = [0]*p
        for i, j in product(field, repeat=2):
            coeffs[(a*(i-j)+b*half*(i*i-j*j)) % p] += 1
        check_integer_at_root(coeffs, p if b else p*p*(a == 0), "slope test")
    f2 = F(2, p*p)
    projected2 = sum(F((j == 0)-(j == 1), p)**2 for j in field) / p
    require(projected2 == f2/p, "contraction equality case")
    print("Exact Fourier frequencies, paired phases, moments and slope test p=%d: PASS" % p)


def decoder_3():
    # On a three-point phase grid l takes values 2, 1/2, 1/2.
    # The symbol -z/k equals a with probability 2/3, each other with 1/6.
    l = [F(2), F(1, 2), F(1, 2)]
    for a in range(3):
        for other in range(3):
            score = sum(l[(z+a*k) % 3]*l[(z+other*k) % 3]
                        for k, z in product((1, 2), range(3))) / 6
            require(score == (F(3, 2) if a == other else F(3, 4)), "wrong-score law")
    for m in (4, 12, 24):
        # Weight each length-m path by its exact likelihood numerator.
        dp = {(0, 0, 0): 1}
        for _ in range(m):
            nxt = Counter()
            for counts, w in dp.items():
                for j, mult in enumerate((4, 1, 1)):
                    c = list(counts)
                    c[j] += 1
                    nxt[tuple(c)] += w*mult
            dp = nxt
        require(sum(dp.values()) == 6**m, "path probability")
        win = F(0)
        wrong = F(0)
        for c, w in dp.items():
            if c[0] == max(c):
                win += F(w, c.count(c[0])*6**m)
            wrong += F(w*4**c[1], 6**m * 2**m)
        require(wrong == F(3, 4)**m, "product-score expectation")
        require(win > F(3, 5), "finite decoder performance")
        print("Exact p=3 phase-grid ML success with fair ties m=%d: %s" % (m, win))


def roots_algorithm(p):
    # Check the reversible-arithmetic subroutine before sorting the two roots.
    d, e = p-1, 0
    while d % 2 == 0:
        d //= 2
        e += 1
    squares = {j*j % p for j in range(1, p)}
    g = pow(next(j for j in range(1, p) if j not in squares), d, p)
    for v in squares:
        x = pow(v, (d+1)//2, p)
        last = e
        while x*x % p != v:
            t = x*x*pow(v, p-2, p) % p
            i = 0
            while t != 1 and i < e:
                i += 1
                t = t*t % p
            require(0 < i < last, "root order did not decrease")
            last = i
            x = x*pow(g, 2**(e-i-1), p) % p
        require(x*x % p == v and (p-x)**2 % p == v, "root reconstruction")


def small_adaptive_tree():
    # p=3. A paired POVM selecting the two nonzero shifted coordinates
    # with probability 2/3, plus a singleton. Use a three-phase grid on
    # the selected pair. Its three effects sum to the pair projection.
    # The next center and final slope both depend on the previous outputs.
    p = 3
    labels = list(product(range(p), repeat=2))
    likelihood = [F(2), F(1, 2), F(1, 2)]
    joint = F(0)
    maximum = F(0)
    correct = F(0)
    qtotal = F(0)
    for history in product(range(4), repeat=3):
        reference = F(1)
        post = {label: F(1) for label in labels}
        center = 0
        for y in history:
            reference *= F(1, 3) if y == 3 else F(2, 9)
            if y != 3:
                for a, b in labels:
                    post[a, b] *= likelihood[(a+center*b-y) % 3]
            center = (center+y+1) % 3
        # At the terminal measurement use the selected slope basis.
        qtotal += reference
        for guess in range(3):
            obs = {label: post[label] * (3*int(label[0] == guess)
                                         if label[1] == center else 1) for label in labels}
            mass = reference / 27
            joint += mass*sum(obs.values())
            maximum = max(maximum, max(obs.values()))
            correct += mass*max(obs.values())
    require(qtotal == joint == 1, "adaptive law normalization")
    require(maximum == 2**3*3 and F(1, 9) < correct < 1, "tree likelihood cap")
    print("Exact p=3 adaptive tree: max joint likelihood %s, optimal decoding success %s" %
          (maximum, correct))


def check_edges(p, bad_degree=False):
    half = (p+1)//2
    chi = [0] + [-1]*(p-1)
    for u in range(1, p):
        chi[u*u % p] = 1
    for q in range(1, p):
        require(sum(chi[j]*chi[(j+q) % p] for j in range(p)) == -1, "correlation")
    reps = (1, chi.index(-1))
    for s in reps:
        roots = [[] for _ in range(p)]
        for u in range(p):
            roots[s*half*u*u % p].append(u)
        weights = [len(row) for row in roots]
        eps = chi[s*half % p]
        require(weights == [1+eps*c for c in chi], "root weights")
        for q in range(1, p):
            degree = [0]*p
            edges = 0
            for r in range(1, p):
                t = (r+q) % p
                if not t:
                    continue
                for u, v in zip(roots[r], roots[t]):
                    degree[u] += 1
                    degree[v] += 1
                    edges += 1
                    require((s*half*(v*v-u*u)-q) % p == 0, "coarse phase")
            require(2*edges >= p-5, "edge density")
            require(max(degree) <= (1 if bad_degree else 2), "edge weights exceed identity")
            require(sum(2-i for i in degree)+2*edges == 2*p, "POVM completeness")
        twice = weights*2
        prefix = [0]
        for w in twice:
            prefix.append(prefix[-1]+w)
        for d in range(1, p+1):
            sq = sum((prefix[j+d]-prefix[j]-d)**2 for j in range(p))
            require(sq == p*d-d*d, "cyclic mass variance")
        for length in {1, 2, 4, max(p//3, 1), p}:
            sizes = [min(length, p-i) for i in range(0, p, length)]
            bound = sum(F(p*d-d*d, p*p*d) for d in sizes)
            require(bound == F(len(sizes)-1, p), "mean block bound")
    print("Exact residue edges, all shifts and block lengths p=%d: PASS" % p)


def paired_suffix(p, bad_pair=False):
    # All cyclic windows, two signs of the quadratic character.
    # Test both short and full final blocks, then all b and all dyadic steps.
    J = (p-1).bit_length()
    scale = 500*p
    signs = [0] + [-1]*(p-1)
    for u in range(1, p):
        signs[u*u % p] = 1
    for sign in (-1, 1):
        weight = [1+sign*c for c in signs]
        alt = [0]
        for j in range(2*p):
            alt.append(alt[-1]+(-1)**j*weight[j % p])
        for d in range(1, p+1):
            sq = sum((alt[j+d]-alt[j])**2 for j in range(p))
            require(sq == p*d + (p-1)*(d % 2), "parity imbalance second moment")
        for L in {2, 5, min(p, 13)}:
            for start in range(p):
                used = set()
                for base in range(start, start+p, L):
                    sides = [[], []]
                    for k in range(base, min(start+p, base+L)):
                        for root in range(weight[k % p]):
                            sides[(k-base) % 2].append((k, root))
                    if bad_pair:
                        sides[1] = sides[0]
                    for a, b in zip(*sides):
                        delta = b[0]-a[0]
                        require(delta % 2 == 1 and abs(delta) < L,
                                "antipodal predictions not orthogonal")
                        for k, root in (a, b):
                            key = (k % p, root)
                            require(key not in used, "pair overlap")
                            used.add(key)
                require(len(used) <= p, "too many coordinates")
    def dist(u, v):
        return min((u-v) % 1, (v-u) % 1)
    for b in range(p):
        for bias in (F(-1, scale), F(1, scale)):
            beta = F(b, p)
            est = ((2**J)*beta+bias) % 1
            for i in range(J-1, -1, -1):
                target = (2**i*beta) % 1
                lo = est/2
                hi = lo+F(1, 2)
                est = min((lo, hi), key=lambda t: dist(t, target))
                require(dist(est, target) == abs(bias)/2**(J-i), "halving error")
                # True phase unchanged by unwrapping the representatives.
                require((p*target) % 1 == 0, "wraparound")
            require(round(est*p) % p == b, "grid rounding")
    print("Exact parity matching, cyclic imbalance and halving p=%d: PASS" % p)


def numerical_readout(p, length):
    # Simulate the actual local reflectors including wraparound and empty blocks.
    def phase(t):
        return cmath.exp(2j*math.pi*t)
    err_max = 0.0
    for s in (1, next(i for i in range(1, p) if pow(i, (p-1)//2, p) == p-1)):
        weight = Counter(s*u*u*((p+1)//2) % p for u in range(p))
        for b in (0, 1, p//2, p-1):
            beta = b/p
            approx = (beta - 1/(1000*length)) % 1
            errors = []
            for start in range(p):
                out = [0j]*p
                for offset in range(0, p, length):
                    block = list(range(start+offset, start+min(p, offset+length)))
                    mass = sum(weight[j % p] for j in block)
                    if not mass:
                        continue
                    vector = [math.sqrt(weight[j % p]/p)*phase(beta*(j % p)-approx*j)
                              for j in block]
                    diff = [math.sqrt(weight[j % p]/mass)-1/math.sqrt(len(block))
                            for j in block]
                    dd = sum(t*t for t in diff)
                    if dd > 1e-22:
                        projection = sum(t*v for t, v in zip(diff, vector))/dd
                        vector = [v-2*projection*t for t, v in zip(diff, vector)]
                    for j, v in zip(block, vector):
                        out[j % p] = v*phase(approx*j)
                require(abs(sum(abs(x)**2 for x in out)-1) < 1e-10, "unitarity")
                amp = sum(x*phase(-j*beta) for j, x in enumerate(out))/math.sqrt(p)
                errors.append(1-abs(amp)**2)
            error = sum(errors)/p
            require(-1e-10 <= error <= 2*math.ceil(p/length)/p+2*(4*math.pi/1000)**2,
                    "readout bound")
            err_max = max(error, err_max)
    print("Numerical block-unitary test p=%d L=%d: max tested mean error %.8f" %
          (p, length, err_max))


def parameters():
    cases = 0
    for r in range(1, 6):
        for schedule in product(range(1, 6), repeat=r):
            D = 1
            for m in schedule:
                old = D
                D *= 1+m
                alpha = F(1, D-1)
                if old == 1:
                    require(m*alpha == 1, "initial exponent")
                else:
                    require((1+alpha)/(1-m*alpha) == 1+F(1, old-1), "batch recursion")
                require(alpha/(1+alpha) == F(1, D), "success exponent")
            cases += 1
    d, time = F(1, 50), F(1, 200)
    require(10*d-1+F(1, 10) == -F(7, 10), "potential exponent")
    require(all(time+x < 0 for x in (-d, d-F(1, 2), 4*d-1, -F(7, 10))),
            "memory error accumulation")
    require(4+1-20//2 == -5, "stopped coupling exponent")
    print("Exact exponent checks: %d batch schedules, storage and coupling PASS" % cases)
    # Deterministic midpoint quadrature, a sanity check only.
    points = 65536
    def moment(k):
        def term(i):
            u = 2*math.cos(math.pi*(i+0.5)/points)**2
            return u*math.log(u)**k
        return math.fsum(term(i) for i in range(points))/points
    mean = moment(1)
    var = moment(2)-mean*mean
    require(abs(mean-(1-math.log(2))) < 1e-10 and
            abs(var-(math.pi**2/3-3)) < 1e-10, "numerical cumulants")
    print("Numerical phase cumulants C=%.10f V=%.10f" % (mean, var))


def main():
    for p in (2, 3, 5):
        all_subgroups(p)
    for p in (3, 5, 7, 11, 13):
        phases(p)
        fixed_spacing(p)
        moment_identities(p)
    decoder_3()
    small_adaptive_tree()
    for p in (3, 5, 7, 11, 13, 17, 31, 61, 101, 257):
        roots_algorithm(p)
        check_edges(p)
        paired_suffix(p)
    print("Exact square-root subroutine on all nonzero squares of the tested odd primes: PASS")
    for p, length in ((31, 4), (101, 13), (257, 31)):
        numerical_readout(p, length)
    parameters()
    must_fail("wrong sign of translation", lambda: phases(5, bad_shift=True))
    must_fail("omitted quadratic frequency", lambda: moment_identities(5, bad_quadratic=True))
    must_fail("doubled edge projectors", lambda: check_edges(13, bad_degree=True))
    must_fail("same-parity pairing", lambda: paired_suffix(7, bad_pair=True))
    must_fail("missing determinant sign", lambda: fixed_spacing(5, bad_shear=True))
    print("PASS: all finite checks passed and all five negative controls failed as expected.")


if __name__ == "__main__":
    main()


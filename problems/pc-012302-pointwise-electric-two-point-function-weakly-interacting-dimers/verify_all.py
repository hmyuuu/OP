"""Finite exact checks for PC-12302. No input, network, random sampling or floats."""
from collections import Counter
from fractions import Fraction as F
from functools import lru_cache
from itertools import product
from math import comb, factorial


class Failure(Exception):
    pass


def require(condition, reason):
    if not condition:
        raise Failure(reason)


def tent(r, j):
    return F(max(0, r - abs(j)), r * r)


@lru_cache(None)
def flow(r):
    # Index a face by its lower left corner. Positive directions are east and north.
    axis = range(-2*r, 2*r + 1)
    c, s = {}, F(0)
    for i in axis:
        s += tent(r, i) - tent(2*r, i)
        c[i] = s
    require(s == 0, "tent normalization")
    out = {}
    for i, j in product(axis, repeat=2):
        for d, v in enumerate((c[i]*tent(r, j), tent(2*r, i)*c[j])):
            if v:
                out[i, j, d] = v
    return out


def check_flows(mutation=""):
    checked = 0
    for r in (1, 2, 4, 8, 16):
        b = flow(r)
        for i, j in product(range(-2*r-1, 2*r+2), repeat=2):
            g = b.get
            div = (g((i,j,0),0) - g((i-1,j,0),0) + g((i,j,1),0)
                   - g((i,j-1,1),0))
            if mutation == "incoming":
                div += 2*g((i-1,j,0),0)
            target = tent(r,i)*tent(r,j) - tent(2*r,i)*tent(2*r,j)
            require(div == target, "flow divergence")
            for d in (0, 1):
                v = g((i,j,d),0)
                require(abs(v)*r <= 1, "flow supremum")
                for a, c in ((0,1), (1,0)):
                    require(abs(v-g((i+a,j+c,d),0))*r*r <= 2, "flow difference")
            checked += 1
        require(len(b) <= 32*r*r, "support")
        require(sum(abs(v)**3 for v in b.values()) * r <= 32, "cubic norm")
    return checked


SIDE = 4
SITES = tuple(product(range(SIDE), repeat=2))


def edge(x, y, d):
    return x % SIDE, y % SIDE, d


def matchings():
    adjacent = {v: [] for v in SITES}
    for x, y in SITES:
        for d in (0, 1):
            w = ((x + 1-d) % SIDE, (y + d) % SIDE)
            e = edge(x, y, d)
            adjacent[x,y].append((w, e))
            adjacent[w].append(((x,y), e))

    def visit(left, chosen):
        if not left:
            yield frozenset(chosen)
            return
        v = min(left)
        for w, e in adjacent[v]:
            if w in left:
                yield from visit(left - {v, w}, chosen + (e,))

    return tuple(visit(set(SITES), ()))


def plaquettes(m):
    count = 0
    for x, y in SITES:
        count += (edge(x,y,0) in m and edge(x,y+1,0) in m)
        count += (edge(x,y,1) in m and edge(x+1,y,1) in m)
    adjacent = sum(edge(x+t*d, y+t*(1-d), d) in m
                   for x,y,d in m for t in (-1,1))
    require(2*count == adjacent, "plaquette multiplicity")
    return count


def crossing(x, y, d, mutation=""):
    # White sites have even parity. Right endpoint of the crossed bond.
    right = x+1, y+d
    sign = 1 if sum(right) % 2 == 0 else -1
    if mutation == "north" and d:
        sign = -sign
    return edge(x+1-d, y+d, 1-d), sign


def step4(m, x, y, d, mutation=""):
    e, sign = crossing(x, y, d, mutation)
    return sign * (4*int(e in m) - 1)


def path4(m, i, j, reverse):
    # Integrate on the cover. The word reverse swaps the order of the two axes.
    here = [0, 0]
    total = 0
    for d in ((1,0) if reverse else (0,1)):
        target = (i,j)[d]
        direction = 1 if target >= 0 else -1
        while here[d] != target:
            if direction == -1:
                here[d] -= 1
            total += direction * step4(m, *here, d)
            if direction == 1:
                here[d] += 1
    return total


def check_heights(ms, mutation=""):
    require(len(set(ms)) == len(ms) == 272, "matching enumeration")
    table = Counter()
    reflection = Counter()
    for m in ms:
        p = plaquettes(m)
        table[p] += 1
        for x, y in SITES:
            a = (step4(m,x,y,0,mutation)+step4(m,x+1,y,1,mutation)
                 -step4(m,x,y+1,0,mutation)-step4(m,x,y,1,mutation))
            require(a == 0, "dual circulation")
        total = F(0)
        for r in (1, 2):
            total += sum(w*step4(m, *key) for key, w in flow(r).items())
            direct = F(0)
            for i,j in product(range(1-2*r, 2*r), repeat=2):
                value = path4(m,i,j,False)
                require(value == path4(m,i,j,True), "path independence")
                direct += tent(2*r,i)*tent(2*r,j)*value
            require(total == direct, "telescoping block height")
        reflection[p, total] += 1
    for (p, x), count in reflection.items():
        require(count == reflection[p,-x], "reflection at fixed plaquette count")
    return sorted(table.items())


def times(a, b):
    # Ordinary series coefficients
    return [sum(a[i] * b[n-i] for i in range(n+1)) for n in range(len(a))]


def log_mgf(mom):
    # Independent recursion on raw moments using M'=K'M.
    coeff = [F(0)]
    for n in range(1, len(mom)):
        coeff.append(mom[n] - sum(comb(n-1, k-1)*coeff[k]*mom[n-k]
                                 for k in range(1,n)))
    return [v/factorial(i) for i, v in enumerate(coeff)]


def check_sources(ms, mutation=""):
    # Actual torus path, in units of one height, with both signs.
    bonds = [crossing(x,y,d) for x,y,d in
             ((0,0,0),(1,0,0),(2,0,1),(2,1,0),(3,1,1))]
    require(len({e for e,_ in bonds}) == len(bonds), "path distinctness")
    degree = 8
    trials = 0
    for activity in (F(9,10), F(1), F(10,9)):
        weights = [activity**plaquettes(m) for m in ms]
        z = sum(weights)
        prob = [w/z for w in weights]
        drops = [sum(s*(int(e in m)-F(1,4)) for e,s in bonds) for m in ms]
        mom = [sum(w*x**k for w,x in zip(prob,drops)) for k in range(degree+1)]
        expected = log_mgf(mom)
        require(expected[1] == 0 and expected[2] > 0, "centering and variance")
        # Reconstruct log E prod (1+J_e n_e) via joint occupation probabilities.
        delta = [F(0)]*(degree+1)
        for mask in range(1, 1 << len(bonds)):
            subset = [pair for i,pair in enumerate(bonds) if mask & (1 << i)]
            weight = sum(w for w,m in zip(prob,ms) if all(e in m for e,_ in subset))
            if not weight:
                continue
            term = [weight]+[F(0)]*degree
            for _, s in subset:
                slot = [F(0)]+[F(s**k, factorial(k)) for k in range(1,degree+1)]
                if mutation == "linear":
                    slot[2:] = [F(0)]*(degree-1)
                term = times(term, slot)
            delta = [u+v for u,v in zip(delta, term)]
        result = [F(0)]*(degree+1)
        result[1] = -sum(F(s,4) for _,s in bonds)
        power = [F(1)]+[F(0)]*degree
        for k in range(1, degree+1):
            power = times(power, delta)
            factor = F((-1)**(k-1), 1 if mutation == "log_weight" else k)
            result = [u+factor*v for u,v in zip(result, power)]
        if mutation == "gaussian_half":
            result[2] *= 2
        require(result == expected, "source coefficients")
        trials += degree
    return trials


def check_translation(mutation=""):
    # On Z/4 the exact projector onto aggregate frequency m uses i^(-m*t)/4.
    # Frequencies (1,2,1) have total 0, while the first two have sum 3.
    # Delta pairing with a character computes the projection without floats.
    unit = ((1,0), (0,1), (-1,0), (0,-1))
    def char(k):
        return unit[k % 4]

    def transform(f, group, freq):
        out = {}
        for x in f:
            real = imag = 0
            for t in range(4):
                y = tuple((xi+t*int(i in group)) % 4 for i,xi in enumerate(x))
                a,b = f[y]
                c,d = char(-freq*t)
                real += a*c-b*d
                imag += a*d+b*c
            out[x] = F(real,4), F(imag,4)
        return out

    for p in product(range(4), repeat=3):
        f = {x: char(sum(a*b for a,b in zip(p,x))) for x in product(range(4), repeat=3)}
        g = transform(f, (0,), p[0])
        g = transform(g, (0,1), p[0] if mutation == "one_leg" else p[0]+p[1])
        g = transform(g, (0,1,2), sum(p))
        require(f == g, "joint translation support")
        wrong = transform(f, (0,1), p[0]+p[1]+1)
        require(all(v == (0,0) for v in wrong.values()), "orthogonality")
    for p in ((2,0), (0,2)):
        shifted = tuple((j+2) % 4 for j in p)
        require(shifted != (0,0) and shifted == p[::-1], "oscillation corner")
    return 64


@lru_cache(None)
def trees(n):
    # Leaves are (). Each ordered internal vertex has arity >= 2.
    if n == 1:
        return ((),)
    def forests(left):
        if left == 0:
            yield ()
        for size in range(1, min(n-1,left)+1):
            for head in trees(size):
                for rest in forests(left-size):
                    yield (head,)+rest
    return tuple(forests(n))


@lru_cache(None)
def leaves(tree):
    return sum(map(leaves, tree)) if tree else 1


def branching(tree):
    return 0 if not tree else 1+sum(map(branching, tree))


def depth(tree):
    return 0 if not tree else 1+max(map(depth, tree))


def check_trees(mutation=""):
    cases = 0
    for q in range(2, 7):
        for tree in trees(q):
            # In the additional assignment, terminal branches are bare
            # source blocks at 0, possibly tied with their parent.
            for gaps in [None, *product((1,2), repeat=branching(tree))]:
                h = -max(1, depth(tree)-1) if gaps is None else -12
                steps = iter(gaps or ())
                ledger = []
                def walk(node, parent, stem):
                    m, s, a = leaves(node), len(node), node.count(())
                    if gaps is None:
                        k = 0 if s == a else parent+1
                    else:
                        k = parent+next(steps)
                    require(parent <= k <= 0, "ordered scales")
                    ledger.append((m,s,a,k,parent,stem))
                    for child in node:
                        if child:
                            walk(child,k,False)
                walk(tree,h,True)
                b = ledger[0][3]
                leafsum = sum(a*k for _,_,a,k,_,_ in ledger)
                lengths = sum(k-p for _,_,_,k,p,stem in ledger if not stem)
                cost = 3 if mutation == "branch_gain" else 4
                lhs = 3*((2-q)*h+leafsum-2*b)-cost*lengths
                sep = (2-q)*h + sum((2*(s-1)-a)*k for _,s,a,k,_,_ in ledger)
                rhs = check = 0
                for m,_,_,k,p,stem in ledger:
                    for _ in range(p+1,k+1):
                        stem_cost = 0 if mutation == "stem" else 2
                        rhs += 3*m-4-(stem_cost if stem else 0)
                        check += m-2
                require(lhs == rhs, "scale identity (10)")
                require(sep == check, "scale identity (15)")
                cases += 1
    return cases


def check_powers(mutation=""):
    # Affine-in-p upper bounds on each regime, checked at the first allowed
    # even p and by slope. m>=2 cancels before taking the multi-slot bound.
    gain = F(1) if mutation == "weak_gain" else F(4,3)
    rows = [(2,0,F(198,100),0), (4,0,F(99,100),0), (6,0,0,0),
            (2,1,F(99,100),0), (4,1,0,0), (2,2,0,2-gain)]
    for p,m,z,bonus in rows:
        upper = 2-F(49,100)*p-m-z+bonus
        require(upper <= -F(1+p,16), "proper-vertex slack")
        sep = 2-F(48,100)*p-m-z+max(0,m-2)+F(1,16)
        require(sep <= -F(1+p,16), "comparison slack")
    require(-F(49,100) < -F(1,16), "field slope")
    # Reciprocal exponents in Young's inequality for input 3/2.
    for rec_out, rec_kernel in ((0,F(1,3)), (F(1,3),F(2,3)), (F(2,3),1)):
        require(1+rec_out == F(2,3)+rec_kernel, "Young exponents")
        require(2*rec_out+2*(1-rec_kernel) == gain, "transport power")
    # All deltas in (0,1] are covered by the worst boundary values.
    for q in range(3, 257):
        ratio = F(1,8*q)
        require((2*q+1)*ratio <= F(1,2), "separated power")
        require(-1+F(q-2,4*q) <= -F(3,4), "collision power")
        # Worst spread/root exceptions imply c*l/q^2 for a fixed c.
        require(ratio/(4*q) >= F(1,32*q*q), "root exception")
    return len(rows)


def check_variance(mutation=""):
    for s in (1,2):
        j = 3-s
        sign = (-1)**j
        if mutation == "parallel":
            sign = (-1)**s
        for x,y in product(range(-6,7), repeat=2):
            if not (x or y):
                continue
            r2 = x*x+y*y
            re = F(x*x-y*y, r2**2)
            coord = (x,y)[s-1]
            derivative = F(r2-2*coord**2, r2**2)
            require(-sign*re == derivative, "log Hessian sign")
            parity = (-1)**((x+y) % 2)
            require(parity*(-1)**((x,y)[j-1] % 2) == (-1)**(coord % 2),
                    "staggered sign")
    return 336


def main():
    print("PC-12302 | exact finite checks | integer and rational arithmetic")
    print("PASS tent flows: %d face tests" % check_flows())
    ms = matchings()
    hist = check_heights(ms)
    print("PASS 4x4 torus: %d matchings, (P,count) = %s" % (len(ms), hist))
    print("PASS centering, contact terms and cumulants: %d coefficients" % check_sources(ms))
    print("PASS nested common-translation projectors: %d characters" % check_translation())
    print("PASS scale identities (10), (15): %d ordered scale trees" % check_trees())
    print("PASS branch power counting: %d regimes and Young exponents" % check_powers())
    print("PASS variance signs and Hessians: %d cases" % check_variance())
    controls = [
        ("incoming", check_flows, "flow divergence"),
        ("north", lambda m: check_heights(ms,m), "dual circulation"),
        ("linear", lambda m: check_sources(ms,m), "source coefficients"),
        ("log_weight", lambda m: check_sources(ms,m), "source coefficients"),
        ("gaussian_half", lambda m: check_sources(ms,m), "source coefficients"),
        ("one_leg", check_translation, "joint translation support"),
        ("branch_gain", check_trees, "scale identity (10)"),
        ("stem", check_trees, "scale identity (10)"),
        ("weak_gain", check_powers, "proper-vertex slack"),
        ("parallel", check_variance, "log Hessian sign"),
    ]
    for name, trial, expected in controls:
        try:
            trial(name)
        except Failure as exc:
            require(str(exc) == expected, "unintended negative-control failure")
            print("REJECT %s (%s)" % (name, exc))
        else:
            raise Failure("mutation survived: " + name)
    print("PASS all checks and %d negative controls" % len(controls))
    print("Scope: finite checks only. The infinite-volume estimates require analytic review.")


if __name__ == "__main__":
    main()


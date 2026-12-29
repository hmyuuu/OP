"""PC-11612. Finite exact audits of the proof, standard library only.

Run with python3 -I -B verify_all.py. All probabilities are rational. State
vectors have integer entries and a shared implicit square-root denominator.
"""
from collections import Counter, defaultdict
from fractions import Fraction as F
from functools import lru_cache
from itertools import combinations, permutations, product
from math import isqrt


def check(ok, name):
    if not ok:
        raise AssertionError(name)


def rejected(reason, test):
    try:
        test()
    except AssertionError as exc:
        if str(exc) != reason:
            raise
    else:
        raise AssertionError("negative control survived: " + reason)
    print("REJECTED |", reason)


def mean(xs):
    xs = tuple(xs)
    return sum(xs, F()) / len(xs)


def worlds(sizes):
    """A matching is its own partner map on left and right vertices."""
    choices = []
    offset = 0
    for n in sizes:
        options = []
        for perm in permutations(range(n)):
            left = tuple(offset + n + y for y in perm)
            right = tuple(offset + perm.index(y) for y in range(n))
            options.append(left + right)
        choices.append(options)
        offset += 2*n
    return tuple(sum(pieces, ()) for pieces in product(*choices))


def changed(w, z):
    return frozenset(i for i, mate in enumerate(w) if mate != z[i])


def switch(w, a, b, stale=False):
    """Swap partners at two same-side vertices, repairing both directions."""
    r = list(w)
    r[a], r[b] = w[b], w[a]
    if not stale:
        r[w[a]], r[w[b]] = b, a
    return tuple(r)


def check_exchange(w, a, b, z):
    check(all(z[z[v]] == v for v in range(len(w))), "stale inverse after swap")
    check(changed(w, z) == {a, b, w[a], w[b]}, "missing changed endpoint")


def density_cap(dmass, umass, delta):
    # D[H] <= U[H]^(1-delta), avoiding logarithms and rounded powers.
    return dmass**delta.denominator <= umass**(delta.denominator-delta.numerator)


def coupling(nu, mu, independent=False):
    common = {x: min(nu[x], mu[x]) for x in nu}
    tv = 1-sum(common.values())
    joint = {}
    for x in nu:
        for y in nu:
            z = common[x] if x == y else F()
            if tv:
                z += (nu[x]-common[x])*(mu[y]-common[y])/tv
            if independent:
                z = nu[x]*mu[y]
            joint[x, y] = z
    check(min(joint.values()) >= 0, "negative coupling")
    check(all(sum(joint[x, y] for y in nu) == nu[x] for x in nu), "row law")
    check(all(sum(joint[x, y] for x in nu) == mu[y] for y in nu), "column law")
    check(sum(q for (x, y), q in joint.items() if x != y) == tv,
          "nonmaximal coupling")
    return joint, tv


def psd(a):
    """Exact symmetric elimination, including the singular constant mode."""
    for i in range(len(a)):
        d = a[i][i]
        check(d >= 0, "Poincare form has a negative direction")
        if d == 0:
            check(not any(a[i][i:]), "Poincare form has a negative direction")
        else:
            for j in range(i+1, len(a)):
                for k in range(i+1, len(a)):
                    a[j][k] -= a[j][i]*a[i][k]/d


def poincare(fiber, neighbors, wrong=False):
    """Matrix of |fiber| times (Dirichlet bound - variance), all functions."""
    size = len(fiber)
    pos = {w: i for i, w in enumerate(fiber)}
    a = [[F(1, size) - (i == j) for j in range(size)] for i in range(size)]
    for w, i in pos.items():
        for z, weight in neighbors[w]:
            j = pos[z]
            lam = weight**2 if wrong else weight
            a[i][i] += lam
            a[j][j] += lam
            a[i][j] -= lam
            a[j][i] -= lam
    psd(a)


# Three layers, two parallel slots in layer one. Basis (mode, x) has size
# 8 x 8. Routing is coherent. Query in a phase-kickback answer eigenstate.
BASIS = tuple(product(range(8), repeat=2))
SIGNS = tuple(tuple((-1)**(bin(m & k).count("1")) for m in range(8))
              for k in range(8))
DEN = tuple(64*8**i for i in range(4))
Q = 3*4
SCALES = (1, 2, 4, 8)
EMPTY = ((frozenset(), frozenset()), (frozenset(),), (frozenset(),))


def walsh(vec):
    return tuple(sum(row[m]*vec[8*m+x] for m in range(8))
                 for row in SIGNS for x in range(8))


def norm2(vec):
    return sum(a*a for a in vec)


def dist2(u, v, layer):
    return F(sum((a-b)**2 for a, b in zip(u, v)), DEN[layer])


def sqrt_down(t):
    """Rational lower endpoint within 2^-80 of the square root."""
    t = F(t)
    return F(isqrt((t.numerator << 160)//t.denominator), 1 << 80)


def gradient_lower(a, b):
    # Lower bound on the positive difference of square roots, squared.
    if a <= b:
        return F()
    return max(F(), a+b-2*(sqrt_down(a*b)+F(1, 1 << 80)))


def moment_test(a, g):
    # p=8. a=f^2, g <= G_f^2. Compare eighth powers using a lower
    # enclosure of the RHS of the squared-norm recursion in Section 4.
    rhs = mean(a)+64*sqrt_down(sqrt_down(mean(x**4 for x in g)))
    check(mean(x**4 for x in a) <= rhs**4, "dyadic moment inequality")


class Case:
    def __init__(self, name, sizes, density, raw_weight, variant):
        self.name, self.delta = name, density
        self.space = worlds(sizes)
        self.labels = tuple(x for n in sizes for _ in range(2) for x in range(n))
        self.left = []
        offset = 0
        for n in sizes:
            self.left.append(tuple(range(offset, offset+n)))
            offset += 2*n
        self.mass = {w: raw_weight(w) for w in self.space}
        total = sum(self.mass.values())
        self.mass = {w: F(v, total) for w, v in self.mass.items()}
        self.routes = (
            tuple((m if variant == 0 or m >= 5 else 6, x) for m, x in BASIS),
            tuple((x if m == 0 else 4,) for m, x in BASIS),
            tuple((x if variant == 0 or m >= 4 else 1,) for m, x in BASIS))
        self.initial = tuple((-1)**self.labels[m] for m, x in BASIS)
        self.nodes = set()
        self.seen_sides = set()
        self.gradients = self.masked = self.active_hits = 0

    def cylinders(self, delta):
        count = 0
        for side in (0, 1):
            vertices = [v+side*len(block) for block in self.left for v in block]
            for flags in product((0, 1), repeat=len(vertices)):
                freq, mass = Counter(), Counter()
                for w in self.space:
                    key = tuple(w[v] for v, take in zip(vertices, flags) if take)
                    freq[key] += 1
                    mass[key] += self.mass[w]
                check(len(set(freq.values())) == 1, "unequal uniform atom sizes")
                for atom in freq:
                    check(density_cap(mass[atom], F(1, len(freq)), delta),
                          "density cap violated")
                    count += 1
        return count

    @lru_cache(None)
    def circuit(self, w, masks=EMPTY):
        states = [self.initial]
        for i, routes in enumerate(self.routes):
            phase = tuple((-1)**sum(self.labels[w[v]] for s, v in enumerate(row)
                                    if v not in masks[i][s]) for row in routes)
            out = walsh(tuple(a*b for a, b in zip(states[-1], phase)))
            check(norm2(out) == DEN[i+1], "unitarity")
            states.append(out)
        return tuple(states)

    @lru_cache(None)
    def weights(self, w, masks=EMPTY):
        answer = {}
        for i, routes in enumerate(self.routes):
            state = self.circuit(w, masks)[i]
            for s in range(len(routes[0])):
                for v in range(8):
                    answer[i, s, v] = F(sum(a*a for row, a in zip(routes, state)
                                             if row[s] == v), DEN[i])
        return answer

    def hit(self, state, i, sets):
        return F(sum(a*a for row, a in zip(self.routes[i], state)
                     if any(v in sets[s] for s, v in enumerate(row))), DEN[i])

    @lru_cache(None)
    def info(self, history):
        fiber = tuple(w for w in self.space if all(w[a] == b for a, b in history))
        free = frozenset(range(8)).difference(v for edge in history for v in edge)
        mass = sum(self.mass[w] for w in fiber)
        check(mass > 0, "unreachable tree node")
        means = {key: sum(self.mass[w]*self.weights(w)[key] for w in fiber)/mass
                 for key in self.weights(fiber[0]) if key[2] in free}
        return fiber, free, mass, means

    @lru_cache(None)
    def step(self, h, v):
        fiber, free, mass, _ = self.info(h)
        check(v in free, "re-exposed vertex")
        self.nodes.add(h)
        self.seen_sides.add(any(v in block for block in self.left))
        choices = sorted({w[v] for w in fiber})
        nu = {x: F(1, len(choices)) for x in choices}
        mu = {x: sum(self.mass[w] for w in fiber if w[v] == x)/mass for x in choices}
        joint, tv = coupling(nu, mu)
        for x in choices:
            for y in choices:
                src = [w for w in fiber if w[v] == x]
                dst = [w for w in fiber if w[v] == y]
                check({switch(w, x, y) for w in src} == set(dst), "fiber bijection")
        return nu, mu, joint, tv

    def advance(self, h, w, k):
        _, free, _, means = self.info(h)
        heavy = sorted(v for (_, _, v), val in means.items() if 2*k*val > 1)
        if not free or (not heavy and k < 8):
            yield h, w, F(1)
            return
        v = heavy[0] if k < 8 else min(free)
        nu, _, joint, _ = self.step(h, v)
        x = w[v]
        for y in nu:
            prob = joint[x, y]/nu[x]
            if prob:
                z = switch(w, x, y)
                if x != y:
                    check_exchange(w, x, y, z)
                    check(changed(w, z) <= free, "damaged prefix")
                for tail, end, q in self.advance(h+((v, y),), z, k):
                    yield tail, end, q*prob

    def paths(self):
        paths = {((), (w,)): F(1, len(self.space)) for w in self.space}
        counts = []
        for k in SCALES:
            nxt, live = Counter(), Counter()
            edits = steps = tv2 = F()
            for (hs, ws), prob in paths.items():
                h = hs[-1] if hs else ()
                check(all(k*m <= 1 for m in self.info(h)[3].values()),
                      "unresolved heavy address")
                for tail, end, q in self.advance(h, ws[-1], k):
                    weight = prob*q
                    nxt[hs+(tail,), ws+(end,)] += weight
                    live[tail, end] += weight
                    edits += weight*len(changed(ws[-1], end))
                    steps += weight*len(tail)
                    ratio = F(1)
                    for i, (a, y) in enumerate(tail):
                        nu, mu, _, tv = self.step(tail[:i], a)
                        ratio *= mu[y]/nu[y]
                        tv2 += weight*tv**2
                    f, _, m, _ = self.info(tail)
                    check(ratio == m*len(self.space)/len(f), "stopped likelihood")
            check(sum(nxt.values()) == 1, "lost probability")
            for tail in {h for h, _ in live}:
                f, _, m, _ = self.info(tail)
                check(all(live[tail, z] == m/len(f) for z in f), "live completion law")
            eps = len(SCALES)*self.delta
            check(steps <= 2*Q*k and 2*tv2 <= eps*steps, "stopped budget")
            check(edits**2 <= 36*Q**2*k**2*eps, "stage edits")
            counts.append((len({h for h, _ in live}), edits))
            paths = nxt
        for w in self.space:
            check(sum(q for (_, ws), q in paths.items() if ws[-1] == w) == self.mass[w],
                  "final law")
        return paths, counts

    @lru_cache(None)
    def edges(self, h):
        fiber, free, _, _ = self.info(h)
        neighbors = {w: [] for w in fiber}
        for w in fiber:
            incidence = Counter()
            for block in self.left:
                avail = sorted(free.intersection(block))
                for a, b in combinations(avail, 2):
                    z = switch(w, a, b)
                    check_exchange(w, a, b, z)
                    lam = F(1, len(avail))
                    neighbors[w].append((z, lam))
                    for v in changed(w, z):
                        incidence[v] += lam
            check(all(incidence[v] <= 1 for v in free), "transposition incidence")
        poincare(fiber, neighbors)
        return neighbors

    @lru_cache(None)
    def masked_circuit(self, h, k, omit=False):
        fiber, free, _, means = self.info(h)
        masks = EMPTY
        active = []
        for i in range(3):
            sets = []
            for s in range(len(EMPTY[i])):
                bad = set()
                for v in sorted(free):
                    key = i, s, v
                    u = mean(self.weights(w, masks)[key] for w in fiber)
                    if k*u > 4 and not omit:
                        check(4*means[key] <= u, "mask comparison")
                        bad.add(v)
                        self.masked += 1
                    else:
                        check(k*u <= 4, "active mean exceeds threshold")
                        active.append(key)
                sets.append(frozenset(bad))
            masks = masks[:i]+(tuple(sets),)+masks[i+1:]
        neighbors = self.edges(h)
        moments = defaultdict(list)
        for w in fiber:
            weights = self.weights(w, masks)
            for key in active:
                prev = max((weights[t] for t in active if t[0] < key[0]), default=F())
                # (sqrt(a)-sqrt(b))_+^2 <= (a-b)_+ gives a stronger test.
                upper = sum(lam*max(F(), weights[key]-self.weights(z, masks)[key])
                            for z, lam in neighbors[w])
                check(upper <= 144*Q**4*prev, "backward gradient bound")
                self.gradients += int(upper > 0)
                lower = sum(lam*gradient_lower(weights[key], self.weights(z, masks)[key])
                            for z, lam in neighbors[w])
                moments[key].append((weights[key], lower))
        for pairs in moments.values():
            moment_test(*zip(*pairs))
        return masks

    def audit(self):
        atoms = self.cylinders(self.delta)
        paths, counts = self.paths()
        averages = defaultdict(F)
        joint = Counter()
        edited = Counter()
        for (hs, ws), prob in paths.items():
            z = ws[-1]
            final = self.circuit(z)
            for j, k in enumerate(SCALES):
                h = hs[j-1] if j else ()
                joint[j, h, z] += prob
                w, nxt = ws[j:j+2]
                masks = self.masked_circuit(h, k)
                delta = changed(w, nxt)
                edited[j] += prob*len(delta)
                check(delta <= self.info(h)[1], "changed fixed address")
                psi, phi = self.circuit(w), self.circuit(w, masks)
                for i in range(3):
                    group = (delta,)*len(masks[i])
                    act = tuple(delta-s for s in masks[i])
                    b = self.hit(psi[i], i, group)
                    c = self.hit(phi[i], i, masks[i])
                    a = self.hit(phi[i], i, act)
                    d = dist2(psi[i], phi[i], i)
                    e = dist2(psi[i], final[i], i)
                    r2 = max((val for (l, s, v), val in self.weights(w, masks).items()
                              if l <= i and v in self.info(h)[1] and v not in masks[l][s]),
                             default=F())
                    check(a <= Q*len(delta)*r2, "realized maximum")
                    averages[j, i, "r8"] += prob*r2**4
                    self.active_hits += int(a > 0)
                    check(b <= 3*(d+c+a), "masked and active split")
                    for name, value in zip("bcade", (b, c, a, d, e)):
                        averages[j, i, name] += prob*value
                averages[j, 3, "e"] += prob*dist2(psi[3], final[3], 3)
        for j, h in {(j, h) for j, h, _ in joint}:
            for z in self.info(h)[0]:
                check(joint[j, h, z] == self.mass[z], "conditional terminal law")
        for j in range(4):
            for i in range(4):
                # Squared hybrid inequalities, using Cauchy on the sums.
                e_sum = sum(averages[t, l, "b"] for t in range(j, 4) for l in range(i))
                check(averages[j, i, "e"] <= 4*(4-j)*i*e_sum, "stage hybrid")
                if i < 3:
                    # Fourth power of E[active hit] in Holder at p=8 and M=8.
                    check(averages[j, i, "a"]**4 <=
                          Q**4*averages[j, i, "r8"]*8*edited[j]**3,
                          "correlated Holder estimate")
                    c_sum = sum(averages[j, l, "c"] for l in range(i))
                    h2 = averages[j, i, "d"]
                    check(h2 <= 4*i*c_sum, "mask hybrid")
                    check(averages[j, i, "c"] <= 8*len(EMPTY[i])*(h2+averages[j, i, "e"]),
                          "conditional masking cost")
        # Measure in the final basis, taking the optimal diagonal effect.
        tv = sum(abs(sum((self.mass[w]-F(1, len(self.space))) *
                         self.circuit(w)[3][i]**2 for w in self.space))
                 for i in range(64))/(2*DEN[3])
        check(tv**2 <= 4*averages[0, 3, "e"], "acceptance comparison")
        print(self.name, "| atoms", atoms, "| paths", len(paths),
              "| Poincare fibers", len({h for _, h, _ in joint}))
        print("  prefix counts", ",".join(str(n) for n, _ in counts),
              "| expected edits", ",".join(str(e) for _, e in counts))
        print("  masks", self.masked, "| positive gradients", self.gradients,
              "| active hits", self.active_hits, "| diagonal advantage", tv)
        return tv


def scalar_audit():
    # Check the dyadic moment recursion and the fourth-power version of
    # the Holder simplification at boundaries of the size parameters.
    count = 0
    for m in (2, 4, 6, 8, 10, 30, 32, 34, 128, 1024, 2**40, 2**80+2):
        for q in (1, 2, 3, 7, 16, 129, 1024):
            p = 4
            while 2**p < m*q:
                p *= 2
            L = 1+(m-1).bit_length()
            check(sum(4**i for i in range(2, p.bit_length())) <= 2*p*p,
                  "moment sum")
            check(4+24*p*q*q <= 32*p*q*q, "amplitude induction")
            check((10*q*L-2)**2 >= 16*q*(1+L)**2, "layer coefficient")
            # For eps >= M^-2, (M/eps^(1/2))^(1/p) <= 4.
            check(m*m <= 4**p and 4**2*6 <= 10**2, "Holder constant")
            count += 1
    print("Coefficient and dyadic checks |", count, "parameter pairs")
    # A nonvacuous size example in the middle regime, using no large vectors.
    n, d, t, delta = 2**1024, 3, 6, F(1, 2**1024)
    m, q = 2*n, d*t
    L, p = 1+(m-1).bit_length(), 4
    while 2**p < m*q:
        p *= 2
    eps = L*delta
    rhs4 = (40*L*d*q*(32*p*q**2)**d*(1+10*q*L)**(d-1))**4*eps
    check(F(1, m*m) < eps < 1 < n*eps, "middle regime")
    check(rhs4 < F(1, 2**(4*64)), "nonvacuous bound")
    print("N=2^1024, d=3, T=6, delta=2^-1024 | bound (2) below 2^-64")


def main():
    print("PC-11612 | exact finite checks")
    scalar_audit()
    parity = Case("S4 parity", (4,), F(1, 2),
                  lambda w: int(len({(i+w[i]) % 2 for i in range(4)}) == 1), 0)
    tilted = Case("S4 tilt", (4,), F(1, 2),
                  lambda w: 2 + int(w[0] == 4) + 2*int(w[2] == 5), 1)
    pair = Case("S2 x S2", (2, 2), F(1, 2),
                lambda w: 3 if (w[0] == 2) == (w[4] == 6) else 1, 0)
    mild = Case("S4 small tilt", (4,), F(1, 128),
                lambda w: 128+int(parity.mass[w] > 0), 0)
    gaps = [case.audit() for case in (parity, tilted, pair, mild)]
    check(gaps[-1] > 0, "small-density measurement gap needed")
    check(any(gaps), "nonzero measurement gap needed")
    check(parity.masked > 0 and tilted.active_hits > 0, "missing projection cases")
    check(tilted.seen_sides == {True, False}, "both exposure directions needed")
    check(sum(c.gradients for c in (parity, tilted, pair)) > 0, "flat gradient tests")
    key = (1, 0, 4)
    u = mean(parity.weights(w)[key] for w in parity.space)
    d = sum(parity.mass[w]*parity.weights(w)[key] for w in parity.space)
    check((u, d) == (F(17, 24), F(1, 8)), "mask witness")
    print("Mask witness | uniform", u, "| dense", d, "| threshold 1/2")
    w = parity.space[0]
    z = switch(w, 0, 1)
    fair = {0: F(1, 2), 1: F(1, 2)}
    rejected("density cap violated", lambda: pair.cylinders(F(0)))
    rejected("nonmaximal coupling", lambda: coupling(fair, fair, True))
    rejected("stale inverse after swap",
             lambda: check_exchange(w, 0, 1, switch(w, 0, 1, True)))
    rejected("missing changed endpoint",
             lambda: check(changed(w, z) == {0, 1}, "missing changed endpoint"))
    rejected("Poincare form has a negative direction",
             lambda: poincare(parity.space, parity.edges(()), True))
    rejected("active mean exceeds threshold",
             lambda: parity.masked_circuit((), 8, True))
    print("PASS | all positive checks and 6 expected rejections")


if __name__ == "__main__":
    main()

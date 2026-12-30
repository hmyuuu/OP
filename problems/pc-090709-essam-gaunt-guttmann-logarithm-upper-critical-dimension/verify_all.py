"""Finite exact checks for PC-90709. No I/O other than stdout."""
from fractions import Fraction as F
from itertools import product
from math import prod
from functools import lru_cache


class Violation(Exception):
    pass


def check(condition, name):
    if not condition:
        raise Violation(name)


def negative(name, expected, test):
    try:
        test()
    except Violation as error:
        check(str(error) == expected, "unexpected rejection of " + name)
        print("REJECT", name, "|", expected)
    else:
        raise Violation("mutation survived: " + name)


# z lies just above the root node. Leaf -1 is the unweighted terminal y.
def graft(tree, new):
    yield (tree, new)
    if isinstance(tree, tuple):
        left, right = tree
        for branch in graft(left, new):
            yield (branch, right)
        for branch in graft(right, new):
            yield (left, branch)


@lru_cache(None)
def trees(k):
    if not k:
        return (-1,)
    return tuple(node for t in trees(k - 1) for node in graft(t, k - 1))


def row_list(t):
    """Independent list by recording the paths from marks to the top."""
    edges = {}
    extra = []

    def walk(node, path):
        if isinstance(node, tuple):
            for i, sub in enumerate(node):
                walk(sub, path + (i,))
        elif node != -1:
            bit = 1 << node
            extra.append(bit)
            for j in range(len(path) + 1):
                key = path[:j]
                edges[key] = edges.get(key, 0) | bit

    walk(t, ())
    return list(edges.values()) + extra


def paint(t):
    # Return mark set, deficient colour (or None), and the three row lists.
    if t == -1:
        return 0, None, [[], [], []]
    if isinstance(t, int):
        return 1 << t, 0, [[], [1 << t], [1 << t]]
    l, a, first = paint(t[0])
    r, b, second = paint(t[1])
    if a is not None and a == b:
        j = (b + 1) % 3
        second[b], second[j] = second[j], second[b]
        b = j
    rows = [x + y for x, y in zip(first, second)]
    rows[b if a is None else a].append(l | r)
    return l | r, None if a is None else b, rows


def unimodular(rows, k):
    # Fraction-free Bareiss elimination with pivoting.
    if len(rows) != k:
        return False
    a = [[(m >> j) & 1 for j in range(k)] for m in rows]
    prev = 1
    for j in range(k - 1):
        pivot = next((i for i in range(j, k) if a[i][j]), None)
        if pivot is None:
            return False
        a[pivot], a[j] = a[j], a[pivot]
        for i in range(j + 1, k):
            for h in range(j + 1, k):
                num = a[i][h] * a[j][j] - a[i][j] * a[j][h]
                check(num % prev == 0, "determinant division")
                a[i][h] = num // prev
        prev = a[j][j]
    return abs(a[-1][-1]) == 1


def certificate(t, k, mutation=""):
    mask, missing, groups = paint(t)
    check(missing is None and mask == (1 << k) - 1, "mark coverage")
    if mutation == "drop":
        groups[0].pop()
    if mutation == "swap":
        # Keep multiplicities intact while making the first basis singular.
        for an in groups[0]:
            if an in groups[1]:
                i = groups[0].index(an)
                j = groups[1].index(an)
                groups[0][1-i], groups[1][j] = groups[1][j], groups[0][1-i]
                break
    check(sorted(sum(groups, [])) == sorted(row_list(t)), "row multiset")
    check(all(unimodular(g, k) for g in groups), "three unimodular bases")


def tree_checks():
    counts = []
    for k in range(1, 7):
        collection = trees(k)
        check(len(set(collection)) == len(collection) == prod(range(1, 2*k, 2)),
              "tree count")
        for tree in collection:
            certificate(tree, k)
        counts.append(len(collection))
    print("PASS labelled trees by order", counts, "| bases", 3*sum(counts))


# Fourier check on (Z/2Z)^3. All transforms have integer entries.
seeds = ((4, 1, 1, 0, 2, 0, 0, 1), (0, 1, 3, 2, 1, 4, 2, 0))


def xor_diagrams(seed, mutation=""):
    size = len(seed)
    group = range(size)
    kernel = [sum(seed[x] * seed[x ^ z] for x in group) for z in group]
    hat = [sum(kernel[x] * (-1)**(bin(x & f).count("1")) for x in group)
           for f in group]
    check(min(hat) >= 0, "spectrum")
    tri = sum(kernel[x]*kernel[y]*kernel[x ^ y] for x in group for y in group)
    check(sum(v**3 for v in hat) == tri*size, "triangle normalization")

    @lru_cache(None)
    def message(t, u):
        if t == -1:
            return 1
        if isinstance(t, int):
            return sum(kernel[u ^ v]*kernel[v] for v in group)
        return sum(kernel[u ^ v]*message(t[0], v)*message(t[1], v) for v in group)

    number = 0
    for k in range(1, 4):
        for t in trees(k):
            rows = row_list(t)
            if mutation == "edge":
                rows.pop()
            total = 0
            for theta in product(group, repeat=k):
                sums = [0]
                for f in theta:
                    sums += [x ^ f for x in sums]
                total += prod(hat[sums[m]] for m in rows)
            check(total == size**k * message(t, 0), "spatial Fourier identity")
            check(message(t, 0) <= tri**k, "diagram bound")
            number += 1
    return number


def members(mask):
    while mask:
        bit = mask & -mask
        yield bit.bit_length() - 1
        mask -= bit


def bits(mask):
    return bin(mask).count("1")


class Model:
    """A finite lattice subgraph. All probabilities use integer configuration weights."""
    def __init__(self, coordinates, numerator, denominator):
        self.sites = coordinates
        self.v = range(len(coordinates))
        self.edges = [(x, y) for x in self.v for y in range(x)
                      if sum(abs(i-j) for i, j in zip(coordinates[x], coordinates[y])) == 1]
        self.all = (1 << len(coordinates)) - 1
        self.p = F(numerator, denominator)
        self.den = denominator**len(self.edges)
        self.adj = [0 for _ in self.v]
        for u, v in self.edges:
            self.adj[u] |= 1 << v
            self.adj[v] |= 1 << u
        self.configs = []
        for mask in range(1 << len(self.edges)):
            op = bits(mask)
            wt = numerator**op * (denominator-numerator)**(len(self.edges)-op)
            score = op/self.p - (len(self.edges)-op)/(1-self.p)
            self.configs.append((mask, wt, score, self.components(mask, 0)))
        check(sum(c[1] for c in self.configs) == self.den, "total probability")
        self.t = [[F(sum(w for _, w, _, cs in self.configs if cs[i] & (1 << j)), self.den)
                   for j in self.v] for i in self.v]
        self.chi = list(map(sum, self.t))
        self.q = sum(x*x for x in self.chi)
        self.law = {}
        for _, w, _, cs in self.configs:
            for h in set(cs):
                self.law[h] = self.law.get(h, 0) + w
        self.off = {}

    def components(self, mask, deleted):
        result = [(1 << i) & ~deleted for i in self.v]
        for j in members(mask):
            x, y = self.edges[j]
            if result[x] and result[y]:
                both = result[x] | result[y]
                for i in members(both):
                    result[i] = both
        return result

    def pressure(self, h, mutation=""):
        if h not in self.off:
            mass = [0 for _ in self.v]
            for m, w, _, _ in self.configs:
                for z, cs in enumerate(self.components(m, h)):
                    mass[z] += w*bits(cs)
            self.off[h] = [F(m, self.den) for m in mass]
        off = self.chi if mutation == "full" else self.off[h]
        base = 0 if mutation == "omit" else 1
        return {z: base+self.p*sum(off[w] for w in members(self.adj[z] & ~h))
                for z in members(h)}

    def exits(self, mutation=""):
        # Test (8) even on sets that cannot be clusters.
        for h in range(1, self.all+1):
            a = self.pressure(h, mutation)
            for u in members(h):
                check(self.chi[u] <= sum(self.t[u][z]*az for z, az in a.items()),
                      "last exit")
        moments = [F(0) for _ in range(5)]
        for h, weight in self.law.items():
            for z, az in self.pressure(h, mutation).items():
                potential = sum(self.t[z][u] for u in members(h))
                for k in range(5):
                    moments[k] += F(weight*bits(h), self.den)*az*potential**k
        deriv = sum(w*sc*sum(map(bits, cs)) for _, w, sc, cs in self.configs)/self.den
        factor = self.p if mutation == "pivotal" else self.p*(1-self.p)
        check(moments[0] == sum(self.chi)+factor*deriv, "closed pivotal identity")
        check(self.q <= moments[1], "pressure domination")
        for k in range(2, 5):
            check(moments[1]**k <= moments[0]**(k-1)*moments[k], "weighted Holder")
        return moments

    def tree_domination(self, moments):
        # Before Fourier majorization, sum each finite tree with its actual T edges.
        # At an internal node we multiply the two independent subtree sums.
        t = self.t
        h = [1 + sum(self.chi[w] for w in members(nb)) for nb in self.adj]
        check(sum(x*x for x in h) <= 13**2*self.q, "translation norm")

        @lru_cache(None)
        def message(tree, z, u):
            if tree == -1:
                return self.chi[u]
            if isinstance(tree, int):
                return sum(t[u][v]*t[z][v] for v in self.v)
            return sum(t[u][v]*message(tree[0], z, v)*message(tree[1], z, v)
                       for v in self.v)
        # A constant on the difference set dominated by an autocorrelation
        # of the sites (integer overlap at least one on every site difference).
        kernel = {}
        for x in self.sites:
            for y in self.sites:
                d = tuple(a-b for a, b in zip(x, y))
                kernel[d] = kernel.get(d, 0) + 1
        tri = sum(v*w*kernel.get(tuple(a-b for a, b in zip(x, y)), 0)
                  for x, v in kernel.items() for y, w in kernel.items())
        for k in range(1, 4):
            bound = F(0)
            for tree in trees(k):
                term = sum(h[z]*message(tree, z, z) for z in self.v)
                check(term <= 13*self.q*tri**k, "one tree translation bound")
                bound += term
            check(moments[k] <= bound, "tree union domination")

    def local(self, mutation=""):
        # Check the local splitting bound on all nonempty subsets and every root.
        cases = 0
        for e in range(1, self.all+1):
            laws = [[0]*(bits(e)+1) for _ in self.v]
            maximum = [0]*(bits(e)+1)
            for _, wt, _, cs in self.configs:
                ns = [bits(c & e) for c in cs]
                maximum[max(ns)] += wt
                for y in self.v:
                    laws[y][ns[y]] += wt
            d2 = sum(self.t[x][y] for x in members(e) for y in members(e))
            for law in laws:
                one = sum(i*w for i, w in enumerate(law))
                two = sum(i*i*w for i, w in enumerate(law))
                check(two**2 <= 250**2*d2*one**2, "local moment")
                for j in range(1, bits(e)//3+1):
                    level = j if mutation == "threshold" else 3*j
                    check(self.den*sum(law[level:]) <= sum(law[j:])*sum(maximum[j:]),
                          "rooted disjoint split")
                    cases += 1
        return cases

    def exploration(self, mutation=""):
        # The full-configuration derivative and the stopped score are different sums.
        count = 0
        for start in self.v:
            for n in range(1, len(self.v)+1):
                mean = full = short = second = length = F(0)
                for mask, wt, score, cs in self.configs:
                    found = 1 << start
                    seen = 0
                    while bits(found) < n:
                        for i, (x, y) in enumerate(self.edges):
                            if seen & (1 << i):
                                continue
                            if ((found >> x) ^ (found >> y)) & 1:
                                seen |= 1 << i
                                if mask & (1 << i):
                                    found |= (1 << x) | (1 << y)
                                break
                        else:
                            break
                    z = bits(found)
                    check(z == min(n, bits(cs[start])), "stopping size")
                    steps = bits(seen)
                    check(steps <= 12*z, "query budget")
                    value = F(bits(mask & seen), 1)/self.p
                    if mutation != "closed":
                        value -= F(bits(seen & ~mask), 1)/(1-self.p)
                    mean += wt*z
                    full += wt*z*score
                    short += wt*z*value
                    second += wt*value**2
                    length += wt*steps
                check(full == short, "stopped derivative")
                check(second*self.p*(1-self.p) == length, "score variance")
                check(short**2*self.p*(1-self.p) <= 12*n*mean**2, "log derivative")
                count += 1
        return count

    def pruning(self):
        # g(r) = (1+r)^(-1) on a line. Test every nonempty choice of retained sites.
        for h in range(1, self.all+1):
            subset = list(members(h))
            choice = h
            while choice:
                kept = list(members(choice))
                bound = max(sum(F(1, 1+abs(x-y)) for y in subset) for x in kept)
                for z in subset:
                    check(sum(F(1, 1+abs(z-y)) for y in kept) <= 2*bound,
                          "pruned potential")
                choice = (choice-1) & h


def shifted_box(mutation=""):
    # Exact one-dimensional realization of the averaged Fourier-positive envelope.
    # In a path the free connection probability is p**distance.
    for n in (1, 2, 3):
        p = F(2, 3)
        H = range(-8*n, 8*n+1)
        kernel = {}
        for x in H:
            for y in H:
                w = y-x
                kernel[w] = kernel.get(w, 0) + p**abs(w)
        divisor = len(H) if mutation == "all" else 8*n+1
        for w in kernel:
            kernel[w] /= divisor
            if abs(w) <= 4*n:
                check(kernel[w] >= p**abs(w), "translation majorant")
            check(kernel[w] <= 2*p**abs(w), "box upper comparison")
        tri = sum(a*b*kernel.get(x-y, 0)
                  for x, a in kernel.items() for y, b in kernel.items())
        whole = sum(p**(abs(x)+abs(y)+abs(x-y))
                    for x in kernel for y in kernel if x-y in kernel)
        check(tri <= 8*whole, "triangle enlargement")


def powers(mutation=""):
    b = F(1, 21)
    volume = (6+2)//2
    mlog = b/2
    upper = 1+b+mlog
    lower = b-2*mlog/volume
    if mutation == "window":
        cutoff = 2
    else:
        cutoff = 3
    check(upper == F(15, 14) and lower == F(1, 28), "spatial powers")
    check(upper-F(cutoff, 2) < lower, "negligible earlier window")
    check(1+3*b == F(8, 7), "triangle exponent")
    check((1+F(1, 3))/2 == F(2, 3) and 1/(1-F(1, 4)) == F(4, 3),
          "rearrangement powers")
    for k in range(20):
        for j in range(k+1):
            for i in range(j+1):
                check(3*(i+j)-2*(i+j+k) == -(k-i)-(k-j), "dyadic block count")
    # For each index i>=1 the geometric tail coefficient is 3**(5-i).
    check(3+F(3**4, 1)/(1-F(1, 3)) <= 250, "local constant")
    check(12+6-20 < 0 and 12-F(30, 2) < 0, "triangle error powers")


def first_exit(mutation=""):
    # On the infinite line tau(x)=q**abs(x). Sum both missing tails by
    # geometric series. The suffix after a first exit may backtrack.
    count = 0
    for q in (F(1, 3), F(1, 2), F(2, 3)):
        for n in (4, 6, 8):
            radius = n-1
            b = sum(q**abs(x) for x in range(-radius, radius+1))
            step = q**n
            check(2*step <= F(1, 2), "first exit contraction")
            if mutation == "extra":
                step *= q
            for x in range(-n*n, n*n+1):
                inside = q**abs(x) if abs(x) <= radius else 0
                after = step*(q**abs(x+n)+q**abs(x-n))
                check(q**abs(x) <= inside + after, "first exit convolution")
                count += 1
            check((1+q)/(1-q) <= 2*b, "line susceptibility")
            outside = 2*q**(n*n+1)/(1-q)
            check(outside <= b*F(2, 2**n), "iterated spatial tail")
            # |x|+|y-x|+|y| is twice the range of (0,x,y).
            # Exactly 6j ordered pairs have nonzero range j.
            m = n*n
            total = 1+6*q**2/(1-q**2)**2
            clip = 1+sum(6*j*q**(2*j) for j in range(1, m+1))
            check(0 <= total-clip <= 3*outside*(1+q)/(1-q),
                  "clipped triangle loss")
    return count


def main():
    print("PC-90709 | exact finite verification | Partial Result")
    tree_checks()
    print("PASS spatial and Fourier diagram pairs", sum(xor_diagrams(s) for s in seeds))
    models = [
        ("path", Model([(i,) for i in range(5)], 1, 3)),
        ("ladder", Model(list(product(range(2), range(3))), 2, 5)),
        ("six-axis star", Model([(0,)*6] + [tuple(int(i == j) for i in range(6))
                                               for j in range(6)], 3, 4)),
    ]
    for name, model in models:
        moments = model.exits()
        model.tree_domination(moments)
        cases = model.local()
        scores = model.exploration()
        print("PASS", name, "| p", model.p, "| configurations", len(model.configs),
              "| sets", model.all, "| split tests", cases, "| stopped tests", scores,
              "| J", moments[0])
    path = models[0][1]
    path.pruning()
    shifted_box()
    powers()
    print("PASS pruned potentials, translated boxes, dyadic counts and rational powers")
    print("PASS first exit points", first_exit(), "| exact infinite-line tails and triangles")
    print("Negative controls")
    example = ((-1, 0), 1)
    negative("delete a frequency row", "row multiset",
             lambda: certificate(example, 2, "drop"))
    negative("swap rows between bases", "three unimodular bases",
             lambda: certificate(example, 2, "swap"))
    negative("drop an external weight", "spatial Fourier identity",
             lambda: xor_diagrams(seeds[0], "edge"))
    negative("omit internal targets", "last exit", lambda: path.exits("omit"))
    negative("remove closed-edge factor", "closed pivotal identity",
             lambda: path.exits("pivotal"))
    negative("allow re-entry after last exit", "closed pivotal identity",
             lambda: path.exits("full"))
    # Need at least six sites to exercise l=2. At l=1 the maximum
    # event is certain for a nonempty set, so it cannot catch this error.
    negative("lower splitting threshold to l", "rooted disjoint split",
             lambda: models[1][1].local("threshold"))
    negative("ignore closed query scores", "stopped derivative",
             lambda: path.exploration("closed"))
    negative("normalize by entire large box", "translation majorant",
             lambda: shifted_box("all"))
    negative("use window exponent two", "negligible earlier window",
             lambda: powers("window"))
    negative("charge exit bond twice", "first exit convolution",
             lambda: first_exit("extra"))
    print("PASS all positive checks and 11 required rejections")
    print("Scope: finite consistency checks only. The critical tail law remains open.")


if __name__ == "__main__":
    main()

#!/usr/bin/env python3
"""PC-6285. Finite regression tests of the exact mathematical circuit.
Only Python's standard library is used. No floating point or external input.
"""
from collections import Counter
from fractions import Fraction as F
from functools import lru_cache
from itertools import product
from math import gcd, lcm

cache = lru_cache(None)


def require(ok, msg):
    if not ok:
        raise AssertionError(msg)


def order(q, m):
    if gcd(q, m) != 1:
        raise ValueError((q, m))
    u = q % m
    e = 1
    while u != 1:
        u = (u * q) % m
        e += 1
    return e


def cycles(perm):
    seen = set()
    for v in range(len(perm)):
        if v not in seen:
            c = []
            while v not in seen:
                seen.add(v)
                c.append(v)
                v = perm[v]
            require(v == c[0], "bad permutation")
            yield tuple(c)


def iterate(p, r):
    t = tuple(range(len(p)))
    for _ in range(r):
        t = tuple(p[v] for v in t)
    return t


class Field:
    """Tiny polynomial-basis fields. Search for a primitive polynomial
    by requiring X to run through every nonzero residue before returning.
    """
    def __init__(self, p, h):
        self.p, self.h = p, h
        self.size = z = p**h
        require(z <= 4096, "test field too large")
        self.digits = [tuple((x // p**j) % p for j in range(h)) for x in range(z)]
        for c in range(1, z):
            if c % p == 0:
                continue
            x, row, seen = 1, [], set()
            while x != 0 and x not in seen:
                row.append(x)
                seen.add(x)
                lead = self.digits[x][-1]
                x = x * p % z
                if lead:
                    x = sum(((u - lead*v) % p) * (p**j)
                            for j, (u, v) in enumerate(zip(self.digits[x], self.digits[c])))
            if len(row) == z - 1 and x == 1:
                self.powers = row
                return
        raise AssertionError("no field")

    def add(self, x, y):
        if self.p == 2:
            return x ^ y
        if self.h == 1:
            return (x + y) % self.p
        return sum(((u + v) % self.p) * (self.p**j)
                   for j, (u, v) in enumerate(zip(self.digits[x], self.digits[y])))

    def val(self, i):
        return self.powers[i % (self.size - 1)]

    @cache
    def trace_power(self, i, depth):
        step, z = (self.size - 1) // (self.p**depth - 1), 0
        require(self.h % depth == 0, "missing subfield")
        for j in range(depth):
            z = self.add(z, self.val(i * step * self.p**j))
        require(z < self.p, "absolute trace")
        return z


field = cache(Field)


def divmonic(f, g):
    a = list(f)
    b = [0] * (len(f) - len(g) + 1)
    for j in reversed(range(len(b))):
        b[j] = t = a[j + len(g) - 1]
        if t:
            for i, x in enumerate(g):
                a[j+i] -= t*x
    return tuple(b), tuple(a[:len(g)-1])


@cache
def cyclo(n):
    f = (-1,) + (0,) * (n-1) + (1,)
    for d in range(1, n):
        if n % d == 0:
            f, rem = divmonic(f, cyclo(d))
            require(not any(rem), "cyclotomic division")
    return f


class Ring:
    """Z[zeta_n], with a canonical coefficient vector in the power basis."""
    def __init__(self, n):
        self.n, self.mod = n, cyclo(n)
        self.t = len(self.mod) - 1
        self.one = (1,) + (0,) * (self.t - 1)
        self.zero = (0,) * self.t
        require(self.root(F(1)) == self.one, "bad ring")

    def add(self, x, y):
        return tuple(a+b for a, b in zip(x, y))

    def scale(self, x, k):
        return tuple(k*a for a in x)

    @cache
    def root(self, angle):
        j = (angle % 1)*self.n
        require(j.denominator == 1, "missing root")
        f = [0] * max(int(j)+1, self.t)
        f[int(j)] = 1
        return divmonic(f, self.mod)[1]

    @cache
    def mul(self, x, y):
        f = [0]*(2*self.t-1)
        for j, a in enumerate(x):
            if a:
                for k, b in enumerate(y):
                    f[j+k] += a*b
        return divmonic(f, self.mod)[1]

    def power(self, x, r):
        out = self.one
        while r:
            if r & 1:
                out = self.mul(out, x)
            x = self.mul(x, x)
            r //= 2
        return out


# A component is ('C' or 'L', length). A local label has its vector of
# fractions plus a set marking the chosen parity class of an empty loop.
def labels(kind, length, d):
    a = d-1
    z = (F(0),)*length
    if kind == 'L':
        D = a**length - (-1)**length
        for k in range(1, D):
            yield tuple(F(k*(-a)**j, D) % 1 for j in reversed(range(length))), ()
        if not length % 2:
            for bit in (0, 1):
                yield z, tuple(range(bit, length, 2))
    else:
        if not length % 2:
            yield z, ()
        for h in range(1 + (length+1) % 2, length+1, 2):
            D = d*a**(h-1)
            for k in range(1, D):
                if h > 1 and k % a == 0:
                    continue
                row = (F(-d*k*(-a)**j, D) % 1 for j in reversed(range(h-1)))
                yield z[:length-h] + tuple(row) + (F(k, D),), ()


def rank_lists(kind, l, d, charge):
    """Arithmetic progressions for the proof's local unranking."""
    a = d-1
    if kind == 'L':
        D = a**l - (-1)**l
        if not charge and l % 2 == 0:
            yield (0, -1)
            yield (0, -2)
        for k in range(((-1)**(l+1)*charge) % d or d, D, d):
            yield l, k
    else:
        if not charge and l % 2 == 0:
            yield (0, 0)
        for h in range(1+(l+1) % 2, l+1, 2):
            b = ((-1)**(h-1)*charge) % d
            if h == 1:
                if b:
                    yield h, b
                continue
            for j in range(a**(h-2)*(a-1)):
                t, u = divmod(j, a-1)
                # k=b+d*i; exclude i == -b mod a.
                i = t*a + u + int(u >= (-b) % a)
                yield h, b + d*i


def count(l, d, c):
    return ((d-1)**l - (-1)**l)//d + (-1)**l*(c == 0)


def check_ranks():
    total = 0
    for d in range(3, 9):
        for l in range(1, 6):
            for kind in ('L', 'C'):
                by_charge = [set() for _ in range(d)]
                for row, marks in labels(kind, l, d):
                    c = sum(row)*d % d
                    require(c.denominator == 1, "charge integrality")
                    h = sum(bool(x) for x in row)
                    D = ((d-1)**l - (-1)**l if kind == 'L'
                         else d*(d-1)**(h-1) if h else 1)
                    k = row[-1]*D if h else -1-marks[0] if marks else 0
                    by_charge[int(c)].add((h, k))
                    total += 1
                for c in range(d):
                    local = list(rank_lists(kind, l, d, c))
                    require(len(local) == count(l, d, c) == len(by_charge[c])
                            and set(local) == by_charge[c], "progression indexing")
            for m in range(0, 5):
                for target in range(d):
                    brute = sum(count(l, d, c)*count(m, d, (target-c) % d)
                                for c in range(d))
                    base = count(l, d, 1)*count(m, d, 1)
                    special = {0, target}
                    fast = (d-len(special))*base + sum(
                        count(l, d, c)*count(m, d, (target-c) % d) for c in special)
                    require(brute == fast == count(l+m, d, target), "suffix counts")
    print("PASS local unranking and suffix counts | labels", total)


class Case:
    def __init__(self, name, p, f, d, blocks, sigma, coeff, degrees, semi=0):
        self.name, self.p, self.f, self.q, self.d = name, p, f, p**f, d
        self.blocks, self.degrees, self.semi = blocks, degrees, semi
        self.n = n = sum(l for _, l in blocks)
        self.sigma = tuple(sigma or range(n))
        self.sizes = [0]*n
        self.coeff = [0]*n
        self.tau = []
        for kind, l in blocks:
            start = len(self.tau)
            self.tau.extend(range(start+1, start+l))
            self.tau.append(start if kind == 'L' else start+l-1)
        for v in range(n):
            require(self.sigma[self.tau[v]] == self.tau[self.sigma[v]], "twist")
        self.sign = (-1)**(n-len(list(cycles(self.sigma))))
        for c, b in zip(cycles(self.sigma), coeff, strict=True):
            for j, v in enumerate(c):
                self.sizes[v] = len(c)
                self.coeff[v] = (b*self.q**j) % (self.q**len(c)-1)
        self.states = []
        for z in product(*(labels(k, l, d) for k, l in blocks)):
            row = tuple(x for local, _ in z for x in local)
            if sum(row) % 1:
                continue
            tags = tuple(i in marks for local, marks in z for i in range(len(local)))
            self.states.append((row, tags))
        require(len(set(self.states)) == len(self.states) == count(n, d, 0), "dimension")
        self.chars = {x for row, _ in self.states for x in row if x}
        self.period = {x: order(self.q, x.denominator) for x in self.chars}
        # Unit coefficients require no generator alignment across counts.
        # Otherwise embed all test fields by norms of one primitive element.
        A = lcm(*(degrees if any(self.coeff) else []),
                *self.sizes, *self.period.values())
        self.K = field(p, A*f)
        self.R = Ring(lcm(p, 2, 4*(semi & -semi) if semi else 1,
                          *(x.denominator for x in self.chars),
                          *(self.q**s-1 for s in self.sizes)))

    @cache
    def direct(self, r):
        """Enumerate descended affine vectors, evaluate the original polynomial
        in one ambient field, then remove the origin and divide by Q-1.
        """
        K = self.K if any(self.coeff) else field(self.p, self.f*lcm(r, *self.sizes))
        Q, M = self.q**r, K.size-1
        cs = list(cycles(iterate(self.sigma, r)))
        choices = []
        for c in cs:
            step = M // (Q**len(c)-1)
            choices.append([(-1,)*len(c)] + [
                tuple((step*i*Q**j) % M for j in range(len(c)))
                for i in range(Q**len(c)-1)])
        co = [b*(M//(self.q**s-1)) for b, s in zip(self.coeff, self.sizes)]
        x, num = [0]*self.n, 0
        for data in product(*choices):
            for c, part in zip(cs, data):
                for v, i in zip(c, part):
                    x[v] = i
            value = 0
            for v, w in enumerate(self.tau):
                if x[v] >= 0 and x[w] >= 0:
                    value = K.add(value, K.val(co[v]+(self.d-1)*x[v]+x[w]))
            num += value == 0
        require((num-1) % (Q-1) == 0, "projectivization")
        return (num-1)//(Q-1)

    @cache
    def gauss(self, x):
        e, R = self.period[x], self.R
        total = R.zero
        for j in range(self.q**e-1):
            t = self.K.trace_power(j, self.f*e)
            total = R.add(total, R.root(x*j + F(t, self.p)))
        return R.scale(total, -1)

    def check_gauss(self):
        R = self.R
        for x in self.chars:
            e = self.period[x]
            g = self.gauss(x)
            h = self.gauss((-x) % 1)
            target = R.scale(R.root(x*(0 if self.p == 2 else (self.q**e-1)//2)), self.q**e)
            require(R.mul(g, h) == target, "Gauss product")
            require(g == self.gauss((x*self.q) % 1), "Frobenius invariance")
            if self.semi and x.denominator > 2:
                phase = R.root(semiphase(self.p, self.f, self.semi, x.denominator))
                require((self.f*e) % 2 == 0 and
                        R.scale(R.power(phase, e), self.p**(self.f*e//2)) == g,
                        "semiprimitive phase")
        for x in self.chars:
            for s in set(self.sizes):
                L, b = lcm(self.period[x], s), self.q**s
                z, acc = x, F(0)
                for _ in range(L//s):
                    acc += F((z*b)//1, b-1)
                    z = z*b % 1
                require(z == x and (acc - x*((self.q**L-1)//(b-1))) % 1 == 0,
                        "coefficient restriction")

    def advance(self, state, fault, cutoff, shortcut):
        """Return next label, numerator in R and exponent of sqrt(p)
        in the denominator. A full action never uses a complex float.
        """
        row, marks = state
        R, q = self.R, self.q
        y = R.scale(R.one, self.sign if fault != 'no-permutation-sign' else 1)
        exp = 0
        for v, x in enumerate(row):
            if not x:
                continue
            s = self.sizes[v]
            if v == min(iterate(self.sigma, i)[v] for i in range(s)):
                b = q**s
                digit = (x*b)//1
                if fault == 'round-digit-up':
                    digit += 1
                if fault != 'drop-coefficients':
                    y = R.mul(y, R.root(F(-self.coeff[v]*digit, b-1)))
            e = self.period[x]
            if fault == 'ignore-variable-period' and e > 1:
                continue
            if cutoff and e // gcd(e, s) > cutoff:
                continue
            if shortcut and x.denominator > 2:
                t = semiphase(self.p, self.f, self.semi, x.denominator)
                if fault == 'erase-dyadic-phase':
                    t = 0
                y = R.mul(y, R.root(t))
            elif x == min(q**i*x % 1 for i in range(e)) or fault == 'every-edge':
                y = R.mul(y, self.gauss(x))
                exp += self.f*e
                if fault == 'unsigned-gauss':
                    y = R.scale(y, -1)
        perm = self.sigma
        nxt = (tuple(q*row[v] % 1 for v in perm),
               marks if fault == 'freeze-colors' else tuple(marks[v] for v in perm))
        return nxt, y, exp

    def predicted(self, fault='', cutoff=0, shortcut=False):
        R = self.R
        unseen = dict.fromkeys(self.states)
        sums = {r: R.zero for r in self.degrees}
        profile = Counter()
        while unseen:
            start = state = next(iter(unseen))
            length, num, exp = 0, R.one, 0
            while True:
                del unseen[state]
                state, z, a = self.advance(state, fault, cutoff, shortcut)
                num, exp, length = R.mul(num, z), exp+a, length+1
                if state == start:
                    break
            profile[length] += 1
            if fault == 'lose-chain-boundary' and not any(start[0]):
                continue
            for r in self.degrees:
                if r % length:
                    continue
                k = r//length
                power = self.f*r*(self.n-2)-exp*k
                require(power % 2 == 0, "residual square root")
                term = R.scale(R.power(num, k), length*F(self.p)**(power//2))
                sums[r] = R.add(sums[r], term)
        out = {}
        for r, z in sums.items():
            require(not any(z[1:]), "nonrational point count")
            out[r] = sum(self.q**(r*i) for i in range(self.n-1)) + (-1)**self.n*z[0]
        return out, profile


def semiphase(p, f, b, m):
    require(m > 2 and pow(p, b, m) == m-1, "semiprimitive witness")
    minus = p != 2 and (pow(p, b, 2*m)+1) % (2*m) == m
    return F(0) if minus else F(f, 4*(b & -b))


def test_cases():
    one, two, loop = ('C', 1), ('C', 2), ('L', 4)
    return [
        Case("binary cubic swap", 2, 1, 3, [one]*3, [1,0,2], [1,0], [1,2,3,6], 1),
        Case("degree seven", 2, 1, 7, [one]*3, (), [0,0,0], [1,3,6]),
        Case("degree seven twist", 2, 1, 7, [one]*3, [1,2,0], [1], [1,3,6]),
        Case("degree nine digits", 2, 1, 9, [one]*3, [1,0,2], [1,0], [1,2,3,6], 3),
        Case("quartic chain", 2, 1, 4, [('C',3)], (), [0]*3, [1,2,3,4,5,6], 3),
        Case("quartic rotated triangle", 2, 1, 4, [('L',3)], [1,2,0], [1], [1,3,6]),
        Case("odd rotation", 2, 1, 3, [loop], [1,2,3,0], [1], [1,2,4], 2),
        Case("even rotation", 2, 1, 3, [loop], [2,3,0,1], [1,0], [1,2,4], 2),
        Case("two loops exchanged", 2, 1, 3, [('L',2)]*2, [2,3,1,0], [1], [1,2,4], 1),
        Case("chain and singleton", 5, 1, 3, [two,one], (), [1,2,0], [1,2], 1),
        Case("two chains exchanged", 5, 1, 3, [two]*2, [2,3,0,1], [1,3], [1,2], 1),
        Case("empty chain suffix", 5, 1, 3, [('C',4)], (), [0]*4, [1,2]),
        Case("odd prime loop", 3, 1, 4, [('L',3)], (), [0]*3, [1,2,3], 3),
        Case("quartic over three", 3, 1, 4, [one]*3, (), [1,0,0], [1,2,4], 1),
        Case("quartic over seven", 7, 1, 4, [one]*3, (), [1,0,0], [1,2], 1),
        Case("nonprime base", 2, 2, 3, [('L',2),one], [1,0,2], [2,1], [1,2], 1),
        Case("short twisted return", 2, 2, 7, [one]*3, [1,2,0], [1], [1,3]),
    ]


def quartic_blocks():
    """Compare the general suffix labels with the interval circuit (17).
    A cycle of length t with phase i^b gives the formal factor 1-i^b X^t.
    Independent of the cyclotomic and field code above.
    """
    for n in range(3, 11):
        states = {row for row, _ in labels("C", n, 4) if sum(row) % 1 == 0}
        require(len(states) == count(n, 4, 0), "quartic dimension")
        factors = Counter()
        while states:
            start = row = next(iter(states))
            t = phase = 0
            while True:
                states.remove(row)
                phase = (phase + sum(bool(x) for x in row)) % 4
                row = tuple((2*x) % 1 for x in row)
                t += 1
                if row == start:
                    break
            factors[t, phase] += 1
        fast = Counter((2*3**(j-2), 2*(n % 2)) for j in range(n, 1, -2))
        if n % 2 == 0:
            fast[1, 0] += 1
        require(factors == fast, "quartic characteristic factors")
    for n in (31, 64, 127, 512):
        total = int(n % 2 == 0)
        for j in range(n, 1, -2):
            t = 2*3**(j-2)
            require(j*t % 4 == 2*(n % 2), "large cycle sign")
            total += t
        require(total == count(n, 4, 0), "large quartic interval partition")
    print("PASS quartic factors | explicit cycles N=3..10 | interval sizes through N=512")


def reference_checks():
    """Integer check of the exact 1/4 marking probability on every gcd
    branch. Also check the arithmetic in the field synchronization step.
    """
    for d in range(2, 513):
        good = [(u, t) for u in range(1, d) for t in range(4) if 4*(u-1)+t < d]
        require(len(good) == d, "one amplification step")
        require(all(2*gcd(d, u) <= d for u, _ in good), "reference termination")
    for q in (2, 3, 4, 5, 7, 9, 11):
        for h in range(1, 41):
            M = q**h-1
            D = lcm(*(q**i-1 for i in range(1, h) if h % i == 0))
            C = M//D
            for ell in range(2, h+1):
                if D % ell == 0:
                    while C % ell == 0:
                        require(h % ell == 0, "small shared prime")
                        C //= ell
            require(gcd(C, D) == 1, "coprime part")
    print("PASS reference marking D=2..512 | norm compatibility arithmetic h=1..40")


def long_periods():
    for k in (1, 2, 3, 16, 64, 256):
        m, b = 3**k, 3**(k-1)
        require(pow(2, b, m) == m-1 and (k == 1 or pow(2, 2*b//3, m) != 1),
                "period certificate")
        require((semiphase(2, 1, b, m)*2*b) % 1 == F(1, 2), "long product")
    print("PASS long periods | order of 2 modulo 3^256 is 2*3^255")


def main():
    print("PC-6285 | exact finite checks")
    check_ranks()
    quartic_blocks()
    reference_checks()
    long_periods()
    cases = test_cases()
    by_name = {c.name:c for c in cases}
    tests, shortcuts, cuts = 0, 0, 0
    for c in cases:
        c.check_gauss()
        want = {r:c.direct(r) for r in c.degrees}
        got, profile = c.predicted()
        require(got == want, (c.name, got, want))
        tests += len(want)
        if c.semi:
            require(c.predicted(shortcut=True)[0] == want, "shortcut spectrum")
            shortcuts += len(want)
        for limit in range(1, max(c.degrees)+1):
            # A truncated power beyond the cutoff can contain an unpaired
            # square root. Request only the guaranteed moments here.
            degrees = c.degrees
            c.degrees = [r for r in degrees if r <= limit]
            part, _ = c.predicted(cutoff=limit)
            c.degrees = degrees
            require(all(part[r] == want[r] for r in part), "short moments")
            cuts += len(part)
        print("PASS", c.name, "| dimension", len(c.states), "| cycles",
              dict(sorted(profile.items())), "| N_r", want)
    print("PASS direct counts", tests, "| shortcut comparisons", shortcuts,
          "| cutoff moments", cuts)
    controls = [
        ("odd rotation", "freeze-colors"),
        ("two loops exchanged", "no-permutation-sign"),
        ("degree seven twist", "drop-coefficients"),
        ("quartic chain", "unsigned-gauss"),
        ("chain and singleton", "round-digit-up"),
        ("empty chain suffix", "lose-chain-boundary"),
        ("degree seven", "every-edge"),
        ("quartic chain", "erase-dyadic-phase"),
        ("short twisted return", "ignore-variable-period"),
    ]
    for name, fault in controls:
        case = by_name[name]
        altered, _ = case.predicted(fault=fault, shortcut=(fault == "erase-dyadic-phase"))
        diffs = [r for r in case.degrees if altered[r] != case.direct(r)]
        require(diffs, "undetected fault " + fault)
        r = diffs[0]
        print("REJECT", fault, "|", name, "| r", r, "| mutated", altered[r],
              "| direct", case.direct(r))
    print("PASS all checks | rejected", len(controls), "negative controls")


if __name__ == "__main__":
    main()

"""Exact, offline spot checks for PC-90520 #4506. Python 3.9+, standard library.

No arguments: independent computations and negative controls.
--pinned-dir DIR: also authenticate the eight pinned files and replay a fresh
copy of the authenticated script in /tmp. DIR itself is only read.
"""
import argparse
import hashlib
import json
import subprocess
import sys
from collections import Counter
from itertools import combinations, combinations_with_replacement, product
from pathlib import Path
from tempfile import TemporaryDirectory


def require(test, reason):
    if not test:
        raise AssertionError(reason)


def replay(path):
    # Authenticate the manifest before using any filenames or running any code.
    require(not (path / "SHA256SUMS").is_symlink(), "manifest symbolic link")
    manifest = (path / "SHA256SUMS").read_bytes()
    digest = hashlib.sha256
    require(digest(manifest).hexdigest() ==
            "956b821dd1af90229814f27b7a1a53c36dd06932a5b26edbdbc2b69936ec83f5",
            "unrecognized SHA256SUMS")
    blobs = {}
    for line in manifest.decode().splitlines():
        expected, name = line.split()
        require(not (path / name).is_symlink(), "unexpected symbolic link")
        data = (path / name).read_bytes()
        require(digest(data).hexdigest() == expected, "hash mismatch for " + name)
        print("SHA256", name, expected, "OK")
        blobs[name] = data
    events = [json.loads(x) for x in blobs["trace.jsonl"].splitlines()]
    snaps = [x for x in events if x["event"] == "technical snapshot"]
    runs = [x for x in events if x["event"] == "reproduction"]
    require(len(snaps) == 5 and len(runs) == 2, "trace counts")
    for e in snaps:
        b = blobs[e["name"]]
        require(b == e["text"].encode() and e["sha256"] == digest(b).hexdigest(),
                "inconsistent trace snapshot")
    for e in runs:
        require(e["script_sha256"] == digest(blobs["check.py"]).hexdigest() and
                e["exit"] == 0 and e["output"].encode() == blobs["checks.txt"],
                "inconsistent trace replay")
    print("Trace:", len(events), "records, 5 matching snapshots and 2 matching logs")
    with TemporaryDirectory(prefix="pc4506-", dir="/tmp") as scratch:
        script = Path(scratch) / "check.py"

        def run(source):
            script.write_bytes(source)
            return subprocess.run([sys.executable, "-I", "-B", "-S", "check.py"],
                                  cwd=scratch, capture_output=True, timeout=60)

        source = blobs["check.py"]
        result = run(source)
        print("Submitted replay: python3 -I -B -S check.py")
        print(result.stdout.decode(), end="")
        require(result.returncode == 0 and not result.stderr, result.stderr.decode())
        require(result.stdout == blobs["checks.txt"], "submitted stdout mismatch")
        print("exit=0 stderr=empty stdout=%d bytes, identical to checks.txt" %
              len(result.stdout))
        # Edit only authenticated bytes in scratch. Demand the specific check,
        # not merely a crash, syntax error, or an arbitrary nonzero status.
        for label, old, new, line in [
            ("infinity sign", b"+[neg(1)]", b"+[1]", 47),
            ("physical weight", b"    Y=[", b"    w[0]=0\n    Y=[", 61),
            ("split with a repeated root", b"else 9)", b"else 8)", 54),
            ("wrong basis count", b"2*(q-1)**2", b"2*(q-1)**2+1", 80),
        ]:
            require(source.count(old) == 1, label + " target")
            bad = run(source.replace(old, new))
            print("Submitted mutation:", label)
            print(bad.stdout.decode(), end="")
            print(bad.stderr.decode(), end="")
            err = bad.stderr.decode().strip()
            require(bad.returncode == 1 and err.endswith("AssertionError") and
                    ("line %d, in run" % line) in err, (label, err))
            print("REJECT submitted:", label, "exit=1", err.splitlines()[-1],
                  "line", line, "(mutated copy)")
    require(not Path(scratch).exists(), "temporary directory still present")
    print("Replay scratch removed")


class Field:
    """Small fields as base-p digits, with polynomial convolution and reduction."""
    def __init__(self, q):
        self.q = q
        self.el = range(q)
        p, poly = {8: (2, (1, 1, 0)), 9: (3, (1, 0))}.get(q, (q, (0,)))
        d = len(poly)  # low coefficients of the monic modulus
        digits = [[x // p**i % p for i in range(d)] for x in self.el]

        def value(a):
            return sum((a[i] % p) * p**i for i in range(d))

        def mul(a, b):
            c = [0] * (2*d-1)
            for i, x in enumerate(a):
                for j, y in enumerate(b):
                    c[i+j] += x*y
            for j in range(d-2, -1, -1):
                for i, x in enumerate(poly):
                    c[i+j] -= c[d+j]*x
            return value(c)

        self.add = [[value([x+y for x, y in zip(a, b)]) for b in digits] for a in digits]
        self.mul = [[mul(a, b) for b in digits] for a in digits]
        self.neg = [a.index(0) for a in self.add]
        self.inv = [None] + [a.index(1) for a in self.mul[1:]]
        for x, y, z in product(self.el, repeat=3):
            a, m = self.add, self.mul
            require(m[x][a[y][z]] == a[m[x][y]][m[x][z]] and
                    m[m[x][y]][z] == m[x][m[y][z]], "field tables")

    def dot(self, u, v):
        s = 0
        for x, y in zip(u, v):
            s = self.add[s][self.mul[x][y]]
        return s

    def linear(self, c, rows):
        return tuple(self.dot(c, col) for col in zip(*rows))

    def times(self, *rows):
        v = rows[0]
        for w in rows[1:]:
            v = tuple(self.mul[x][y] for x, y in zip(v, w))
        return v

    def power(self, x, n):
        s = 1
        for _ in range(n):
            s = self.mul[s][x]
        return s

    def reduce(self, rows):
        """Reduced row basis indexed by pivot column."""
        basis = {}
        for row in rows:
            v = list(row)
            for i, b in basis.items():
                if v[i]:
                    table = self.mul[self.neg[v[i]]]
                    v = [self.add[x][table[y]] for x, y in zip(v, b)]
            if not any(v):
                continue
            i = next(j for j, x in enumerate(v) if x)
            v = [self.mul[self.inv[v[i]]][x] for x in v]
            for j, b in basis.items():
                if b[i]:
                    table = self.mul[self.neg[b[i]]]
                    basis[j] = [self.add[x][table[y]] for x, y in zip(b, v)]
            basis[i] = v
        return basis

    def kernel(self, rows, n):
        b = self.reduce(rows)
        out = []
        for j in range(n):
            if j not in b:
                v = [0]*n
                v[j] = 1
                for i, row in b.items():
                    v[i] = self.neg[row[j]]
                out.append(tuple(v))
        return out

    def projective(self, n):
        for j in range(n):
            for tail in product(self.el, repeat=n-1-j):
                yield (0,)*j + (1,) + tail

    def normalize(self, v):
        u = self.inv[next(x for x in v if x)]
        return tuple(self.mul[u][x] for x in v)


def evaluation(F, P, d):
    return [tuple(F.mul[F.power(x, d-j)][F.power(y, j)] for x, y in P)
            for j in range(d+1)]


def rank_at(F, rows, I):
    return len(F.reduce(tuple(row[i] for i in I) for row in rows))


def schur(F, rows, m):
    return list(F.reduce(F.times(*xs) for xs in
                         combinations_with_replacement(rows, m)).values())


def centroid(F, tensor, K, t):
    # Solve M^T S = S M for every two-slot slice of the actual logical tensor.
    # Symmetry makes the first pair sufficient. No polynomial data enter here.
    equations = []
    for tail in combinations_with_replacement(range(K), t-2):
        for i, j in combinations(range(K), 2):
            v = [0]*(K*K)
            for u in range(K):
                v[K*u+i] = tensor[(u, j)+tail]
                v[K*u+j] = F.neg[tensor[(i, u)+tail]]
            equations.append(v)
    basis = F.kernel(equations, K*K)
    require(len(basis) == K, "centroid dimension")

    def compose(a, b):
        return tuple(F.dot(a[i:i+K], b[j::K]) for i in range(0, K*K, K)
                     for j in range(K))

    idem = []
    for c in product(F.el, repeat=K):
        if any(c):
            x = F.linear(c, basis)
            if compose(x, x) == x:
                idem.append(x)
    atoms = [x for x in idem if not any(y != x and compose(x, y) == y for y in idem)]
    dims = sorted(len(F.reduce(x[i:i+K] for i in range(0, K*K, K))) for x in atoms)
    require(sum(dims) == K and len(idem)+1 == 2**len(dims), "idempotent lattice")
    return dims


def diagonal_count(F, T):
    # Every two different projective lines are independent. Evaluate the
    # mixed entries of the compressed physical tensor on each ordered pair.
    lines = list(F.projective(2))

    def test(a, b, c):
        u = (F.dot(c, [T[i,j,k] for k in range(2)])
             for i in range(2) for j in range(2))
        return F.dot([F.mul[x][y] for x in a for y in b], u)

    good = 0
    for a in lines:
        for b in lines:
            if a != b and not test(a, b, a) and not test(a, b, b):
                require(test(a, a, a) and test(b, b, b), "degenerate diagonal")
                good += 1
    return len(lines)*(len(lines)-1)*(F.q-1)**2, good*(F.q-1)**2


class Experiment:
    def __init__(self, q, t, K, r, affine=False, scaled=False):
        F = self.F = Field(q)
        self.t, self.K, self.r = t, K, r
        n = self.n = (t-1)*K + t*r - (t-2)
        k = self.k = K+r
        self.line = [(1, a) for a in F.el] + [(0, 1)]
        require(n <= len(self.line), "too many points")
        P = self.line[:n] if affine else self.line[:n-1]+[(0, 1)]
        self.v = tuple(1+(3*i+2) % (q-1) if scaled else 1 for i in range(n))
        if scaled:
            P = [tuple(F.mul[1+i % (q-1)][x] for x in pt) for i, pt in enumerate(P)]
        self.P = P
        E = evaluation(F, P, k-1)
        self.H = [F.times(self.v, row) for row in E]
        self.U = evaluation(F, P, r-1)
        self.G = evaluation(F, P, K)
        self.Y = schur(F, self.H, t-1)
        require(len(self.Y) == n-r and len(F.reduce(self.H)) == k, "power dimensions")
        require(all(rank_at(F, self.H, I) == k for I in combinations(range(n), k)),
                "outer MDS")
        relations = F.kernel(evaluation(F, P, n-2), n)
        require(len(relations) == 1 and all(relations[0]), "projective relation")
        self.ell = relations[0]
        # Recover ALL inclusion multipliers from H^perp constraints without g.
        self.equations = [F.times(b, u) for b in F.kernel(E, n) for u in self.U]
        self.space = F.kernel(self.equations, n)
        require(len(self.space) == K+1 == len(F.reduce(self.space + self.G)),
                "multiplier space mismatch")
        print("q=%d t=%d K=%d r=%d N=%d | H=%d Y=%d inclusion dim=%d %s%s" %
              (q, t, K, r, n, k, len(self.Y), len(self.space),
               "affine" if affine else "with infinity", ", rescaled" if scaled else ""))

    def roots(self, g):
        return self.F.linear(g, evaluation(self.F, self.line, self.K)).count(0)

    def data(self, g):
        F = self.F
        require(len(g) == self.K + 1, "degree")
        eta = F.linear(g, self.G)
        require(all(eta), "zero on a physical point")
        W = [F.times(self.v, eta, u) for u in self.U]
        # Solve G_t directly as a linear system for the weights.
        weights = F.kernel((F.times(b, y) for y in self.Y for b in W), self.n)
        require(len(weights) == 1 and all(weights[0]), "weight kernel")
        w = weights[0]
        vt = tuple(F.power(x, self.t) for x in self.v)
        require(F.normalize(F.times(w, vt, eta)) == F.normalize(self.ell),
                "recovered weights")
        return W, w

    def physical(self, W, w):
        F, k, n, r = self.F, self.k, self.n, self.r
        require(all(w) and len(w) == n, "zero weight")
        require(len(F.reduce(self.H+W)) == k, "inner inclusion")
        require(all(F.dot(w, F.times(b, y)) == 0 for y in self.Y for b in W),
                "gate condition")
        constraints = [[F.dot(w, F.times(h, y)) for h in self.H] for y in self.Y]
        R = F.kernel(constraints, k)
        radical = [F.linear(c, self.H) for c in R]
        require(len(R) == r == len(F.reduce(W)) == len(F.reduce(W+radical)),
                "radical equality")
        # A restricted rank difference is exactly existence of a distinguishing
        # dual word supported on this subset (possibly on a strict subset).
        for d in range(1, r+2):
            for I in combinations(range(n), d):
                rw = rank_at(F, W, I)
                require(rw == min(r, d) and rank_at(F, self.H, I)-rw == int(d > r),
                        "relative distance")
        # Use the free columns of the computed radical as quotient coordinates.
        pivots = F.reduce(R)
        B = [h for i, h in enumerate(self.H) if i not in pivots]
        require(len(F.reduce(W+B)) == k, "quotient complement")
        return {I: F.dot(w, F.times(*(B[i] for i in I)))
                for I in product(range(self.K), repeat=self.t)}

    def moments(self, g, w):
        # Check the functional in (2) independently via the companion recurrence
        # of g. Swap X,Y if the physical chart is affine (contains physical 0).
        F = self.F
        P = self.P
        if not any(x == 0 for x, y in P):
            P, g = [(y, x) for x, y in P], g[::-1]
        require(g[-1], "degree lost at infinity")
        d = self.t*(self.k-1)
        wt = F.times(w, tuple(F.power(x, self.t) for x in self.v))
        L = [F.dot(wt, h) for h in evaluation(F, P, d)]
        require(d-self.K == self.n-2 and
                all(F.dot(g, L[i:i+self.K+1]) == 0 for i in range(d-self.K+1)),
                "quotient functional")
        require(len(F.reduce(L[i:i+self.K] for i in range(self.K))) == self.K,
                "singular product pairing")

    def check(self, g, blocks, name="", expected=None):
        W, w = self.data(g)
        T = self.physical(W, w)
        self.moments(g, w)
        dims = centroid(self.F, T, self.K, self.t)
        require(dims == blocks, "primitive dimensions")
        require((len(dims) == self.K) == (self.roots(g) == self.K), "diagonal test")
        counts = None
        if self.K == 2 and self.t == 3:
            counts = diagonal_count(self.F, T)
            require((counts[1] > 0) == (dims == [1, 1]), "mixed entries")
            if expected is not None:
                require(counts == expected, "ordered basis counts")
        if name:
            print(" ", name, "dZ=%d" % (self.r+1), "blocks", dims,
                  "bases/diagonal=" + str(counts) if counts else "OK")
        return W, w, T

    def exhaustive(self, totals):
        F = self.F
        candidates = {F.normalize(F.linear(c, self.space))
                      for c in F.projective(len(self.space))}
        forms = {F.normalize(F.linear(g, self.G)): g for g in F.projective(self.K+1)}
        require(candidates == forms.keys() and
                len(forms) == (F.q**(self.K+1)-1)//(F.q-1), "projective enumeration")
        histogram = Counter()
        for eta, g in forms.items():
            if all(eta):
                roots = self.roots(g)
                histogram[roots] += 1
                self.check(g, [1]*self.K if roots == self.K else [self.K])
        require(dict(histogram) == totals, "admissible forms by root count")
        print("  exhaustive projective multipliers=%d admissible=%d by rational roots=%s"
              % (len(forms), sum(histogram.values()), dict(sorted(histogram.items()))))


def polynomial(F, *factors):
    c = [1]
    for factor in factors:
        b = [0]*(len(c)+len(factor)-1)
        for i, x in enumerate(c):
            for j, y in enumerate(factor):
                b[i+j] = F.add[b[i+j]][F.mul[x][y]]
        c = b
    return tuple(c)


def reject(label, reason, func):
    try:
        func()
    except AssertionError as exc:
        require(str(exc) == reason, (label, "unexpected failure", str(exc)))
        print("REJECT independent:", label, "->", exc)
    else:
        raise AssertionError("mutant survived: " + label)


def distance_two():
    F = Field(2)
    H = [(1,)*8] + list(zip(*product(F.el, repeat=3)))
    Y = schur(F, H, 2)
    R = F.kernel([[F.dot(h, y) for h in H] for y in Y], 4)
    require(R == [(1, 0, 0, 0)] and len(Y) == 7, "binary radical")
    dz = min(sum(v) for v in product(F.el, repeat=8)
             if not F.dot(H[0], v) and any(F.dot(h, v) for h in H))
    dh = min(sum(F.linear(c, H)) for c in F.projective(4))
    require(dz == 2 and dh == 4 and 2*(len(H)-len(R))+3*(dz-1) == 9,
            "binary equality")
    print("Boundary outside theorem: RM(1,3) N=8 K_tau=3 dZ=2 dH=4 < 5")


def independent():
    print("Independent linear systems, relative distances and centroid checks")
    a = Experiment(11, 3, 2, 2)
    split = polynomial(a.F, (3, 1), (2, 1))
    double = polynomial(a.F, (3, 1), (3, 1))
    W, w, _ = a.check(split, [1, 1], "split", (13200, 200))
    a.check(double, [2], "double", (13200, 0))
    a.check((1, 0, 1), [2], "irreducible", (13200, 0))
    a.exhaustive({0: 55, 1: 3, 2: 3})
    b = Experiment(8, 3, 2, 2)
    b.check((1, 1, 1), [2], "irreducible", (3528, 0))
    b.exhaustive({0: 28})
    Experiment(9, 3, 2, 2).exhaustive({0: 36, 1: 1})
    Experiment(7, 3, 1, 2, affine=True).exhaustive({1: 1})
    Experiment(9, 3, 1, 3).exhaustive({})
    c = Experiment(11, 3, 2, 2, affine=True, scaled=True)
    c.check((2, 1, 0), [1, 1], "logical roots 9 and infinity")
    d = Experiment(13, 4, 2, 2, scaled=True)
    W4, w4, _ = d.check((2, 3, 1), [1, 1], "N+K=q+1, logical roots 11 and 12")
    Experiment(17, 5, 2, 2, scaled=True).check((1, 2, 1), [2], "double")
    e = Experiment(13, 3, 3, 2, scaled=True)
    e.check(polynomial(e.F, (1, 1), (2, 1), (3, 1)), [1, 1, 1], "N+K=q+1")
    e.check(polynomial(e.F, (1, 1), (1, 1), (2, 1)), [1, 2], "double + simple")
    e.check(polynomial(e.F, (1, 1), (11, 0, 1)), [1, 2], "quadratic + simple")
    f = Experiment(13, 3, 3, 3, scaled=True)
    f.check((11, 0, 0, 1), [3], "full line irreducible cubic")
    h = Experiment(13, 3, 4, 2)
    h.check(polynomial(h.F, (11, 0, 1), (11, 0, 1)), [4], "quadratic squared")
    h.check(polynomial(h.F, (11, 0, 1), (8, 0, 1)), [2, 2], "two quadratics")
    distance_two()
    reject("wrong nonzero infinity weight", "gate condition",
           lambda: a.physical(W, w[:-1]+(a.F.neg[w[-1]],)))
    reject("swap inner code only", "gate condition",
           lambda: a.physical(a.data(double)[0], w))
    reject("drop a stabilizer", "radical equality", lambda: a.physical(W[:1], w))
    reject("root on the physical line", "zero on a physical point",
           lambda: b.data((0, 1, 1)))
    reject("declare double root diagonal", "primitive dimensions",
           lambda: a.check(double, [1, 1]))
    reject("split a nonsplit quadratic", "primitive dimensions",
           lambda: b.check((1, 1, 1), [1, 1]))
    reject("wrong exponent of v in weights", "gate condition",
           lambda: d.physical(W4, d.F.times(w4, d.v)))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--pinned-dir", type=Path)
    opts = parser.parse_args()
    print("Python", sys.version.split()[0])
    if opts.pinned_dir:
        replay(opts.pinned_dir)
    independent()
    print("PASS: exact finite tests and all requested negative controls")

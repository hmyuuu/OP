#!/usr/bin/env python3
"""OP-0085: how few qubits can need five Pauli settings?  Standard library only.

    python3 -I -B verify_proposal.py                    all checks (well under a minute)
    python3 -I -B verify_proposal.py --candidate FILE   check a submitted graph (format: sources.md, Section 7)

A graph state on n qubits has adjacency matrix A over F_2 and stabilizers K^x, x in F_2^n.
A setting is a word in {X,Y,Z}^n.  It reads K^x exactly when, at every site i,
    letter Z: x_i = 0      letter X: (Ax)_i = 0      letter Y: (Ax)_i = x_i.
A list of settings verifies the state iff the vectors x it reads span F_2^n.
Vectors and matrix rows are Python integers; bit i is qubit i.
"""
import itertools
import sys
import time

# ---------------------------------------------------------------- linear algebra over F_2


def parity(v):
    return bin(v).count("1") & 1


def rank(vectors):
    pivots = {}
    for v in vectors:
        while v:
            h = v.bit_length()
            if h in pivots:
                v ^= pivots[h]
            else:
                pivots[h] = v
                break
    return len(pivots)


def impose(basis, row):
    """Basis of the vectors b in span(basis) with <b,row> = 0."""
    out, pivot = [], None
    for b in basis:
        if parity(b & row):
            if pivot is None:
                pivot = b
            else:
                out.append(b ^ pivot)
        else:
            out.append(b)
    return out


def row(A, i, letter):
    return {"X": A[i], "Y": A[i] ^ (1 << i), "Z": 1 << i}[letter]


def read(A, word):
    """Basis of all x whose stabilizer K^x is read by the setting `word`."""
    basis = [1 << i for i in range(len(A))]
    for i, letter in enumerate(word):
        basis = impose(basis, row(A, i, letter))
    return basis


def verifies(A, words):
    return all(len(w) == len(A) and set(w) <= set("XYZ") for w in words) and \
        rank([x for w in words for x in read(A, w)]) == len(A)


def find_setting(A, target, sites=None, basis=None, count=None):
    """True if some setting has rank >= target.  Branches over all letters of all listed sites."""
    if basis is None:
        basis, sites = [1 << i for i in range(len(A))], list(range(len(A)))
    if count is not None:
        count[0] += 1
    if len(basis) < target:
        return False
    if not sites:
        return True
    return any(find_setting(A, target, sites[1:], impose(basis, row(A, sites[0], c)), count) for c in "XYZ")


# ---------------------------------------------------------------- graphs


def graph(n, edges):
    A = [0] * n
    for i, j in edges:
        A[i] |= 1 << j
        A[j] |= 1 << i
    return A


def ring5():
    return graph(5, [(i, (i + 1) % 5) for i in range(5)])


def two_pentagons():
    """Two 5-cycles with every vertex of one joined to every vertex of the other."""
    cycles = [(b + i, b + (i + 1) % 5) for b in (0, 5) for i in range(5)]
    return graph(10, cycles + [(i, j) for i in range(5) for j in range(5, 10)])


def clique_with_leaves(m, leaves):
    e = [(i, j) for i in range(m) for j in range(i)]
    return graph(m * (leaves + 1), e + [(i, m + i * leaves + k) for i in range(m) for k in range(leaves)])


SQUARES = {i * i % 29 for i in range(1, 29)}


def paley29():
    return graph(29, [(i, j) for i in range(29) for j in range(i) if (i - j) % 29 in SQUARES])


def paley30():
    return graph(30, [(i, j) for i in range(29) for j in range(i) if (i - j) % 29 in SQUARES] + [(29, i) for i in range(29)])


def delete(A, v):
    low = (1 << v) - 1
    return [(a & low) | (a >> (v + 1) << v) for i, a in enumerate(A) if i != v]


def orbit(A):
    """All labelled graphs reached by local complementation."""
    start = tuple(A)
    seen, queue = {start}, [start]
    for g in queue:
        for v, N in enumerate(g):
            h = tuple(a ^ (N & ~(1 << i)) if N >> i & 1 else a for i, a in enumerate(g))
            if h not in seen:
                seen.add(h)
                queue.append(h)
    return seen


def colourable(A, k):
    n, colour = len(A), {}

    def go():
        if len(colour) == n:
            return True
        seen = {v: {colour[u] for u in colour if A[v] >> u & 1} for v in range(n) if v not in colour}
        v = max(seen, key=lambda w: len(seen[w]))
        for c in range(min(k, max(colour.values(), default=-1) + 2)):
            if c not in seen[v]:
                colour[v] = c
                if go():
                    return True
                del colour[v]
        return False
    return go()


# ---------------------------------------------------------------- the 30-qubit state

# A local map at one site acts on (x,z) in F_2^2 as (p x + q z, r x + s z), written (p,q,r,s).
ID, SWAP = (1, 0, 0, 1), (0, 1, 1, 0)
ROT, ROT_BACK = (0, 1, 1, 1), (1, 1, 1, 0)
SYMMETRIES = {
    "shift i -> i+1": ([(i + 1) % 29 for i in range(29)] + [29], [ID] * 30),
    "scale i -> 4i": ([4 * i % 29 for i in range(29)] + [29], [ID] * 30),
    "rotate the three axes": (list(range(30)), [ROT] * 29 + [ROT_BACK]),
    "invert i -> -1/i": ([29] + [-pow(i, -1, 29) % 29 for i in range(1, 29)] + [0], [SWAP] + [ID] * 28 + [SWAP]),
}


def z_part(A, x):
    z = 0
    for i, a in enumerate(A):
        if x >> i & 1:
            z ^= a
    return z


def image(sym, x, z):
    perm, maps = sym
    X = Z = 0
    for i, (p, q, r, s) in enumerate(maps):
        a, b = x >> i & 1, z >> i & 1
        X |= (p & a ^ q & b) << perm[i]
        Z |= (r & a ^ s & b) << perm[i]
    return X, Z


def is_symmetry(A, sym):
    pairs = [image(sym, 1 << i, a) for i, a in enumerate(A)]
    return sorted(sym[0]) == list(range(len(A))) and all(z_part(A, x) == z for x, z in pairs)


def low_weight(A, cap, max_x):
    """All x with bit 0 set, |x| <= max_x and stabilizer weight <= cap."""
    n, found = len(A), []

    def go(start, left, x, z):
        if bin(x | z).count("1") <= cap:
            found.append(x)
        if left:
            for i in range(start, n):
                go(i + 1, left - 1, x | 1 << i, z ^ A[i])
    go(1, max_x - 1, 1, A[0])
    return found


def orbit_representatives(A, seeds):
    """Close `seeds` under the four symmetries; return (size, one representative per orbit)."""
    tables = []
    for sym in SYMMETRIES.values():
        # the x-part of the image is linear in x: image of the generator K_i
        gen = [image(sym, 1 << i, A[i])[0] for i in range(30)]
        tab = []
        for block in range(0, 30, 10):
            t = [0] * 1024
            for v in range(1, 1024):
                low = v & -v
                t[v] = t[v ^ low] ^ (gen[block + low.bit_length() - 1])
            tab.append(t)
        tables.append(tab)
    seen, reps = set(), []
    for s in sorted(seeds):
        if s in seen:
            continue
        reps.append(s)
        seen.add(s)
        queue = [s]
        for x in queue:
            for a, b, c in tables:
                y = a[x & 1023] ^ b[x >> 10 & 1023] ^ c[x >> 20]
                if y not in seen:
                    seen.add(y)
                    queue.append(y)
    return len(seen), reps


def setting_through(A, x, target, count):
    """Is there a setting of rank >= target that reads K^x ?"""
    z, basis, free = z_part(A, x), [1 << i for i in range(len(A))], []
    for i in range(len(A)):
        a, b = x >> i & 1, z >> i & 1
        if a or b:
            basis = impose(basis, row(A, i, "Y" if a and b else "X" if a else "Z"))
        else:
            free.append(i)
    return find_setting(A, target, free, basis, count)


# ---------------------------------------------------------------- explicit settings (0,1,2 = X,Y,Z)


def words(text):
    return [w.translate(str.maketrans("012", "XYZ")) for w in text.split()]


FIVE_30 = words("""110002222200011021100111212200 201222010110001012202102121201 201102110012010012022212001210
                   221010010121210211102220001200 122201021011120210210022102102""")
FIVE_29 = words("""22020200112001220012112102111 00002221120110200121122112120 22212122000110000221211101120
                   11210210122120220112002020011 22121101002210011200211022021""")
FOUR_28 = words("""210001122200221211011212000212 210211220102102011122001202012
                   200122100211002222001111012212 222102102001122012111102000122""")

# ---------------------------------------------------------------- checks

FAILED = []


def check(label, ok):
    print(("PASS  " if ok else "FAIL  ") + label)
    if not ok:
        FAILED.append(label)


def section(title):
    print("\n" + title)


def main():
    print("OP-0085 verifier: Pauli settings needed to verify a stabilizer state")

    section("1. The reading rule")
    A, good = ring5(), True
    letters = {(0, 0): "I", (1, 0): "X", (1, 1): "Y", (0, 1): "Z"}
    for w in itertools.product("XYZ", repeat=5):
        direct = sum(all(letters[x >> i & 1, z_part(A, x) >> i & 1] in ("I", w[i]) for i in range(5)) for x in range(32))
        good &= direct == 1 << len(read(A, w))
    check("5-ring: the matrix rule matches a direct Pauli comparison for all 243 settings and 32 stabilizers", good)

    section("2. Small examples")
    K2 = graph(2, [(0, 1)])
    check("Bell pair (2 qubits): no setting has rank 2, and XZ, ZX suffice, so exactly 2 settings",
          not find_setting(K2, 2) and verifies(K2, ["XZ", "ZX"]))
    three = ["XZXZZ", "ZXZXZ", "ZZZZX"]
    check("5-ring: no setting has rank 3 and 2*2 < 5; three settings suffice, so exactly 3",
          not find_setting(A, 3) and verifies(A, three))
    P = two_pentagons()
    four = first_cover(P, 4)
    check("two joined pentagons (10 qubits): no setting has rank 4 and 3*3 < 10; four settings suffice, so exactly 4",
          not find_setting(P, 4) and four is not None and verifies(P, four))
    print("      settings: " + " ".join(four or []))

    section("3. Colouring does not decide the number of settings")
    for m, size in ((4, 392), (5, 4809)):
        G = clique_with_leaves(m, m - 2)
        cent = ["Y" * (m - 1) + "Z", "Z" * (m - 1) + "X", "X" + "Z" * (m - 1)]
        W = [c + "".join(("X" if ch == "Z" else "Z") * (m - 2) for ch in c) for c in cent]
        O = orbit(G)
        check("K_%d with %d leaves per vertex (%d qubits): three settings verify it" % (m, m - 2, len(G)), verifies(G, W))
        check("   its orbit has %d graphs; none is %d-colourable, and the graph itself is %d-colourable" % (size, m - 1, m),
              len(O) == size and not any(colourable(g, m - 1) for g in O) and colourable(G, m))

    section("4. A 30-qubit state in which no setting has rank 8")
    S = paley30()
    for name, sym in SYMMETRIES.items():
        check("symmetry: " + name, is_symmetry(S, sym))
    check("every generator has even weight, so every stabilizer has even weight", all(bin(a).count("1") % 2 for a in S))
    check("Griesmer: a binary [30,8] code with even weights >= 14 needs length 31 > 30, so rank 8 forces a weight <= 12",
          sum(-(-14 // 2 ** i) for i in range(8)) == 31)
    low = low_weight(S, 12, 8)
    size, reps = orbit_representatives(S, low)
    weights = {bin(x | z_part(S, x)).count("1") for x in low}
    check("all stabilizers of weight <= 12: %d of them, all of weight 12, in %d orbits" % (size, len(reps)),
          size == 118755 and weights == {12})
    count = [0]
    hit = [setting_through(S, x, 8, count) for x in reps]
    check("no setting of rank >= 8 contains one of them (%d search nodes)" % count[0], not any(hit))
    check("so every setting has rank <= 7 and 4*7 = 28 < 30: four settings never suffice on 30 qubits", not any(hit))
    check("five listed settings verify the 30-qubit state, so it needs exactly 5",
          len(FIVE_30) == 5 and verifies(S, FIVE_30))
    T = paley29()
    check("deleting vertex 29 gives the Paley graph on 29 vertices; its settings have rank <= 7 too, and 28 < 29",
          delete(S, 29) == T)
    check("five listed settings verify the 29-qubit state, so it needs exactly 5",
          len(FIVE_29) == 5 and verifies(T, FIVE_29))
    R = delete(T, 0)
    check("one more deletion fails: four listed settings verify the 28-qubit state",
          verifies(R, [w[1:29] for w in FOUR_28]))

    section("5. Negative controls (each false claim must be rejected)")
    check("rejects 'every setting of the 30-qubit state has rank <= 6'", any(setting_through(S, x, 7, [0]) for x in reps))
    check("rejects the three 5-ring settings after one letter is changed", not verifies(A, ["XZXZZ", "ZXZXZ", "ZZZZY"]))
    check("rejects five 30-qubit settings when one of them is a repeat", not verifies(S, FIVE_30[:4] + FIVE_30[:1]))
    check("rejects any four of the five 29-qubit settings",
          not any(verifies(T, FIVE_29[:i] + FIVE_29[i + 1:]) for i in range(5)))
    broken = list(S)
    broken[0] ^= 2
    broken[1] ^= 1
    check("rejects the symmetry list after one edge is flipped", not all(is_symmetry(broken, s) for s in SYMMETRIES.values()))
    check("rejects 'three settings verify the two joined pentagons'", first_cover(P, 3) is None)
    check("rejects a two-setting list for K_4 with leaves",
          not verifies(clique_with_leaves(4, 2), ["YYYZZZZZZZXX", "ZZZXXXXXXXZZ"]))
    check("rejects 'no graph in the orbit of K_4 with leaves is 4-colourable'",
          any(colourable(g, 4) for g in orbit(clique_with_leaves(4, 2))))
    verdict = decide(28, R, [w[1:29] for w in FOUR_28])
    check("the candidate checker refuses the 28-qubit state as an answer", verdict[0] == "NOT AN ANSWER")

    print("\nNot checked here: the lower bound on the number of qubits (exhaustive_search.c, sources.md Section 5).")
    print("The open question itself is not decided by this program.")
    print("\nRESULT: " + ("ALL CHECKS PASSED" if not FAILED else "%d CHECK(S) FAILED" % len(FAILED)))
    return 1 if FAILED else 0


def first_cover(A, k):
    """Exact search for k settings that verify a small graph state (n <= 10)."""
    n = len(A)
    spaces = {}

    def go(i, basis, word):
        if i == n:
            if basis:
                spaces.setdefault(frozenset(span(basis)), word)
            return
        for c in "XYZ":
            go(i + 1, impose(basis, row(A, i, c)), word + c)
    go(0, [1 << i for i in range(n)], "")
    items = sorted(((len(s).bit_length() - 1, w) for s, w in spaces.items()), key=lambda t: (-t[0], t[1]))
    if k * items[0][0] < n:
        return None
    items = [(r, w, read(A, w)) for r, w in items]

    def pick(start, chosen, vecs, have):
        if have == n:
            return chosen + [items[0][1]] * (k - len(chosen))
        if len(chosen) == k:
            return None
        for j in range(start, len(items)):
            r, w, b = items[j]
            if have + r * (k - len(chosen)) < n:
                return None
            got = rank(vecs + b)
            if got > have:
                res = pick(j + 1, chosen + [w], vecs + b, got)
                if res:
                    return res
        return None
    return pick(0, [], [], 0)


def span(basis):
    out = [0]
    for b in basis:
        out += [v ^ b for v in out]
    return out


# ---------------------------------------------------------------- submitted graphs


def decide(n, A, settings, limit=5_000_000):
    """Verdict on a graph with n <= 28 vertices offered as 'needs five settings'."""
    if settings:
        if verifies(A, settings):
            k = len(settings)
            return ("NOT AN ANSWER" if k <= 4 else "UPPER BOUND ONLY", "%d listed settings verify this state" % k)
        return ("INVALID SETTINGS", "the listed settings do not verify this state")
    if n > 28:
        return ("NOT AN ANSWER", "29 qubits are already known; submit at most 28")
    target = (n - 1) // 4 + 1  # if no setting has rank >= target, then 4*(target-1) < n
    if 3 ** (n - target) > limit:
        return ("TOO LARGE FOR PYTHON", "run: exhaustive_search rank %d 0 1  (needs all settings of rank <= %d)" % (target, target - 1))
    if not find_setting(A, target):
        return ("ANSWER", "no setting has rank %d, so four settings read fewer than %d independent stabilizers" % (target, n))
    return ("UNDECIDED", "some setting has rank %d; the rank argument alone does not exclude four settings" % target)


def candidate(path):
    n, edges, settings = None, [], []
    with open(path, encoding="ascii") as f:
        for line in f:
            t = line.split("#")[0].split()
            if not t:
                continue
            if t[0] == "n" and len(t) == 2:
                n = int(t[1])
            elif t[0] == "edge" and len(t) == 3:
                edges.append((int(t[1]), int(t[2])))
            elif t[0] == "setting" and len(t) == 2:
                settings.append(t[1])
            else:
                raise SystemExit("bad line: " + line.strip())
    if not n or not 1 <= n <= 64 or any(not (0 <= i < n and 0 <= j < n and i != j) for i, j in edges):
        raise SystemExit("bad graph")
    if any(len(w) != n or set(w) - set("XYZ") for w in settings):
        raise SystemExit("bad setting")
    verdict, why = decide(n, graph(n, edges), settings)
    print("%s: %s" % (verdict, why))
    return 0 if verdict == "ANSWER" else 1


if __name__ == "__main__":
    if len(sys.argv) == 3 and sys.argv[1] == "--candidate":
        sys.exit(candidate(sys.argv[2]))
    if len(sys.argv) != 1:
        sys.exit("usage: verify_proposal.py [--candidate FILE]")
    start = time.time()
    code = main()
    print("elapsed: %.1f s" % (time.time() - start), file=sys.stderr)
    sys.exit(code)

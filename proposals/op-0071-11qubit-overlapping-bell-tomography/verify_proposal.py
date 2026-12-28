#!/usr/bin/env python3
"""Checks for: how many settings read every two-qubit correlation of eleven qubits?

A setting is one projective measurement on all n qubits. It reads a Pauli string if the string is
diagonal in the measured basis. By the lemma in sources.md, a setting reads at most what this data reads:
    local letters  : a letter X, Y or Z for each unpaired qubit
    Bell pairs     : disjoint pairs (i, j, "abc"); the pair reads X_i a_j, Y_i b_j, Z_i c_j

  python3 -I verify_proposal.py                 quick checks (standard library, seconds)
  python3 -I verify_proposal.py --nine          also excludes nine qubits with twelve settings (minutes)
  python3 -I verify_proposal.py --design FILE   checks a submitted list of settings
FILE is JSON: {"n": 11, "settings": [{"local": "XZ..Y", "bell": [[2, 3, "YZX"]]}, ...]}
In "local", a dot marks a qubit that belongs to a Bell pair. Qubits are numbered from 0.
"""
import itertools, json, os, sys, time

LET = "XYZ"
PERMS = ["".join(p) for p in itertools.permutations(LET)]
FAILED = []


def report(name, good, note=""):
    print(("PASS  " if good else "FAIL  ") + name + (f"  [{note}]" if note else ""), flush=True)
    if not good:
        FAILED.append(name)


# ---------------------------------------------------------------- Pauli strings and designs
def commute(p, q):
    """Two Pauli strings {qubit: letter} commute iff they differ on an even number of shared qubits."""
    return sum(1 for i in p if i in q and p[i] != q[i]) % 2 == 0


def strings_read(n, s):
    """One- and two-qubit Pauli strings read by a setting. Raises ValueError on bad input."""
    loc, bell = s["local"], s.get("bell", [])
    if len(loc) != n or any(c not in "XYZ." for c in loc):
        raise ValueError("bad local string")
    seen, out = set(), []
    for i, j, p in bell:
        if type(i) is not int or type(j) is not int or not (0 <= i < n and 0 <= j < n) or i == j:
            raise ValueError("bad pair")
        if sorted(p) != list(LET):
            raise ValueError("Bell triple is not a permutation of XYZ")
        if i in seen or j in seen or loc[i] != "." or loc[j] != ".":
            raise ValueError("qubit used twice in one setting")
        seen |= {i, j}
        out += [{i: a, j: b} for a, b in zip(LET, p)]
    free = [i for i in range(n) if i not in seen]
    if any(loc[i] == "." for i in free):
        raise ValueError("unmeasured qubit")
    out += [{i: loc[i]} for i in free]
    out += [{i: loc[i], j: loc[j]} for i, j in itertools.combinations(free, 2)]
    return out


def missing(n, settings):
    """Pauli strings of weight one and two that no setting reads. Also rechecks commutation."""
    need = {((i, a),) for i in range(n) for a in LET}
    need |= {((i, a), (j, b)) for i, j in itertools.combinations(range(n), 2) for a in LET for b in LET}
    for s in settings:
        r = strings_read(n, s)
        if not all(commute(p, q) for p, q in itertools.combinations(r, 2)):
            raise ValueError("setting is not jointly measurable")
        need -= {tuple(sorted(p.items())) for p in r}
    return need


def local(rows):
    return [{"local": r, "bell": []} for r in rows]


def doubled(rows):
    """Give each column to two qubits, then add two settings made of Bell pairs only."""
    k = len(rows[0])
    out = local(["".join(c + c for c in r) for r in rows])
    for p in ("YZX", "ZXY"):
        out.append({"local": "." * (2 * k), "bell": [[2 * i, 2 * i + 1, p] for i in range(k)]})
    return out


CA9_4 = ["XXXX", "XYYY", "XZZZ", "YXYZ", "YYZX", "YZXY", "ZXZY", "ZYXZ", "ZZYX"]
CA11_5 = ["ZZXYX", "XZZXY", "ZXZXZ", "XXYYZ", "YZXZZ", "YZYXX", "XYXXX", "XXZZX", "YYZYZ", "ZYYZY", "YXXYY"]
CA12_7 = ["YYXYXYX", "XZZZYZX", "ZXYZXXX", "YYYZZZY", "YZYYYXZ", "ZYXZYYZ", "ZXZYZZZ", "XYZXXXZ", "XXXYZXY", "YXZXYYY", "ZZXXXZY", "XZYXZYX"]


# ---------------------------------------------------------------- the structure lemma, brute force
def maximal_cliques(adj, r, p, x):
    if not p and not x:
        yield r
        return
    piv = max(p | x, key=lambda v: len(adj[v] & p))
    for v in list(p - adj[piv]):
        yield from maximal_cliques(adj, r | {v}, p & adj[v], x & adj[v])
        p = p - {v}
        x = x | {v}


def matchings(q):
    if not q:
        yield []
        return
    a, rest = q[0], q[1:]
    yield from matchings(rest)
    for b in rest:
        for m in matchings([c for c in rest if c != b]):
            yield [(a, b)] + m


def lemma(n):
    P = [{i: a} for i in range(n) for a in LET]
    P += [{i: a, j: b} for i, j in itertools.combinations(range(n), 2) for a in LET for b in LET]
    adj = [{w for w in range(len(P)) if w != v and commute(P[v], P[w])} for v in range(len(P))]
    key = [tuple(sorted(p.items())) for p in P]
    found = {frozenset(key[v] for v in c) for c in maximal_cliques(adj, frozenset(), set(range(len(P))), set())}
    patt = set()
    for m in matchings(list(range(n))):
        used = {i for e in m for i in e}
        free = [i for i in range(n) if i not in used]
        for ps in itertools.product(PERMS, repeat=len(m)):
            for ls in itertools.product(LET, repeat=len(free)):
                loc = ["."] * n
                for i, a in zip(free, ls):
                    loc[i] = a
                s = {"local": "".join(loc), "bell": [[i, j, p] for (i, j), p in zip(m, ps)]}
                patt.add(frozenset(tuple(sorted(q.items())) for q in strings_read(n, s)))
    return len(found), found <= patt


# ---------------------------------------------------------------- exhaustive search, two stages
# Stage 1: list all layouts (which pairs are measured in a Bell basis, in which setting) up to symmetry.
# Stage 2: for each layout, search for the letters, one qubit (one column) at a time.
def canon(n, E):
    """Canonical form of a layout under renaming of qubits and settings."""
    rows = {}
    for i, j, r in E:
        rows.setdefault(r, []).append((i, j))
    rows = list(rows.values())
    act = sorted({v for i, j, _ in E for v in (i, j)})

    def refine(col):
        while True:
            sig = {v: [] for v in act}
            for es in rows:
                rc = tuple(sorted(tuple(sorted((col[i], col[j]))) for i, j in es))
                for i, j in es:
                    sig[i].append((rc, col[j]))
                    sig[j].append((rc, col[i]))
            full = {v: (col[v], tuple(sorted(sig[v]))) for v in act}
            rank = {s: k for k, s in enumerate(sorted(set(full.values())))}
            new = {v: rank[full[v]] for v in act}
            if len(rank) == len(set(col.values())):
                return new
            col = new

    best = [None]

    def go(col):
        col = refine(col)
        cells = {}
        for v in act:
            cells.setdefault(col[v], []).append(v)
        big = [c for c in sorted(cells) if len(cells[c]) > 1]
        if not big:
            code = tuple(sorted(tuple(sorted(tuple(sorted((col[i], col[j]))) for i, j in es)) for es in rows))
            if best[0] is None or code < best[0]:
                best[0] = code
            return
        c = min(big, key=lambda c: (len(cells[c]), c))
        for v in cells[c]:
            go({u: 2 * col[u] + (1 if u != v and col[u] == c else 0) for u in act})

    go({v: 0 for v in act})
    return best[0]


def layout_info(n, E):
    B, m = [0] * n, {}
    for i, j, r in E:
        B[i] |= 1 << r
        B[j] |= 1 << r
        m[i, j] = m.get((i, j), 0) + 1
    return B, m


def layout_status(n, N, E):
    """Pair (i,j) with q Bell settings needs at least 9-3q settings where both qubits are unpaired."""
    B, m = layout_info(n, E)
    s, ok = N - 9, True
    for i, j in itertools.combinations(range(n), 2):
        if (B[i] | B[j]).bit_count() > s + 3 * m.get((i, j), 0):
            ok = False
            if max(B[i].bit_count(), B[j].bit_count()) >= s:
                return "dead"
    return "ok" if ok else "open"


def independence(n, m):
    bad = [sum(1 << j for j in range(n) if (min(i, j), max(i, j)) in m) for i in range(n)]
    def rec(c):
        if not c:
            return 0
        v = c.bit_length() - 1
        c ^= 1 << v
        return max(rec(c), 1 + rec(c & ~bad[v]))
    return rec((1 << n) - 1)


def children(job):
    n, N, E = job
    B, _ = layout_info(n, E)
    k, s, out = len({r for *_, r in E}), N - 9, {}
    for i, j in itertools.combinations(range(n), 2):
        if B[i].bit_count() >= s or B[j].bit_count() >= s:
            continue
        for r in range(min(k + 1, N)):
            if (B[i] | B[j]) >> r & 1:
                continue
            F = E + ((i, j, r),)
            if layout_status(n, N, F) != "dead":
                c = canon(n, F)
                if c not in out:
                    out[c] = F
    return out


def layouts(n, N, cap, mapper):
    """All feasible layouts. No qubit is paired in more than N-9 settings (sources.md)."""
    level, good = {(): ()}, []
    while level:
        for E in level.values():
            if layout_status(n, N, E) == "ok" and independence(n, layout_info(n, E)[1]) <= cap:
                good.append(E)
        nxt = {}
        for part in mapper(children, [(n, N, E) for E in level.values()]):
            nxt.update(part)
        level = nxt
    return good


UNI = {}


def universe(k):
    """Columns on k settings: splits into three letters, each used at least three times, up to renaming."""
    if k not in UNI:
        cols = []
        def gen(r, a):
            if r == k:
                if min(x.bit_count() for x in a) >= 3:
                    cols.append(tuple(a))
                return
            for s in range(3):
                b = list(a)
                b[s] |= 1 << r
                if sum(max(0, 3 - x.bit_count()) for x in b) <= k - r - 1:
                    gen(r + 1, b)
                if not a[s]:
                    break
        gen(0, [0, 0, 0])
        R = [[int("".join("1" if c[s] >> r & 1 else "0" for c in reversed(cols)) or "0", 2) for s in range(3)]
             for r in range(k)]
        UNI[k] = cols, R
    return UNI[k]


def solve_layout(job):
    """Letters for one layout: a tuple of columns, or None if the exhaustive search finds none."""
    n, N, E = job
    B, m = layout_info(n, E)
    mult = [[m.get((min(i, j), max(i, j)), 0) for j in range(n)] for i in range(n)]
    rows = [[r for r in range(N) if not B[i] >> r & 1] for i in range(n)]
    uni = [universe(len(rows[i])) for i in range(n)]
    used = 0
    for b in B:
        used |= b
    pure = [r for r in range(N) if not used >> r & 1]

    def column(i, k):
        return tuple(sum(1 << rows[i][t] for t in range(len(rows[i])) if x >> t & 1) for x in uni[i][0][k])

    def filt(col, i, q):
        """Bitset of columns of qubit i that cover the pair with `col`, given q Bell settings for the pair."""
        if q >= 3:
            return -1
        R = uni[i][1]
        H = [[0] * 3 for _ in range(3)]
        for t, r in enumerate(rows[i]):
            for a in range(3):
                if col[a] >> r & 1:
                    h, g = H[a], R[t]
                    h[0] |= g[0]; h[1] |= g[1]; h[2] |= g[2]
                    break
        lines = H + [list(c) for c in zip(*H)]
        res = -1
        for x, y, z in lines:          # at most q of the three cells may be missing
            res &= x & y & z if q == 0 else (x & y | x & z | y & z if q == 1 else x | y | z)
        return res

    def bits(x):
        while x:
            l = x & -x
            yield l.bit_length() - 1
            x ^= l

    sol = [None] * n

    def rec(cand):
        if not cand:
            return True
        v = min(cand, key=lambda i: cand[i].bit_count())
        rest = {i: c for i, c in cand.items() if i != v}
        for k in bits(cand[v]):
            sol[v] = column(v, k)
            new = {}
            for i, c in rest.items():
                c &= filt(sol[v], i, mult[v][i])
                if not c:
                    break
                new[i] = c
            else:
                if rec(new):
                    return True
        return False

    def letters(col, rs):
        return [next(a for a in range(3) if col[a] >> r & 1) for r in rs]

    size = [b.bit_count() for b in B]
    v = max(range(n), key=lambda i: size[i])
    w = max((i for i in range(n) if i != v and not mult[v][i]), key=lambda i: size[i])
    every = {i: (1 << len(uni[i][0])) - 1 for i in range(n)}
    for k in range(len(uni[v][0])):
        A = column(v, k)
        blocks = [(a, len(list(g))) for a, g in itertools.groupby(letters(A, pure))]
        if len({a for a, _ in blocks}) < len(blocks):      # Bell-free settings can be reordered
            continue
        if len(rows[v]) == len(pure) and [t for _, t in blocks] != sorted(t for _, t in blocks):
            continue
        sol[v] = A
        cand = {i: every[i] & filt(A, i, mult[v][i]) for i in range(n) if i != v}
        if not all(cand.values()):
            continue
        inside = [[r for r in pure if A[a] >> r & 1] for a in range(3)]
        for kw in bits(cand[w]):
            W = column(w, kw)
            if any(l != sorted(l) for l in (letters(W, rs) for rs in inside)):
                continue
            sol[w] = W
            new = {i: c & filt(W, i, mult[w][i]) for i, c in cand.items() if i != w}
            if all(new.values()) and rec(new):
                return tuple(sol)
    return None


def as_design(n, N, E, sol):
    """Turn a solution of the search into settings, choosing the Bell triples."""
    bell = {r: [] for r in range(N)}
    pairs = {}
    for i, j, r in E:
        pairs.setdefault((i, j), []).append(r)
    for (i, j), rs in pairs.items():
        miss = {(a, b) for a in range(3) for b in range(3) if not sol[i][a] & sol[j][b]}
        for ps in itertools.product(PERMS, repeat=len(rs)):
            if miss <= {(a, LET.index(p[a])) for p in ps for a in range(3)}:
                break
        else:
            raise ValueError("no Bell triples")
        for r, p in zip(rs, ps):
            bell[r].append([i, j, p])
    return [{"local": "".join("".join(LET[a] for a in range(3) if sol[i][a] >> r & 1) or "." for i in range(n)),
             "bell": bell[r]} for r in range(N)]


def exhaust(n, N, cap, mapper=map):
    L = layouts(n, N, cap, mapper)
    hits = [(E, s) for E, s in zip(L, mapper(solve_layout, [(n, N, E) for E in L])) if s]
    return len(L), hits


# ---------------------------------------------------------------- main
def quick():
    for n in (2, 3, 4):
        k, ok = lemma(n)
        report(f"lemma, {n} qubits: every maximal commuting set is Bell pairs plus letters", ok, f"{k} maximal sets")

    for name, n, D in (("4 qubits, 9 local settings", 4, local(CA9_4)),
                       ("7 qubits, 12 local settings", 7, local(CA12_7)),
                       ("8 qubits, 11 settings", 8, doubled(CA9_4)),
                       ("10 qubits, 13 settings", 10, doubled(CA11_5)),
                       ("14 qubits, 14 settings", 14, doubled(CA12_7))):
        size = int(name.split(", ")[1].split()[0])
        report(f"design: {name}", len(D) == size and not missing(n, D))
    D = [{"local": s["local"][:10] + ("X" if s["bell"] else s["local"][10]), "bell": s["bell"][:5]}
         for s in doubled(CA12_7)]
    report("design: 11 qubits, 14 settings (cut from the design for 14)", len(D) == 14 and not missing(11, D))

    most = max(3 * p + (4 - 2 * p) * (3 - 2 * p) // 2 for p in range(3))
    report("lower bound: 4 qubits need 54/6 = 9 settings", most == 6)
    k, hits = exhaust(5, 10, 5)
    report("lower bound: no design for 5 qubits with 10 settings", not hits, f"{k} layouts, all excluded")
    k, hits = exhaust(9, 11, 5)
    report("lower bound: no design for 9 qubits with 11 settings", not hits, f"{k} layouts, all excluded")
    k, hits = exhaust(8, 11, 5)
    ok = len(hits) == 1 and not missing(8, as_design(8, 11, *hits[0]))
    report("positive control: the same search finds 8 qubits with 11 settings", ok, f"{k} layouts, {len(hits)} solvable")

    print("Negative controls (each must be rejected)")
    good = doubled(CA9_4)
    report("reject: 8-qubit design with one setting removed",
           all(missing(8, good[:i] + good[i + 1:]) for i in range(11)))
    swap = [dict(s) for s in good]
    swap[-1] = swap[-2]
    report("reject: 8-qubit design with the same Bell setting twice", bool(missing(8, swap)))
    report("reject: 8-qubit local part alone", bool(missing(8, good[:9])))
    one = [dict(s) for s in good]
    one[0] = {"local": "Y" + one[0]["local"][1:], "bell": []}
    report("reject: 8-qubit design with one letter changed", bool(missing(8, one)))
    for label, s in (("a qubit in two Bell pairs", {"local": "...", "bell": [[0, 1, "XYZ"], [1, 2, "XYZ"]]}),
                     ("a Bell triple XXY", {"local": "..X", "bell": [[0, 1, "XXY"]]}),
                     ("a letter on a paired qubit", {"local": "X.X", "bell": [[0, 1, "XYZ"]]})):
        try:
            missing(3, [s])
            report("reject: " + label, False)
        except ValueError:
            report("reject: " + label, True)
    report("reject: XX with XY as jointly measurable", not commute({0: "X", 1: "X"}, {0: "X", 1: "Y"}))


def nine():
    from multiprocessing import Pool
    t = time.time()
    with Pool(min(8, os.cpu_count() or 1)) as pool:        # small jobs, about 0.1 GiB each
        mapper = lambda f, jobs: pool.imap(f, jobs, chunksize=1 + len(jobs) // 200)
        # cap 7: eight qubits that are never paired with each other need 13 settings (CAN(8,3)=13, Ref. 3)
        k, hits = exhaust(9, 12, 7, mapper)
        report("lower bound: no design for 9 qubits with 12 settings", not hits,
               f"{k} layouts, all excluded, {time.time() - t:.0f} s")


def main(argv):
    if argv[:1] == ["--design"] and len(argv) == 2:
        d = json.load(open(argv[1]))
        n, S = d["n"], d["settings"]
        try:
            miss = missing(n, S)
        except (ValueError, KeyError, TypeError) as e:
            print("INVALID:", e)
            return 2
        print(f"{n} qubits, {len(S)} settings, {len(miss)} Pauli strings missing")
        print("DESIGN VALID" if not miss else "DESIGN INCOMPLETE, for example " + str(sorted(miss)[0]))
        if not miss and n >= 11 and len(S) <= 13:
            print("This answers the question: YES")
        return 0 if not miss else 1
    if argv not in ([], ["--nine"]):
        print(__doc__)
        return 2
    quick()
    if argv:
        nine()
    print("The question, 11 qubits with 13 settings, is not decided by this program.")
    print("RESULT: " + ("ALL CHECKS PASSED" if not FAILED else f"{len(FAILED)} CHECKS FAILED"))
    return 1 if FAILED else 0


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))

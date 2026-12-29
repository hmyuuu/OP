#!/usr/bin/env python3
"""Independent verifier: 13 settings cannot read every two-qubit correlation of eleven qubits; 14 can.

  python3 -I -B verify_all.py            all checks, one thread, about half an hour
  python3 -I -B verify_all.py --quick    all checks except the runs with 13 settings (does NOT prove the theorem)

Needs the Python 3.10+ standard library and a C++17 compiler (c++, clang++ or g++; or set CXX).
Section numbers refer to proof.md.  Everything is integer arithmetic.  Timings go to stderr, results to stdout.
Build files are written to ./scratch next to this script and removed at the end.
"""
import itertools, os, re, shutil, subprocess, sys, tempfile, time

LET = "XYZ"
PERMS = ["".join(p) for p in itertools.permutations(LET)]
COUNT = {"PASS": 0, "FAIL": 0}
T0 = time.time()


def check(name, good, note=""):
    k = "PASS" if good else "FAIL"
    COUNT[k] += 1
    print(f"{k}  {name}" + (f"  [{note}]" if note else ""), flush=True)
    print(f"   {time.time() - T0:.0f} s", file=sys.stderr, flush=True)
    return bool(good)


# ------------------------------------------------------------------ Pauli strings, settings, designs
def commute(p, q):
    p, q = dict(p), dict(q)
    return sum(p[i] != q[i] for i in p if i in q) % 2 == 0


def weight12(n):
    out = [((i, a),) for i in range(n) for a in LET]
    return out + [((i, a), (j, b)) for i, j in itertools.combinations(range(n), 2) for a in LET for b in LET]


def reads(n, setting):
    """Pauli strings of weight 1 and 2 read by (letters, pairs).  letters has '.' on paired qubits."""
    loc, pairs = setting
    if len(loc) != n or set(loc) - set("XYZ."):
        raise ValueError("bad letters")
    paired, out = [], set()
    for i, j, p in pairs:
        if not (0 <= i < j < n) or p not in PERMS:
            raise ValueError("bad Bell pair")
        paired += [i, j]
        out |= {((i, a), (j, b)) for a, b in zip(LET, p)}
    if len(set(paired)) != len(paired) or set(paired) != {i for i in range(n) if loc[i] == "."}:
        raise ValueError("Bell pairs do not match the free places")
    free = [i for i in range(n) if loc[i] != "."]
    out |= {((i, loc[i]),) for i in free}
    out |= {((i, loc[i]), (j, loc[j])) for i, j in itertools.combinations(free, 2)}
    if not all(commute(p, q) for p, q in itertools.combinations(out, 2)):
        raise ValueError("strings do not commute")
    return out


def unread(n, design):
    left = set(weight12(n))
    for s in design:
        left -= reads(n, s)
    return left


def rejected(n, design):
    try:
        return bool(unread(n, design))
    except ValueError:
        return True


CA9_4 = ["XXXX", "XYYY", "XZZZ", "YXYZ", "YYZX", "YZXY", "ZXZY", "ZYXZ", "ZZYX"]
CA11_5 = ["ZZXYX", "XZZXY", "ZXZXZ", "XXYYZ", "YZXZZ", "YZYXX", "XYXXX", "XXZZX", "YYZYZ", "ZYYZY", "YXXYY"]
CA12_7 = ["YYXYXYX", "XZZZYZX", "ZXYZXXX", "YYYZZZY", "YZYYYXZ", "ZYXZYYZ", "ZXZYZZZ", "XYZXXXZ", "XXXYZXY",
          "YXZXYYY", "ZZXXXZY", "XZYXZYX"]


def doubled(rows):
    k = len(rows[0])
    return [("".join(c + c for c in r), []) for r in rows] + \
           [("." * 2 * k, [(2 * i, 2 * i + 1, p) for i in range(k)]) for p in ("YZX", "ZXY")]


def cut(design, n):
    """Delete the qubits n, n+1, ...; a qubit that loses its Bell partner is measured along X."""
    out = []
    for loc, pairs in design:
        keep = [(i, j, p) for i, j, p in pairs if j < n]
        lone = {i for i, j, _ in pairs if i < n <= j}
        out.append(("".join("X" if i in lone else loc[i] for i in range(n)), keep))
    return out


# ------------------------------------------------------------------ Section 2: the structure lemma by brute force
def cliques(adj, r, p, x):
    if not p and not x:
        yield frozenset(r)
        return
    piv = max(p | x, key=lambda v: len(adj[v] & p))
    for v in list(p - adj[piv]):
        yield from cliques(adj, r | {v}, p & adj[v], x & adj[v])
        p, x = p - {v}, x | {v}


def matchings(q):
    if not q:
        yield []
        return
    yield from matchings(q[1:])
    for b in q[1:]:
        for m in matchings([c for c in q[1:] if c != b]):
            yield [(q[0], b)] + m


def lemma(n):
    P = weight12(n)
    adj = [{w for w in range(len(P)) if w != v and commute(P[v], P[w])} for v in range(len(P))]
    maximal = {frozenset(P[v] for v in c) for c in cliques(adj, set(), set(range(len(P))), set())}
    normal = set()
    for m in matchings(list(range(n))):
        used = {i for e in m for i in e}
        for ps in itertools.product(PERMS, repeat=len(m)):
            for ls in itertools.product(LET, repeat=n - len(used)):
                it = iter(ls)
                loc = "".join("." if i in used else next(it) for i in range(n))
                normal.add(frozenset(reads(n, (loc, [(i, j, p) for (i, j), p in zip(m, ps)]))))
    return len(maximal), maximal <= normal


# ------------------------------------------------------------------ Section 3: the numerical bounds
def slot_cap(N, n):
    """True if (A) forces at most N-9 Bell slots per qubit.  Otherwise some b > N-9 slots must survive:
    then every other qubit is a partner, so b >= n-1, and N-b >= 9-3q gives the least q for each partner."""
    for b in range(N - 8, N + 1):
        q = max(1, -(-(9 - (N - b)) // 3))
        if q * (n - 1) <= b:
            return False
    return True


# ------------------------------------------------------------------ a second, slower search in Python (small cases)
class PySearch:
    """Same decomposition as the C++ program, written separately.  A column is a tuple of characters."""

    def __init__(self, N):
        self.N, self.S = N, N - 9
        self.uni = {}
        for b in range(self.S + 1):
            for bl in itertools.combinations(range(N), b):
                self.uni[frozenset(bl)] = self.columns(bl)

    def columns(self, bl):
        out = []
        def go(r, w):
            if r == self.N:
                if all(w.count(s) >= 3 for s in "012"):
                    out.append(tuple(w))
                return
            if r in bl:
                go(r + 1, w + ".")
                return
            for s in "012"[:len(set(w) - {"."}) + 1]:
                go(r + 1, w + s)
        go(0, "")
        table = {(r, s): sum(1 << x for x, c in enumerate(out) if c[r] == s) for r in range(self.N) for s in "012"}
        return out, table

    def matching(self, bl, col, q):
        """Bit set of the columns with blank set bl that may be paired q times with col."""
        cols, table = self.uni[bl]
        full = (1 << len(cols)) - 1
        if q >= 3:
            return full
        H = [[0] * 3 for _ in range(3)]
        for r in range(self.N):
            if col[r] != ".":
                for s in range(3):
                    H[int(col[r])][s] |= table[r, str(s)]
        for x, y, z in H + [list(t) for t in zip(*H)]:
            full &= (x & y & z, x & y | x & z | y & z, x | y | z)[q]
        return full

    @staticmethod
    def bits(x):
        while x:
            yield (x & -x).bit_length() - 1
            x &= x - 1

    def normal(self, cols):
        """Complete normal form: refine the settings, branch on ties, keep the least relabelled array."""
        if len(cols) == 1:                       # one column: only the letter counts matter
            c = cols[0]
            return ("".join(str(i) * m for i, m in enumerate(sorted((c.count(s) for s in "012"), reverse=True))) + "." * c.count("."),)
        N, best = self.N, [None]
        def ranks(key):
            o = {k: i for i, k in enumerate(sorted(set(key)))}
            return [o[k] for k in key]
        def refine(h):
            while True:
                sig = [[] for _ in range(N)]
                for c in cols:
                    cell = {s: tuple(sorted(h[r] for r in range(N) if c[r] == s)) for s in "012."}
                    whole = tuple(sorted(cell[s] for s in "012")) + (cell["."],)
                    for r in range(N):
                        sig[r].append((whole, cell[c[r]], c[r] == "."))
                new = ranks([(h[r], tuple(sorted(sig[r]))) for r in range(N)])
                if len(set(new)) == len(set(h)):
                    return new
                h = new
        def go(h):
            h = refine(h)
            groups = {}
            for r in range(N):
                groups.setdefault(h[r], []).append(r)
            ties = [g for _, g in sorted(groups.items()) if len({tuple(c[r] for c in cols) for r in g}) > 1]
            if not ties:
                order = sorted(range(N), key=lambda r: h[r])
                leaf = []
                for c in cols:
                    m = {".": "."}
                    leaf.append("".join(m.setdefault(c[r], str(len(m) - 1)) for r in order))
                leaf = tuple(sorted(leaf))
                if best[0] is None or leaf < best[0]:
                    best[0] = leaf
                return
            seen = set()
            for r in min(ties, key=len):
                w = tuple(c[r] for c in cols)
                if w not in seen:
                    seen.add(w)
                    go([2 * h[x] + (x != r and h[x] == h[r]) for x in range(N)])
        go([0] * N)
        return best[0]

    def independent(self, k, T, most=99):
        """All independent k-sets with at least T blanks, up to equivalence (Section 4.1)."""
        size = lambda c: c.count(".")
        level = {self.normal((c,)) for bl, (cols, _) in self.uni.items() if len(bl) * k >= T and len(bl) <= most for c in cols}
        for m in range(1, k):
            nxt = set()
            for A in level:
                tot, low = sum(map(size, A)), min(map(size, A))
                for bl in self.uni:
                    if len(bl) <= low and (tot + len(bl)) * k >= T * (m + 1):
                        x = -1
                        for c in A:
                            x &= self.matching(bl, c, 0)
                            if not x:
                                break
                        nxt |= {self.normal(A + (self.uni[bl][0][t],)) for t in self.bits(x)}
            level = nxt
        return level

    def extend(self, n, k, A):
        """Section 4.2: add n-k more qubits to the independent set A.  Returns a design (columns, pairs) or None."""
        N = self.N
        def ok(cols, open_, adj):
            m = len(cols)
            for J in itertools.combinations(range(m), k + 1):
                if all(b not in adj[a] for a, b in itertools.combinations(J, 2)):
                    return False
            for J in itertools.combinations(range(m), k):
                if all(b not in adj[a] for a, b in itertools.combinations(J, 2)):
                    if sum(len(open_[a]) for a in J) < n - m:
                        return False
            return all(sum(r in o for o in open_) <= n - m for r in range(N))
        def rec(cols, open_, adj, pairs):
            m = len(cols)
            if m == n:
                return (cols, pairs) if not any(open_) else None
            i0, r0 = next((i, r) for i in range(k) for r in sorted(open_[i]))
            for bl, (uni, _) in self.uni.items():
                if r0 not in bl:
                    continue
                rows = sorted(bl)
                for who in itertools.product(*[[i0] if r == r0 else [None] + [i for i in range(m) if r in open_[i]] for r in rows]):
                    x = -1
                    for i in range(m):
                        x &= self.matching(bl, cols[i], who.count(i))
                        if not x:
                            break
                    if not x:
                        continue
                    o2 = [set(o) for o in open_] + [{r for r, i in zip(rows, who) if i is None}]
                    a2 = [set(a) for a in adj] + [set()]
                    p2 = list(pairs)
                    for r, i in zip(rows, who):
                        if i is not None:
                            o2[i].discard(r); a2[i].add(m); a2[m].add(i); p2.append((i, m, r))
                    if not ok(cols + (uni[0],), o2, a2):
                        continue
                    for t in self.bits(x):
                        got = rec(cols + (uni[t],), o2, a2, p2)
                        if got:
                            return got
            return None
        start = [{r for r in range(N) if c[r] == "."} for c in A]
        return rec(tuple(A), start, [set() for _ in A], [])

    def decide(self, n):
        """(number of independent sets for each k, first design found or None)"""
        counts, hit, k = {}, None, -(-n // (self.S + 1))
        while k < n and self.independent(k, 0, most=0):     # blanks can be filled, so no full array means no set
            sets = self.independent(k, n - k)
            counts[k] = len(sets)
            for A in sorted(sets):
                hit = hit or self.extend(n, k, A)
            k += 1
        return counts, hit


def explicit(n, N, rows, pairs):
    """Turn letters and pairing into a design with explicit Bell triples; None if no choice works."""
    trip = {}
    for i, j in {(i, j) for i, j, _ in pairs}:
        rs = [r for a, b, r in pairs if (a, b) == (i, j)]
        need = set(itertools.product(LET, LET)) - {(rows[r][i], rows[r][j]) for r in range(N)}
        for ps in itertools.product(PERMS, repeat=len(rs)):
            if need <= {ab for p in ps for ab in zip(LET, p)}:
                trip.update({(i, j, r): p for r, p in zip(rs, ps)})
                break
        else:
            return None
    return [(rows[r], [(i, j, trip[i, j, r]) for i, j, s in pairs if s == r]) for r in range(N)]


# ------------------------------------------------------------------ the C++ program (Section 4)
CPP = r'''
// Exhaustive search used by verify_all.py.   usage: search N n [firstonly] [k-list]
// Decides whether n qubits can be served by N settings.  S = N-9 is the cap on Bell slots per qubit.
// No external library.  One thread.
#include <algorithm>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <functional>
#include <string>
#include <unordered_set>
#include <vector>
using namespace std;
typedef uint64_t u64; typedef uint32_t u32;
static int N, n, S, FULL;
static int pc(u32 x) { return __builtin_popcount(x); }

// ---------- arrays: one column = 2 bits per setting, value 3 = Bell slot (blank) ----------
struct Arr { int k; u32 c[10]; bool operator==(const Arr& o) const { return k == o.k && !memcmp(c, o.c, 4 * k); } };
static u64 mix(u64 x) { x += 0x9e3779b97f4a7c15ull; x = (x ^ x >> 30) * 0xbf58476d1ce4e5b9ull; x = (x ^ x >> 27) * 0x94d049bb133111ebull; return x ^ x >> 31; }
struct HashArr { size_t operator()(const Arr& a) const { u64 h = a.k; for (int i = 0; i < a.k; i++) h = mix(h ^ a.c[i]); return h; } };
typedef unordered_set<Arr, HashArr> Set;

// Normal form.  Every leaf is a true relabelling of A (settings, qubits, letters), so two arrays that
// share a normal form are equivalent.  Failure to merge equivalent arrays only costs time.
struct Canon {
  const Arr* A; int k; Arr best; bool have; int leaves;
  void refine(u64* h) {
    int cells = count(h);
    for (;;) {
      u64 g[13] = {0};
      for (int i = 0; i < k; i++) {
        u64 s[4] = {0}; u32 c = A->c[i];
        for (int r = 0; r < N; r++) s[c >> 2 * r & 3] += mix(h[r]);
        u64 col = mix(s[0]) + mix(s[1]) + mix(s[2]) + mix(s[3] ^ 77);
        for (int x = 0; x < 4; x++) s[x] = mix(s[x] * 3 + col + (x == 3));
        for (int r = 0; r < N; r++) g[r] += s[c >> 2 * r & 3];
      }
      for (int r = 0; r < N; r++) h[r] = mix(h[r] ^ mix(g[r]));
      int m = count(h); if (m == cells) return; cells = m;
    }
  }
  int count(const u64* h) { u64 t[13]; memcpy(t, h, 8 * N); sort(t, t + N); return unique(t, t + N) - t; }
  void go(const u64* h0) {
    if (leaves > 5000) return;
    u64 h[13]; memcpy(h, h0, sizeof h); refine(h);
    int ord[13]; for (int r = 0; r < N; r++) ord[r] = r;
    sort(ord, ord + N, [&](int a, int b) { return h[a] < h[b]; });
    int bs = 99, bp = -1;
    for (int p = 0; p < N;) { int q = p; while (q < N && h[ord[q]] == h[ord[p]]) q++; if (q - p > 1 && q - p < bs) { bs = q - p; bp = p; } p = q; }
    if (bp < 0) {
      leaves++; Arr L; L.k = k;
      for (int i = 0; i < k; i++) { int map[4] = {-1, -1, -1, 3}, nx = 0; u32 w = 0;
        for (int r = 0; r < N; r++) { int x = A->c[i] >> 2 * ord[r] & 3; if (map[x] < 0) map[x] = nx++; w |= (u32)map[x] << 2 * r; } L.c[i] = w; }
      sort(L.c, L.c + k);
      if (!have || memcmp(L.c, best.c, 4 * k) < 0) { best = L; have = true; }
      return;
    }
    u32 seen[13]; int ns = 0;
    for (int x = 0; x < bs; x++) {                       // equal settings give equal leaves: try one of them
      u32 w = 0; for (int i = 0; i < k; i++) w = w << 2 | (A->c[i] >> 2 * ord[bp + x] & 3);
      bool dup = false; for (int y = 0; y < ns; y++) dup |= seen[y] == w; if (dup) continue; seen[ns++] = w;
      u64 t = h[ord[bp + x]]; h[ord[bp + x]] = mix(t ^ 12345); go(h); h[ord[bp + x]] = t; }
  }
  Arr run(const Arr& a) { A = &a; k = a.k; have = false; leaves = 0; u64 h[13] = {0}; go(h); return best; }
};
static Arr canon(const Arr& a) { static Canon C; return C.run(a); }

// ---------- all columns for a given blank set, letters up to renaming, each letter at least 3 times ----------
struct Uni { vector<u32> col; vector<u64> R; int W = 0; };     // R[(3r+s)W + w]: column has letter s in setting r
static vector<Uni> UB;
static void build(int bl) {
  Uni& u = UB[bl];
  function<void(int, u32, int, int, int, int)> g = [&](int r, u32 w, int a, int b, int c, int used) {
    if (r == N) { if (a >= 3 && b >= 3 && c >= 3) u.col.push_back(w); return; }
    if (bl >> r & 1) { g(r + 1, w | 3u << 2 * r, a, b, c, used); return; }
    g(r + 1, w, a + 1, b, c, max(used, 1));
    if (used >= 1) g(r + 1, w | 1u << 2 * r, a, b + 1, c, max(used, 2));
    if (used >= 2) g(r + 1, w | 2u << 2 * r, a, b, c + 1, 3);
  };
  g(0, 0, 0, 0, 0, 0);
  u.W = (u.col.size() + 63) / 64; u.R.assign((size_t)3 * N * u.W, 0);
  for (size_t x = 0; x < u.col.size(); x++) for (int r = 0; r < N; r++) { int s = u.col[x] >> 2 * r & 3; if (s < 3) u.R[(size_t)(3 * r + s) * u.W + (x >> 6)] |= 1ull << (x & 63); }
}
static u32 blanks(u32 c) { u32 b = 0; for (int r = 0; r < N; r++) if ((c >> 2 * r & 3) == 3) b |= 1u << r; return b; }
// H[3a+s]: columns of the universe that show the letter pair (a,s) with column c
static void pairs_shown(u32 c, const Uni& u, vector<u64>& H) {
  int W = u.W; H.assign((size_t)9 * W, 0);
  for (int r = 0; r < N; r++) { int a = c >> 2 * r & 3; if (a == 3) continue;
    for (int s = 0; s < 3; s++) { u64* h = &H[(size_t)(3 * a + s) * W]; const u64* p = &u.R[(size_t)(3 * r + s) * W]; for (int w = 0; w < W; w++) h[w] |= p[w]; } }
}
static void init_mask(const Uni& u, vector<u64>& m) { m.assign(u.W, ~0ull); if (u.col.size() % 64) m[u.W - 1] = (1ull << u.col.size() % 64) - 1; }

// add to `out` every one-column extension of A by a column with blank set bl (all letter pairs shown)
static void extend(const Arr& A, int bl, Set& out) {
  const Uni& u = UB[bl]; int W = u.W; if (!W) return; static vector<u64> H, m; init_mask(u, m);
  for (int i = 0; i < A.k; i++) { pairs_shown(A.c[i], u, H); for (int x = 0; x < 9; x++) { const u64* h = &H[(size_t)x * W]; for (int w = 0; w < W; w++) m[w] &= h[w]; } }
  Arr B = A; B.k++;
  for (int w = 0; w < W; w++) for (u64 x = m[w]; x; x &= x - 1) { B.c[A.k] = u.col[64 * w + __builtin_ctzll(x)]; out.insert(canon(B)); }
}

// ---------- stage 1a: independent sets of k qubits with at least T Bell slots, built with slots descending ----------
static vector<Arr> indep_direct(int k, int T) {
  Set lev; Arr E; E.k = 0;
  for (int bl = 0; bl <= FULL; bl++) if (pc(bl) <= S && pc(bl) * k >= T) for (u32 c : UB[bl].col) { E.k = 1; E.c[0] = c; lev.insert(canon(E)); }
  for (int m = 1; m < k; m++) { Set nx;
    for (auto& A : lev) { int tot = 0, mn = S; for (int i = 0; i < m; i++) { int b = pc(blanks(A.c[i])); tot += b; mn = min(mn, b); }
      for (int bl = 0; bl <= FULL; bl++) { int b = pc(bl); if (b > mn || (tot + b) * k < T * (m + 1)) continue; bool ok = true; for (int i = 0; i < m; i++) if (pc(bl | blanks(A.c[i])) > S) ok = false; if (ok) extend(A, bl, nx); } }
    lev.swap(nx); }
  return vector<Arr>(lev.begin(), lev.end());
}
// ---------- stage 1b: all full covering arrays CA(N;k,3), then blank as many entries as possible ----------
static vector<vector<Arr>> CA;
static void classify(int upto) {
  if (CA.empty()) { Set s; for (u32 c : UB[0].col) { Arr E; E.k = 1; E.c[0] = c; s.insert(canon(E)); } CA.resize(2); CA[1].assign(s.begin(), s.end()); }
  while ((int)CA.size() <= upto && !CA.back().empty()) { Set s; for (auto& A : CA.back()) extend(A, 0, s); CA.emplace_back(s.begin(), s.end());
    printf("CA(%d;%zu,3) classes %zu\n", N, CA.size() - 1, CA.back().size()); fflush(stdout); }
}
static vector<Arr> indep_blanked(int k, int T) {
  Set out;
  for (auto& A : CA[k]) {
    static u32 P[10][10][9]; memset(P, 0, sizeof P);
    for (int i = 0; i < k; i++) for (int j = 0; j < k; j++) if (i != j) for (int r = 0; r < N; r++) P[i][j][3 * (A.c[i] >> 2 * r & 3) + (A.c[j] >> 2 * r & 3)] |= 1u << r;
    auto fine = [&](int i, int j, u32 b) { for (int x = 0; x < 9; x++) if (!(P[i][j][x] & ~b)) return false; return true; };
    vector<u32> sets[10]; int suf[11];
    for (int i = 0; i < k; i++) { function<void(u32, int)> g = [&](u32 b, int st) { sets[i].push_back(b); if (pc(b) == S) return; for (int r = st; r < N; r++) { u32 c = b | 1u << r; bool ok = true; for (int j = 0; j < k && ok; j++) if (j != i) ok = fine(i, j, c); if (ok) g(c, r + 1); } }; g(0, 0);
      sort(sets[i].begin(), sets[i].end(), [](u32 a, u32 b) { return pc(a) != pc(b) ? pc(a) > pc(b) : a < b; }); }
    suf[k] = 0; for (int i = k - 1; i >= 0; i--) suf[i] = suf[i + 1] + pc(sets[i][0]);
    u32 B[10]; function<void(int, int)> rec = [&](int i, int tot) {
      if (i == k) { Arr C = A; for (int c = 0; c < k; c++) for (int r = 0; r < N; r++) if (B[c] >> r & 1) C.c[c] |= 3u << 2 * r; out.insert(canon(C)); return; }
      for (u32 b : sets[i]) { if (tot + pc(b) + suf[i + 1] < T) break; bool ok = true; for (int j = 0; j < i && ok; j++) ok = fine(i, j, b | B[j]); if (ok) { B[i] = b; rec(i + 1, tot + pc(b)); } } };
    rec(0, 0); }
  return vector<Arr>(out.begin(), out.end());
}

// ---------- stage 2: add the other qubits, one at a time ----------
struct Col { u32 c; int B, H, adj; };                      // letters, Bell slots, slots still without partner, partners so far
struct Cache { vector<int> stamp; vector<vector<u64>> F; int cur = 0; };   // F[3*bl+q]: columns compatible with this one if paired q times
static Col st[14]; static Cache ca[14]; static int K, B0; static u64 nodes[15]; static bool firstonly, stopped; static u64 sols;
struct Edge { int i, j, r; }; static vector<Edge> edges; static vector<string> shown;
static const u64* compat(int i, int bl, int q) {
  Cache& C = ca[i]; if (C.stamp.empty()) { C.stamp.assign(FULL + 1, -1); C.F.resize(3 * (FULL + 1)); }
  if (C.stamp[bl] != C.cur) { C.stamp[bl] = C.cur; const Uni& u = UB[bl]; int W = u.W; static vector<u64> H; pairs_shown(st[i].c, u, H);
    for (int t = 0; t < 3; t++) { auto& f = C.F[3 * bl + t]; init_mask(u, f);
      for (int l = 0; l < 6; l++) { const u64 *x, *y, *z; if (l < 3) { x = &H[(size_t)3 * l * W]; y = x + W; z = y + W; } else { x = &H[(size_t)(l - 3) * W]; y = x + 3 * W; z = y + 3 * W; }
        if (t == 0) for (int w = 0; w < W; w++) f[w] &= x[w] & y[w] & z[w];           // in each line, at most t letter pairs are unread
        else if (t == 1) for (int w = 0; w < W; w++) f[w] &= (x[w] & y[w]) | (x[w] & z[w]) | (y[w] & z[w]);
        else for (int w = 0; w < W; w++) f[w] &= x[w] | y[w] | z[w]; } } }
  return C.F[3 * bl + q].data();
}
struct Cand { u32 c; int bl; signed char p[5]; };         // p[t]: partner of the t-th slot, or -1
static void candidates(int m, int c0, int r0, vector<Cand>& out, size_t lim) {
  out.clear(); int rem = n - m - 1, hc[13] = {0}; static vector<u64> mask;
  for (int i = 0; i < m; i++) for (int r = 0; r < N; r++) hc[r] += st[i].H >> r & 1;
  static vector<int> bls; if (bls.empty()) for (int b = 1; b <= FULL; b++) if (pc(b) <= S) bls.push_back(b);
  for (int bl : bls) { if (!(bl >> r0 & 1)) continue; const Uni& u = UB[bl]; int W = u.W;
    int need[14], sum = 0; bool ok = true;
    for (int i = 0; i < m && ok; i++) { int v = pc(bl | st[i].B) - S; need[i] = max(v > 0 ? (v + 2) / 3 : 0, i == c0 ? 1 : 0); sum += need[i]; if (need[i] > pc(bl & st[i].H)) ok = false; }
    if (!ok || sum > pc(bl)) continue;
    int rows[5], nr = 0, asg[5], q[14] = {0}; for (int r = 0; r < N; r++) if (bl >> r & 1) rows[nr++] = r;
    function<void(int)> go = [&](int t) {
      if (out.size() >= lim) return;
      if (t < nr) { int r = rows[t]; if (r != r0 && hc[r] + 1 <= rem) { asg[t] = -1; go(t + 1); }   // partner comes later
        for (int i = 0; i < m; i++) if ((st[i].H >> r & 1) && (r != r0 || i == c0)) { asg[t] = i; q[i]++; go(t + 1); q[i]--; } return; }
      for (int i = 0; i < m; i++) if (q[i] < need[i]) return;
      init_mask(u, mask); for (int i = 0; i < m; i++) if (q[i] < 3) { const u64* f = compat(i, bl, q[i]); u64 any = 0; for (int w = 0; w < W; w++) any |= mask[w] &= f[w]; if (!any) return; }
      for (int w = 0; w < W; w++) for (u64 x = mask[w]; x; x &= x - 1) { Cand c; c.c = u.col[64 * w + __builtin_ctzll(x)]; c.bl = bl; for (int y = 0; y < nr; y++) c.p[y] = asg[y]; out.push_back(c); if (out.size() >= lim) return; } };
    go(0); if (out.size() >= lim) return; }
}
// Every independent set of K qubits must still reach all missing qubits, must not have more slots than the
// first one, and no independent set may have K+1 qubits.
static bool sets_ok(int m, int from, int avail, int cnt, int half, int slots) {
  if (cnt == K) return !avail && half >= n - m && slots <= B0;
  for (int i = from; i < m; i++) if (avail >> i & 1) if (!sets_ok(m, i + 1, avail & ~st[i].adj & ~(1 << i), cnt + 1, half + pc(st[i].H), slots + pc(st[i].B))) return false;
  return true;
}
static void rec(int m) {
  nodes[m]++; int left = n - m;
  if (left == 0) { for (int i = 0; i < n; i++) if (st[i].H) return; sols++; if (shown.empty()) for (int r = 0; r < N; r++) { string s; for (int i = 0; i < n; i++) s += "XYZ."[st[i].c >> 2 * r & 3]; for (auto& e : edges) if (e.r == r) s += " " + to_string(e.i) + "-" + to_string(e.j); shown.push_back(s); } if (firstonly) stopped = true; return; }
  for (int r = 0; r < N; r++) { int h = 0; for (int i = 0; i < m; i++) h += st[i].H >> r & 1; if (h > left) return; }
  vector<Cand> best, cur; bool have = false;
  for (int i = 0; i < K; i++) for (int r = 0; r < N; r++) if (st[i].H >> r & 1) { candidates(m, i, r, cur, have ? best.size() : ~(size_t)0); if (!have || cur.size() < best.size()) { best.swap(cur); have = true; } if (best.empty()) return; }
  if (!have) return;
  for (auto& c : best) { Col save[14]; memcpy(save, st, sizeof save); st[m] = {c.c, c.bl, 0, 0}; ca[m].cur++; size_t e0 = edges.size();
    for (int r = 0, t = 0; r < N; r++) if (c.bl >> r & 1) { int i = c.p[t++]; if (i < 0) st[m].H |= 1 << r; else { st[i].H &= ~(1 << r); st[i].adj |= 1 << m; st[m].adj |= 1 << i; edges.push_back({i, m, r}); } }
    if (sets_ok(m + 1, 0, (1 << (m + 1)) - 1, 0, 0, 0)) rec(m + 1);
    edges.resize(e0); memcpy(st, save, sizeof save); if (stopped) return; }
}
int main(int ac, char** av) {
  N = atoi(av[1]); n = atoi(av[2]); firstonly = ac > 3 && atoi(av[3]); S = N - 9; FULL = (1 << N) - 1;
  if (getenv("SLOTCAP")) S = atoi(getenv("SLOTCAP"));     // used only by a negative control
  UB.resize(FULL + 1); for (int b = 0; b <= FULL; b++) if (pc(b) <= S) build(b);
  int klo = (n + S) / (S + 1); const char* only = ac > 4 ? av[4] : 0;             // a graph of degree <= S has an independent set of n/(S+1)
  int part = ac > 5 ? atoi(av[5]) : 0, parts = ac > 6 ? atoi(av[6]) : 1;
  for (K = klo; K <= n && !stopped; K++) { if (only && !strchr(only, '0' + K)) continue; int T = n - K; vector<Arr> I;
    if (K <= 5 && T > K) I = indep_direct(K, T); else { classify(K); if ((int)CA.size() <= K || CA[K].empty()) { printf("k>=%d: no covering array, stop\n", K); break; } I = indep_blanked(K, T); }
    sort(I.begin(), I.end(), [](const Arr& a, const Arr& b) { return memcmp(a.c, b.c, 4 * a.k) < 0; });
    memset(nodes, 0, sizeof nodes); u64 s0 = sols; printf("k=%d T=%d independent sets %zu", K, T, I.size()); fflush(stdout);
    int valid = 0;                                      // caches of the first K columns are kept between runs
    for (size_t x = part; x < I.size() && !stopped; x += parts) { B0 = 0; for (int i = 0; i < K; i++) { int b = blanks(I[x].c[i]); if (st[i].c != I[x].c[i] || ca[i].cur == 0 || i >= valid) ca[i].cur++; st[i] = {I[x].c[i], b, b, 0}; B0 += pc(b); } rec(K); valid = K; }
    printf(" nodes"); for (int i = K; i <= n; i++) printf(" %llu", (unsigned long long)nodes[i]); printf(" designs %llu\n", (unsigned long long)(sols - s0)); fflush(stdout); }
  for (auto& s : shown) printf("ROW %s\n", s.c_str());
  printf("RESULT N=%d n=%d designs %s\n", N, n, sols ? "FOUND" : "NONE");
}
'''


class Cpp:
    def __init__(self, folder):
        self.exe = os.path.join(folder, "search")
        src = self.exe + ".cpp"
        with open(src, "w") as f:
            f.write(CPP)
        cxx = os.environ.get("CXX") or next((c for c in ("c++", "clang++", "g++") if shutil.which(c)), None)
        if not cxx:
            raise SystemExit("NOT VERIFIED: no C++ compiler found")
        subprocess.run([cxx, "-std=c++17", "-O3", src, "-o", self.exe], check=True, env={**os.environ, "TMPDIR": folder})

    def run(self, N, n, first=0, ks="", cap=None):
        env = {**os.environ, **({"SLOTCAP": str(cap)} if cap is not None else {})}
        out = subprocess.run([self.exe, str(N), str(n), str(first)] + ([ks] if ks else []), check=True,
                             capture_output=True, text=True, env=env).stdout
        r = {"CA": {int(k): int(c) for k, c in re.findall(rf"CA\({N};(\d+),3\) classes (\d+)", out)}, "sets": {}, "nodes": {}, "hits": {}}
        for k, sets, nodes, hits in re.findall(r"k=(\d+) T=\d+ independent sets (\d+) nodes ([\d ]+) designs (\d+)", out):
            r["sets"][int(k)], r["nodes"][int(k)], r["hits"][int(k)] = int(sets), nodes, int(hits)
        r["stop"] = [int(k) for k in re.findall(r"k>=(\d+): no covering array", out)]
        r["found"] = f"RESULT N={N} n={n} designs FOUND" in out
        r["none"] = f"RESULT N={N} n={n} designs NONE" in out
        rows, pairs = [], []
        for t, line in enumerate(re.findall(r"^ROW (.*)$", out, re.M)):
            loc, *ps = line.split()
            rows.append(loc)
            pairs += [tuple(map(int, p.split("-"))) + (t,) for p in ps]
        r["design"] = explicit(n, N, rows, pairs) if rows else None
        return r


# Kokkala et al., arXiv:1901.03594v2, Table 1, column "# CA" for v = 3
PUBLISHED = {10: {2: 1, 3: 3, 4: 2, 5: 0}, 11: {2: 3, 3: 20, 4: 27, 5: 3, 6: 0},
             12: {2: 7, 3: 134, 4: 987, 5: 891, 6: 13, 7: 1, 8: 0},
             13: {2: 16, 3: 937, 4: 53523, 5: 739845, 6: 752165, 7: 24934, 8: 5, 9: 4, 10: 0}}


def main(quick):
    print("1. Structure lemma (Section 2), all sets of commuting strings of weight one and two")
    for n in (2, 3, 4):
        k, ok = lemma(n)
        check(f"lemma for {n} qubits", ok, f"{k} maximal sets, all of the stated form")

    print("2. Designs (Section 5), every string checked")
    D14, D10, D8 = doubled(CA12_7), doubled(CA11_5), doubled(CA9_4)
    check("14 settings serve 14 qubits", len(D14) == 14 and not unread(14, D14))
    for n in (13, 12, 11):
        check(f"14 settings serve {n} qubits", len(cut(D14, n)) == 14 and not unread(n, cut(D14, n)))
    check("13 settings serve 10 qubits", len(D10) == 13 and not unread(10, D10))
    check("11 settings serve 8 qubits", len(D8) == 11 and not unread(8, D8))

    print("3. Negative controls for the design checker (each must be rejected)")
    D11 = cut(D14, 11)
    check("reject: 11-qubit design with any one setting removed", all(rejected(11, D11[:i] + D11[i + 1:]) for i in range(14)))
    check("reject: the same Bell setting twice", rejected(11, D11[:13] + D11[12:13]))
    check("reject: 14-qubit design without its Bell settings", rejected(14, D14[:12]))
    flip = lambda s, i: (s[0][:i] + LET[(LET.index(s[0][i]) + 1) % 3] + s[0][i + 1:], s[1])
    check("reject: 8-qubit design with any one letter changed",
          all(rejected(8, D8[:t] + [flip(D8[t], i)] + D8[t + 1:]) for t in range(9) for i in range(8)))
    check("reject: a qubit in two Bell pairs", rejected(3, [("...", [(0, 1, "XYZ"), (1, 2, "XYZ")])]))
    check("reject: Bell triple XXY", rejected(3, [("..X", [(0, 1, "XXY")])]))
    check("reject: a letter on a paired qubit", rejected(3, [("X.X", [(0, 1, "XYZ")])]))

    print("4. Bounds (Section 3)")
    check("11 qubits, 13 settings: at most 4 Bell slots per qubit", slot_cap(13, 11))
    check("the same step for the control cases", all(slot_cap(*x) for x in ((11, 8), (11, 9), (12, 9), (13, 10))))
    check("negative control: the step fails for 5 qubits, 13 settings", not slot_cap(13, 5))
    check("11 qubits with at most 4 partners each: 3 are mutually unpaired", -(-11 // 5) == 3)

    base = os.path.join(os.path.dirname(os.path.abspath(__file__)), "scratch")
    os.makedirs(base, exist_ok=True)
    folder = tempfile.mkdtemp(prefix="verify_", dir=base)
    try:
        cpp = Cpp(folder)
        print("5. Two separate searches on small cases (Python and C++)")
        py = PySearch(11)
        classes = {k: len(py.independent(k, 0, most=0)) for k in (2, 3, 4, 5, 6)}
        check("Python: covering arrays with 11 settings match the published counts", classes == PUBLISHED[11], str(classes))
        p8, p9, c8, c9 = py.decide(8), py.decide(9), cpp.run(11, 8), cpp.run(11, 9)
        E = None
        if p8[1]:
            cols, pairs = p8[1]
            E = explicit(8, 11, ["".join("." if c[r] == "." else LET[int(c[r])] for c in cols) for r in range(11)], pairs)
        check("Python: finds a design for 8 qubits with 11 settings", E and len(E) == 11 and not unread(8, E))
        check("C++: finds a design for 8 qubits with 11 settings", c8["found"] and c8["design"] and not unread(8, c8["design"]))
        check("Python: no design for 9 qubits with 11 settings", p9[1] is None)
        check("C++: no design for 9 qubits with 11 settings", c9["none"])
        same = all(p[0].get(k) == c["sets"].get(k) for p, c in ((p8, c8), (p9, c9)) for k in c["sets"])
        check("both programs list the same number of independent sets", same, f"8 qubits {c8['sets']}, 9 qubits {c9['sets']}")
        check("C++: covering arrays with 11 settings match the published counts",
              all(PUBLISHED[11][k] == v for k, v in c9["CA"].items()) and c9["stop"] == [6])
        check("negative control: with the slot cap set too low, the search misses the 8-qubit design", not cpp.run(11, 8, cap=1)["found"])
        r = cpp.run(12, 9)
        check("C++: no design for 9 qubits with 12 settings", r["none"], f"independent sets {r['sets']}")
        check("C++: covering arrays with 12 settings match the published counts", all(PUBLISHED[12][k] == v for k, v in r["CA"].items()) and r["stop"] == [8])

        if not quick:
            print("6. Thirteen settings (Section 4)")
            r = cpp.run(13, 10, 1, "5")
            check("positive control: finds a design for 10 qubits with 13 settings", r["found"] and r["design"] and len(r["design"]) == 13 and not unread(10, r["design"]))
            r = cpp.run(13, 11)
            check("covering arrays with 13 settings match the published counts", r["CA"] == PUBLISHED[13], str(r["CA"]))
            check("no 10 mutually unpaired qubits, so k runs from 3 to 9", r["stop"] == [10] and sorted(r["sets"]) == list(range(3, 10)))
            for k in range(3, 10):
                check(f"no design whose largest unpaired set has {k} qubits", r["hits"].get(k) == 0,
                      f"{r['sets'].get(k)} independent sets with at least {11 - k} Bell slots; nodes {r['nodes'].get(k)}")
            check("no design for 11 qubits with 13 settings", r["none"])
    finally:
        shutil.rmtree(folder)
    print(f"{COUNT['PASS']} checks passed, {COUNT['FAIL']} failed")
    if COUNT["FAIL"]:
        print("RESULT: FAILED")
        return 1
    print("RESULT: quick checks passed; the theorem was NOT checked (run without --quick)" if quick else
          "RESULT: ALL CHECKS PASSED.  N(11) = N(12) = N(13) = N(14) = 14")
    return 0


if __name__ == "__main__":
    if sys.argv[1:] not in ([], ["--quick"]):
        raise SystemExit(__doc__)
    sys.exit(main(bool(sys.argv[1:])))

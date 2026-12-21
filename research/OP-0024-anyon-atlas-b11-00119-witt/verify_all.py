#!/usr/bin/env python3
"""Offline exact checks of the B11-00119 baseline. No third-party packages."""
import argparse
import gzip
import hashlib
import itertools
import json
import math
import os
from functools import lru_cache
from fractions import Fraction
from pathlib import Path
import re
import struct
import sys
import tarfile

for key in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "RAYON_NUM_THREADS"):
    os.environ[key] = "1"

LABELS = range(11)
TWISTS = (0, 3, 13, 33, 28, 0, 5, 10, 20, 14, 28)
SQUARE = (1, 1, 1, 0, 1, 1, 1, 0, 0, 1, 0)
CUBE = (1, 7, 3, 1, 5, 5, 6, 3, 5, 7, 6)
DIGEST = {
    "F": "68c6c51cae73efed00b350b1dbfacf01af0c0dab2030cada54dac228fb9cabac",
    "R": "3b077ae57b9a7ac8e389b753b4ed8c68f6bf9c1447d9d3d757a239ef2975718b",
}
HEADINGS = ("Field", "Statement", "Best known result", "Why it matters",
            "How an answer can be checked", "Sources", "Materials", "Tools used",
            "AI trajectory", "Contributors", "Confirmation", "Credit consent")


class Invalid(ValueError):
    pass


def check(test, reason):
    if not test:
        raise Invalid(reason)


# Z[zeta_35] in the power basis. Phi_35 = (1+x^7+...+x^28)/(1+x+...+x^4).
def cyclotomic():
    a = [int(j % 7 == 0) for j in range(29)]
    phi = [0] * 25
    for j in reversed(range(25)):
        phi[j] = a[j + 4]
        for k in range(j, j + 5):
            a[k] -= phi[j]
    check(not any(a) and phi[24] == 1, "cyclotomic division")
    return tuple(phi)


PHI = cyclotomic()
ZERO = (0,) * 24
ONE = (1,) + (0,) * 23


def reduce_poly(a):
    while len(a) > 24:
        c = a.pop()
        if c:
            for i, z in enumerate(PHI[:-1]):
                a[len(a) - 24 + i] -= c * z
    return tuple(a + [0] * (24 - len(a)))


def root(i):
    return reduce_poly([0] * (i % 35) + [1])


def scale(x, n):
    return tuple(n * v for v in x)


def add(*xs):
    return tuple(map(sum, zip(*xs))) if xs else ZERO


@lru_cache(maxsize=16384)
def mul(x, y):
    a = [0] * 47
    for i, xi in enumerate(x):
        if xi:
            for j, yj in enumerate(y):
                a[i + j] += xi * yj
    return reduce_poly(a)


def prod(xs):
    a = ONE
    for x in xs:
        a = mul(a, x)
    return a


def dot(row, col):
    return add(*(mul(x, y) for x, y in zip(row, col)))


def matrix_product(a, b):
    return [[dot(row, col) for col in zip(*b)] for row in a]


def scalar_matrix(a, x):
    return all(a[i][j] == (x if i == j else ZERO) for i in LABELS for j in LABELS)


def atlas_s():
    # arXiv:2610.25439v1 (5.2)-(5.3). c_m^n has index n*(35/m).
    def expr(constant, *pairs):
        return add(scale(ONE, constant), *(scale(add(root(k), root(-k)), v)
                                          for k, v in pairs))
    a = expr(2,(4,1),(6,1),(8,-1),(9,1),(12,-1),(14,-1),(17,-1))
    b = expr(0,(2,2),(3,2),(4,1),(6,1),(9,1),(13,2),(14,-3))
    c = add(b, expr(0,(14,-1)))
    d = add(c, ONE)
    e = expr(2,(2,3),(3,3),(4,2),(6,2),(9,2),(13,3),(14,-4))
    f = add(e, expr(0,(7,1)))
    g = expr(0,(1,3),(3,2),(4,1),(6,2),(11,-1),(13,-2),(15,-3),(17,-2))
    h = expr(0,(2,2),(3,-2),(4,2),(9,1),(10,-3),(11,3),(12,-2),(16,-1))
    i = expr(0,(1,1),(2,2),(5,3),(6,-1),(8,2),(9,-2),(13,-2),(16,-3))
    j = expr(0,(2,1),(5,2),(6,-2),(9,-1),(13,-2),(15,-1),(16,-2))
    k = expr(0,(1,2),(6,1),(10,-1),(11,-2),(13,-1),(15,-2),(17,-2))
    l = expr(0,(3,-1),(4,1),(5,-1),(10,-2),(11,2),(12,-2),(16,-2))
    values = dict(zip("10abcdefghijkl", (ONE,ZERO,a,b,c,d,e,f,g,h,i,j,k,l)))
    rows = [
        "1   a  a  a   b  c   d  d  d  e  f",
        "a   g  h -i   d  a   j -k -l  0 -d",
        "a   h -i  g   d  a  -k -l  j  0 -d",
        "a  -i  g  h   d  a  -l  j -k  0 -d",
        "b   d  d  d  -c -f  -a -a -a  e  1",
        "c   a  a  a  -f  1   d  d  d -e -b",
        "d   j -k -l  -a  d  -h  i -g  0  a",
        "d  -k -l  j  -a  d   i -g -h  0  a",
        "d  -l  j -k  -a  d  -g -h  i  0  a",
        "e   0  0  0   e -e   0  0  0 -e  e",
        "f  -d -d -d   1 -b   a  a  a  e -c",
    ]
    return [[scale(values[v[-1]], -1 if v.startswith("-") else 1)
             for v in row.split()] for row in rows]


def modular(s, twists):
    check(len(s) == 11 and all(len(row) == 11 for row in s), "matrix shape")
    check(len(twists) == 11 and all(type(u) is int and 0 <= u < 35 for u in twists),
          "twist format")
    check(s == list(map(list, zip(*s))) and s[0][0] == ONE, "symmetry or unit")
    check(twists[0] == 0 and math.gcd(35, *twists) == 1, "twist order")
    d = s[0]
    dim = dot(d, d)
    check(dim != ZERO and scalar_matrix(matrix_product(s, s), dim), "S square")
    st = [[mul(v, root(t)) for v,t in zip(row, twists)] for row in s]
    tau = dot(d, st[0])
    check(scalar_matrix(matrix_product(matrix_product(st, st), st), mul(dim, tau)),
          "projective modular relation")
    return dim


def verlinde(s, dim):
    # Clear all denominators simultaneously in (A.59). Self-duality follows
    # from the S-square test. Check the recovered integer in all 24 coordinates.
    d = s[0]
    den = mul(dim, prod(d))
    check(den != ZERO, "zero denominator")
    pivot = next(i for i,v in enumerate(den) if v)
    co = [prod(d[:x] + d[x+1:]) for x in LABELS]
    n = [[[None] * 11 for _ in LABELS] for _ in LABELS]
    for a,b,c in itertools.combinations_with_replacement(LABELS, 3):
        num = add(*(prod((s[a][x],s[b][x],s[c][x],co[x])) for x in LABELS))
        q, r = divmod(num[pivot], den[pivot])
        check(r == 0 and q >= 0 and num == scale(den, q), "nonintegral fusion")
        for i,j,k in itertools.permutations((a,b,c)):
            n[i][j][k] = q
    check(all(n[0][i][j] == int(i == j) for i in LABELS for j in LABELS), "fusion unit")
    return n


def triple(n, a, b, c):
    return tuple(sum(n[a][b][x] * n[x][c][j] for x in LABELS) for j in LABELS)


def baseline(n):
    check(tuple(n[1][1]) == SQUARE and triple(n,1,1,1) == CUBE, "generator powers")
    check(max(max(row) for m in n for row in m) == n[9][9][9] == 4, "maximum fusion")
    check(n[9][9][1] == 2, "multiplicity")
    for a in range(1,11):
        closure = {0,a}
        while True:
            new = closure | {j for i in closure for j in LABELS if n[a][i][j]}
            if closure == new:
                break
            closure = new
        check(len(closure) == 11, "simple generator")
    blocks = entries = 0
    for a,b,c in itertools.product(range(1,11), repeat=3):
        sizes = triple(n,a,b,c)
        check(sizes == triple(n,c,b,a), "associativity dimensions")
        blocks += sum(x > 0 for x in sizes)
        entries += sum(x*x for x in sizes)
    check((blocks,entries) == (10886,3855922), "F matrix counts")
    return blocks, entries


def internal_condensation(s, twists):
    check([i for i,t in enumerate(twists) if t == 0] == [0,5], "boson support")
    # S[4,0] = d4, S[4,5] = -(d4 + d1). Both dimensions are positive
    # in the specified category. Hence the vacuum row times S has a
    # negative entry for every nontrivial candidate 1 + m V5, m>=1.
    check(add(s[4][5], s[0][4], s[0][1]) == ZERO, "branching obstruction")


def rank_count(weights, level):
    # Coefficient of x^level, with slack variable of weight one.
    counts = [1] + [0]*level
    for w in [1] + weights:
        for x in range(w, level+1):
            counts[x] += counts[x-w]
    return counts[level]


def candidate():
    # (D.4) at t = 0. K determinant, G2, C68, D33, C25.
    ranks = (2*4-1,rank_count([1,2],1),rank_count([1]*68,1),
             rank_count([1]*3+[2]*30,6),rank_count([1]*25,9))
    check(ranks[3] == sum(math.comb(29+j,j)*math.comb(9-2*j,3)
                          for j in range(4)), "D33 comarks")
    check(ranks[4] == math.comb(34,9), "C25 comarks")
    check(math.prod(ranks) == 544376060452224, "candidate rank")
    return ranks


def parse_entry(value):
    """Read only the integer-linear E(a/b) syntax of the Atlas export."""
    t = value.replace(" ", "")
    check(t != "", "empty catalog entry")
    if t[0] not in "+-":
        t = "+" + t
    acc = ZERO
    while t:
        m = re.match(r"([+-])(?:(?:(\d+)\*)?E\((\d+)/(\d+)\)|(\d+))", t)
        check(m is not None, "catalog syntax")
        sign, k, a, b, z = m.groups()
        if z is not None:
            w = scale(ONE, int(z))
        else:
            check(int(b) > 0 and 35 % int(b) == 0, "wrong conductor")
            w = scale(root(int(a)*(35//int(b))), int(k or 1))
        acc = add(acc, scale(w, 1 if sign == "+" else -1))
        t = t[m.end():]
    return acc


def check_r(path, n, d):
    """Decode the v1 R payload as data only. Its coefficients are integral."""
    with tarfile.open(path, mode="r:xz") as archive:
        with archive.extractfile("B11-00119-R-symbols/rsymbols.aasym") as stream:
            payload = stream.read()
    pos = 0

    def read(fmt):
        nonlocal pos
        value = struct.unpack_from("<"+fmt, payload, pos)
        pos += struct.calcsize("<"+fmt)
        return value

    def natural():
        w = 0
        for shift in range(0,64,7):
            b, = read("B")
            w += (b & 127) << shift
            if b < 128:
                return w
        raise Invalid("varint length")

    def mask():
        tag, = read("B")
        check(tag in (0,1,2), "coefficient mask")
        return read("I")[0] if tag == 2 else tag * ((1 << 24) - 1)

    # zeta_70 = -zeta_35^18. Decode coordinates in the same field as S.
    basis = [scale(root(18*j), (-1)**j) for j in range(24)]

    def entry(bits):
        check(bits < 1 << 24, "mask overflow")
        v = ZERO
        for j,x in enumerate(basis):
            if bits & (1 << j):
                u = natural()
                v = add(v, scale(x, (u >> 1) ^ -(u & 1)))
        return v

    *header, count = read("8sBBBBHHI")
    check(header == [b"ANYSYM01",1,2,11,24,70,0], "R header")
    expected = {(a,b,c) for a,b,c in itertools.product(LABELS, repeat=3) if n[a][b][c]}
    blocks = {}
    for _ in range(count):
        a,b,c,pad,h,w = read("BBBBHH")
        key = a,b,c
        check(key in expected and key not in blocks and pad == 255, "R index")
        check(h == w == n[a][b][c], "R block dimensions")
        masks = [mask() for _ in range(h*w)]
        for bits in masks:
            if bits:
                check(natural() == 1, "R denominator")
        blocks[key] = [[entry(bits) for bits in masks[j:j+w]] for j in range(0,h*w,w)]
    check(set(blocks) == expected and pos == len(payload), "R coverage")
    for (a,b,c), block in blocks.items():
        phase = root(TWISTS[c] - TWISTS[a] - TWISTS[b])
        product = matrix_product(blocks[b,a,c], block)
        check(all(v == (phase if i == j else ZERO)
                  for i,row in enumerate(product) for j,v in enumerate(row)), "R balancing")
    for a in LABELS:
        lhs = mul(d[a], root(TWISTS[a]))
        rhs = add(*(mul(d[c], row[j]) for c in LABELS
                    for j,row in enumerate(blocks.get((a,a,c), []))))
        check(lhs == rhs, "twist trace")
    print("PASS  R data:", count, "blocks, all double exchanges and 11 twist traces")


def compare_evidence(path, s, n):
    def record(name):
        with gzip.open(path/name, "rt", encoding="utf8") as stream:
            items = json.load(stream)["records"]
        found = [r for r in items if r["id"] == "B11-00119"]
        check(len(found) == 1, "catalog ID")
        return found[0]
    a = record("detail.json.gz")
    check([[parse_entry(v) for v in row] for row in a["sMatrix"]] == s, "Atlas S")
    check([parse_entry(v) for v in a["twists"]] == list(map(root, TWISTS)), "Atlas T")
    check({k:v["sha256"] for k,v in a["symbolDownloads"].items()} == DIGEST, "archive IDs")
    check(hashlib.sha256((path/"r.tar.xz").read_bytes()).hexdigest() == DIGEST["R"], "R digest")
    lifts = record("fusion.json.gz")["lifts"]
    terms, offsets = [], [0]
    # The Atlas stores one row for each unordered input pair.
    for i,mat in enumerate(n):
        for row in mat[i:]:
            for k, val in enumerate(row):
                if val:
                    terms.extend((k, val))
            offsets.append(len(terms))
    check(all(n[i][j] == n[j][i] for i in LABELS for j in LABELS)
          and lifts == [dict(offsets=offsets, terms=terms)], "Atlas fusion table")
    print("PASS  Atlas export: 121 S entries, 11 twists, all 1331 multiplicities, F/R metadata, R digest")
    check_r(path/"r.tar.xz", n, s[0])


def verify_headings(headings):
    check(tuple(headings) == HEADINGS, "issue heading sequence")


def verify_pins(text):
    for kind, digest in DIGEST.items():
        check(digest in text, kind+" symbol pin")
        url = ("https://anyonatlas.org/symbols/objects/" + digest[:24] +
               "/AnyonAtlas-B11-00119-" + kind + "-symbols-v1.tar.xz")
        check("]("+url+")" in text, kind+" archive URL")
    check("B11-00119" in text, "record ID")


def generator_rows(n):
    """Check the small fusion specification without a numerical rank test."""
    def action(i, vec):
        return tuple(sum(a*b for a,b in zip(row, vec)) for row in n[i])

    def powers(i):
        cols = [tuple(int(j == i) for j in LABELS)]
        for _ in range(10):
            cols.append(action(1, cols[-1]))
        return cols

    cols = powers(0)
    a = [list(map(Fraction, col)) for col in cols]  # transpose has same determinant
    det = 1
    for i in LABELS:
        pivot = a[i][i]
        check(pivot != 0, "unexpected zero pivot")
        det *= pivot
        for j in range(i+1,11):
            ratio = a[j][i] / pivot
            a[j] = [x-ratio*y for x,y in zip(a[j],a[i])]
    check(det == -38269, "generator determinant")
    for i in LABELS:
        check([action(i,col) for col in cols] == powers(i), "generator reconstruction")
    print("PASS  fusion generator: det(K)=-38269, all 11 multiplication matrices recovered")
    return ["".join(map(str,row)) for row in n[1]]


def verify_proposal(text, rows):
    check(text.startswith("# [New problem] "), "issue title")
    verify_headings(re.findall(r"^### (.+)$", text, flags=re.M))
    verify_pins(text)
    check(re.findall(r"^[0-9]{11}$", text, flags=re.M) == rows and
          r"\det K=-38269" in text, "draft fusion data")
    check("("+",".join(map(str, TWISTS))+")" in text.replace(" ", ""), "proposal twists")
    for arxiv in ("2610.25439", "2611.24753"):
        check("https://arxiv.org/pdf/"+arxiv+"v1" in text, "primary PDF")
    check(len(re.findall(r"^- \[ \] ", text, flags=re.M)) == 4 and not
          re.search(r"^- \[[Xx]\] ", text, flags=re.M), "unsigned consent")


def must_fail(name, expected, function, *args):
    try:
        function(*args)
    except Invalid as exc:
        check(str(exc) == expected, "unexpected failure in " + name + ": " + str(exc))
        print("REJECT (expected)  " + name + " [" + expected + "]")
    else:
        raise Invalid("accepted bad control: "+name)


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--proposal", type=Path, help="check the local issue draft too")
    p.add_argument("--evidence", type=Path, help="cross-check downloaded Atlas packs and R data")
    args = p.parse_args()
    s = atlas_s()
    dim = modular(s, TWISTS)
    print("PASS  B11-00119: rank 11, ord(T)=35, S^2=D^2 I, (ST)^3=D^2 tau I")
    n = verlinde(s, dim)
    blocks, entries = baseline(n)
    rows = generator_rows(n)
    print("PASS  1331 nonnegative integral fusion coefficients, maximum 4, all 10 nonunits generate")
    print("PASS  V1 squared", tuple(n[1][1]))
    print("PASS  V1 cubed  ", triple(n,1,1,1))
    print("PASS  F matrix shapes:", blocks, "nonempty blocks,", entries, "entries")
    internal_condensation(s,TWISTS)
    print("PASS  only twist-one labels 0,5; S[4,5]=-(d4+d1), excluding 1 + m V5 for m>=1")
    ranks = candidate()
    print("PASS  (D.4) t=0 factor ranks", ranks, "product", math.prod(ranks))
    if args.evidence:
        compare_evidence(args.evidence,s,n)
    if args.proposal:
        draft = args.proposal.read_text(encoding="utf8")
        verify_proposal(draft, rows)
        print("PASS  draft title, 12 headings, fusion data, twists, pins, URLs and four unsigned boxes")
        changes = (
            ("### Statement", "### Claim", "issue heading sequence"),
            (rows[0], "1"+rows[0][1:], "draft fusion data"),
            ("0,3,13,33", "0,4,13,33", "proposal twists"),
            ("/objects/"+DIGEST["F"][:24], "/objects/incorrect", "F archive URL"),
            ("[ ]", "[x]", "unsigned consent"),
        )
        for old, new, expected in changes:
            must_fail("changed draft", expected, verify_proposal, draft.replace(old,new,1), rows)
    bad = [row[:] for row in s]
    bad[4][5] = bad[5][4] = scale(s[4][5], -1)
    must_fail("flipped symmetric S pair", "S square", modular, bad, TWISTS)
    must_fail("changed V1 spin", "projective modular relation", modular, s, (0,4)+TWISTS[2:])
    must_fail("missing twist", "twist format", modular, s, TWISTS[:-1])
    must_fail("boolean twist", "twist format", modular, s, (False,)+TWISTS[1:])
    must_fail("dropped issue section", "issue heading sequence", verify_headings, HEADINGS[:-1])
    must_fail("replaced F data", "F symbol pin", verify_pins, "B11-00119 "+DIGEST["R"])
    must_fail("wrong root field", "wrong conductor", parse_entry, "E(1/6)")
    n[1][1][0] = 0
    must_fail("removed vacuum channel", "generator powers", baseline, n)
    print("PASS  baseline and controls only. The unrestricted Witt question remains for proof review.")


if __name__ == "__main__":
    try:
        main()
    except (Invalid, OSError, KeyError, ValueError) as exc:
        sys.exit("FAIL  "+str(exc))

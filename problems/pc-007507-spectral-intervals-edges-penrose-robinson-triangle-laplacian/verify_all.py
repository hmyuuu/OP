"""Finite exact checks for PC-7507. Python 3, standard library only."""

from collections import Counter
from functools import lru_cache

cache = lru_cache(maxsize=None)
ZERO = (0, 0, 0, 0)
ONE = (1, 0, 0, 0)


def require(condition, message):
    if not condition:
        raise ValueError(message)


def add(p, q):
    a, b, c, d = p
    e, f, g, h = q
    return a + e, b + f, c + g, d + h


def sub(p, q):
    a, b, c, d = p
    e, f, g, h = q
    return a - e, b - f, c - g, d - h


def turn(p):
    a, b, c, d = p
    return -d, a + d, b - d, c + d


def inflate(p):
    # phi = z + z^(-1)
    a, b, c, d = p
    return a + b - d, c + d, b + a, c + d - a


def rot(p, k):
    for _ in range(k % 10):
        p = turn(p)
    return p


def mirror(p):
    a, b, c, d = p
    return a + b, -b, b - d, -b - c


RAY = tuple(rot(ONE, k) for k in range(10))


def sign(a, b):
    # sign(a + b*phi)
    u = 2 * a + b
    if u * b >= 0:
        return (u + b > 0) - (u + b < 0)
    return (1 if u > 0 else -1) * (1 if u * u > 5 * b * b else -1)


def coords(p):
    # 2 Re = x + y phi, Im / sin(pi/5) = v + w phi
    a, b, c, d = p
    return 2 * a - c + d, b + c - d, b, c + d


@cache
def near(p):
    x, y, v, w = coords(p)
    a, b = v * v + w * w, 2 * v * w + w * w
    # Expand 4(|p|^2 - 36), using 4 sin^2(pi/5) = 3 - phi.
    test = sign(x * x + y * y + 3 * a - b - 144, 2 * x * y + y * y + 2 * b - a)
    # Independently compute |p|^2 from 2 cos(j*pi/5), j = 1, 2, 3.
    c1, c2, c3 = (sum(i * j for i, j in zip(p, p[d:])) for d in (1, 2, 3))
    check = sign(sum(i * i for i in p) - 36 - c2 + c3, c1 + c2 - c3)
    require(test == check, "distance predicates disagree")
    return test <= 0


@cache
def side(k, p):
    _, _, v, w = coords(rot(p, -k))
    return sign(v, w)


# (width in units of 36 deg, sign of hand, apex-to-first-base angle index)
@cache
def vertices(tile):
    a, h, k = tile
    return ZERO, RAY[k], RAY[(k + h * a) % 10]


def identify(t, b, c):
    k = RAY.index(sub(b, t))
    d = (RAY.index(sub(c, t)) - k + 5) % 10 - 5
    require(abs(d) in (1, 3), "bad child width")
    return (abs(d), 1 if d > 0 else -1, k), t


@cache
def children(tile):
    _, u, v = vertices(tile)
    t, b, c = ZERO, inflate(u), inflate(v)
    if tile[0] == 1:
        x = v
        return identify(b, c, x), identify(x, b, t)
    x, y = sub(b, u), add(b, sub(v, u))
    return identify(x, y, b), identify(y, t, x), identify(y, c, t)


def canonical(p, q, z):
    a, h, k = p
    b, g, l = q
    z = rot(z, -k)
    return (a, (b, h * g, ((l - k) * h) % 10), z if h == 1 else mirror(z))


@cache
def descendants(state):
    a, q, z = state
    w = inflate(z)
    return tuple(
        canonical(p, c, add(sub(w, u), v))
        for p, u in children((a, 1, 0))
        for c, v in children(q)
    )


def close_pairs():
    todo = [(a, (a, 1, 0), ZERO) for a in (1, 3)]
    seen = set(todo)
    for t in todo:
        for s in descendants(t):
            if s not in seen and near(s[2]):
                todo.append(s)
                seen.add(s)
    return seen


@cache
def edges(tile):
    v = vertices(tile)
    if tile[1] < 0:
        v = v[::-1]
    out = []
    for a, b in zip(v, v[1:] + v[:1]):
        w = sub(b, a)
        k = next(i for i in range(10) if side(i, w) == 0 and side(i - 1, w) > 0)
        out.append((a, k))
    return out


def crosses(p, q, z):
    for a, k in edges(p):
        if not any(side(k, add(sub(z, a), b)) > 0 for b in vertices(q)):
            return False
    return True


def det_sign(p, q):
    """Sign of the determinant in Cartesian coordinates, without rotating."""
    x, y, v, w = coords(p)
    a, b, c, d = coords(q)
    return sign(
        x * c + y * d - v * a - w * b, x * d + y * c + y * d - v * b - w * a - w * b
    )


def direct_overlap(p, q, z):
    """Check both triangles' supporting lines by determinants."""
    first = vertices(p)
    second = tuple(add(z, a) for a in vertices(q))
    for here, there, hand in ((first, second, p[1]), (second, first, q[1])):
        for a, b in zip(here, here[1:] + here[:1]):
            if not any(det_sign(sub(b, a), sub(c, a)) == hand for c in there):
                return False
    return True


@cache
def defect(s):
    a, q, z = s
    p = (a, 1, 0)
    overlap = crosses(p, q, z) and crosses(q, p, sub(ZERO, z))
    require(overlap == direct_overlap(p, q, z), "overlap predicates disagree")
    return (p != q or z != ZERO) and overlap


def graph(pairs, shifts):
    """Explore all positive-area mismatches starting from shifted close pairs."""
    todo = []
    seen = set()
    for a, q, z in pairs:
        for v in shifts:
            s = (a, q, add(z, v))
            if s not in seen and defect(s):
                seen.add(s)
                todo.append(s)
    start = len(todo)
    mat = {}
    for t in todo:
        row = Counter(s for s in descendants(t) if defect(s))
        mat[t] = row
        for s in row:
            if s not in seen:
                seen.add(s)
                todo.append(s)
    return start, mat


def arrows(tile, origin=ZERO):
    t, b, c = (add(origin, w) for w in vertices(tile))
    if tile[0] == 1:
        return (("S", b, c), ("U", t, b), ("V", t, c))
    return (("L", b, c), ("U", t, c), ("V", b, t))


WORDS = {"S": ("U",), "L": ("-L", "-V"), "U": ("-L",), "V": ("-U", "-S")}


def check_seams(tile, kids, words):
    # The child arrows left after removing the boundary paths
    # must be matching pairs on the interior.
    remaining = Counter(e for child, w in kids for e in arrows(child, w))
    for label, x, y in arrows(tile):
        pos = inflate(x)
        for symbol in words[label]:
            reverse = symbol.startswith("-")
            choices = [
                e
                for e, n in remaining.items()
                if n and e[0] == symbol[-1] and e[2 if reverse else 1] == pos
            ]
            require(len(choices) == 1, "boundary arrow mismatch")
            e = choices[0]
            remaining[e] -= 1
            pos = e[1 if reverse else 2]
        require(pos == inflate(y), "boundary endpoint mismatch")
    require(all(n in (0, 2) for n in remaining.values()), "unpaired internal arrow")
    require(sum(remaining.values()) == 2 * (len(kids) - 1), "incorrect internal count")


def geometry():
    require(len(set(RAY)) == 10 and RAY[5] == sub(ZERO, ONE), "wrong rays")
    for k, p in enumerate(RAY):
        require(turn(p) == RAY[(k + 1) % 10], "rotation")
        require(mirror(p) == RAY[-k], "conjugation")
        require(inflate(p) == add(RAY[k - 1], RAY[(k + 1) % 10]), "inflation")
        require(inflate(inflate(p)) == add(inflate(p), p), "golden ratio")
        require(
            near(tuple(6 * x for x in p)) and not near(tuple(7 * x for x in p)),
            "cutoff",
        )
        for j in range(10):
            require(
                side(k, RAY[j]) == (0, 1, 1, 1, 1, 0, -1, -1, -1, -1)[(j - k) % 10],
                "angle test",
            )
    hands = {1: ((1, 1), (3, -1)), 3: ((3, -1), (1, 1), (3, 1))}
    for a in (1, 3):
        for h in (1, -1):
            for k in range(10):
                tile = (a, h, k)
                kids = children(tile)
                require(
                    tuple((b, h * g) for (b, g, _), _ in kids) == hands[a],
                    "wrong shapes or hands",
                )
                check_seams(tile, kids, WORDS)
                for child, z in kids:
                    # inverse of canonical rotation/reflection
                    p = rot(z, -k)
                    p = p if h == 1 else mirror(p)
                    b, g, j = child
                    require(
                        ((b, g * h, (h * (j - k)) % 10), p) in children((a, 1, 0)),
                        "symmetry",
                    )
    loops = tuple(
        next(t[2] for t, w in children((a, 1, 0)) if t[:2] == (a, 1)) for a in (1, 3)
    )
    require(loops == (3, 4) and 2 * (loops[0] - loops[1]) % 10 != 0, "tensor mixing")
    print("Geometry: 40 oriented tiles, all seam words and child hands checked")
    print("Positive-hand rotation indices on the two loops: 3 4")


def check_pairs(pairs):
    require(all((a, (a, 1, 0), ZERO) in pairs for a in (1, 3)), "missing root")
    for t in pairs:
        require(near(t[2]) and not defect(t), "illegal unshifted pair")
        for s in descendants(t):
            require(not near(s[2]) or s in pairs, "close pair missing")


def check_rows(mat):
    for t, row in mat.items():
        expected = Counter(s for s in descendants(t) if defect(s))
        require(
            defect(t) and row == expected and all(s in mat for s in row),
            "wrong overlap row",
        )


def counts(mat):
    v = [dict.fromkeys(mat, 1)]
    for _ in range(8):
        v.append(
            {t: sum(n * v[-1][s] for s, n in row.items()) for t, row in mat.items()}
        )
    return v


def certificate(v, offset=4):
    # (M^2-I)(M^2-M-I) M^offset 1 = 0
    a, b, c, d, e = v[offset : offset + 5]
    for t in a:
        require(e[t] - d[t] - 2 * c[t] + b[t] + a[t] == 0, "recurrence violated")


def negative(name, fn, expected):
    try:
        fn()
    except ValueError as exc:
        require(str(exc) == expected, "wrong rejection")
        print("REJECTED", name, "-", exc)
        return
    raise RuntimeError("negative control accepted: " + name)


def main():
    geometry()
    pairs = close_pairs()
    check_pairs(pairs)
    require(len(pairs) == 2570, "pair count")
    shifts = tuple(sub(p, rot(p, 2)) for p in RAY)
    require(
        len(set(shifts)) == 10 and all(mirror(w) in shifts for w in shifts),
        "shift orbit",
    )
    start, mat = graph(pairs, shifts)
    check_rows(mat)
    edges_count = sum(sum(row.values()) for row in mat.values())
    require((start, len(mat), edges_count) == (170, 187, 340), "state counts")
    print("Distance and positive-area overlap tests agree with second exact predicates")
    print("Close pairs:", len(pairs))
    print(
        "Shifted seeds, reachable defects, transitions:", start, len(mat), edges_count
    )
    v = counts(mat)
    certificate(v)
    print("Maximum descendants at depths 0 through 8:", *(max(x.values()) for x in v))
    print("Vector identity v8 - v7 - 2*v6 + v5 + v4 = 0 holds in all 187 entries")
    print("Negative controls")
    p = (1, 1, 0)
    negative(
        "reverse short seam",
        lambda: check_seams(p, children(p), dict(WORDS, S=("-U",))),
        "boundary arrow mismatch",
    )
    negative(
        "drop child",
        lambda: check_seams(p, children(p)[:1], WORDS),
        "boundary arrow mismatch",
    )
    root = (1, p, ZERO)
    missing = next(s for s in descendants(root) if s[1][0] != 1)
    negative(
        "omit close pair", lambda: check_pairs(pairs - {missing}), "close pair missing"
    )
    bad = mat.copy()
    t = max(mat, key=lambda s: len(mat[s]))
    bad[t] = mat[t].copy()
    bad[t].pop(min(bad[t]))
    negative("delete transition", lambda: check_rows(bad), "wrong overlap row")
    negative(
        "start recurrence too early", lambda: certificate(v, 3), "recurrence violated"
    )
    badcounts = v[:-1] + [v[-1].copy()]
    badcounts[-1][t] += 1
    negative(
        "alter depth-eight count", lambda: certificate(badcounts), "recurrence violated"
    )
    other = tuple(sub(p, rot(p, 1)) for p in RAY)
    _, wrong = graph(pairs, other)
    negative(
        "use 36-degree chord", lambda: certificate(counts(wrong)), "recurrence violated"
    )
    print("PASS: exact finite certificate, 7 negative controls rejected")


if __name__ == "__main__":
    main()

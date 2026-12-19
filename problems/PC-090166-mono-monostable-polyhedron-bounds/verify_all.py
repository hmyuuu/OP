#!/usr/bin/env python3
"""Integer certificates for PC-90166. Run with Python 3.9+ in this directory."""

import hashlib
import json
import math
from collections import Counter, defaultdict
from itertools import combinations
from pathlib import Path

ROOT = Path(__file__).resolve().parent
S = 1 << 112
Q = 1 << 44
# Upper bound on the additional scaled error from the angular neighborhood.
PAD = (7 * Q + 4999) // 5000
DIGESTS = {
    "granaria": "81b91c4ebed85510419610bf62c993c81c066a171677ee6911cf2fe2c3c8939b",
    "mikkola": "adc141c196433bc3629e42d5fbcbda865d2210bd2e80bcdf5f4780f208ab34d4",
}


class Invalid(Exception):
    pass


def require(ok, label):
    if not ok:
        raise Invalid(label)


def unique(pairs):
    d = dict(pairs)
    require(len(d) == len(pairs), "duplicate JSON key")
    return d


def parse(data):
    require(
        set(data) == {"schema", "halfspaces"}
        and type(data["schema"]) is int
        and data["schema"] == 1,
        "schema",
    )
    out = []
    for row in data["halfspaces"]:
        require(
            type(row) is list
            and len(row) == 4
            and all(
                type(x) is str and str(int(x)) == x and abs(int(x)).bit_length() <= 2048
                for x in row
            ),
            "expected canonical integer strings fitting 2048 bits",
        )
        a = tuple(map(int, row))
        require(a[3] > 0 and any(a[:3]), "plane")
        d = math.gcd(*a)
        out.append(tuple(x // d for x in a))
    require(len(out) == len(set(out)), "duplicate halfspace")
    return out


def dot(x, y):
    return x[0] * y[0] + x[1] * y[1] + x[2] * y[2]


def cross(x, y):
    return (
        x[1] * y[2] - x[2] * y[1],
        x[2] * y[0] - x[0] * y[2],
        x[0] * y[1] - x[1] * y[0],
    )


def delta(a, x, b, y):
    return tuple(a * x[i] - b * y[i] for i in range(3))


def intersection(planes, I):
    for i, j, k in combinations(I, 3):
        a, b, c = planes[i], planes[j], planes[k]
        x, y, z = cross(b, c), cross(c, a), cross(a, b)
        w = dot(a, x)
        if w:
            v = [a[3] * x[t] + b[3] * y[t] + c[3] * z[t] for t in range(3)] + [w]
            g = math.gcd(*v) * (1 if w > 0 else -1)
            return tuple(p // g for p in v)
    raise Invalid("rank of vertex")


def geometry(planes, incidences):
    """Prove each listed point and each polygon edge, including completeness."""
    n = len(planes)
    vertices = []
    pair = defaultdict(list)
    for i, labels in enumerate(incidences):
        I = set(labels)
        require(
            len(I) == len(labels) and all(type(a) is int and 0 <= a < n for a in I),
            "incidences",
        )
        v = intersection(planes, sorted(I))
        for j, p in enumerate(planes):
            slack = v[3] * p[3] - dot(p, v)
            require(slack == 0 if j in I else slack > 0, "support")
        vertices.append(v)
        for edge in combinations(sorted(I), 2):
            pair[edge].append(i)
    require(len(vertices) == len(set(vertices)), "duplicate vertex")
    cycles = [defaultdict(list) for _ in planes]
    edges = []
    for (a, b), ids in pair.items():
        require(len(ids) <= 2, "too many endpoints")
        if len(ids) == 2:
            i, j = ids
            edges.append((a, b, i, j))
            for f in (a, b):
                cycles[f][i].append(j)
                cycles[f][j].append(i)
    faces = []
    for a, graph in enumerate(cycles):
        require(
            len(graph) >= 3 and all(len(t) == 2 for t in graph.values()), "face degrees"
        )
        require(
            set(graph) == {i for i, I in enumerate(incidences) if a in I},
            "face incidences",
        )
        walk = [min(graph)]
        for _ in range(len(graph) - 1):
            x, y = graph[walk[-1]]
            walk.append(y if len(walk) > 1 and x == walk[-2] else x)
        require(len(set(walk)) == len(graph) and walk[0] in graph[walk[-1]], "cycle")
        faces.append(walk)
    require(len(vertices) - len(edges) + n == 2, "Euler")
    return vertices, edges, faces


def centroid(v, faces):
    # Enclose six times volume and its three corresponding first moments.
    L = S * S
    acc = [0] * 4
    count = 0
    for f in faces:
        a = v[f[0]]
        for r in range(1, len(f) - 1):
            i, j = f[r], f[r + 1]
            b, c = v[i], v[j]
            d = abs(dot(a, cross(b, c)))
            require(d > 0, "nonzero tetrahedron")
            w = a[3] * b[3] * c[3]
            acc[0] += d * L // w
            for k in range(3):
                u = a[k] * b[3] * c[3] + b[k] * a[3] * c[3] + c[k] * a[3] * b[3]
                acc[k + 1] += d * u * L // (4 * w * w)
            count += 1
    require(acc[0] > 0, "volume")
    ctr = []
    for m in acc[1:]:
        ratios = [S * x // y for x in (m, m + count) for y in (acc[0], acc[0] + count)]
        require(max(ratios) - min(ratios) <= 1, "centroid resolution")
        ctr.append(min(ratios))
    return ctr, acc[0], acc[0] + count


def check_clearance(planes, center):
    """Prove the centroid is more than 1/2 from every plane."""
    for p in planes:
        gap = S * p[3] - dot(p, center) - 2 * sum(map(abs, p[:3]))
        require(gap > 0 and 4 * gap * gap > S * S * dot(p, p), "center clearance")


def escape(planes, vertices, center, typ, i, j):
    # Return X, Y with sign X^t M Y. One vector has coordinate error <= err.
    if typ == "V":
        v, w = vertices[i], vertices[j]
        x = delta(S, v, v[3], center)
        y = delta(v[3], w, w[3], v)
        return y, x, 2 * v[3]
    p, q = planes[i], planes[j]
    a = S * p[3] - dot(p, center)
    b = S * q[3] - dot(q, center)
    z = delta(a, q, b, p)
    err = 2 * max(
        sum(abs(q[k] * p[t] - p[k] * q[t]) for t in range(3)) for k in range(3)
    )
    return p[:3], z, err


def equilibrium(planes, vertices, edges, center, radius_den=None):
    blocked = {"F": set(), "V": set()}
    sad = 0
    for a, b, i, j in edges:
        count = 0
        for typ, u, w in (("F", a, b), ("F", b, a), ("V", i, j), ("V", j, i)):
            x, y, err = escape(planes, vertices, center, typ, u, w)
            value = dot(x, y)
            lower = abs(value) - sum(map(abs, x)) * err
            require(lower > 0, "tie or inadequate precision")
            if value > 0:
                blocked[typ].add(u)
                count += 1
            if radius_den:
                if typ == "V":
                    change2 = dot(x, x) * (S * vertices[u][3]) ** 2
                else:
                    p, q = planes[u], planes[w]
                    z = delta(dot(p, p), q, dot(p, q), p)
                    change2 = dot(z, z) * S * S
                require((radius_den * lower) ** 2 > change2, "center tolerance")
        if not count:
            sad += 1
    stable = sorted(set(range(len(planes))) - blocked["F"])
    unstable = sorted(set(range(len(vertices))) - blocked["V"])
    require(len(stable) == len(unstable) == 1 and sad == 0, "equilibrium counts")
    return stable[0], unstable[0]


def metric_graph(P, V, E, center, typ):
    # Each row is for M=(m11,m22,m33,m12,m23,m31), entries rounded down.
    n = len(P) if typ == "F" else len(V)
    adj = [set() for _ in range(n)]
    rows = {}
    for a, b, i, j in E:
        u, w = (a, b) if typ == "F" else (i, j)
        for src, dst in ((u, w), (w, u)):
            x, y, err = escape(P, V, center, typ, src, dst)
            length = math.isqrt(dot(x, x) * dot(y, y))
            # Scale is fixed at the approximate vectors, no variable denominator.
            require(
                length >= 1000 and 4 * err * sum(map(abs, x)) * Q <= length,
                "row precision",
            )
            if 3 * (dot(x, y) * Q + (1 + PAD) * length) + (length + 1) * Q < 0:
                continue
            adj[src].add(dst)
            diag = [x[k] * y[k] for k in range(3)]
            other = [x[k] * y[(k + 1) % 3] + x[(k + 1) % 3] * y[k] for k in range(3)]
            rows[src, dst] = tuple(v * Q // length for v in diag + other)
    return adj, rows


def has_root(adj, skip=None):
    # On the reversed graph a root reaches everyone. The last new DFS start
    # is such a vertex if one exists.
    rev = [[] for _ in adj]
    for i, ns in enumerate(adj):
        for j in ns:
            if (i, j) != skip:
                rev[j].append(i)

    def visit(u, seen):
        todo = [u]
        seen.add(u)
        while todo:
            for v in rev[todo.pop()]:
                if v not in seen:
                    seen.add(v)
                    todo.append(v)

    seen = set()
    for i in range(len(adj)):
        if i not in seen:
            root = i
            visit(i, seen)
    seen = set()
    visit(root, seen)
    return len(seen) == len(adj)


def exclude(adj, rows, proof):
    forced = set()
    for step, (opt, combo) in enumerate(proof):
        optional = tuple(opt) if opt is not None else None
        if optional is not None:
            i, j = optional
            require(
                type(i) is int and type(j) is int and 0 <= i < len(adj) and j in adj[i],
                "unknown arc",
            )
        total = [0] * 6
        weight = 0
        for i, j, w in combo:
            e = (i, j)
            require(
                type(w) is int
                and w > 0
                and type(i) is int
                and type(j) is int
                and 0 <= i < len(adj)
                and j in adj[i],
                "weight or arc",
            )
            if e != optional and e not in forced:
                require(not has_root(adj, e), "nonmandatory escape")
                forced.add(e)
            weight += w
            for k, t in enumerate(rows[e]):
                total[k] += w * t
        # M=I+D, |D_ij|<=1/3. Each coefficient error is <2 in scaled units.
        require(
            3 * sum(total[:3]) + sum(map(abs, total)) + (48 + 3 * PAD) * weight < 0,
            "linear exclusion",
        )
        if optional is None:
            require(step == len(proof) - 1, "trailing proof")
            return
        adj[optional[0]].remove(optional[1])
    require(not has_root(adj), "graph still has possible root")


# Rows (F, E, V, inverse displacement bound). The 118-face body is separate.
TABLE = [
    (113, 263, 152, 50000),
    (115, 263, 150, 10000),
    (116, 262, 148, 10000),
    (117, 262, 147, 100000),
    (118, 261, 145, 25000),
    (121, 263, 144, 10000),
    (125, 265, 142, 20000),
    (128, 267, 141, 10000),
]


def read(file):
    return json.loads((ROOT / file).read_text(), object_pairs_hook=unique)


def verify_family(name, data):
    source = data["baseline"]
    require(
        hashlib.sha256(json.dumps(source).encode()).hexdigest() == DIGESTS[name],
        "source digest",
    )
    p = parse(source)
    base = data["incidence"]
    v, e, f = geometry(p, base)
    c, _, _ = centroid(v, f)
    equilibrium(p, v, e, c)
    require((len(p), len(e), len(v)) == (112, 330, 220), "baseline counts")
    print(name, "baseline passed, (F,E,V)=(112,330,220), (S,H,U)=(1,0,1)")
    results = Counter()
    require(len(data["deletions"]) == 112, "all deletions")
    for k, (typ, proof, extra) in enumerate(data["deletions"]):
        require(typ in ("V", "F"), "graph label")
        hull = sorted([t for t in base if k not in t] + extra)
        require(all(k not in t for t in hull), "removed index")
        incidence = [[a - int(a > k) for a in t] for t in hull]
        planes = p[:k] + p[k + 1 :]
        vert, edges, faces = geometry(planes, incidence)
        ctr, _, _ = centroid(vert, faces)
        check_clearance(planes, ctr)
        adj, rows = metric_graph(planes, vert, edges, ctr, typ)
        exclude(adj, rows, proof)
        results[typ] += 1
        results["combinations"] += len(proof)
    print(
        name,
        "all 112 deletions excluded at stretch ratio <= sqrt(2) with direction tolerance 1/2000,",
        results["F"],
        "by faces and",
        results["V"],
        "by vertices,",
        results["combinations"],
        "linear certificates",
    )


def verify_witnesses():
    data = read("witnesses.json")
    require(len(data) == len(TABLE), "number of examples")
    print(" F   E   V    C   displacement   unstable vertex (incident planes)")
    for record, (nf, ne, nv, den) in zip(data, TABLE):
        require(record["faces"] == nf, "face label")
        body = record["body"]
        if nf == 118:
            require(body == "polyhedron.json", "primary witness")
            body = read(body)
        p = parse(body)
        inc = record["incidences"]
        v, e, f = geometry(p, inc)
        c, lo, hi = centroid(v, f)
        check_clearance(p, c)
        require((len(p), len(e), len(v)) == (nf, ne, nv), "witness counts")
        require(
            16994 * S * S * 6 < 1000 * lo <= 1000 * hi < 16995 * S * S * 6, "volume"
        )
        require(all(10**10 * (abs(x) + 2) < S for x in c), "centroid bound")
        i, j = equilibrium(p, v, e, c, den)
        require(i == 0, "stable face")
        print(f"{nf} {ne} {nv}  {2 * ne}   1/{den:<9}", inc[j])
    print("All eight have (S,H,U) = (1,0,1), stable face 0, indices zero-based.")
    print("16.994 < volume < 16.995 and all |centroid coordinates| < 10^-10.")
    print("Least exhibited mechanical complexity = 522. None has F <= 111.")
    try:
        geometry(p, inc[:-1])
    except Invalid as exc:
        print("Negative control passed, incomplete vertex list rejected for", str(exc))
    else:
        raise Invalid("incomplete geometry accepted")


def main():
    verify_witnesses()
    cert = read("affine_certificates.json")
    for name in DIGESTS:
        verify_family(name, cert[name])
    # A bidirected triangle has a root regardless of deletion of any one arc.
    # An empty proof must not certify its exclusion.
    try:
        exclude([{1, 2}, {0, 2}, {0, 1}], {}, [])
    except Invalid as exc:
        print("Negative control passed, empty exclusion rejected because", str(exc))
    else:
        raise Invalid("empty exclusion accepted")
    print("All checks passed.")


if __name__ == "__main__":
    main()

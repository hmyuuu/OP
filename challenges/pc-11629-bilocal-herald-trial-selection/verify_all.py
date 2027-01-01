"""Exact, offline checks for PC-11629. Run with python3 -I -B verify_all.py."""

from collections import defaultdict
from fractions import Fraction as F
from itertools import product


BITS = (0, 1)
PAIRS = tuple(product(BITS, repeat=2))
KEYS = tuple(product(BITS, repeat=6))  # x,z,a,b0,b1,c
HALF = F(1, 2)


class Failure(Exception):
    pass


def require(ok, label):
    if not ok:
        raise Failure(label)


def sign(bit):
    return (-1) ** bit


def quantum(x, z, a, b0, b1, c):
    """Contract two singlets with Bob's Bell bra, then the endpoint effects."""
    # Singlet and Bell components have a suppressed common 1/sqrt(2).
    def singlet(i, j):
        return j - i

    def bell(j, k):
        return int((j ^ k) == b0) * sign(b1 * j)

    # Unnormalised AC vector, in units of 1/(2 sqrt(2)).
    g = {(i, l): sum(singlet(i, j) * bell(j, k) * singlet(k, l)
                     for j, k in PAIRS) for i, l in PAIRS}
    require(sum(t * t for t in g.values()) == 2, "Bell probability")

    def effect(i, j, setting, outcome):
        # Twice the POVM effect entry, as p + q/sqrt(2).
        return int(i == j), sign(outcome + (i if i == j else setting))

    rational = radical = 0
    for (i, l), (ip, lp) in product(PAIRS, repeat=2):
        p, q = effect(i, ip, x, a)
        r, s = effect(l, lp, z, c)
        w = g[i, l] * g[ip, lp]
        rational += w * (2 * p * r + q * s)
        radical += w * (p * s + q * r)
    require(radical == 0, "irrational coefficient")
    return F(rational, 64)  # squared amplitude 1/8, effects 1/4, extra 1/2


def equation30(x, z, a, b0, b1, c):
    return F(2 + sign(a + c) * (sign(b0) + sign(x + z + b1)), 32)


def scores(table):
    # Average over four setting pairs, never over the sixteen outcomes.
    return tuple(sum(sign(a + c + (b0 if j == 0 else b1 + x + z)) * p
                     for (x, z, a, b0, b1, c), p in table.items()) / 4
                 for j in BITS)


def square(table):
    i, j = scores(table)
    require(i == j and i >= 0, "symmetric scores")
    return 4 * i  # (sqrt(I) + sqrt(J))^2 on this slice


def emit(t, r, u, s, x, z):
    return r ^ (t & x), s ^ (u & z)


def relay(t, r, s, d):
    return (r ^ s, d) if t == 0 else (d, r ^ s)


def simulate(h, w, *, source=lambda t, r, u, s: F(1, 16),
             equal=lambda t, u: t == u, end=emit, bob=relay,
             coin=HALF, noise=lambda b0, b1: F(1, 4)):
    """w=h*V. Return raw successes, explicit failures, and accepted source law."""
    match = min(1, 2 * h)
    mismatch = 2 * h - match
    require(0 <= mismatch <= match <= 1 and 0 <= 2 * w <= match, "relay weights")
    good = dict.fromkeys(KEYS, F(0))
    fail = dict.fromkeys(product(BITS, repeat=4), F(0))
    kept = defaultdict(F)
    for t, r, u, s in product(BITS, repeat=4):
        mass = source(t, r, u, s)
        require(mass == F(1, 16), "product sources")
        same = equal(t, u)
        accept = match if same else mismatch
        signal = 2 * w if same else 0
        kept[t, r, u, s] += mass * accept
        for x, z in PAIRS:
            a, c = end(t, r, u, s, x, z)
            fail[x, z, a, c] += mass * (1 - accept)
            for d in BITS:
                b0, b1 = bob(t, r, s, d)
                good[x, z, a, b0, b1, c] += mass * signal * (coin if d else 1 - coin)
            for b0, b1 in PAIRS:
                good[x, z, a, b0, b1, c] += mass * (accept - signal) * noise(b0, b1)
    return good, fail, kept


def audit(q, h, v, **rules):
    w = h * v
    good, fail, kept = simulate(h, w, **rules)
    require(sum(kept.values()) == h, "herald rate")
    for t, r in PAIRS:
        require(sum(kept[t, r, u, s] for u, s in PAIRS) == h / 4, "left marginal")
        require(sum(kept[u, s, t, r] for u, s in PAIRS) == h / 4, "right marginal")
    if h == HALF and v == 1:
        joint = {(t, u): sum(kept[t, r, u, s] for r, s in PAIRS) / h
                 for t, u in PAIRS}
        det = joint[0, 0] * joint[1, 1] - joint[0, 1] * joint[1, 0]
        require(det == F(1, 4), "posterior determinant")
    for x, z in PAIRS:
        mass = sum(p for k, p in good.items() if k[:2] == (x, z))
        require(mass == h, "per-setting acceptance")
        require(mass + sum(fail[x, z, a, c] for a, c in PAIRS) == 1, "normalization")
    require(all(p == (1 - h) / 4 for p in fail.values()), "erasure table")
    target = {k: w * q[k] + (h - w) / 16 for k in KEYS}
    require(good == target, "success table")
    # Independent fair bits at Bob on the failed attempts.
    full = {k: p + fail[k[0], k[1], k[2], k[5]] / 4 for k, p in good.items()}
    require(scores(full) == (w / 2, w / 2), "unconditional scores")
    require(square(full) <= 1, "all-attempt bound")
    if h:
        selected = {k: p / h for k, p in good.items()}
        require(scores(selected) == (v / 2, v / 2), "conditional scores")
        require(square(selected) == 2 * v, "conditional square")
        return square(selected), square(full)


def negative_controls(q):
    # Change one physical rule per run. An unrelated exception cannot count.
    cases = [
        ("correlated sources", "product sources",
         dict(source=lambda t, r, u, s: F(int(t == u), 8))),
        ("keep everything", "herald rate", dict(equal=lambda t, u: True)),
        ("gate on left type", "left marginal", dict(equal=lambda t, u: t == 0)),
        ("gate on right type", "right marginal", dict(equal=lambda t, u: u == 0)),
        ("keep opposite types", "posterior determinant", dict(equal=lambda t, u: t != u)),
        ("ignore x", "success table", dict(end=lambda t, r, u, s, x, z: (r, s ^ (u & z)))),
        ("ignore z", "success table", dict(end=lambda t, r, u, s, x, z: (r ^ (t & x), s))),
        ("flip parity", "success table", dict(bob=lambda t, r, s, d: relay(t, r ^ 1, s, d))),
        ("swap relay bits", "success table", dict(bob=lambda t, r, s, d: relay(t, r, s, d)[::-1])),
        ("bias unused bit", "success table", dict(coin=F(3, 4))),
        ("pin Alice output", "erasure table", dict(end=lambda t, r, u, s, x, z: (0, s ^ (u & z)))),
        ("bias noise branch", "success table", dict(noise=lambda i, j: F(int(i == j), 2))),
    ]
    for name, expected, rules in cases:
        h, v = (F(3, 4), F(2, 3)) if "noise" in rules else (HALF, F(1))
        try:
            audit(q, h, v, **rules)
        except Failure as exc:
            require(str(exc) == expected, "unexpected rejection for " + name)
            print(f"REJECT  {name} [{exc}]")
        else:
            raise Failure("mutation survived: " + name)
    print(f"PASS  {len(cases)}/{len(cases)} negative controls rejected as expected")


def main():
    q = {k: quantum(*k) for k in KEYS}
    require(all(p >= 0 and p == equation30(*k) for k, p in q.items()), "Born rule")
    for x, z in PAIRS:
        require(sum(p for k, p in q.items() if k[:2] == (x, z)) == 1, "Born normalization")
    require(scores(q) == (HALF, HALF), "Eq. (31)")
    print("PASS  two singlets + Bell projection = Eq. (30), 64/64 cells, I=J=1/2")
    require(audit(q, HALF, F(1)) == (2, 1), "principal example")
    print("PASS  h=1/2, V=1, posterior type determinant=1/4, both source marginals uniform")
    print("PASS  64 success + 16 failure cells, selected S^2=2, all-attempt S^2=1")
    # The two (h,w) pieces are affine. Test all vertices and additional points.
    vertices = [(0, 0), (HALF, 0), (HALF, HALF), (1, 0), (1, HALF)]
    for h, w in vertices:
        audit(q, F(h), F(w) / h if h else F(0))
    print("PASS  all five vertices of the two affine pieces in (h,hV)")
    for h in (F(1, 5), F(3, 4), F(99, 100), F(1)):
        vmax = min(F(1), HALF / h)
        audit(q, h, vmax / 3)
        selected, full = audit(q, h, vmax)
        require(selected == min(F(2), 1 / h), "sharp envelope")
        print(f"PASS  h={h}, V={vmax}, selected S^2={selected}, all-attempt S^2={full}")
    negative_controls(q)


if __name__ == "__main__":
    main()

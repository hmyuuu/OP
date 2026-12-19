"""Optional independent rank certificate, using six ordered products modulo 101."""
from itertools import permutations, product

if not __debug__:
    raise RuntimeError("Run without -O")

PRIME = 101
IMAG = 10
assert all(PRIME % k for k in range(2, 11))
assert IMAG**2 % PRIME == PRIME - 1


def multiply(a, b):
    cols = list(zip(*b))
    return [[sum(x*y for x, y in zip(row, col)) % PRIME for col in cols] for row in a]


def sign(i, c):
    return (-1)**bin(i & c).count("1")


def effect(blocks, c):
    # Reduce each adjoint from Z[i] explicitly. Nonidentity units are skew-adjoint.
    w = [[sign(i, c)*x for x in row] for i, unit in enumerate(blocks) for row in unit]
    adj = [[sign(i, c) * blocks[i][s][t] * (1 if blocks[i] == blocks[0] else -1)
            for i in range(4) for t in range(2)] for s in range(2)]
    assert multiply(adj, w) == [[4, 0], [0, 4]]
    return multiply(w, adj)


def columns(s, t):
    identity = ((1, 0), (0, 1))

    def units(e):
        return [identity, ((0, IMAG), (IMAG, 0)), ((0, -1), (1, 0)),
                ((e*IMAG, 0), (0, -e*IMAG))]

    ops = [(effect([identity]*4, b), effect(units(s), c), effect(units(t), c))
           for c, b in product(range(4), repeat=2)]
    # Apply all six words to each of the 64 matrix units individually.
    for i, j in product(range(8), repeat=2):
        z = [[int((a, b) == (i, j)) for b in range(8)] for a in range(8)]
        col = []
        for q, left, right in ops:
            words = []
            for order in permutations("qrz"):
                r = left if order.index("r") < order.index("z") else right
                x, y, w = ({"q": q, "r": r, "z": z}[letter] for letter in order)
                words.append(multiply(multiply(x, y), w))
            for a, b in product(range(8), repeat=2):
                if a//2 == b//2:
                    col.append(sum(word[a][b] for word in words) % PRIME)
        assert len(col) == 256
        yield col


def rank(rows):
    a = [list(row) for row in rows]
    row = 0
    for col in range(len(a[0])):
        k = next((i for i in range(row, len(a)) if a[i][col]), None)
        if k is None:
            continue
        a[k], a[row] = a[row], a[k]
        inv = pow(a[row][col], -1, PRIME)
        pivot = [v*inv % PRIME for v in a[row]]
        for i in range(row+1, len(a)):
            factor = a[i][col]
            if factor:
                a[i] = [(x-y*factor) % PRIME for x, y in zip(a[i], pivot)]
        row += 1
    return row


if __name__ == "__main__":
    for s, t in product((1, -1), repeat=2):
        matrix = list(zip(*columns(s, t)))
        ranks = [rank(matrix[:64*n]) for n in range(1, 5)]
        assert ranks == ([46, 58, 63, 64] if s == t else [56, 64, 64, 64])
        print(f"Signs ({s:+d},{t:+d}), ranks modulo 101 for 1 to 4 outcomes: {ranks}")
    print("PASS")

#!/usr/bin/env python3
"""Exhaustively compare two 842-point codes using only standard-library integers."""

from fractions import Fraction
from hashlib import sha256
from math import gcd, isqrt, lcm
from pathlib import Path

ROOT = Path(__file__).resolve().parent
N, DIM = 842, 12
S = 10**18
TARGET = Fraction("0.500899960640624")
CANDIDATE_HASH = "01e23a666796f78e19d08acac1f718c2bcabd712947c54f45dcf00a90218ddf9"
SOURCE_HASH = "19492d1fe46c62f694ed719ed386d05e47c1623138aae0d659ab04ecd7e89ccf"


def require(ok, message):
    if not ok:
        raise ValueError(message)


def read(name, expected_hash=None):
    data = (ROOT / name).read_bytes()
    digest = sha256(data).hexdigest()
    print(name, "SHA256", digest)
    if expected_hash is not None:
        require(digest == expected_hash, "file hash mismatch")
    result = []
    for line in data.decode("ascii").splitlines():
        row = [Fraction(t) for t in line.split(",")]
        require(len(row) == DIM, "wrong dimension")
        scale = lcm(*(t.denominator for t in row))
        z = tuple(t.numerator * (scale // t.denominator) for t in row)
        common = gcd(*z)
        require(common > 0, "zero vector")
        result.append(tuple(t // common for t in z))
    require(len(result) == N and len(set(result)) == N, "wrong number of distinct rays")
    return result


def dot(x, y):
    return sum(a * b for a, b in zip(x, y))


def fixed(v):
    return f"{v // S}.{v % S:018d}"


def scan(rows):
    norm = [dot(x, x) for x in rows]
    pairs = bad = over = 0
    P, Q = 0, 1
    u2, v2 = TARGET.numerator**2, TARGET.denominator**2
    for j, y in enumerate(rows):
        for i in range(j):
            pairs += 1
            d = dot(rows[i], y)
            if d <= 0:
                continue
            p, q = d * d, norm[i] * norm[j]
            bad += 4 * p > q
            over += v2 * p > u2 * q
            if p * Q > P * q:
                P, Q, witness = p, q, (i + 1, j + 1)
    require(
        pairs == N * (N - 1) // 2 and P > 0, "incomplete scan or nonpositive maximum"
    )
    lo = isqrt((P * S * S) // Q)
    hi = lo + 1
    require(lo * lo * Q < P * S * S < hi * hi * Q, "strict interval check failed")
    print(f"  rows {len(rows)}, dimension {DIM}, unordered pairs {pairs}")
    print(f"  maximizing rows (1-based) {witness}, c^2 = {Fraction(P, Q)}")
    print(f"  {fixed(lo)} < c < {fixed(hi)}")
    print(f"  pairs above 1/2 = {bad}, above {downward(TARGET)} = {over}")
    return lo, hi, bad, over


def positive(matrix):
    # Prove positive definiteness by conservative integer Schur complements.
    # Only the upper triangle is updated. Rounding costs at most one
    # per affected entry, covered by the diagonal subtraction below.
    n = len(matrix)
    require(all(len(row) == n for row in matrix), "not square")
    require(
        all(matrix[i][j] == matrix[j][i] for i in range(n) for j in range(i)),
        "not symmetric",
    )
    B = [row[:] for row in matrix]
    for k in range(n):
        pivot = B[k][k]
        if pivot <= 0:
            raise ValueError(f"nonpositive pivot {k} = {pivot}")
        nz = [i for i in range(k + 1, n) if B[k][i]]
        v = [B[k][i] for i in nz]
        for t, i in enumerate(nz):
            row = B[i]
            w = v[t]
            for j, r in zip(nz[t:], v[t:]):
                row[j] -= w * r // pivot
            row[i] -= len(nz)
    return min(B[i][i] for i in range(n))


def weighted_bound(filename, source, candidate, frobenius):
    """Certify a quadratic lower bound at each reference code."""
    with (ROOT / filename).open(encoding="ascii") as f:
        cap = int(next(f)) if frobenius else None
        u = list(map(int, next(f).split()))
        require(len(u) == N and min(u) > 0, "invalid diagonal")
        W = [[0] * N for _ in range(N)]
        degree = [0] * N
        edges = []
        for line in f:
            a, b, w = map(int, line.split())
            i, j = a - 1, b - 1
            require(
                0 <= i < j < N and w > 0 and W[i][j] == 0, "malformed weighted edge"
            )
            W[i][j] = W[j][i] = w
            degree[i] += w
            degree[j] += w
            edges.append((i, j, w))
    wsum = sum(degree) // 2
    require(wsum > 0, "no edges")
    if frobenius:
        shift = [cap - t for t in u]
        quadratic = Fraction(cap, 2 * wsum)
    else:
        shift = [(p * 50089996) // 100000000 for p in degree]
        quadratic = Fraction(sum(u) + sum(shift), 2 * wsum)
    require(min(shift) >= 0, "negative shift")
    print(f"{filename}  edges {len(edges)}, total weight {wsum}")
    if not frobenius:
        require(degree.count(0) == 33, "unexpected support")
        print("  rows outside the support", degree.count(0))
    for i in range(N):
        W[i][i] = u[i]
    order = sorted(range(N), key=lambda i: degree[i])
    minimum = positive([[W[i][j] for j in order] for i in order])
    print(f"  {N} positive integer pivots, minimum {minimum}")
    print(f"  quadratic coefficient <= {upward(quadratic)}")
    D = 10**30
    for name, rows in (("source", source), ("candidate", candidate)):
        z = normalized_grid(rows, D)
        r = [[0] * DIM for _ in range(N)]
        base = 0
        for i, j, w in edges:
            base += w * dot(z[i], z[j])
            for a, b in ((i, j), (j, i)):
                for k in range(DIM):
                    r[a][k] += w * z[b][k]
        # The grid vectors have norm <= 1 and Euclidean error < 4/D.
        start = Fraction(base, wsum * D * D) - Fraction(8, D)
        errors = []
        for i in range(N):
            v = [t - shift[i] * s for t, s in zip(r[i], z[i])]
            errors.append(isqrt(dot(v, v)) + 1 + 4 * (degree[i] + shift[i]))
        if frobenius:
            linear = Fraction(isqrt(dot(errors, errors)) + 1, D * wsum)
            radius = Fraction("0.32")
        else:
            linear = Fraction(sum(errors), D * wsum)
            radius = Fraction("0.02969" if name == "source" else "0.029795")
        print(
            f"  {name}  weighted cosine >= {downward(start)}, linear coefficient <= {upward(linear)}"
        )
        bound = start - linear * radius - quadratic * radius**2
        require(bound > Fraction(1, 2), "radius too large")
        norm = "Frobenius" if frobenius else "maximum row"
        print(
            f"PASS  {norm} displacement <= {downward(radius)} implies c >= {downward(bound)} > 1/2"
        )
        if not frobenius:
            # Drop all edges incident to up to k exceptional points.
            top = sorted(degree, reverse=True)
            for k, thresh in [(1, "0.0168"), (2, "0.0109"), (10, "0.00246")]:
                d = Fraction(thresh)
                mass = Fraction(sum(top[:k]), wsum)
                margin = (
                    start
                    - Fraction(1, 2)
                    - linear * d
                    - quadratic * d * d
                    - mass * (d + Fraction("0.0009"))
                )
                require(margin > 0, "too many exceptional rows")
                print(
                    f"PASS  unrestricted rows <= {k}, radius {thresh}, excess >= {downward(margin)}"
                )


def normalized_grid(rows, D):
    result = []
    for v in rows:
        n = dot(v, v)
        result.append([(1 if t >= 0 else -1) * isqrt(t * t * D * D // n) for t in v])
    return result


def downward(x):
    return fixed(S * x.numerator // x.denominator)


def upward(x):
    return fixed(-((-S * x.numerator) // x.denominator))


def affine_bound(rows, filename, gamma):
    # Approximate normalized lifts coordinatewise toward zero, with error <= 1/D.
    D = 10**30
    dim = DIM + 1
    z = [v + [D] for v in normalized_grid(rows, D)]
    M = [[0] * dim for _ in range(dim)]
    P, R = gamma.numerator, gamma.denominator
    wsum = count = 0
    with (ROOT / filename).open(encoding="ascii") as f:
        for line in f:
            i, j, w = map(int, line.split())
            require(1 <= i < j <= N and w > 0, "bad affine weight")
            a, b = z[i - 1], z[j - 1]
            for k in range(dim):
                for l in range(dim):
                    M[k][l] += w * (
                        R * (a[k] * b[l] + b[k] * a[l])
                        - P * (a[k] * a[l] + b[k] * b[l])
                    )
            count += 1
            wsum += w
    require(wsum > 0 and 0 < P < R, "invalid affine certificate")
    for k in range(dim):
        M[k][k] -= 8 * dim * wsum * D * R
    positive(M)
    print(
        f"PASS  {filename}, {count} terms, {dim} positive pivots, affine c > {fixed(int(gamma * S))}"
    )


def main():
    source = read("kremer842.txt", SOURCE_HASH)
    old = scan(source)
    candidate = read("candidate842.txt", CANDIDATE_HASH)
    new = scan(candidate)
    require(max(old[1], new[1]) <= 500900000000000000, "reference above 0.5009")

    def check_target(summary):
        require(
            summary[1] * TARGET.denominator <= TARGET.numerator * S and summary[3] == 0,
            "target missed",
        )

    check_target(new)
    require(old[0] > new[1], "no strict improvement")
    require(new[1] < 500899969704000000, "attachment target missed")
    print("PASS  strict decrease >", fixed(old[0] - new[1]))
    print("  fewer violations of 1/2", old[2] - new[2])
    try:
        check_target(old)
    except ValueError:
        print(f"EXPECTED FAIL  source at the new target ({old[3]} violations)")
    else:
        raise ValueError("source unexpectedly met the new target")
    require(new[2] > 0, "possible kissing code, check separately")
    print("EXPECTED FAIL  new code at the kissing threshold 1/2")

    affine_bound(source, "affine_source.txt", Fraction("0.500899969324"))
    affine_bound(candidate, "affine_candidate.txt", Fraction("0.500899960640623"))
    require(new[1] - 500899960640623000 < 1000, "affine bracket too wide")
    print("PASS  possible gain from a common affine map on candidate < 10^(-15)")
    weighted_bound("stress.txt", source, candidate, False)
    weighted_bound("rms.txt", source, candidate, True)
    require(
        Fraction("0.32") ** 2 > N * Fraction("0.011") ** 2, "RMS implication failed"
    )
    print("PASS  0.32 / sqrt(842) > 0.011")
    try:
        positive([[1, 2], [2, 1]])
    except ValueError:
        print("EXPECTED FAIL  indefinite test matrix rejected")
    else:
        raise ValueError("indefinite matrix accepted")


if __name__ == "__main__":
    main()

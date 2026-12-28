#!/usr/bin/env python3
"""Exact checks for the four-mode Gaussian sensing ceiling.

Standard library, one thread, no floating point in any decision.
Numbers live in Q(sqrt 2).  Quadratures are ordered (q_1..q_N, p_1..p_N).

  python3 -I -B verify_proposal.py                    run the built-in checks
  python3 -I -B verify_proposal.py --candidate X.json test a proposed counterexample

Candidate JSON: {"nu": [N widths], "mu": [N responses], "M": 2N x 2N matrix}.
An entry is an integer, a string "a/b", or a pair [a, b] meaning a + b*sqrt(2).

Scope: this verifies the benchmark and finite examples.  It does not prove the ceiling.
"""
import json
import random
import sys
from fractions import Fraction as Fr

if not __debug__:
    raise SystemExit("run without -O")


class R2:
    """a + b*sqrt(2) with rational a, b."""
    __slots__ = ("a", "b")

    def __init__(self, a=0, b=0):
        self.a, self.b = Fr(a), Fr(b)

    @staticmethod
    def of(x):
        return x if isinstance(x, R2) else R2(x)

    def __add__(self, o):
        o = R2.of(o)
        return R2(self.a + o.a, self.b + o.b)
    __radd__ = __add__

    def __neg__(self):
        return R2(-self.a, -self.b)

    def __sub__(self, o):
        return self + (-R2.of(o))

    def __rsub__(self, o):
        return R2.of(o) - self

    def __mul__(self, o):
        o = R2.of(o)
        return R2(self.a * o.a + 2 * self.b * o.b, self.a * o.b + self.b * o.a)
    __rmul__ = __mul__

    def inv(self):
        n = self.a * self.a - 2 * self.b * self.b
        if n == 0:
            raise ZeroDivisionError
        return R2(self.a / n, -self.b / n)

    def __truediv__(self, o):
        return self * R2.of(o).inv()

    def __rtruediv__(self, o):
        return R2.of(o) * self.inv()

    def sign(self):
        a, b = self.a, self.b
        sa, sb = (a > 0) - (a < 0), (b > 0) - (b < 0)
        if sa * sb >= 0:
            return sa or sb
        d = a * a - 2 * b * b            # opposite signs: larger modulus wins
        return sa if d > 0 else sb

    def __eq__(self, o):
        return (self - o).sign() == 0

    def __lt__(self, o):
        return (self - o).sign() < 0

    def __le__(self, o):
        return (self - o).sign() <= 0

    def __gt__(self, o):
        return (self - o).sign() > 0

    def __ge__(self, o):
        return (self - o).sign() >= 0

    __hash__ = None

    def show(self):
        return str(self.a) if self.b == 0 else f"{self.a} + ({self.b})*sqrt(2)"

    def dec(self, k=9):
        """Decimal text, truncated, from an exact integer enclosure of sqrt(2)."""
        s = Fr(isqrt2(60), 10 ** 60)
        return f"{float(self.a + self.b * s):.{k}f}"


def isqrt2(d):
    from math import isqrt
    return isqrt(2 * 10 ** (2 * d))


ZERO, ONE, SQ2 = R2(0), R2(1), R2(0, 1)
NUC = ONE + SQ2                     # width where homodyne and heterodyne tie
CEIL = R2(4, -2)                    # 4 - 2 sqrt(2)


class Rejected(ValueError):
    pass


def need(ok, msg):
    if not ok:
        raise Rejected(msg)


# ---------- linear algebra ----------
def mul(A, B):
    Bt = list(zip(*B))
    out = []
    for r in A:
        nz = [(i, x) for i, x in enumerate(r) if x != 0]
        out.append([sum((x * c[i] for i, x in nz), ZERO) for c in Bt])
    return out


def tr(A):
    return [list(r) for r in zip(*A)]


def mat(A):
    return [[R2.of(x) for x in r] for r in A]


def eye(n):
    return [[ONE if i == j else ZERO for j in range(n)] for i in range(n)]


def diag(v):
    return [[R2.of(v[i]) if i == j else ZERO for j in range(len(v))] for i in range(len(v))]


def solve(A, B):
    """A^{-1} B by exact elimination."""
    n = len(A)
    W = [list(A[i]) + list(B[i]) for i in range(n)]
    for c in range(n):
        p = next((r for r in range(c, n) if W[r][c] != 0), None)
        need(p is not None, "singular matrix")
        W[c], W[p] = W[p], W[c]
        k = W[c][c].inv()
        W[c] = [x * k for x in W[c]]
        for r in range(n):
            if r != c and W[r][c] != 0:
                f = W[r][c]
                W[r] = [x - f * y for x, y in zip(W[r], W[c])]
    return [r[n:] for r in W]


def is_psd(A):
    """Exact LDL^T test for a real symmetric matrix (zero pivots allowed)."""
    A = [list(r) for r in A]
    n = len(A)
    for k in range(n):
        s = A[k][k].sign()
        if s < 0:
            return False
        if s == 0:
            if any(A[k][j] != 0 for j in range(k, n)):
                return False
            continue
        for i in range(k + 1, n):
            if A[i][k] != 0:
                f = A[i][k] / A[k][k]
                for j in range(k, n):
                    A[i][j] = A[i][j] - f * A[k][j]
    return True


def omega(N):
    O = [[ZERO] * (2 * N) for _ in range(2 * N)]
    for i in range(N):
        O[i][N + i], O[N + i][i] = ONE, -ONE
    return O


def physical(M):
    """M real symmetric with M + i*Omega >= 0, via the doubled real matrix."""
    n = len(M)
    need(n % 2 == 0 and all(len(r) == n for r in M), "M must be 2N x 2N")
    need(all(M[i][j] == M[j][i] for i in range(n) for j in range(i)), "M is not symmetric")
    O = omega(n // 2)
    D = [M[i] + [-x for x in O[i]] for i in range(n)] + [O[i] + M[i] for i in range(n)]
    return is_psd(D)


# ---------- the problem ----------
def gamma(nu):
    a, b = 2 * nu * nu, (nu + 1) * (nu + 1)
    return a if a <= b else b


def separate(nu, mu):
    return sum((m * m / gamma(n) for n, m in zip(nu, mu)), ZERO)


def trace_sq(X):
    n = len(X)
    return sum((X[i][j] * X[j][i] for i in range(n) for j in range(n)), ZERO)


def check_widths(nu, mu):
    need(len(nu) == len(mu) and nu, "nu and mu need equal positive length")
    need(all(n >= 1 for n in nu), "a width is below the vacuum value 1")
    need(any(m != 0 for m in mu), "all responses vanish")


def ratio_seed(nu, mu, M):
    nu, mu, M = [R2.of(x) for x in nu], [R2.of(x) for x in mu], mat(M)
    check_widths(nu, mu)
    need(len(M) == 2 * len(nu), "M has the wrong size")
    need(physical(M), "M violates the uncertainty relation")
    W = [[M[i][j] + ((nu + nu)[i] if i == j else 0) for j in range(len(M))] for i in range(len(M))]
    return trace_sq(solve(W, diag(mu + mu))) / 2 / separate(nu, mu)


def ratio_homodyne(nu, mu, A):
    """Ideal limit: record the N commuting quadratures in the rows of A."""
    nu, mu, A = [R2.of(x) for x in nu], [R2.of(x) for x in mu], mat(A)
    check_widths(nu, mu)
    N = len(nu)
    need(len(A) == N and all(len(r) == 2 * N for r in A), "need N rows of length 2N")
    need(all(x == 0 for r in mul(mul(A, omega(N)), tr(A)) for x in r), "the quadratures do not commute")
    C = mul(mul(A, diag(nu + nu)), tr(A))
    D = mul(mul(A, diag(mu + mu)), tr(A))
    return trace_sq(solve(C, D)) / 2 / separate(nu, mu)


def pairings(ix):
    if not ix:
        yield []
        return
    h, t = ix[0], ix[1:]
    for p in pairings(t):
        yield [(h,)] + p
    for k in t:
        for p in pairings([x for x in t if x != k]):
            yield [(h, k)] + p


def best_pairing(nu, mu):
    """Largest ratio from separate homodynes and Bell homodyne on disjoint pairs."""
    nu, mu = [R2.of(x) for x in nu], [R2.of(x) for x in mu]
    best = None
    for P in pairings(list(range(len(nu)))):
        F = ZERO
        for b in P:
            q = sum((mu[i] for i in b), ZERO) / sum((nu[i] for i in b), ZERO)
            F = F + (q * q if len(b) == 2 else q * q / 2)
        best = F if best is None or F > best else best
    return best / separate(nu, mu)


# ---------- explicit measurements ----------
def bell_rows(N, pairs):
    rows, used = [], set()
    for i, j in pairs:
        a, b = [0] * (2 * N), [0] * (2 * N)
        a[i], a[j], b[N + i], b[N + j] = 1, -1, 1, 1
        rows += [a, b]
        used |= {i, j}
    for i in range(N):
        if i not in used:
            rows.append([int(c == i) for c in range(2 * N)])
    return rows


def bell_seed(N, pairs, k):
    """Pure seed: two-mode squeezing k on each pair, position squeezing k elsewhere."""
    k = Fr(k)
    C, S = (k * k + 1) / (2 * k), (k * k - 1) / (2 * k)
    M = [[Fr(0)] * (2 * N) for _ in range(2 * N)]
    used = set()
    for i, j in pairs:
        for a, b, s in ((i, j, S), (N + i, N + j, -S)):
            M[a][a] = M[b][b] = C
            M[a][b] = M[b][a] = s
        used |= {i, j}
    for i in range(N):
        if i not in used:
            M[i][i], M[N + i][N + i] = 1 / k, k
    return M


def random_network(N, rng):
    """Exact orthogonal symplectic matrix, Cayley transform of a Hermitian matrix."""
    H = [[ZERO] * (2 * N) for _ in range(2 * N)]
    for i in range(N):
        for j in range(i, N):
            x, y = Fr(rng.randint(-2, 2), 2), Fr(rng.randint(-2, 2), 2) if i != j else 0
            for a, b, v in ((i, j, x), (j, i, x), (N + i, N + j, x), (N + j, N + i, x),
                            (i, N + j, -y), (N + j, i, -y), (j, N + i, y), (N + i, j, y)):
                H[a][b] = R2(v)
    K = mul(omega(N), H)
    I = eye(2 * N)
    P = [[I[i][j] + K[i][j] for j in range(2 * N)] for i in range(2 * N)]
    Q = [[I[i][j] - K[i][j] for j in range(2 * N)] for i in range(2 * N)]
    O = tr(solve(tr(P), tr(Q)))
    need(mul(O, tr(O)) == I, "network is not orthogonal")
    need(mul(mul(O, omega(N)), tr(O)) == omega(N), "network is not symplectic")
    return O


# ---------- reporting ----------
COUNT = 0


def check(name, ok, detail=""):
    global COUNT
    if not ok:
        print(f"FAIL  {name}")
        raise SystemExit(1)
    COUNT += 1
    print(f"PASS  {name}" + (f": {detail}" if detail else ""))


def rejected(name, fn):
    try:
        fn()
    except Rejected as e:
        check(name, True, str(e))
        return
    check(name, False)


def parse(x):
    if isinstance(x, list):
        need(len(x) == 2, "a pair [a, b] is required")
        return R2(Fr(str(x[0])), Fr(str(x[1])))
    need(isinstance(x, (int, str)) and not isinstance(x, bool), "use integers, 'a/b' or [a, b]")
    return R2(Fr(x))


def candidate(path):
    try:
        with open(path) as f:
            d = json.load(f)
        r = ratio_seed([parse(x) for x in d["nu"]], [parse(x) for x in d["mu"]],
                       [[parse(x) for x in row] for row in d["M"]])
    except (Rejected, KeyError, TypeError, ValueError, ZeroDivisionError, OSError) as e:
        print("REJECTED:", e)
        return 2
    print("ratio =", r.show(), "~", r.dec())
    if r > CEIL:
        print("COUNTEREXAMPLE: the ratio exceeds 4 - 2*sqrt(2)")
        return 0
    print("NOT A COUNTEREXAMPLE: the ratio is at most 4 - 2*sqrt(2)")
    return 1


def main():
    print("Exact checks over Q(sqrt 2). Scope: benchmark and finite examples, not a proof of the ceiling.")
    print("\n[1] Separate readout")
    check("homodyne and heterodyne tie at nu = 1 + sqrt(2)", 2 * NUC * NUC == (NUC + 1) * (NUC + 1))
    ok = True
    for nu in (R2(1), R2(Fr(3, 2)), R2(2), NUC, R2(3), R2(7)):
        for r in (Fr(1), Fr(5, 4), Fr(2), Fr(5), Fr(100)):
            f = (1 / ((nu + r) * (nu + r)) + 1 / ((nu + 1 / r) * (nu + 1 / r))) / 2
            D, a2 = nu * nu + 1 + nu * (r + 1 / r), nu * nu
            alpha, beta = 2 - 2 * (a2 + 1) / a2, (a2 - 1) * (a2 - 1) / a2
            ok &= f == (1 / a2 + alpha / D + beta / (D * D)) / 2 and beta >= 0 and f <= 1 / gamma(nu)
    check("one-mode formula is a convex quadratic in 1/D and stays below 1/Gamma", ok, "30 exact cases")

    print("\n[2] Benchmark: the ceiling is approached by two of the four modes")
    nu, mu = [ONE, NUC], [ONE, NUC * NUC]
    check("ideal Bell homodyne on (1, 1+sqrt2) gives 4 - 2 sqrt2",
          ratio_homodyne(nu, mu, bell_rows(2, [(0, 1)])) == CEIL, "ratio " + CEIL.dec())
    n4, m4 = [ONE, NUC, R2(2), R2(3)], [ONE, NUC * NUC, ZERO, ZERO]
    check("four modes, two of them silent", ratio_homodyne(n4, m4, bell_rows(4, [(0, 1)])) == CEIL)
    n4, m4 = [ONE, NUC, ONE, NUC], [ONE, NUC * NUC, ONE, NUC * NUC]
    check("four modes, two active Bell pairs", ratio_homodyne(n4, m4, bell_rows(4, [(0, 1), (2, 3)])) == CEIL)
    last = ZERO
    for k in (10, 100, 1000, 10000):
        r = ratio_seed(n4, m4, bell_seed(4, [(0, 1), (2, 3)], k))
        check(f"finite four-mode seed, squeezing {k}", last < r < CEIL, "ratio " + r.dec())
        last = r

    print("\n[3] The 2022 equality conjecture fails for two thermal modes (published exact witness)")
    # T = 1, frequencies ln 3 and 2 ln 3; responses in units of ln 3.
    nu, mu = [R2(2), R2(Fr(5, 4))], [R2(Fr(3, 2)), R2(Fr(9, 16))]
    r = ratio_seed(nu, mu, bell_seed(2, [(0, 1)], 25))
    check("separate optimum is 153/400", separate(nu, mu) == Fr(153, 400))
    check("joint value is 1493661/3857296", r * Fr(153, 400) == Fr(1493661, 3857296), "ratio " + r.dec())
    r = ratio_homodyne(nu, mu, bell_rows(2, [(0, 1)]))
    check("ideal Bell value is 1089/2704", r * Fr(153, 400) == Fr(1089, 2704), "ratio " + r.dec())

    print("\n[4] Small exact cases")
    rng = random.Random(56)
    pool = [ONE, R2(Fr(11, 10)), R2(Fr(3, 2)), R2(2), NUC, R2(3), R2(5)]
    for N, runs in ((2, 40), (3, 40), (4, 40)):
        top, good = ZERO, True
        for _ in range(runs):
            nu = [rng.choice(pool) for _ in range(N)]
            mu = [n * n * Fr(rng.randint(1, 8), 4) for n in nu]
            r = ratio_homodyne(nu, mu, random_network(N, rng)[:N])
            good &= r <= CEIL and r <= best_pairing(nu, mu)
            top = r if r > top else top
        check(f"N={N}: {runs} random passive networks obey the ceiling and the best pairing", good, "largest " + top.dec(6))
    top, good = ZERO, True
    for _ in range(12):
        nu = [rng.choice(pool) for _ in range(4)]
        mu = [n * n * Fr(rng.randint(1, 8), 4) for n in nu]
        O = random_network(4, rng)
        s = [Fr(rng.choice((1, 2, 5, 20))) for _ in range(4)]
        r = ratio_seed(nu, mu, mul(mul(O, diag([1 / x for x in s] + s)), tr(O)))
        good &= r <= CEIL
        top = r if r > top else top
    check("N=4: 12 random squeezed pure seeds obey the ceiling", good, "largest " + top.dec(6))

    print("\n[5] Negative controls")
    nu, mu = [ONE, NUC], [ONE, NUC * NUC]
    rejected("noise below the uncertainty limit", lambda: ratio_seed(nu, mu, [[x / 2 for x in r] for r in bell_seed(2, [(0, 1)], 100)]))
    bad = bell_seed(2, [(0, 1)], 100)
    bad[0][1] += 1
    rejected("asymmetric seed", lambda: ratio_seed(nu, mu, bad))
    rejected("width below vacuum", lambda: ratio_seed([Fr(9, 10), 2], [1, 1], bell_seed(2, [(0, 1)], 100)))
    rejected("noncommuting quadratures", lambda: ratio_homodyne(nu, mu, [[1, 0, 0, 0], [0, 0, 1, 0]]))
    fake = trace_sq(solve(diag(nu + nu), diag(mu + mu))) / 2 / separate(nu, mu)
    check("dropping the uncertainty relation breaks the ceiling", fake > CEIL, "ratio " + fake.dec())
    check("the smaller constant 1.1714 is already false", last > Fr(11714, 10000))
    swapped = ratio_homodyne(nu, [NUC * NUC, ONE], bell_rows(2, [(0, 1)]))
    check("swapping the two responses destroys the gain", swapped < 1, "ratio " + swapped.dec())
    print(f"\nALL {COUNT} CHECKS PASSED. The four-mode ceiling itself remains unproved here.")
    return 0


if __name__ == "__main__":
    if len(sys.argv) == 3 and sys.argv[1] == "--candidate":
        raise SystemExit(candidate(sys.argv[2]))
    if len(sys.argv) != 1:
        raise SystemExit("usage: verify_proposal.py [--candidate FILE.json]")
    raise SystemExit(main())

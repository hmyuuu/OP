#!/usr/bin/env python3
"""Exact checks for OP-0068: fewest gates in an exact qutrit unitary 2-design.

Python 3 standard library only. No floating point is used.
  python3 -I verify_proposal.py                    run all checks
  python3 -I verify_proposal.py --candidate FILE   test a design with 65..71 gates

Candidate file (JSON): {"n": 12, "gates": [G1, G2, ...]}
  Each G is a 3x3 matrix. Each entry is a list of rational coefficients
  [c0, c1, ...] and means c0 + c1*z + c2*z^2 + ... with z = exp(2*pi*i/n).
  Coefficients are integers or strings such as "-3/4". JSON floats are rejected.
  A gate may be scaled: G^dagger G = c*1 with rational c > 0 is accepted.
"""
import json
import sys
from fractions import Fraction as Q

D = 3
LOW, KNOWN = 65, 72
FAILED = []


def check(name, ok):
    print(("PASS  " if ok else "FAIL  ") + name)
    if not ok:
        FAILED.append(name)


# ---------------------------------------------------------------- cyclotomic numbers
def polydiv(num, den):
    num, out = num[:], [0] * (len(num) - len(den) + 1)
    for i in range(len(out) - 1, -1, -1):
        out[i] = q = num[i + len(den) - 1] // den[-1]
        for j, c in enumerate(den):
            num[i + j] -= q * c
    if any(num):
        raise ArithmeticError("inexact division")
    return out


def cyclotomic(n, memo={}):
    if n not in memo:
        p = [-1] + [0] * (n - 1) + [1]
        for m in range(1, n):
            if n % m == 0:
                p = polydiv(p, cyclotomic(m))
        memo[n] = p
    return memo[n]


class Field:
    """Q(z), z = exp(2 pi i/n). An element is a tuple of phi(n) rationals."""

    def __init__(self, n):
        self.n, self.phi = n, cyclotomic(n)
        self.deg = len(self.phi) - 1
        self.pw = [self._red([0] * k + [1]) for k in range(n)]
        self.zero = (0,) * self.deg

    def _red(self, c):
        c = list(c) + [0] * max(0, self.deg - len(c))
        for i in range(len(c) - 1, self.deg - 1, -1):
            q = c[i]
            if q:
                for j in range(self.deg + 1):
                    c[i - self.deg + j] -= q * self.phi[j]
        return tuple(c[:self.deg])

    def elem(self, coeffs):
        out = [0] * self.n
        for k, c in enumerate(coeffs):
            out[k % self.n] += c
        return self._red(out)

    def rat(self, r):
        return (r,) + self.zero[1:]

    def add(self, a, b):
        return tuple(x + y for x, y in zip(a, b))

    def mul(self, a, b):
        out = [0] * (2 * self.deg - 1)
        for i, x in enumerate(a):
            if x:
                for j, y in enumerate(b):
                    if y:
                        out[i + j] += x * y
        return self._red(out)

    def conj(self, a):
        out = [0] * self.deg
        for k, x in enumerate(a):
            if x:
                for j, y in enumerate(self.pw[-k % self.n]):
                    out[j] += x * y
        return tuple(out)


def matmul(K, A, B):
    R = []
    for i in range(D):
        row = []
        for j in range(D):
            s = K.zero
            for k in range(D):
                s = K.add(s, K.mul(A[i][k], B[k][j]))
            row.append(s)
        R.append(row)
    return R


def dagger(K, A):
    return [[K.conj(A[j][i]) for j in range(D)] for i in range(D)]


def scale_of(K, A):
    """Return c if A^dagger A = c*1 with rational c != 0, else None (c>0 is automatic)."""
    P = matmul(K, dagger(K, A), A)
    c = P[0][0]
    if any(c[1:]) or c[0] == 0:
        return None
    for i in range(D):
        for j in range(D):
            if P[i][j] != (c if i == j else K.zero):
                return None
    return Q(c[0])


def overlap(K, A, B, ca, cb):
    """|tr(A^dagger B)|^2 for the normalized gates, as a field element."""
    t = K.zero
    for i in range(D):
        for j in range(D):
            t = K.add(t, K.mul(K.conj(A[i][j]), B[i][j]))
    s = K.mul(t, K.conj(t))
    f = 1 / (ca * cb)
    return tuple(x * f for x in s)


def analyse(K, gates):
    """(message, mean of |tr|^4). The gates form a 2-design iff the mean is exactly 2."""
    cs = []
    for g in gates:
        c = scale_of(K, g)
        if c is None:
            return "a matrix is not a scaled unitary", None
        cs.append(c)
    nine, tot, N = K.rat(9), K.zero, len(gates)
    for i in range(N):
        for j in range(i):
            s = overlap(K, gates[i], gates[j], cs[i], cs[j])
            if s == nine:
                return "two gates are equal up to a phase", None
            tot = K.add(tot, K.mul(s, s))
    mean = tuple(Q(2 * x + (81 * N if k == 0 else 0)) / N**2 for k, x in enumerate(tot))
    return "ok", mean


def is_design(K, gates):
    m, mean = analyse(K, gates)
    return m == "ok" and mean == K.rat(2)


# ---------------------------------------------------------------- the 72-gate design
def known_design():
    K = Field(3)
    e = lambda k: K.pw[k % 3]
    o = K.zero
    I = [[e(0) if i == j else o for j in range(3)] for i in range(3)]
    X = [[e(0) if i == (j + 1) % 3 else o for j in range(3)] for i in range(3)]
    Z = [[e(i) if i == j else o for j in range(3)] for i in range(3)]
    F = [[e(i * j) for j in range(3)] for i in range(3)]              # F^dagger F = 3
    S = [[e(1) if i == j == 2 else (e(0) if i == j else o) for j in range(3)] for i in range(3)]
    G = matmul(K, matmul(K, S, F), dagger(K, S))                      # S F S^-1
    theta_bar = K.elem([-1, -2])                                      # conj of 1+2w, norm 3

    def reduce(A):
        """Divide by sqrt(-3) while all entries stay in Z[w]."""
        while True:
            B = [[K.mul(x, theta_bar) for x in r] for r in A]
            if any(c % 3 for r in B for x in r for c in x):
                return A
            A = [[tuple(c // 3 for c in x) for x in r] for r in B]

    def same(A, B):
        return overlap(K, A, B, scale_of(K, A), scale_of(K, B)) == K.rat(9)

    P, A = [], I
    for _ in range(3):
        B = A
        for _ in range(3):
            P.append(B)
            B = matmul(K, B, Z)
        A = matmul(K, X, A)
    H = [I]
    for a in H:                                    # classes of <F,G> modulo the 9 gates in P
        for g in (F, G):
            b = reduce(matmul(K, g, a))
            if not any(same(matmul(K, p, h), b) for h in H for p in P):
                H.append(b)
        if len(H) > 60:
            break
    return K, P, H, [[matmul(K, p, h) for p in P] for h in H], F


def haar_moments_ok(K, gates):
    """Direct test: average of U_ia U_jb conj(U_kc) conj(U_ld) equals the Haar value."""
    N = len(gates)
    R = range(3)
    idx = [(i, a) for i in R for a in R]
    tens = []
    for g in gates:
        c = scale_of(K, g)
        T = [[K.mul(g[i][a], g[j][b]) for (j, b) in idx] for (i, a) in idx]
        tens.append((1 / c**2, T, [[K.conj(x) for x in r] for r in T]))
    for p, (i, a) in enumerate(idx):
        for q, (j, b) in enumerate(idx[p:], p):
            for r, (k, c) in enumerate(idx):
                for s, (l, d) in enumerate(idx[r:], r):
                    tot = K.zero
                    for w, T, C in tens:
                        x, y = T[p][q], C[r][s]
                        if any(x) and any(y):
                            tot = K.add(tot, tuple(w * v for v in K.mul(x, y)))
                    e1, e2 = (i == k) * (j == l), (i == l) * (j == k)
                    f1, f2 = (a == c) * (b == d), (a == d) * (b == c)
                    want = Q(e1 * f1 + e2 * f2, 8) - Q(e1 * f2 + e2 * f1, 24)
                    if tot != K.rat(want * N):
                        return False
    return True


# ---------------------------------------------------------------- symmetry bound
def order(a, n):
    """Order of diag(z^a) up to a phase."""
    k = 1
    while any((k * (x - a[0])) % n for x in a):
        k += 1
    return k


def symmetric_bound(n, a):
    """Least N for a 2-design invariant under U -> diag(z^a) U, projective order n."""
    mult = [0] * n
    for x in a:
        for y in a:
            mult[(x - y) % n] += 1
    mult[0] -= 1                                    # adjoint = 3 x 3bar - 1
    return n * max(8 * m + (1 if c == 0 else 0) for c, m in enumerate(mult))


def best_symmetric_bound(n):
    return min(symmetric_bound(n, (0, p, q)) for p in range(n) for q in range(n)
               if order((0, p, q), n) == n)


# ---------------------------------------------------------------- candidate files
class Bad(ValueError):
    pass


def rational(x):
    if isinstance(x, bool) or not isinstance(x, (int, str)):
        raise Bad("coefficients must be integers or strings, not floats")
    try:
        return Q(x)
    except (ValueError, ZeroDivisionError):
        raise Bad("bad coefficient")


def judge(data, sizes=range(LOW, KNOWN)):
    try:
        n, gs = data["n"], data["gates"]
        if type(n) is not int or not 1 <= n <= 2000:
            raise Bad("n must be an integer from 1 to 2000")
        if len(gs) not in sizes:
            raise Bad("the number of gates must be %d to %d" % (sizes[0], sizes[-1]))
        K = Field(n)
        gates = []
        for g in gs:
            if len(g) != 3 or any(len(r) != 3 for r in g):
                raise Bad("every gate must be a 3x3 matrix")
            for r in g:
                for x in r:
                    if not isinstance(x, list) or len(x) > n:
                        raise Bad("an entry must be a list of at most n coefficients")
            gates.append([[K.elem([rational(c) for c in x]) for x in r] for r in g])
    except Bad as err:
        return False, str(err)
    except (KeyError, TypeError):
        return False, "malformed file"
    msg, mean = analyse(K, gates)
    if msg != "ok":
        return False, msg
    if mean != K.rat(2):
        return False, "the mean of |tr|^4 is not 2"
    return True, "exact unitary 2-design with %d gates" % len(gates)


def to_json(K, gates):
    return {"n": K.n, "gates": [[[[str(c) for c in x] for x in r] for r in g] for g in gates]}


# ---------------------------------------------------------------- main
def main():
    print("== A. The known design ==")
    K, P, H, cosets, F = known_design()
    full = [g for c in cosets for g in c]
    check("construction gives 9 shift/clock gates times 8 = 72 gates", len(P) == 9 and len(H) == 8 and len(full) == 72)
    msg, mean = analyse(K, full)
    check("72 gates are unitary and distinct up to a phase", msg == "ok")
    check("mean of |tr(U^+V)|^4 is exactly 2", mean == K.rat(2))
    check("all fourth-order moments equal the Haar values (independent test)", haar_moments_ok(K, full))
    cs = [scale_of(K, g) for g in full]
    prof = {}
    for g, cg in zip(full, cs):
        s = overlap(K, full[0], g, cs[0], cg)
        prof[s] = prof.get(s, 0) + 1
    check("overlaps |tr|^2 with one gate: 0 (8x), 1 (63x), 9 (1x)", prof == {K.rat(0): 8, K.rat(1): 63, K.rat(9): 1})

    print("== B. Lower bound 65 ==")
    # Haar means over U(3) of |tr|^2 and |tr|^4 are 1 and 2. f = (8s-7)^2 >= 0 with s=|tr|^2.
    f0 = 64 * 2 - 2 * 56 * 1 + 49
    f1 = (8 * 9 - 7) ** 2
    check("f = (8s-7)^2 has Haar mean 65 and f(identity) = 65^2", (f0, f1) == (65, 65**2))
    check("N >= f(identity)/mean = 65", Q(f1, f0) == LOW)
    check("formulas: d^4-2d^2+2 = 65 and d^4-d^2 = 72 at d=3", (D**4 - 2 * D**2 + 2, D**4 - D**2) == (LOW, KNOWN))
    s = Q(7, 8)
    check("at N=65 every pair needs |tr|^2 = 7/8; this passes the moment test", (81 + 64 * s**2) / 65 == 2)

    print("== C. Translation symmetry ==")
    b = {n: best_symmetric_bound(n) for n in range(2, KNOWN)}
    print("      least size allowed for order 2..8:", [b[n] for n in range(2, 9)])
    check("order 2: N >= 66;  order 3: N >= 72;  order 4: N >= 68", (b[2], b[3], b[4]) == (66, 72, 68))
    check("orders 5 to 71: N >= 17*order >= 85", all(b[n] >= 17 * n >= 85 for n in range(5, KNOWN)))
    left = {N: [n for n in range(2, N + 1) if N % n == 0 and n in b and b[n] <= N] for N in range(LOW, KNOWN)}
    check("possible orders: 66:{2} 68:{2,4} 70:{2}, none for 65, 67, 69, 71",
          left == {65: [], 66: [2], 67: [], 68: [2, 4], 69: [], 70: [2], 71: []})
    check("the bound is met by the known design for order 3 (72 = 72)", b[3] == len(full))
    check("no union of 9-gate operator bases has 65 to 71 gates", all(N % 9 for N in range(LOW, KNOWN)))

    print("== D. Qubit benchmark ==")
    q = [(1, 0, 0, 0), (0, 1, 0, 0), (0, 0, 1, 0), (0, 0, 0, 1)]
    q = [tuple(2 * x for x in v) for v in q] + [(1, i, j, k) for i in (1, -1) for j in (1, -1) for k in (1, -1)]
    dot = lambda u, v: sum(x * y for x, y in zip(u, v))
    m4 = lambda L: Q(sum(Q(dot(u, v), 2) ** 4 for u in L for v in L), len(L) ** 2)
    check("12 tetrahedral rotations are a qubit 2-design; d^4-d^2 = 12", m4(q) == 2 and len(q) == 2**4 - 2**2)

    print("== E. Negative controls (each input must be rejected) ==")
    check("71 of the 72 gates: mean is 10161/5041, not 2", analyse(K, full[1:])[1] == K.rat(Q(10161, 5041)))
    check("66 gates of the 72", not is_design(K, full[6:]))
    F2 = matmul(K, F, F)
    check("36 gates (group generated by shift, clock and F)", not is_design(
        K, [matmul(K, p, h) for h in (H[0], F, F2, matmul(K, F, F2)) for p in P]))
    T = [[K.pw[1] if i == j == 1 else (K.pw[0] if i == j else K.zero) for j in range(3)] for i in range(3)]
    check("one gate multiplied by diag(1,w,1)", not is_design(K, [matmul(K, T, full[1])] + full[:1] + full[2:]))
    check("one 9-gate coset multiplied by diag(1,w,1)", not is_design(K, [matmul(K, T, g) for g in cosets[1]] + cosets[0] + [g for c in cosets[2:] for g in c]))
    check("moment test also rejects the 71 gates", not haar_moments_ok(K, full[1:]))
    check("qubit: 11 of the 12 rotations", m4(q[1:]) != 2)
    check("false claim 'order 3 allows 69 gates'", not b[3] <= 69)
    check("false claim 'f proves N >= 66'", not Q(f1, f0) >= 66)

    print("== F. Candidate mode ==")
    J = to_json(K, full)
    check("the reader accepts the 72-gate design when size 72 is allowed", judge(J, range(65, 73))[0])
    rej = lambda d, why, sizes=range(LOW, KNOWN): (lambda r: not r[0] and why in r[1])(judge(d, sizes))
    check("reject 72 gates (size limit)", rej(J, "number of gates"))
    J71 = {"n": 3, "gates": J["gates"][1:]}
    check("reject 71 of the 72 gates", rej(J71, "not 2"))
    check("reject a repeated gate", rej({"n": 3, "gates": J71["gates"][:-1] + J71["gates"][:1]}, "equal up to a phase"))
    bad = json.loads(json.dumps(J71))
    bad["gates"][0][0][0] = ["5"]
    check("reject a matrix that is not unitary", rej(bad, "not a scaled unitary"))
    bad["gates"][0][0][0] = [0.5]
    check("reject floating-point input", rej(bad, "floats"))
    check("reject a malformed file", rej({"gates": []}, "malformed"))

    print()
    print("Scope: the 65 to 71 range is NOT decided here. Numerical searches are not repeated.")
    if FAILED:
        print("RESULT: %d CHECK(S) FAILED" % len(FAILED))
        return 1
    print("RESULT: ALL CHECKS PASSED")
    return 0


if __name__ == "__main__":
    if len(sys.argv) == 3 and sys.argv[1] == "--candidate":
        try:
            with open(sys.argv[2]) as fh:
                ok, why = judge(json.load(fh))
        except (OSError, ValueError) as err:
            ok, why = False, "cannot read file: %s" % err
        print("ACCEPTED: " + why if ok else "REJECTED: " + why)
        sys.exit(0 if ok else 1)
    if len(sys.argv) != 1:
        print(__doc__)
        sys.exit(2)
    sys.exit(main())

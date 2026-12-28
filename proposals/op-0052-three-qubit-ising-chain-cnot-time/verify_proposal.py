#!/usr/bin/env python3
"""Checks for: is sqrt(3/2)/J the shortest time for a CNOT between the end qubits
of a three-qubit Ising chain with free local control?

Run: python3 -BIS -W error verify_proposal.py      (standard library, one thread)

Exact checks use rational numbers and the field Q(sqrt6, sqrt10). One check, clearly
labelled, is floating point. The script does NOT decide the open question.
"""
import cmath
import math
from fractions import Fraction as Fr
from itertools import product


def need(ok, message):
    # explicit raise, so python -O cannot remove a check
    if not ok:
        raise SystemExit("FAIL: " + message)


# --- exact field Q(sqrt6, sqrt10), basis 1, r6, r10, r15 -------------------
MUL = {(1, 1): (0, 6), (2, 2): (0, 10), (3, 3): (0, 15),
       (1, 2): (3, 2), (1, 3): (2, 3), (2, 3): (1, 5)}


def el(a=0, b=0, c=0, d=0):
    return (Fr(a), Fr(b), Fr(c), Fr(d))


ZERO, ONE = el(), el(1)


def add(x, y):
    return tuple(p + q for p, q in zip(x, y))


def mul(x, y):
    out = [Fr(0)] * 4
    for i, p in enumerate(x):
        if p:
            for j, q in enumerate(y):
                if q:
                    k, w = (i + j, 1) if i * j == 0 else MUL[min(i, j), max(i, j)]
                    out[k] += p * q * w
    return tuple(out)


def madd(A, B):
    return [[add(x, y) for x, y in zip(r, s)] for r, s in zip(A, B)]


def mscale(c, A):
    return [[mul(c, x) for x in r] for r in A]


def mmul(A, B):
    n = len(A)
    out = [[ZERO] * n for _ in range(n)]
    for i in range(n):
        for k in range(n):
            if A[i][k] != ZERO:
                for j in range(n):
                    if B[k][j] != ZERO:
                        out[i][j] = add(out[i][j], mul(A[i][k], B[k][j]))
    return out


def kron(*ms):
    out = [[1]]
    for m in ms:
        out = [[a * b for a in r for b in s] for r in out for s in m]
    return [[el(x) for x in r] for r in out]


I2, X, Z = [[1, 0], [0, 1]], [[0, 1], [1, 0]], [[1, 0], [0, -1]]
ID, Z1Z2, Z2Z3 = kron(I2, I2, I2), kron(Z, Z, I2), kron(I2, Z, Z)
X2, Z2 = kron(I2, X, I2), kron(I2, Z, I2)
CZ13 = [[el((-1 if (i >> 2) & i & 1 else 1) if i == j else 0) for j in range(8)] for i in range(8)]
CNOT13 = [[el(int(i == (j ^ (j >> 2)))) for j in range(8)] for i in range(8)]
MINUS = el(-1)


def generator(jt12, jt23, bx, bz):
    """G with exp(-i pi G) the propagator. jt = J T; fields are multiplied by T/pi."""
    G = madd(mscale(mul(el(Fr(1, 2)), jt12), Z1Z2), mscale(mul(el(Fr(1, 2)), jt23), Z2Z3))
    return madd(G, madd(mscale(bx, X2), mscale(bz, Z2)))


def exact_gate(G):
    """exp(-i pi G) when (G^2-1)(G^2-4)=0; None when that identity fails.

    G is real symmetric, so its eigenvalues are then +-1 or +-2 and
    exp(-i pi G) = -(projector on G^2=1) + (projector on G^2=4) = (2 G^2 - 5)/3.
    """
    S = mmul(G, G)
    if any(x != ZERO for r in mmul(madd(S, mscale(MINUS, ID)), madd(S, mscale(el(-4), ID))) for x in r):
        return None
    return madd(mscale(el(Fr(2, 3)), S), mscale(el(Fr(-5, 3)), ID))


def benchmark():
    jt = el(0, Fr(1, 2))                       # J T = sqrt(6)/2 = sqrt(3/2)
    need(mul(jt, jt) == el(Fr(3, 2)), "J T squared")
    bx, bz = el(0, 0, Fr(1, 4)), el(0, Fr(-1, 4))
    # H = (pi J/2)(Z1Z2 + Z2Z3 - Z2 + sqrt(5/3) X2): compare T H / pi with G
    root53 = el(0, 0, 0, Fr(1, 3))             # sqrt(5/3) = sqrt(15)/3
    need(mul(root53, root53) == el(Fr(5, 3)), "sqrt(5/3)")
    half = mul(el(Fr(1, 2)), jt)
    need(bz == mul(half, MINUS) and bx == mul(half, root53), "field amplitudes")
    U = exact_gate(generator(jt, jt, bx, bz))
    need(U is not None and U == mscale(MINUS, CZ13), "propagator must equal -CZ(1,3)")
    had = kron(I2, I2, [[1, 1], [1, -1]])      # sqrt(2) times a Hadamard on qubit 3
    need(mscale(el(Fr(1, 2)), mmul(mmul(had, CZ13), had)) == CNOT13, "CZ to CNOT")
    print("PASS exact benchmark: JT=sqrt(3/2) gives -CZ(1,3), hence CNOT(1,3) tensor identity on qubit 2")

    bad = [("time shortened by 1 percent", mscale(el(Fr(99, 100)), generator(jt, jt, bx, bz))),
           ("Z2 field removed", generator(jt, jt, bx, ZERO)),
           ("coupling 2-3 removed", generator(jt, ZERO, bx, bz))]
    for name, G in bad:
        need(exact_gate(G) is None, "control passed: " + name)
        print("PASS negative control rejected:", name)


# --- elementary lower bound ------------------------------------------------
LETTER = {("X", "Y"): ("Z", 1), ("Y", "Z"): ("X", 1), ("Z", "X"): ("Y", 1),
          ("Y", "X"): ("Z", -1), ("Z", "Y"): ("X", -1), ("X", "Z"): ("Y", -1)}


def times(p, q):
    """Pauli string product: returns (string, power of i)."""
    s, k = "", 0
    for a, b in zip(p, q):
        if a == "I" or b == "I" or a == b:
            s += "I" if a == b else (b if a == "I" else a)
        else:
            c, sign = LETTER[a, b]
            s, k = s + c, k + sign
    return s, k % 4


def ad(coupling, p):
    """i[coupling/2, p], as {string: coefficient}; time unit 1/(pi J)."""
    s, k = times(coupling, p)
    return {} if k % 2 == 0 else {s: {1: -1, 3: 1}[k]}


def support(p):
    return "".join(str(i + 1) for i, a in enumerate(p) if a != "I")


def lower_bound():
    inflow = {}
    for p in map("".join, product("IXYZ", repeat=3)):
        for c in ("ZZI", "IZZ"):
            for q, v in ad(c, p).items():
                if support(q) == "1":
                    need(support(p) == "12" and c == "ZZI" and abs(v) == 1, "unexpected inflow")
                    inflow.setdefault(q, []).append(p)
    # A distinct source per target, all coefficients +-1: a partial isometry, norm 1.
    need(sorted(inflow) == ["XII", "YII"], "targets")
    src = [p for ps in inflow.values() for p in ps]
    need(len(src) == len(set(src)) == 2, "partial isometry")
    # CNOT(1,3) maps X1 to X1X3, which has no component on qubit 1 alone.
    x1, x1x3 = kron(X, I2, I2), kron(X, I2, X)
    need(mmul(mmul(CNOT13, x1), CNOT13) == x1x3, "CNOT conjugation")
    print("PASS lower-bound ingredients: |d r/dt| <= pi J sqrt(1-r^2), r goes 1 -> 0, so JT >= 1/2")
    wrong = mmul(mmul(CNOT13, kron(Z, I2, I2)), CNOT13)
    need(wrong == kron(Z, I2, I2), "Z1 is conserved")
    print("PASS negative control: Z1 is unchanged by CNOT(1,3), so it would give no bound")


# --- middle-qubit-only problem: integer condition --------------------------
def smallest(limit, triangle):
    best = None
    for n1, n2, n3 in product(range(limit), repeat=3):
        N = n1 * n1 + n2 * n2 - 2 * n3 * n3    # N = 2 (J T)^2
        if (n1 + n2) % 2 == 0 or N <= 0:
            continue
        if triangle and max((n1 - n3) ** 2, (n2 - n3) ** 2) * 2 > N:
            continue
        if best is None or (N, n1, n2, n3) < best:
            best = (N, n1, n2, n3)
    return best


def restricted_class():
    got = smallest(60, True)
    need(got == (3, 1, 2, 1), "restricted optimum " + str(got))
    print("PASS pulses on qubit 2 only: smallest admissible 2(JT)^2 is 3 for integers below 60 (proof for all in sources.md)")
    loose = smallest(60, False)
    need(loose is not None and loose[0] == 1, "control should reach 1")
    print("PASS negative control: without the triangle inequality the search wrongly returns 2(JT)^2 = 1")


# --- earlier published pulse, floating point -------------------------------
def rot(ax, ay, az):
    """exp(-i(ax X + ay Y + az Z))"""
    a = math.sqrt(ax * ax + ay * ay + az * az)
    s = math.sin(a) / a if a else 1.0
    return [[math.cos(a) - 1j * s * az, -1j * s * (ax - 1j * ay)],
            [-1j * s * (ax + 1j * ay), math.cos(a) + 1j * s * az]]


def dot(A, B):
    return [[sum(A[i][k] * B[k][j] for k in range(2)) for j in range(2)] for i in range(2)]


def pulse_2007(tau, u, theta, both=True):
    """Average-gate-style overlap with CZ(1,3), optimised over final local gates."""
    blocks = {}
    for m in (2, 0, -2):                       # m = s1 + s3
        h = math.pi * tau / 2
        first, last = rot(0, h * u, h * m), rot(h * u, 0, h * (m if both else 0))
        blocks[m] = dot(last, dot(rot(theta / 2, 0, 0), dot(rot(0, theta / 2, 0), first)))
    tr = []
    for m in (2, -2):
        a, b = blocks[0], blocks[m]
        tr.append(sum(a[i][j].conjugate() * b[i][j] for i in range(2) for j in range(2)) / 2)
    # a CZ-class gate needs both blocks = phase * middle block, phase product -1
    phase = cmath.phase(-tr[0] * tr[1])
    return min(abs(tr[0]), abs(tr[1])), abs(phase)


def earlier_pulse():
    overlap, phase = pulse_2007(0.627, 1.04, 0.5476)
    need(overlap > 0.9999 and phase < 0.01, "2007 pulse %r %r" % (overlap, phase))
    need(2 * 0.627 > math.sqrt(1.5), "2007 pulse is slower")
    print("PASS floating point: rounded 2007 pulse, JT=1.254, has block overlap > 0.9999 and is slower than 1.2248")
    overlap, phase = pulse_2007(0.627, 1.04, 0.5476, both=False)
    need(overlap < 0.99 or phase > 0.1, "2007 control passed")
    print("PASS negative control rejected: 2007 pulse without coupling in its second half")


if __name__ == "__main__":
    benchmark()
    lower_bound()
    restricted_class()
    earlier_pulse()
    print("Scope: certified bracket 1/2 <= J T_min <= sqrt(3/2). Whether the upper value is optimal stays OPEN.")

#!/usr/bin/env python3
"""Independent verifier for the challenge to PC-5424.

Claim tested: "With an axial mechanical detuning of 2 g_a, the rotating-wave
model predicts decay of b_- = (a1 - i a2)/sqrt(2)" and a plateau at
D11/(2 g_a) - 1/2.  The card does not say which frequency difference is meant.

Standard library only. All verdicts use exact arithmetic: rationals, Gaussian
rationals and Q(sqrt 3). Certified enclosures use rational Taylor bounds.
Run:  python3 -I -B verify_challenge.py
"""
import sys
from fractions import Fraction as Fr
from itertools import product

COUNT = 0


def check(ok, text):
    global COUNT
    if not ok:
        print("FAIL  " + text)
        print("RESULT: CHALLENGE NOT CONFIRMED")
        sys.exit(1)
    COUNT += 1
    print("PASS  " + text)


def must_fail(ok, text):
    """Negative control: the tested wrong statement has to be rejected."""
    check(not ok, "[control] rejected: " + text)


# ---------------------------------------------------------------- numbers
class K:
    """Exact element (p + q sqrt3) + i (r + s sqrt3) with rational p,q,r,s."""
    __slots__ = ("v",)

    def __init__(self, p=0, q=0, r=0, s=0):
        self.v = (Fr(p), Fr(q), Fr(r), Fr(s))

    @staticmethod
    def of(x):
        return x if isinstance(x, K) else K(x)

    def __add__(self, o):
        return K(*[x + y for x, y in zip(self.v, K.of(o).v)])
    __radd__ = __add__

    def __neg__(self):
        return K(*[-x for x in self.v])

    def __sub__(self, o):
        return self + (-K.of(o))

    def __rsub__(self, o):
        return K.of(o) - self

    def __mul__(self, o):
        a, b, c, d = self.v
        e, f, g, h = K.of(o).v
        return K(a*e + 3*b*f - c*g - 3*d*h, a*f + b*e - c*h - d*g,
                 a*g + 3*b*h + c*e + 3*d*f, a*h + b*g + c*f + d*e)
    __rmul__ = __mul__

    def conj(self):
        a, b, c, d = self.v
        return K(a, b, -c, -d)

    def __eq__(self, o):
        return self.v == K.of(o).v

    def __hash__(self):
        return hash(self.v)

    def zero(self):
        return self.v == (0, 0, 0, 0)

    def rational(self):
        assert self.v[1:] == (0, 0, 0), "not rational"
        return self.v[0]


I = K(0, 0, 1)
ISQRT3 = K(0, Fr(1, 3))          # 1/sqrt(3)
HALF = Fr(1, 2)


def mm(A, B):
    return [[sum((A[i][k]*B[k][j] for k in range(len(B))), K())
             for j in range(len(B[0]))] for i in range(len(A))]


def ma(A, B):
    return [[x + y for x, y in zip(r, s)] for r, s in zip(A, B)]


def ms(c, A):
    return [[K.of(c)*x for x in r] for r in A]


def dag(A):
    return [[A[i][j].conj() for i in range(len(A))] for j in range(len(A[0]))]


def mat(rows):
    return [[K.of(x) for x in r] for r in rows]


ID = mat([[1, 0], [0, 1]])
# b = V a for row vectors V (without the common factor 1/sqrt2)
V_MINUS = [[K(1), -I]]
V_PLUS = [[K(1), I]]


def mode_value(V, C):
    """<V C V^dagger>/2 : value of a 2x2 moment matrix in the mode V/sqrt2."""
    return mm(mm(V, C), dag(V))[0][0]*HALF


# ------------------------------------------- 1. derive the model exactly
# Two-mode oscillator algebra. A word is normal ordered: a1+^m1 a1^n1 a2+^m2 a2^n2.
def add(P, Q, c=1):
    R = dict(P)
    for w, x in Q.items():
        y = R.get(w, K()) + K.of(c)*x
        if y.zero():
            R.pop(w, None)
        else:
            R[w] = y
    return R


def one_mode(n, m):
    """a^n a+^m = sum_k k! C(n,k) C(m,k) a+^(m-k) a^(n-k)."""
    out, c = [], Fr(1)
    for k in range(min(n, m) + 1):
        out.append((m - k, n - k, c))
        c = c*(n - k)*(m - k)/(k + 1)
    return out


def mul(P, Q):
    R = {}
    for (m1, n1, m2, n2), x in P.items():
        for (p1, q1, p2, q2), y in Q.items():
            for (u1, v1, c1), (u2, v2, c2) in product(one_mode(n1, p1), one_mode(n2, p2)):
                w = (m1 + u1, v1 + q1, m2 + u2, v2 + q2)
                R = add(R, {w: x*y*c1*c2})
    return R


def comm(P, Q):
    return add(mul(P, Q), mul(Q, P), -1)


A = [{(0, 1, 0, 0): K(1)}, {(0, 0, 0, 1): K(1)}]
AD = [{(1, 0, 0, 0): K(1)}, {(0, 0, 1, 0): K(1)}]
R2Z = [add(A[j], AD[j]) for j in (0, 1)]       # sqrt2 * z_j


def zz(j, k):
    return {w: x*HALF for w, x in mul(R2Z[j], R2Z[k]).items()}


def adjoint(O, om1, om2, gr, ga, d1, d2, re12):
    """Heisenberg generator of the linearised master equation of
    arXiv:2412.03204 (bare oscillators, stiffness shift, g_r term, diffusion)."""
    H = {}
    H = add(H, mul(AD[0], A[0]), om1)
    H = add(H, mul(AD[1], A[1]), om2)
    H = add(H, zz(0, 0), Fr(gr) + ga)          # delta H0: local stiffness shift
    H = add(H, zz(1, 1), Fr(gr) - ga)
    H = add(H, zz(0, 1), -2*Fr(gr))            # +2 i g_r [z1 z2, rho]
    out = add({}, comm(H, O), I)
    D = [[K(d1), K(re12) + I*Fr(ga)], [K(re12) - I*Fr(ga), K(d2)]]
    for j, k in product((0, 1), (0, 1)):       # 2 D_jk [z_j rho z_k - ...]
        t = mul(mul(R2Z[k], O), R2Z[j])
        anti = add(mul(mul(R2Z[k], R2Z[j]), O), mul(O, mul(R2Z[k], R2Z[j])))
        out = add(out, add(t, anti, -HALF), D[j][k])   # factor 2 * (1/sqrt2)^2
    return out


def charge(w):
    return w[0] - w[1] + w[2] - w[3]


def rwa(P, q):
    return {w: x for w, x in P.items() if charge(w) == q}


def h_source(dw, gr, ga):
    """H_NH as printed in arXiv:2412.03204; dw = omega_2 - omega_1 (bare)."""
    dw, gr, ga = Fr(dw), Fr(gr), Fr(ga)
    return mat([[-dw/2 + ga, -gr - ga], [-gr + ga, dw/2 - ga]])


print("== 1. Model derived from the source master equation (exact operator algebra)")
# The generator is linear in all parameters, so unit parameter vectors are a proof.
names = ("omega_mean", "delta_omega", "g_r", "g_a", "D11", "D22", "Re D12")
ok = True
for n in range(7):
    e = [Fr(int(i == n)) for i in range(7)]
    w0, dw, gr, ga, d1, d2, re = e
    H = h_source(dw, gr, ga)
    frame = w0 + gr                            # source frame exp[i(omega+g_r)t]
    for j in (0, 1):
        got = rwa(adjoint(A[j], w0 - dw/2, w0 + dw/2, gr, ga, d1, d2, re), -1)
        want = add(add({}, A[0], -I*H[j][0]), A[1], -I*H[j][1])
        want = add(want, A[j], -I*frame)
        ok &= got == want
check(ok, "rotating-wave drift equals the printed H_NH, with delta_omega = omega_2 - omega_1 (bare)")

ok_shift = True
for ga in (Fr(1), Fr(3, 7)):
    H = h_source(0, 0, ga)
    ok_shift &= H[0][0] == ga and H[1][1] == -ga
check(ok_shift, "optical binding itself shifts the two trap frequencies by +g_a and -g_a")
check(all((h_source(dw, 0, 1)[1][1] - h_source(dw, 0, 1)[0][0]) == Fr(dw) - 2
          for dw in (-2, 0, 2, 4)),
      "shifted frequency difference = bare (omega_2 - omega_1) - 2 g_a")

BD = lambda s: ({(1, 0, 0, 0): K(1), (0, 0, 1, 0): -s*I}, {(0, 1, 0, 0): K(1), (0, 0, 0, 1): s*I})
bmd, bm = BD(-1)                               # b_-^dagger, b_-  (times sqrt2)
NM = {w: x*HALF for w, x in mul(bmd, bm).items()}


def rate_b_minus(ga, D):
    got = rwa(adjoint(NM, Fr(7) - ga, Fr(7) + ga, 0, ga, D, D, 0), 0)
    damp = K(-2*Fr(ga))
    rest = add(got, NM, -damp)
    return rest


ok = all(rate_b_minus(Fr(g), Fr(D)) == ({(0, 0, 0, 0): K(Fr(D) - g)} if D != g else {})
         for g, D in ((1, 10), (1, 0), (0, 1), (Fr(2, 3), 5)))
check(ok, "source convention: d<n_->/dt = -2 g_a <n_-> + D11 - g_a exactly")
check(all((Fr(D) - g)/(2*Fr(g)) == Fr(D)/(2*Fr(g)) - HALF for g, D in ((1, 10), (Fr(2, 3), 5))),
      "source convention: plateau is D11/(2 g_a) - 1/2, as the card says")

# --------------------------------------------- 2. all readings of the card
print("== 2. Every reading of 'phase difference' and 'detuning of 2 g_a' (units g_a = 1, g_r = 0)")


def reading(phase, order, kind):
    """phase: sign of g_a in the source labelling; order: +1 for 2-1, -1 for 1-2."""
    ga = Fr(phase)
    dw = Fr(2*order)
    if kind == "shifted":
        dw = dw + 2*ga                         # bare value that gives that shifted difference
    return h_source(dw, 0, ga)


def classify(H):
    """H is traceless, so H^2 = q I. q>0: oscillation; q=0: exceptional point; q<0: broken."""
    S = mm(H, H)
    q = S[0][0].rational()
    assert S == ms(q, ID)
    if q > 0:
        return q, "no decaying mode"
    if q == 0:
        return q, "exceptional point" if H != mat([[0, 0], [0, 0]]) else "uncoupled"
    for sgn, name in ((-1, "b_- decays"), (1, "b_- grows")):
        if mm(V_MINUS, ms(-I, H)) == ms(sgn, V_MINUS) and q == -1:
            return q, name
    return q, "other"


expected = {
    (1, 1, "bare"): (-1, "b_- decays"),
    (1, -1, "bare"): (3, "no decaying mode"),
    (-1, 1, "bare"): (3, "no decaying mode"),
    (-1, -1, "bare"): (-1, "b_- grows"),
    (1, 1, "shifted"): (0, "exceptional point"),
    (1, -1, "shifted"): (0, "exceptional point"),
    (-1, 1, "shifted"): (0, "exceptional point"),
    (-1, -1, "shifted"): (0, "exceptional point"),
}
good = 0
for key, (q, name) in expected.items():
    got = classify(reading(*key))
    phase = "phi1-phi2" if key[0] == 1 else "phi2-phi1"
    order = "omega2-omega1" if key[1] == 1 else "omega1-omega2"
    check(got == (q, name), f"phi = {phase}, {key[2]} {order} = 2 g_a: H^2 = {q} g_a^2, {name}")
    good += got[1] == "b_- decays"
check(good == 1, "exactly 1 of the 8 readings gives the decay stated in the card")

SRC, REV, EPT = reading(1, 1, "bare"), reading(1, -1, "bare"), reading(1, 1, "shifted")

# ------------------------------------------------------- 3. no plateau
print("== 3. Occupation of b_- in the failing readings (exact, vacuum start, D22 = D11)")
# n_-(t) + 1/2 = f(t)/2 + D11 * integral_0^t f,   f(t) = |v exp(-iHt)|^2 for v = b_- row.


def conserved(C, H):
    """ -iHC + iCH^dagger """
    return ma(ms(-I, mm(H, C)), ms(I, mm(C, dag(H))))


ok = True
for H in (SRC, REV, EPT):
    # symmetric-ordered moments from the operator algebra: diffusion matrix = D11 * identity
    ga = Fr(1)
    dw = H[1][1].rational()*2 + 2*ga
    for i, j in product((0, 1), (0, 1)):
        O = mul(AD[j], A[i])
        if i == j:
            O = add(O, {(0, 0, 0, 0): K(HALF)})
        got = rwa(adjoint(O, Fr(7) - dw/2, Fr(7) + dw/2, 0, ga, 10, 10, 0), 0)
        want = {}
        for k in (0, 1):
            t1 = add(mul(AD[j], A[k]), {(0, 0, 0, 0): K(HALF)} if k == j else {})
            t2 = add(mul(AD[k], A[i]), {(0, 0, 0, 0): K(HALF)} if k == i else {})
            want = add(want, t1, -I*H[i][k])
            want = add(want, t2, I*H[j][k].conj())
        if i == j:
            want = add(want, {(0, 0, 0, 0): K(10)})
        ok &= got == want
check(ok, "second moments obey C' = -iHC + iCH^+ + D11*1 in all three cases (operator algebra)")

# Reversed order: exp(-iHt) = c*1 - i s H/sqrt3, with c,s = cos,sin(sqrt3 g_a t), since H^2 = 3.
cc = mode_value(V_MINUS, ID)
VH = ms(-I*ISQRT3, mm(V_MINUS, REV))
ss = mm(VH, dag(VH))[0][0]*HALF
cs = (mm(VH, dag(V_MINUS))[0][0] + mm(V_MINUS, dag(VH))[0][0])*HALF
# f - 2/3 (c^2+s^2) must equal (1/3)(sqrt3 s - c)^2
check(cc - Fr(2, 3) == Fr(1, 3) and ss - Fr(2, 3) == 1 and cs == K(0, Fr(-2, 3)),
      "omega1-omega2 = 2 g_a: f(t) = 2/3 + (sqrt3 sin - cos)^2/3 >= 2/3 at all times")
check((cc + ss)*HALF == Fr(4, 3),
      "omega1-omega2 = 2 g_a: <n_-> gains exactly (4/3) D11 T per period T = pi/(sqrt3 g_a)")
# Exceptional point: exp(-iHt) = 1 - iHt, since H^2 = 0.
VH = ms(-I, mm(V_MINUS, EPT))
f2 = mm(VH, dag(VH))[0][0]*HALF
f1 = (mm(VH, dag(V_MINUS))[0][0] + mm(V_MINUS, dag(VH))[0][0])*HALF
check((cc, f1, f2) == (K(1), K(-2), K(2)),
      "shifted difference = 2 g_a: f = 1 - 2u + 2u^2 = 2(u-1/2)^2 + 1/2 with u = g_a t")
f0, f1r, f2r = cc.rational(), f1.rational(), f2.rational()
floor_ep = f0 - f1r*f1r/(4*f2r)                # minimum of the quadratic f
floor_rev = (cc + ss)*HALF - Fr(2, 3)          # mean 4/3 minus amplitude 2/3
amp2 = ((cc - ss)*HALF)*((cc - ss)*HALF) + (cs*HALF)*(cs*HALF)
check(floor_ep == HALF and amp2 == Fr(4, 9) and floor_rev == Fr(2, 3),
      "both cases: <n_-> + 1/2 >= D11 t/2, so <n_-> has no upper limit and no plateau")

# ------------------------------------------- 4. independent certified ODE
print("== 4. Independent certified integration of the moment equations (g_a t = 5, D11 = 10 g_a)")


def certified(H, t, D):
    """Taylor series of C' = LC + D*1 with a rational bound on the discarded tail."""
    t, C0 = Fr(t), ms(HALF, ID)
    term = C0
    total = [r[:] for r in C0]
    n = 0
    # 1-norm bound on L in entrywise l1 norm: 2 * max column abs sum (|re|+|im|)
    absx = lambda z: sum((abs(x) for x in (z.v[0], z.v[2])), Fr(0))
    L = 2*max(max(sum(absx(H[i][j]) for i in (0, 1)) for j in (0, 1)),
              max(sum(absx(H[i][j]) for j in (0, 1)) for i in (0, 1)))
    while True:
        nxt = conserved(term, H)
        if n == 0:
            nxt = ma(nxt, ms(D, ID))
        term = ms(t/(n + 1), nxt)
        n += 1
        total = ma(total, term)
        size = sum(absx(x) for r in term for x in r)
        ratio = L*t/(n + 1)
        if ratio < HALF and size < Fr(1, 10**14):
            err = 2*size                       # geometric tail, mode vector weight <= 1
            break
    mid = mode_value(V_MINUS, total).rational() - HALF
    return mid - 2*err, mid + 2*err


vals = {}
for name, H in (("source", SRC), ("reversed", REV), ("shifted", EPT)):
    lo, hi = certified(H, 5, 10)
    vals[name] = (lo, hi)
    print(f"      {name:9s} <n_-> in [{float(lo):.9f}, {float(hi):.9f}]")
plateau = Fr(10, 2) - HALF
check(plateau == Fr(9, 2) and abs(vals["source"][0] - plateau) < Fr(1, 1000)
      and abs(vals["source"][1] - plateau) < Fr(1, 1000),
      "source convention: <n_-> is within 0.001 of the plateau 9/2")
check(vals["reversed"][0] > 10*plateau, "omega1-omega2 = 2 g_a: <n_-> is more than 10 times the plateau")
exact = (1 - 10 + 50)*HALF + 10*(5 - 25 + Fr(250, 3)) - HALF
check(vals["shifted"][0] <= exact <= vals["shifted"][1] and exact > 100*plateau,
      f"shifted difference = 2 g_a: <n_-> = {exact} exactly, more than 100 times the plateau")

# ------------------------------------------- 5. window of the right convention
print("== 5. Where a decaying mode exists (g_r = 0)")
ok = all(mm(h_source(dw, 0, 1), h_source(dw, 0, 1)) == ms(Fr(dw)*(Fr(dw) - 4)/4, ID)
         for dw in (-3, -1, 0, 1, 2, 5))
check(ok, "H^2 = d(d-4)/4 with d = (omega2-omega1)/g_a (6 points fix a quadratic): decay only for 0 < d < 4")
check(all(Fr(d)*(Fr(d) - 4)/4 >= 0 for d in (-2, 0, 4)) and Fr(2)*(2 - 4)/4 == -1,
      "d = +2 is the best point; d = -2 lies outside the window; d = 0 and 4 are its edges")
SW = mat([[0, 1], [1, 0]])
check(mm(V_MINUS, SW) == ms(-I, V_PLUS), "swapping the particle labels turns b_- into b_+ (up to a phase)")
check(mm(V_PLUS, ms(-I, SRC)) == V_PLUS, "in the source convention b_+ grows at rate g_a")

# --------------------------------------------------- 6. negative controls
print("== 6. Negative controls")
must_fail(classify(REV)[1] == "b_- decays", "'b_- decays for omega1-omega2 = 2 g_a'")
must_fail(classify(EPT)[1] == "b_- decays", "'b_- decays when the shifted difference is 2 g_a'")
must_fail(vals["source"][0] > 10*plateau, "'the source convention also has no plateau'")
must_fail(rate_b_minus(Fr(1), Fr(10)) == {(0, 0, 0, 0): K(10)},
          "'the plateau is D11/(2 g_a) without the -1/2'")


def h_no_shift(dw, ga):                        # stiffness shift forgotten, as in the card text
    return mat([[-Fr(dw)/2, -Fr(ga)], [Fr(ga), Fr(dw)/2]])


must_fail(h_no_shift(2, 1) == SRC, "'the local shift can be left out of the model'")
must_fail(classify(h_no_shift(2, 1))[1] == "b_- decays",
          "'the couplings named in the card plus a 2 g_a detuning give decay'")
bad = rwa(adjoint(A[0], Fr(7) + 1, Fr(7) - 1, 0, 1, 10, 10, 0), -1)
want = add(add({}, A[0], -I*(SRC[0][0] + 7)), A[1], -I*SRC[0][1])
must_fail(bad == want, "'reversing omega1 and omega2 leaves the equations unchanged'")

print(f"CHECKS PASSED: {COUNT}")
print("RESULT: CHALLENGE CONFIRMED")

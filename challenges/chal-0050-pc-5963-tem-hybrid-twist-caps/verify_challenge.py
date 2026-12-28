#!/usr/bin/env python3
"""Check for the challenge to PC-5963 (twisting, QND measurement, and both combined).

Standard library only, one thread, a few seconds.
  [exact]     integers / Gaussian rationals, no rounding
  [certified] rational arithmetic with outward-rounded bounds
  [float]     cross-check only; the argument does not rest on it

F is Fisher information, so the phase uncertainty is 1/sqrt(F). Shot noise is F = N.
Not in scope: which protocol wins for N >= 3 under loss, or loss thresholds under a cap.

Run:  python3 -I -B verify_challenge.py
"""
from fractions import Fraction as Fr
from math import isqrt, comb
import cmath, math, random, sys

passed = 0


class CheckFailed(Exception):
    pass


def need(cond, msg):
    """Like assert, but also active under python -O."""
    if not cond:
        raise CheckFailed(msg)


def ok(msg):
    global passed
    passed += 1
    print("  ok   " + msg)


def rejected(name, f):
    """A negative control: the false claim must raise CheckFailed."""
    try:
        f()
    except CheckFailed:
        ok("rejected: " + name)
    else:
        print("  FAIL control accepted: " + name)
        sys.exit(1)


# ---------------------------------------------------------------- exact algebra
class G:
    """Gaussian rational x + iy."""
    __slots__ = ("x", "y")

    def __init__(self, x, y=0):
        self.x, self.y = Fr(x), Fr(y)

    def __add__(s, o): return G(s.x + o.x, s.y + o.y)
    def __sub__(s, o): return G(s.x - o.x, s.y - o.y)
    def __mul__(s, o): return G(s.x * o.x - s.y * o.y, s.x * o.y + s.y * o.x)
    def conj(s): return G(s.x, -s.y)
    def n2(s): return s.x * s.x + s.y * s.y
    def __eq__(s, o): return s.x == o.x and s.y == o.y


I1 = G(0, 1)


def twice_spin(axis, v, n):
    """Apply 2*S_axis to a vector of 2**n amplitudes (bit 0 = spin up = path L)."""
    out = [G(0)] * len(v)
    for k in range(len(v)):
        for q in range(n):
            bit = k >> q & 1
            if axis == "z":
                out[k] = out[k] + (v[k] if bit == 0 else G(0) - v[k])
            elif axis == "x":
                out[k] = out[k] + v[k ^ (1 << q)]
            else:                       # Y: <0|Y|1> = -i, <1|Y|0> = i
                out[k] = out[k] + (G(0, -1) if bit == 0 else I1) * v[k ^ (1 << q)]
    return out


def dot(a, b):
    s = G(0)
    for p, q in zip(a, b):
        s = s + p.conj() * q
    return s


def fisher_matrix(v, n):
    """4*Cov(S_i, S_j) (real part) of a possibly unnormalized vector."""
    nn = dot(v, v).x
    w = [twice_spin(a, v, n) for a in "xyz"]
    m = [dot(v, u).x / nn for u in w]
    return [[dot(w[i], w[j]).x / nn - m[i] * m[j] for j in range(3)] for i in range(3)]


def det3(M):
    return (M[0][0] * (M[1][1] * M[2][2] - M[1][2] * M[2][1])
            - M[0][1] * (M[1][0] * M[2][2] - M[1][2] * M[2][0])
            + M[0][2] * (M[1][0] * M[2][1] - M[1][1] * M[2][0]))


def is_top_eigenvalue(M, lam):
    """True iff lam is the largest eigenvalue of the symmetric rational 3x3 matrix M."""
    P = [[(lam if i == j else 0) - M[i][j] for j in range(3)] for i in range(3)]
    if det3(P) != 0:
        return False
    minors = [P[i][i] for i in range(3)]
    minors += [P[i][i] * P[j][j] - P[i][j] ** 2 for i, j in ((0, 1), (0, 2), (1, 2))]
    return all(x >= 0 for x in minors)


def twist_amplitudes(n, phase_of_twice_m):
    """|+>^n after exp(-i chi S_z^2/2); the phase is given as a function of 2m."""
    return [phase_of_twice_m(n - 2 * bin(k).count("1")) for k in range(2 ** n)]


# ------------------------------------------------- 1. no limit on the twist, no loss
def full_twist(n):
    """Twist chi = pi, up to a global phase, as exact Gaussian integers."""
    pw = [G(1), G(0, -1), G(-1), G(0, 1)]       # (-i)^k
    if n % 2 == 0:                              # exp(-i pi m^2/2) = (-i)^(m^2)
        return twist_amplitudes(n, lambda t: pw[(t // 2) ** 2 % 4])
    # m^2/2 = k(k+1)/2 + 1/8 with m = k + 1/2
    return twist_amplitudes(n, lambda t: pw[(((t - 1) // 2) * ((t + 1) // 2)) % 4])


def check_heisenberg(n, vec):
    F = fisher_matrix(vec, n)
    need(max(F[0][0], F[1][1]) == n * n, f"N={n}: the Heisenberg limit is not reached")


def section1():
    print("\n1. No cap, no loss: twisting alone reaches the absolute maximum F = N^2")
    for n in range(2, 9):
        check_heisenberg(n, full_twist(n))
    ok("[exact] chi = pi gives F = N^2 for N = 2,...,8 (any state obeys F <= N^2)")


# ---------------------------------------- 2. two electrons: twisting covers everything
def half_twist_phase(r):
    """exp(-i chi/2) with tan(chi/4) = r, exact."""
    d = 1 + r * r
    return G((1 - r * r) / d, -2 * r / d)


def twisted_pair(r):
    """Two electrons after the twist, order 00, 01, 10, 11, each amplitude times 2."""
    p = half_twist_phase(r)
    return [p, G(1), G(1), p]


def conc_sq(v):
    """Squared concurrence of a two-electron vector."""
    d = v[0] * v[3] - v[1] * v[2]
    return 4 * d.n2() / dot(v, v).x ** 2


def takagi(a, b, d):
    """Unitary U and s1 >= s2 >= 0 with [[a,b],[b,d]] = U diag(s1,s2) U^T (floats)."""
    h11 = abs(a) ** 2 + abs(b) ** 2
    h22 = abs(b) ** 2 + abs(d) ** 2
    h12 = a * b.conjugate() + b * d.conjugate()
    g = math.sqrt(((h11 - h22) / 2) ** 2 + abs(h12) ** 2)
    l1 = (h11 + h22) / 2 + g
    u = (h12, l1 - h11) if abs(l1 - h11) > abs(l1 - h22) else (l1 - h22, h12.conjugate())
    nu = math.sqrt(abs(u[0]) ** 2 + abs(u[1]) ** 2)
    u = (u[0] / nu, u[1] / nu)
    w = (-u[1].conjugate(), u[0].conjugate())
    cols, s = [], []
    for c in (u, w):
        x, y = c[0].conjugate(), c[1].conjugate()
        z = x * x * a + 2 * x * y * b + y * y * d
        ph = cmath.exp(0.5j * cmath.phase(z))
        cols.append((c[0] * ph, c[1] * ph))
        s.append(abs(z))
    return cols, s


def rotate_pair(U, a, b, d):
    """(U x U) acting on the symmetric amplitudes a, b, d; U given by rows."""
    M = ((a, b), (b, d))
    f = lambda i, j: sum(U[i][k] * M[k][l] * U[j][l] for k in (0, 1) for l in (0, 1))
    return f(0, 0), f(0, 1), f(1, 1)


def section2():
    print("\n2. Two electrons, no cap: twisting plus rotations reaches every symmetric state")
    for r in (Fr(0), Fr(1, 9), Fr(9, 40), Fr(1, 2), Fr(3, 4), Fr(1)):
        v = twisted_pair(r)
        C = 2 * r / (1 + r * r)                              # = sin(chi/2)
        need(conc_sq(v) == C * C, "concurrence is not sin(chi/2)")
        need(is_top_eigenvalue(fisher_matrix(v, 2), 2 + 2 * C), "F is not 2 + 2C")
    ok("[exact] concurrence C = sin(chi/2) covers 0 to 1, and best F = 2 + 2C")
    rng = random.Random(5963)
    n = 0
    while n < 300:
        a, b, c, d = (Fr(rng.randint(-9, 9)) for _ in range(4))
        if (a, b, d) == (0, 0, 0):
            continue
        v = [G(a), G(b), G(b), G(d)]
        C = 2 * abs(a * d - b * b) / dot(v, v).x
        need(is_top_eigenvalue(fisher_matrix(v, 2), 2 + 2 * C), "F is not 2 + 2C")
        n += 1
    ok("[exact] best F = 2 + 2C on 300 random real symmetric states")
    worst = 0.0
    for _ in range(2000):
        t = [complex(rng.gauss(0, 1), rng.gauss(0, 1)) for _ in range(3)]
        q = math.sqrt(abs(t[0]) ** 2 + 2 * abs(t[1]) ** 2 + abs(t[2]) ** 2)
        a, b, d = (x / q for x in t)
        chi = 2 * math.asin(min(1.0, 2 * abs(a * d - b * b)))
        p = cmath.exp(-0.5j * chi) / 2
        Ut, _s = takagi(a, b, d)
        Us, _s = takagi(p, 0.5 + 0j, p)
        R = [[sum(Ut[k][i] * Us[k][j].conjugate() for k in (0, 1)) for j in (0, 1)] for i in (0, 1)]
        x, y, z = rotate_pair(R, p, 0.5 + 0j, p)
        ov = abs(a.conjugate() * x + 2 * b.conjugate() * y + d.conjugate() * z)
        worst = max(worst, abs(1 - ov))
    need(worst < 1e-10, f"a symmetric state was not reached, defect {worst}")
    ok("[float] 2000 random complex symmetric states each built from one twist and one rotation")


# ----------------------------------------------- 3. two electrons, lowest transmission
def loss_fisher(T, q):
    """Exact F after loss: weights q = (q0, q1, q2) of LL, one-each, RR; T per electron."""
    q0, q1, q2 = q
    both = T * T * 4 * (q0 + q2 - (q0 - q2) ** 2)
    one = Fr(0)
    for x in (q0, q2):                      # an electron lost from L, or from R
        if x + q1 / 2 > 0:
            one += 2 * T * (1 - T) * 4 * x * (q1 / 2) / (x + q1 / 2)
    return both + one


def best_loss_fisher(T):
    """Maximum over all symmetric states (formula derived in challenge.md)."""
    return 4 * T * T if T >= Fr(2, 3) else T * (2 - T) ** 2 / (2 * (1 - T))


def section3():
    print("\n3. Two electrons, no cap: lowest transmission that beats shot noise (F > 2)")
    for i in range(1, 21):
        T = Fr(i, 20)
        best = best_loss_fisher(T)
        vals = [loss_fisher(T, (Fr(x, 24), Fr(24 - x - y, 24), Fr(y, 24)))
                for x in range(25) for y in range(25 - x)]
        need(max(vals) <= best, "a state beats the claimed maximum")
        p = Fr(1) if T >= Fr(2, 3) else (2 - T) / (4 * (1 - T))
        need(loss_fisher(T, (p / 2, 1 - p, p / 2)) == best, "the maximum is not attained")
    ok("[exact] closed-form maximum attained, and not exceeded on a grid (20 values of T)")
    lo, hi = Fr(7071067, 10 ** 7), Fr(7071068, 10 ** 7)
    need(best_loss_fisher(lo) < 2 < loss_fisher(hi, (Fr(1, 2), 0, Fr(1, 2))), "threshold")
    ok("[exact] threshold between 0.7071067 and 0.7071068 (= 1/sqrt 2), reached by twisting alone")


# ---------------------------------------- 4. two electrons, capped twist: hybrid wins
def rotated_twist(r):
    """The twisted pair after a 90-degree rotation about x, exact, unnormalized.
    In the basis Phi+ = (00+11), Psi+ = (01+10) the rotation is (1 i; i 1)/sqrt 2."""
    p = half_twist_phase(r)
    phi, psi = p + I1, I1 * p + G(1)
    # remove the common phase: multiply by the conjugate of psi (psi != 0 for 0 <= r <= 1)
    a, b = phi * psi.conj(), psi * psi.conj()
    need(a.y == 0 and b.y == 0, "the rotated state is not real")
    return a.x, b.x


def counting_fisher_times_prob(a, b, d):
    """p*F for real amplitudes (a, b, b, d), generator S_y, electrons counted in L and R.
    Amplitudes stay real, so F_count = 4 * sum (dc/dphi)^2 at every phase."""
    v = [G(a), G(b), G(b), G(d)]
    w = twice_spin("y", v, 2)               # derivative = -i S_y v = -i w / 2
    dv = [G(0, -1) * x for x in w]
    need(all(x.y == 0 for x in dv), "derivative is not real")
    need(dot(v, dv).x == 0, "norm is not conserved")
    return sum(x.n2() for x in dv)          # 4 * |w/2|^2


def hybrid_projective(r):
    """Twist (tan(chi/4) = r), rotate, ideal count of S_z, then phase and counting."""
    a, b = rotated_twist(r)
    nn = 2 * a * a + 2 * b * b
    tot = Fr(0)
    for rec in ((a, 0, 0), (0, b, 0), (0, 0, a)):
        tot += counting_fisher_times_prob(*rec)
    return tot / nn


def three_values(C, D):
    """(twisting alone, measurement alone, hybrid) for cap C = sin(chi_max/2), D = 1-exp(-chi_meas)."""
    return 2 + 2 * C, 2 + D, 2 + 2 * C + D * (1 - C)


def check_strict(C, D):
    t, m, h = three_values(C, D)
    need(h > t and h > m, "the hybrid is not strictly better")


def section4():
    print("\n4. Two electrons, no loss, with a cap chi_max < pi: the hybrid is strictly better")
    for r in (Fr(1, 9), Fr(9, 40), Fr(1, 2), Fr(3, 4)):
        C = 2 * r / (1 + r * r)
        h = hybrid_projective(r)
        need(h == 3 + C == three_values(C, Fr(1))[2], "ideal measurement: hybrid is not 3 + C")
        need(h > 2 + 2 * C and h > 3, "no strict gain")
        print(f"       chi_max = {4 * math.atan(r):.3f}: twisting {float(2 + 2 * C):.4f}, "
              f"measurement 3.0000, hybrid {float(h):.4f}")
    ok("[exact] ideal measurement: hybrid = 3 + C, above 2 + 2C and above 3, for four caps")
    # Gaussian record: amplitudes become (a u t, b, b, a t/u), u = exp(h/(2 s^2)), t^2 = exp(-chi_meas)
    for r in (Fr(1, 9), Fr(1, 2), Fr(3, 4)):
        a, b = rotated_twist(r)
        for u in (Fr(1, 3), Fr(1), Fr(7, 5)):
            for t in (Fr(1, 4), Fr(2, 3), Fr(1)):
                x, z = a * u * t, a * t / u
                nn = x * x + 2 * b * b + z * z
                need(counting_fisher_times_prob(x, b, z) == 2 * nn + 4 * (b * b - x * z),
                     "record formula fails")
    ok("[exact] formula for one noisy record, 27 cases")
    n = 0
    for i in range(1, 60):
        for j in range(1, 61):
            check_strict(Fr(i, 60), Fr(j, 60))
            n += 1
    ok(f"[exact] strict gain on a grid of {n} pairs (cap, resolution)")
    # float: integrate over the Gaussian record for the source's chi_meas = 2
    r, chi_m = Fr(9, 40), 2.0
    a, b = map(float, rotated_twist(r))
    q = math.sqrt(2 * a * a + 2 * b * b)
    a, b = a / q, b / q
    tot, dh = 0.0, 0.002
    norm = math.sqrt(chi_m / math.pi)
    for i in range(-4000, 4001):
        h = i * dh
        k = [math.exp(-chi_m * (m - h) ** 2 / 2) for m in (1, 0, -1)]
        x, y, z = a * k[0], b * k[1], a * k[2]
        tot += (2 * (x * x + 2 * y * y + z * z) + 4 * (y * y - x * z)) * norm * dh
    C = float(2 * r / (1 + r * r))
    need(abs(tot - three_values(C, 1 - math.exp(-chi_m))[2]) < 1e-9, "integral disagrees")
    ok(f"[float] integral over the noisy record at chi_meas = 2 matches the formula ({tot:.6f})")


# ------------------------------------------------- 5. forty electrons, source's numbers
BITS = 96


def rd(x, up):
    """Round a Fraction outward to a multiple of 2**-BITS."""
    n = x.numerator << BITS
    return Fr(-((-n) // x.denominator) if up else n // x.denominator, 1 << BITS)


def cosb(x, up):                             # 0 <= x < 1
    c = 1 - x ** 2 / 2 + x ** 4 / 24 - x ** 6 / 720
    return rd(c + (x ** 8 / 40320 if up else 0), up)


def sinb(x, up):
    s = x - x ** 3 / 6 + x ** 5 / 120 - x ** 7 / 5040
    return rd(s + (x ** 9 / 362880 if up else 0), up)


def powb(x, n, up):
    y = Fr(1)
    for _ in range(n):
        y = rd(y * x, up)
    return y


def sqrtb(x, up):
    n = (x.numerator << (2 * BITS)) // x.denominator
    return Fr(isqrt(n) + (1 if up else 0), 1 << BITS)


def twist_upper(N, cap, cells=60):
    """Certified upper bound on F of twisting alone for every chi in [0, cap]."""
    top = Fr(0)
    for i in range(cells):
        x0, x1 = cap * i / cells, cap * (i + 1) / cells
        A = 1 - powb(cosb(x1, False), N - 2, False)
        B = rd(4 * sinb(x1 / 2, True) * powb(cosb(x0 / 2, True), N - 2, True), True)
        yz = N * (1 + Fr(N - 1, 4) * (A + sqrtb(A * A + B * B, True)))
        xx = (N + Fr(N * (N - 1), 2) * (1 + powb(cosb(x0, True), N - 2, True))
              - N * N * powb(cosb(x1 / 2, False), 2 * N - 2, False))
        top = max(top, yz, xx)
    return top


def hybrid_lower(N, chi):
    """Certified lower bound: twist chi, align, ideal S_z count.
    F = 2 j(j+1) - 2 Vmin with Vmin = (N/4)[1 + (N-1)/4 (A - sqrt(A^2+B^2))]."""
    A_hi = 1 - powb(cosb(chi, False), N - 2, False)
    A_lo = 1 - powb(cosb(chi, True), N - 2, True)
    B_lo = rd(4 * sinb(chi / 2, False) * powb(cosb(chi / 2, False), N - 2, False), False)
    V = Fr(N, 4) * (1 + Fr(N - 1, 4) * (A_hi - sqrtb(A_lo * A_lo + B_lo * B_lo, False)))
    return Fr(N * N, 2) + N - 2 * V


def spin_moments_float(N, chi):
    """(F twisting, F hybrid) from the state vector itself, floats."""
    j = N / 2
    ms = [j - k for k in range(N + 1)]
    c = [math.sqrt(comb(N, k) / 2 ** N) * cmath.exp(-0.5j * chi * ms[k] ** 2) for k in range(N + 1)]
    sp = [math.sqrt(j * (j + 1) - ms[k] * (ms[k] - 1)) for k in range(N)]   # S+ from k+1 to k
    e1 = sum(c[k].conjugate() * sp[k] * c[k + 1] for k in range(N))
    e2 = sum(c[k].conjugate() * sp[k] * sp[k + 1] * c[k + 2] for k in range(N - 1))
    ez = sum(c[k].conjugate() * sp[k] * (ms[k] + ms[k + 1]) * c[k + 1] for k in range(N))
    z2 = sum(abs(c[k]) ** 2 * ms[k] ** 2 for k in range(N + 1))
    y2 = (j * (j + 1) - z2 - e2.real) / 2
    x2 = (j * (j + 1) - z2 + e2.real) / 2
    yz = ez.imag / 2                                            # <(Sy Sz + Sz Sy)>/2
    g = math.sqrt(((y2 - z2) / 2) ** 2 + yz ** 2)
    vmax, vmin = (y2 + z2) / 2 + g, (y2 + z2) / 2 - g
    return max(4 * vmax, 4 * (x2 - e1.real ** 2)), 2 * j * (j + 1) - 2 * vmin


def section5():
    print("\n5. Forty electrons, no loss, twist capped at values quoted in the source")
    N = 40
    qnd = N + Fr(N * N - N, 2)                                   # source, chi_meas -> infinity
    for cap in (Fr(122, 1000), Fr(177, 1000)):
        t, h = twist_upper(N, cap), hybrid_lower(N, cap)
        need(t < qnd < h < N * N, "the order twisting < measurement < hybrid < N^2 fails")
        ft, fh = spin_moments_float(N, float(cap))
        need(ft <= float(t) + 1e-6 and float(t) - ft < 8 and abs(fh - float(h)) < 1e-6,
             "closed forms disagree with the state vector")
        print(f"       cap {float(cap):.3f}: twisting {ft:.1f} (certified < {float(t):.1f}), "
              f"measurement {qnd}, hybrid {float(h):.1f}; no cap: twisting {N * N}")
    ok("[certified] with either cap: twisting < ideal measurement < hybrid; without: twisting = 1600")


# ---------------------------------------------------------------- 6. negative controls
def section6():
    print("\n6. Negative controls (each false claim must fail)")
    rejected("the hybrid is strictly better without a cap (C = 1)", lambda: check_strict(Fr(1), Fr(1)))
    rejected("the hybrid gains from a measurement with no resolution", lambda: check_strict(Fr(1, 2), Fr(0)))
    rejected("the hybrid gains over measurement alone with no twist", lambda: check_strict(Fr(0), Fr(1)))

    def quarter():
        N = 4
        need(abs(spin_moments_float(N, math.pi / 2)[0] - N * N) < 1e-9, "not the Heisenberg limit")
    rejected("half the twist (chi = pi/2) already reaches N^2 for N = 4", quarter)
    rejected("no twist reaches the Heisenberg limit", lambda: check_heisenberg(4, [G(1)] * 16))

    def low_threshold():
        need(best_loss_fisher(Fr(7, 10)) > 2, "shot noise is not beaten")
    rejected("two electrons beat shot noise at transmission 0.70", low_threshold)

    def three_electrons():
        # Hyperdeterminant of the symmetric state (a,b,c,d) = (1,w,w,1), w = exp(i chi).
        poly = [1, 0, -6, 8, -3]
        cube, lin = [1, -3, 3, -1], [1, 3]
        prod = [sum(cube[i] * lin[k - i] for i in range(4) if 0 <= k - i < 2) for k in range(5)]
        if prod != poly:
            print("  FAIL factorization"); sys.exit(1)
        # On |w| = 1 it vanishes only at w = 1, a product state. The state (LLR+LRL+RLL)
        # has hyperdeterminant 0 and is entangled, so a twist and rotations never give it.
        a, b, c, d = 0, 1, 0, 0
        hyp = a * a * d * d - 3 * b * b * c * c + 4 * a * c ** 3 + 4 * b ** 3 * d - 6 * a * b * c * d
        need(hyp != 0, "this three-electron state is out of reach")
    rejected("step 2 also holds for three electrons", three_electrons)


def main():
    print("PC-5963: does adding a QND measurement to twisting help? It depends on a limit the card omits.")
    for s in (section1, section2, section3, section4, section5, section6):
        s()
    print(f"\n{passed} checks passed")
    print("RESULT: CHALLENGE CONFIRMED")


if __name__ == "__main__":
    try:
        main()
    except CheckFailed as e:
        print("CHECK FAILED:", e)
        print("RESULT: NOT CONFIRMED")
        sys.exit(1)

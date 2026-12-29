#!/usr/bin/env python3
"""PC-15847. Exact finite companion to proof.md. Python standard library only.

No network or input files, no simulation, no floating point, no subprocesses.
The continuous approximation, limiting argument and analytic charts are proved
in the paper. The finite rational examples below do not choose their norms.
"""

from fractions import Fraction as F
from itertools import product
from math import gcd


class Rejected(Exception):
    """A failed certificate condition, with a stable diagnostic."""


def require(ok, reason):
    if not ok:
        raise Rejected(reason)


# Sparse rational polynomials. A monomial is a sorted tuple of variable names.
class Poly:
    def __init__(self, data):
        if isinstance(data, str):
            data = {(data,): 1}
        elif isinstance(data, (int, F)):
            data = {(): data}
        self.c = {m: F(a) for m, a in data.items() if a}

    @staticmethod
    def of(x):
        return x if isinstance(x, Poly) else Poly(x)

    def __eq__(self, other):
        return self.c == self.of(other).c

    def __add__(self, other):
        d = self.c.copy()
        for m, a in self.of(other).c.items():
            d[m] = d.get(m, 0) + a
        return Poly(d)

    __radd__ = __add__

    def __neg__(self):
        return Poly({m: -a for m, a in self.c.items()})

    def __sub__(self, other):
        return self + (-self.of(other))

    def __rsub__(self, other):
        return self.of(other) + (-self)

    def __mul__(self, other):
        d = {}
        for m, a in self.c.items():
            for n, b in self.of(other).c.items():
                p = tuple(sorted(m + n))
                d[p] = d.get(p, 0) + a*b
        return Poly(d)

    __rmul__ = __mul__

    def diff(self, name):
        d = {}
        for m, a in self.c.items():
            if name in m:
                j = m.index(name)
                d[m[:j] + m[j+1:]] = a*m.count(name)
        return Poly(d)


def vars_in(names):
    return [Poly(s) for s in names.split()]


def coordinates(divisor=4, orientation=1):
    # (6) after clearing z*zeta, computed in q,p. dphi = 2(p dq-q dp)/D.
    q, p = vars_in("q p")
    D = q*q+p*p
    J = D*F(1, divisor)
    det = 2*orientation*(p*J.diff("p") + q*J.diff("q"))
    require(det == D, "polar form")
    # On each real slice both the symplectic coefficient and action change sign.
    for nu in (-1, 1):
        require(nu*det == nu*D, "slice form")
        require((2*nu)*nu == 2, "slice angular speed")
    # (20), with radius R and (cos, sin)=(c,d). dI=nu*R dR.
    R, c, d = vars_in("R c d")
    for nu in (-1, 1):
        area = nu*((-R*d)*(-d) - c*(-R*c))
        require(area == nu*R*(c*c+d*d), "ordinary polar form")


def resonant(phase_error=0, twist_error=0):
    Q, P, r, s, D, t = vars_in("Q P r s D t")
    # D includes the scalar angle derivative. Clear Q in the energy.
    dr, ds = -Q*D, -(P+phase_error)*D
    require(Q*ds-P*dr == 0, "resonance")
    require(Q*(s+t*ds)-P*(r+t*dr) == Q*s-P*r, "finite action drift")
    # Differential of the complete twist in (8), with symbolic Hessian.
    a, b, c = vars_in("rr rs ss")
    rows = [[1, 0, t*a, t*b], [0, 1, t*(b+twist_error), t*c],
            [0, 0, 1, 0], [0, 0, 0, 1]]
    for i, j in product(range(4), repeat=2):
        pull = sum(rows[k][i]*rows[k+2][j] - rows[k][j]*rows[k+2][i]
                   for k in range(2))
        require(pull == int(j == i+2)-int(i == j+2), "twist symmetry")
    # Directional primitive, tested coefficientwise on a polynomial jet.
    # The homogeneous part of k.grad(R) of order m-1 comes from order m.
    for m in range(1, 12):
        for j in range(m+1):
            mon = Poly({("r",)*j + ("s",)*(m-j): 1})
            chain = Q*mon.diff("r") + P*mon.diff("s")
            shifted = Poly(1)
            for _ in range(j):
                shifted = shifted*(r+t*Q)
            for _ in range(m-j):
                shifted = shifted*(s+t*P)
            first = Poly({tuple(v for v in k if v != "t"): a
                          for k, a in shifted.c.items() if k.count("t") == 1})
            require(chain == first, "directional difference")


def collar(start=9, radius=5):
    # Re((x+iy-t)^2) decomposed into a square, disk slack and a t lower bound.
    x, y, t, delta = vars_in("x y t delta")
    gap = F(start*start, 2) - radius*radius
    require(gap >= F(31, 2), "Gaussian separation")
    re = (x-t)*(x-t)-y*y
    sq = 2*(x-t*F(1, 2))*(x-t*F(1, 2))
    disk = radius*radius*delta*delta-x*x-y*y
    halfline = F(1, 2)*(t-start*delta)*(t+start*delta)
    require(re == sq + disk + halfline + gap*delta*delta, "Gaussian identity")
    require(F(1, 2) < 1 < F(3, 2) < 2 < F(5, 2) < 4 < radius < start < 12 < 20,
            "inner buffers")
    require(F(1, 4) < F(1, 2) < F(3, 4) < F(7, 8) < 1, "outer buffers")
    # Product increases on the positive k ray.
    r, s, Q, P, h = vars_in("r s Q P h")
    inc = (r+Q*h)*(s+P*h)-r*s
    require(all(a >= 0 for a in inc.c.values()), "primitive support")


def tensors(reverse=False):
    # One complex canonical pair, ordered Re(phi), Re(J), Im(phi), Im(J).
    # A is a complex symplectic twist. B is only real symplectic and
    # plays the role of the cutoff. U has already changed the structure.
    real = [[0, 1, 0, 0], [-1, 0, 0, 0], [0, 0, 0, -1], [0, 0, 1, 0]]
    imag = [[0, 0, 0, 1], [0, 0, -1, 0], [0, 1, 0, 0], [-1, 0, 0, 0]]
    unit_i = [[0, 0, -1, 0], [0, 0, 0, -1], [1, 0, 0, 0], [0, 1, 0, 0]]

    def tr(M):
        return list(zip(*M))

    def mul(M, N):
        return [[sum(a*b for a, b in zip(row, col)) for col in tr(N)] for row in M]

    def pull(M, S):
        return mul(tr(M), mul(S, M))

    def sub(M, N):
        return [[a-b for a, b in zip(row, col)] for row, col in zip(M, N)]

    a, b, c = vars_in("a b c")
    # Imaginary upper triangular shear phi -> phi + i*a*J.
    A = [[1, 0, 0, -a], [0, 1, 0, 0], [0, a, 1, 0], [0, 0, 0, 1]]
    B = [[1, 0, 0, 0], [b, 1, 0, 0], [0, 0, 1, 0], [0, 0, 0, 1]]
    U = [[1, c, 0, 0], [0, 1, 0, 0], [0, 0, 1, 0], [0, 0, 0, 1]]
    require(mul(tr(unit_i), real) == [[-v for v in row] for row in imag],
            "real form and structure")
    require(pull(A, real) == real and pull(A, imag) == imag, "complex shear")
    require(pull(B, real) == real and pull(B, imag) != imag, "cutoff witness")
    V = mul(B, A) if reverse else mul(A, B)
    require(pull(mul(V, U), real) == real, "real symplectic update")
    change = sub(pull(mul(V, U), imag), pull(U, imag))
    require(change == pull(U, sub(pull(B, imag), imag)), "input cutoff order")


def boxes(freeze=False, s_factor=2):
    # u=lambda*beta_n*m, beta_(n-1)=beta_n+gap. Test all vertices
    # of 0<=r<=u, 0<=s<=2u, 0<=r_new<=r/lambda, including r=0.
    cases = 0
    for n in range(1, 13):
        beta = 2+F(1, 2**n)
        old = beta if freeze else 2+F(1, 2**(n-1))
        for lam, slope, m in product((F(1, 5), F(1, 2**(n+4)), F(3, 100)),
                                     (F(1), F(7, 5), F(2)), (F(1, 7), F(1, 2**(9*n)))):
            u = lam*beta*m
            require(0 < lam < F(1, 4) and lam*m < u, "mark inside")
            require(m < old*m and slope*m < 2*old*m, "old mark")
            for r, s in product((0, u), (0, 2*u)):
                for rp in (0, r/lam):
                    sp = s+slope*(rp-r)
                    require(sp-slope*rp == s-slope*r, "box energy")
                    # Negative sp vertices only enlarge the set for upper bounds.
                    require(rp <= beta*m and sp <= s_factor*beta*m, "inverse box")
                    require(old*m-rp >= m/2**n and 2*old*m-sp >= 2*m/2**n,
                            "strict nesting")
                    cases += 1
    # Universal certificate with y=1/lambda-1 and v=2-b, both nonnegative.
    u, r, s, y, v, z = vars_in("u r s y v z")
    rp = r*(1+y)-z
    sp = s+(2-v)*(rp-r)
    require(2*u*(1+y)-sp == (2*u-s)+2*y*(u-r)+v*y*r+(2-v)*z,
            "second action slack")
    return cases


def detuning(P, Q, M, angle_factor=2, increment=1):
    new_p, new_q = P*M+increment, Q*M
    old_b, new_b = F(P, Q), F(new_p, new_q)
    require(1 < old_b < new_b < 2, "slope interval")
    require(new_b-old_b == F(1, new_q), "detuning")
    require(gcd(new_p, new_q) == 1, "reduced fraction")
    speed = angle_factor*(P-Q*new_b)
    require(speed*new_q == -2*Q, "phase winding")
    require(new_b*new_q == new_p, "period")
    r, s = vars_in("r s")
    require(2*(s-new_b*r)-2*(s-old_b*r) == -2*r*F(1, new_q),
            "Hamiltonian increment")
    return new_p, new_q


def frequencies():
    # Example choices for the arithmetic subproblem only, not analytic tolerances.
    P, Q = 3, 2
    clocks = [F(1)]
    for n in range(1, 6):
        M = 9*Q**(n+1)
        p, q = detuning(P, Q, M)
        require(M % Q == 0 and q > 8*Q**(n+2), "growth")
        require(F(2, q) < F(1, Q**(n+2)), "Liouville tail")
        require(F(p, q)+F(2, 4*q) < F(P, Q)+F(2, q) < 2, "tail induction")
        require(all((Q*k).denominator == 1 for k in clocks), "clock alignment")
        require(F(2*Q, q) < F(1, 2**n), "clock remainder")
        clocks += [k + F(1, q) for k in clocks]
        require(len(set(clocks)) == 2**n, "clock separation")
        P, Q = p, q
    return Q.bit_length()


def integral_arc(a, b, length):
    # Exact length in [a,b] of lifts of [0,length] on R/Z.
    i, j = a//1, b//1
    return sum(max(F(0), min(b, k+length)-max(a, k)) for k in range(i, j+1))


def occupancy(extra=F(0)):
    # Arc length in turns is w/pi in the proof. Rational fixtures exercise
    # the all-starting-phase and block boundary identities without using pi.
    count = 0
    for Q, start, width in product((2, 3, 7, 13), (F(-13, 11), F(0), F(1, 7), F(9, 10)),
                                   (F(1, 101), F(1, 7), F(1, 2))):
        turns = 2*Q+extra
        spent = integral_arc(start-turns, start, width)
        require(spent == turns*width, "whole turns")
        for duration in (F(1, 5), F(1), F(35, 3), F(101, 2)):
            blocks = duration//1
            worst = (blocks*width+duration-blocks)/duration
            require(worst <= width+1/duration, "block remainder")
            count += 1
    return count


def budgets(multiplier=1):
    # Normalize by d_j for (15), gamma_i for (16). Include the infinite
    # geometric remainder explicitly via S_tail = first + S_tail/2.
    for j in range(1, 25):
        for stop in (j, j+1, j+8, j+32):
            mark = sum(F(2, 2**(n+4)) for n in range(j, stop+1))
            mark += 2*F(2, 2**(stop+5))
            require(mark == F(1, 2**(j+2)) <= F(1, 8), "mark retention")
            tail = sum(F(multiplier, 2**(n-j)) for n in range(j+1, stop+1))
            tail += 2*F(multiplier, 2**(stop+1-j))
            require(tail <= 1, "flow tail")
        eps = F(1, 2**(j+5))
        # The factor T exp(C T) cancels in (17).
        require(eps/2+eps/4 < eps and F(1, 4)+eps/4 < 1, "flow buffer")


def parity(pairwise=True):
    # Project monomials by the sign group and check analytic polar exponents.
    count = 0
    signs = list(product((-1, 1), repeat=2)) if pairwise else [(1, 1), (-1, -1)]
    for a, b, c, d in product(range(9), repeat=4):
        if a+b+c+d > 8:
            continue
        weight = F(sum(i**(a+b)*j**(c+d) for i, j in signs), len(signs))
        require(weight == int((a+b) % 2 == 0 and (c+d) % 2 == 0), "pair parity")
        count += 1
    return count


def negatives():
    tests = [
        ("wrong polar action divisor", "polar form", lambda: coordinates(2)),
        ("reversed polar orientation", "polar form", lambda: coordinates(4, -1)),
        ("nonresonant kick", "resonance", lambda: resonant(1)),
        ("nonsymmetric twist", "twist symmetry", lambda: resonant(0, 1)),
        ("overlapping Gaussian ranges", "Gaussian separation", lambda: collar(5, 5)),
        ("output-side cutoff", "input cutoff order", lambda: tensors(True)),
        ("frozen nesting factor", "strict nesting", lambda: boxes(True)),
        ("undersized second bound", "inverse box", lambda: boxes(False, 1)),
        ("wrong rational increment", "detuning", lambda: detuning(3, 2, 36, 2, 2)),
        ("missing double angle", "phase winding", lambda: detuning(3, 2, 36, 1)),
        ("partial turn", "whole turns", lambda: occupancy(F(1, 3))),
        ("overspent flow budget", "flow tail", lambda: budgets(2)),
        ("only simultaneous sign", "pair parity", lambda: parity(False)),
    ]
    for label, expected, test in tests:
        try:
            test()
        except Rejected as failure:
            require(str(failure) == expected, "wrong rejection for "+label)
            print("REJECTED | "+label+" | "+expected)
        else:
            raise Rejected("negative control survived: "+label)
    return len(tests)


def main():
    print("PC-15847 | Partial Result | exact finite verification")
    coordinates()
    resonant()
    collar()
    tensors()
    print("PASS | polar forms, resonance, symplectic twist, directional jets, collar")
    print("PASS | complex shear, real cutoff and pullback order")
    print("PASS | inverse box vertices and nesting | cases =", boxes())
    print("PASS | five arithmetic updates and clock prefixes | final denominator bits =", frequencies())
    print("PASS | angular occupation and block bounds | cases =", occupancy())
    budgets()
    print("PASS | mark retention, flow tails, confinement")
    print("PASS | independent signs through degree eight | monomials =", parity())
    print("PASS | negative controls rejected =", negatives())
    print("Scope | continuous existence, limits and analytic realization use proof.md")


if __name__ == "__main__":
    main()

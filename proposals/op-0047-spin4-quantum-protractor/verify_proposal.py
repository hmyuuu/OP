#!/usr/bin/env python3
"""Offline single-threaded benchmark checks for the spin-4 protractor question.

Run with python3 -IS -W error verify_proposal.py. No external packages or data.
The conventions and the algebraic two-axis construction are in sources.md.
"""
from fractions import Fraction as F
from math import comb, factorial, isqrt

if not __debug__:
    raise RuntimeError("Run without -O so all certificate checks stay enabled.")


def kraw(n):
    """K[r][k] = coefficient of t^r in (1-t)^k (1+t)^(n-k)."""
    return [[sum((-1)**h * comb(k, h) * comb(n-k, r-h) for h in range(r+1))
             for k in range(n+1)] for r in range(n+1)]


def check_transform(n, mat):
    # Weighted orthogonality and the J_x eigenvalue equation in the scaled basis.
    for r, row in enumerate(mat):
        for s, other in enumerate(mat):
            dot = sum(comb(n, k)*x*y for k, (x, y) in enumerate(zip(row, other)))
            assert dot == (1 << n)*comb(n, r)*(r == s), "orthogonality"
        for k, a in enumerate(row):
            left = k*row[k-1] if k else 0
            right = (n-k)*row[k+1] if k < n else 0
            assert left + right == (n-2*r)*a, "spin eigenvalue"


def turn(z, k):
    """Multiply each consecutive real/imaginary pair by (-i)^k."""
    for _ in range(k % 4):
        z = tuple(c for a, b in zip(z[::2], z[1::2]) for c in (b, -a))
    return z


def amplitudes(w, axis):
    if axis == "z":
        return w
    assert axis in ("x", "y")
    v = [turn(z, k) if axis == "y" else z for k, z in enumerate(w)]
    return [tuple(sum(a*b for a, b in zip(row, col)) for col in zip(*v))
            for row in kraw(len(w)-1)]


def perfect(w, a, b, scale):
    # w_k = sqrt(a)(u+iv) + sqrt(b)(s+it), with |w_k|^2 = scale*C(n,k).
    # a*b is nonsquare, so rational and radical coefficients separate.
    n = len(w)-1
    assert a > 0 and b > 0 and isqrt(a*b)**2 != a*b and scale > 0
    for axis in "zxy":
        for r, (u, v, s, t) in enumerate(amplitudes(w, axis)):
            target = scale*comb(n, r)*(1 if axis == "z" else 2**n)
            assert a*(u*u+v*v)+b*(s*s+t*t) == target and u*s+v*t == 0, axis


def reject(label, reason, operation):
    try:
        operation()
    except AssertionError as exc:
        if str(exc) != reason:
            raise
        print("REJECT", label, "(" + reason + ")")
        return
    raise AssertionError("negative control passed: " + label)


def known_examples():
    # With w=(1,u+iv) and u^2+v^2=1, x,y outcome differences
    # before normalization are linear in (u,v). Derive their coefficients.
    def diff(axis, u, v):
        p, q = amplitudes([(1, 0), (u, v)], axis)
        return sum(x*x for x in p)-sum(x*x for x in q)

    rows = [(diff(axis, 1, 0), diff(axis, 0, 1)) for axis in "xy"]
    assert rows == [(4, 0), (0, 4)]  # both zero would contradict the unit circle
    print("PASS j=1/2: flat x,y,z would require u=v=0 and u^2+v^2=1")
    # Piotrak et al., Eq. (96), then Eqs. (29),(31),(34), first choice.
    perfect([(-1, 1, 0, 0), (2, 0, 0, 0), (1, 1, 0, 0)], 1, 2, 2)
    perfect([(2, 0, 0, 0), (-2, -2, 1, -1), (0, 2, 2, 0),
             (0, 0, 1, 1)], 1, 2, 4)
    # Eqs. (58)-(59), descending m, scaled by 4. See sources.md for phase labels.
    w = [(-1, -1, 1, -1), (4, 4, 0, 0), (-5, 5, -3, -3),
         (0, 0, 8, 0), (5, 5, 3, -3), (4, -4, 0, 0), (1, -1, -1, -1)]
    perfect(w, 3, 5, 16)
    print("PASS j=1,3/2,3: all 9,12,21 probabilities exactly uniform")
    reject("j=3 sign flip preserving z", "x",
           lambda: perfect([turn(w[0], 2)]+w[1:], 3, 5, 16))
    reject("j=3 wrong normalization", "z", lambda: perfect(w, 3, 5, 15))


# Closed rational intervals for the separate, approximate Appendix B check.
def root(x, digits=24):
    assert x >= 0
    m = 10**digits
    b = isqrt((x*m*m)//1)
    return F(b, m), F(b+1, m)


class Box:
    def __init__(self, lo, hi=None):
        self.lo = F(lo)
        self.hi = self.lo if hi is None else F(hi)
        assert self.lo <= self.hi

    def __neg__(self):
        return Box(-self.hi, -self.lo)

    def __add__(self, other):
        b = other if isinstance(other, Box) else Box(other)
        return Box(self.lo+b.lo, self.hi+b.hi)

    __radd__ = __add__

    def __mul__(self, other):
        b = other if isinstance(other, Box) else Box(other)
        p = [x*y for x in (self.lo, self.hi) for y in (b.lo, b.hi)]
        return Box(min(p), max(p))

    __rmul__ = __mul__

    def sqrt(self):
        return Box(root(self.lo)[0], root(self.hi)[1])


def cis(x):
    # Real Taylor polynomials for cos and sin through degree 30.
    def trig(parity):
        val = sum((-1)**(k//2)*x**k/factorial(k) for k in range(parity, 31, 2))
        err = abs(x)**31/factorial(31)
        return Box(val-err, val+err)
    return trig(0), trig(1)


def cmul(v, w):
    a, b = v
    c, d = w
    return a*c + (-b)*d, a*d+b*c


def appendix_b():
    # Eq. (135) decimals treated as exact input data, in radians.
    a, b, c, d = map(F, ("-2.30181413", "-0.60467766", "-1.46074545", "-0.57982923"))
    s = (b+a+d)/2
    g = Box(F(7, 15)).sqrt()*cis(c+(b-a-d)/2)[1]
    assert F("-1.960") < (g+s).lo <= (g+s).hi < F("-1.959")
    # The printed arcsin argument is outside [-1,1]. Test theta=-arcsin(g)
    # as an explicit reconstruction, keeping Eq. (133) unchanged.
    phase = ((1+(-g)*g).sqrt(), -g)
    z = [cis(F(0)), turn(cis(b-a+c), 2), cis(a), cmul(phase, cis(s)),
         turn(cmul(phase, cis(s-d)), 2), cis(b), cis(c), cis(d)]
    w = [cmul((Box(comb(7, k)).sqrt(), Box(0)), p) for k, p in enumerate(z)]
    p = []
    for axis in "xy":
        for r, (u, v) in enumerate(amplitudes(w, axis)):
            p.append((u*u+v*v)*F(1, 8*128*comb(7, r)) + F(-1, 8))
    assert all(-F("2.44e-9") < q.lo <= q.hi < F("2.44e-9") for q in p)
    assert any(q.lo > F("2.43e-9") or q.hi < -F("2.43e-9") for q in p)
    print("PASS j=7/2: Eq. (134) as rendered in v2 HTML has argument in (-1.960,-1.959)")
    print("PASS j=7/2 reconstruction: 2.43e-9 < max probability error < 2.44e-9")


def two_axes():
    # Real Gram data for the even entries 1,C,E. See sources.md.
    def gram(x):
        y, z = F(16*x-35, 6), F(70-14*x, 3)
        return [[1, x, y], [x, 28, z], [y, z, 70]]

    def det9(x):
        (_, x, y), (_, _, z), _ = gram(x)
        return 9*((28-x*x)*(70-y*y)-(z-x*y)**2)

    assert det9(4) == 3101 and det9(5) == -12285 and 28 > 5**2
    for x in (4, 5):
        g = gram(x)
        lengths = [g[0][0], 8, g[1][1], 56, g[2][2]]
        assert lengths + lengths[-2::-1] == [comb(8, k) for k in range(9)]
    # At a root in (4,5), the leading 2x2 block is positive definite
    # and the Schur complement is zero. The Gram matrix has rank two.
    # B,D have lengths sqrt(8),sqrt(56) and are perpendicular.
    for r, row in enumerate(kraw(8)):
        v = [row[k]+row[8-k] for k in (0, 2)]+[row[4]]
        t = [row[k]-row[8-k] for k in (1, 3)]
        assert not any(v) or not any(t)
        for x in (4, 5):  # squared lengths are affine in x
            g = gram(x)
            even = sum(v[i]*v[j]*g[i][j] for i in range(3) for j in range(3))
            assert even+8*t[0]**2+56*t[1]**2 == 256*comb(8, r)
        if r % 2:  # w_{8-k}=(-1)^k w_k, so these y entries vanish identically
            for k in range(4):
                a = turn((row[k], 0), k)
                b = turn(((-1)**k*row[8-k], 0), 8-k)
                assert (a[0]+b[0], a[1]+b[1]) == (0, 0)
            assert row[4] == 0
    print("PASS j=4: exact x,z construction, 9*det endpoints 3101,-12285")
    print("REJECT j=4 two-axis construction as perfect (y outcomes r=1,3,5,7 vanish)")


def projector_probabilities(w, axis):
    """Check the spin-4 basis change independently by polynomial projectors."""
    def act(v):
        # In weighted coordinates the ladder coefficients are integers.
        out = []
        for k in range(9):
            plus = [(k+1)*a for a in v[k+1]] if k < 8 else (0, 0)
            minus = [(9-k)*a for a in v[k-1]] if k else (0, 0)
            if axis == "x":
                out.append(tuple(F(a+b, 2) for a, b in zip(plus, minus)))
            elif axis == "y":
                out.append((F(plus[1]-minus[1], 2), F(minus[0]-plus[0], 2)))
            else:
                out.append(tuple((4-k)*a for a in v[k]))
        return out

    def inner(v, u):
        return sum(F(a*c+b*d, comb(8, k))
                   for k, ((a, b), (c, d)) in enumerate(zip(v, u)))

    for r in range(9):
        v = w
        for s in range(9):
            if s != r:
                # Product of (J_a - (4-s)I)/(s-r) over s != r.
                v = [tuple(F(b-(4-s)*a, s-r) for a, b in zip(x, y))
                     for x, y in zip(v, act(v))]
        assert inner(w, v) == inner(v, v)
        yield inner(v, v)/inner(w, w)


def scores(w):
    n = len(w)-1
    norm = sum(F(u*u+v*v, comb(n, k)) for k, (u, v) in enumerate(w))
    assert norm == F(56340957, 7)
    for axis in "xyz":
        factor = norm*(1 if axis == "z" else 2**n)
        p = [F(u*u+v*v, comb(n, r))/factor
             for r, (u, v) in enumerate(amplitudes(w, axis))]
        assert sum(p) == 1 and min(p) > 0
        assert p == list(projector_probabilities(w, axis)), "spectral projectors"
        lo, hi = zip(*(root(x, 15) for x in p))
        yield axis, sum(lo)**2/(n+1), sum(hi)**2/(n+1)


def finite_benchmark():
    w = [(1000, 0), (2309, 116), (3985, 3436), (924, 7305), (-5098, 5469),
         (7305, -924), (-3985, -3436), (-116, 2309), (1000, 0)]
    for axis, lo, hi in scores(w):
        assert F("0.99388") < lo < hi < F("0.99390")
        a = (lo*10**9)//1
        assert hi < F(a+1, 10**9)
        print(f"PASS j=4 Fourier readout {axis}: 0.{a:09d} < success < 0.{a+1:09d}")
    print("PASS j=4: all 27 rational probabilities agree with direct spectral projectors")

    def altered():
        for _, lo, hi in scores([(-1000, 0)]+w[1:]):
            assert lo > F("0.99388"), "success bound"
    reject("j=4 first coefficient sign flip", "success bound", altered)


def main():
    print("Scope: finite benchmarks only. Existence of a perfect spin-4 probe is open here.")
    for n in range(1, 9):
        check_transform(n, kraw(n))
    print("PASS Krawtchouk transforms n=1..8: orthogonality and spin eigenvalues")
    bad = kraw(8)
    bad[2][3] += 1
    reject("corrupted spin-4 matrix", "orthogonality", lambda: check_transform(8, bad))
    known_examples()
    appendix_b()
    two_axes()
    finite_benchmark()
    print("PASS all benchmark checks and negative controls")


if __name__ == "__main__":
    main()

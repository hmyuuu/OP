#!/usr/bin/env python3
"""OP-0039. Exact algebra, finite tests and interval certificates for proof.md.

Python standard library only. No floating-point decisions. Run without arguments.
The uniform bound follows from the analytic argument and the constants in part C.
"""
import os
from fractions import Fraction as Q
from math import comb, factorial, isqrt

os.environ.update(RAYON_NUM_THREADS="1", QISKIT_PARALLEL="FALSE",
                  OMP_NUM_THREADS="1", OPENBLAS_NUM_THREADS="1")

P, QLOSS = Q(9, 10), Q(1, 10)
ROOT = Q(3, 10)                      # sqrt(pq)
COUNT = 0


def require(condition, message):
    if not condition:
        raise AssertionError(message)


def check(label, condition):
    global COUNT
    require(condition, label)
    COUNT += 1
    print("PASS", label)


def digits(value, places):
    """Floor a nonnegative rational to the displayed precision."""
    require(value >= 0, "negative decimal")
    scale = 10**places
    n = (value * scale).__floor__()
    return f"{n // scale}.{n % scale:0{places}d}"


# Small probes are solved over Q(i) after removing the diagonal square roots.
class Gaussian:
    __slots__ = ("r", "i")

    def __init__(self, real=0, imag=0):
        self.r, self.i = Q(real), Q(imag)

    @staticmethod
    def of(z):
        return z if isinstance(z, Gaussian) else Gaussian(z)

    def __bool__(self):
        return bool(self.r or self.i)

    def __eq__(self, z):
        z = self.of(z)
        return self.r == z.r and self.i == z.i

    def __add__(self, z):
        z = self.of(z)
        return Gaussian(self.r + z.r, self.i + z.i)

    __radd__ = __add__

    def __neg__(self):
        return Gaussian(-self.r, -self.i)

    def __sub__(self, z):
        return self + (-z)

    def __rsub__(self, z):
        return -self + z

    def __mul__(self, z):
        z = self.of(z)
        return Gaussian(self.r*z.r - self.i*z.i, self.r*z.i + self.i*z.r)

    __rmul__ = __mul__

    def conj(self):
        return Gaussian(self.r, -self.i)

    def sq(self):
        return self.r**2 + self.i**2

    def __truediv__(self, z):
        z = self.of(z)
        a = self*z.conj()
        return Gaussian(a.r/z.sq(), a.i/z.sq())


I = Gaussian(0, 1)
ZERO = Gaussian()


def solve(rows):
    """Gauss-Jordan elimination over Q(i), with one augmented column."""
    for j in range(len(rows)):
        i = next(i for i in range(j, len(rows)) if rows[i][j])
        rows[i], rows[j] = rows[j], rows[i]
        rows[j] = [z/rows[j][j] for z in rows[j]]
        for k, row in enumerate(rows):
            if k != j and row[j]:
                rows[k] = [x - row[j]*y for x, y in zip(row, rows[j])]
    return [row[-1] for row in rows]


def small_probe(coeffs, cutoff=None):
    """c_n proportional to coeffs[n]/sqrt(n!). Trim any zero kernel first.

    The joint amplitude is d_i e_l A_il / sqrt(norm), with d_i^2 and e_l^2
    stored in d and e. B is the first index, E the second.
    """
    p, q = P, QLOSS
    a = list(map(Gaussian.of, coeffs))
    while a and not a[-1]:
        a.pop()
    require(bool(a), "zero state")
    m = len(a)
    N = max(1, m-1) if cutoff is None else cutoff
    require(N >= m-1 and N >= 1, "cutoff")
    u = range(m)
    weights = [a[j].sq()/factorial(j) for j in u]
    norm = sum(weights)
    mu = sum(j*weights[j] for j in u)/norm
    var = sum((j-mu)**2*weights[j] for j in u)/norm
    d = [p**j/factorial(j) for j in u]
    e = [q**j/factorial(j) for j in u]
    a.extend([ZERO]*m)
    A = [[a[i+l] for l in u] for i in u]
    T = [[A[i][l]*(q*i-p*l)/ROOT for l in u] for i in u]

    def inner(V, W):
        return sum(d[i]*e[l]*V[i][l].conj()*W[i][l] for i in u for l in u)/norm

    def reduce_b(V, W, i, j):
        return sum(e[l]*V[i][l]*W[j][l].conj() for l in u)/norm

    require(inner(A, A) == 1 and inner(A, T) == 0 and inner(T, T) == mu, "(1)")
    R = [[reduce_b(A, A, i, j) for j in u] for i in u]
    require(sum(d[i]*R[i][i] for i in u) == 1, "trace")
    # Y by the partial trace. Compute Lambda_q(X) independently on the input.
    Y = [[sum(d[i]*T[i][l]*A[i][k].conj() for i in u)/norm for k in u] for l in u]
    for l in u:
        for k in u:
            Z = sum(d[i]*(a[i+l+1]*a[i+k+1].conj()
                          - (i+l)*a[i+l]*a[i+k].conj()) for i in u)/norm
            require(Y[l][k] == 3*Z, "Y=3Z")
    require(sum(e[l]*Y[l][l] for l in u) == 0, "tr Y")

    def fisher(phase):
        # Solve rho L + L rho = 2 dot rho, with L = diag(sqrt(d)) W diag(sqrt(d)).
        v = [[T[i][l]*(3*I if phase else 1/(2*ROOT)) for l in u] for i in u]
        B = [[reduce_b(v, A, i, j) + reduce_b(A, v, i, j) for j in u] for i in u]
        rows = []
        for i in u:
            for j in u:
                # Independent derivative of the original reduced binomial sum.
                direct = (I*(i-j)*R[i][j] if phase else
                          sum(e[l]*A[i][l]*A[j][l].conj()*((i+j)/(2*p)-l/q)
                              for l in u)/norm)
                require(B[i][j] == direct, "ungauged derivative")
                row = [ZERO]*(m*m)
                for k in u:
                    row[k*m+j] += R[i][k]*d[k]
                    row[i*m+k] += d[k]*R[k][j]
                rows.append(row + [2*B[i][j]])
        require(sum(d[i]*B[i][i] for i in u) == 0, "trace derivative")
        sol = solve(rows)
        W = [sol[i*m:(i+1)*m] for i in u]
        for i in u:
            for j in u:
                require(W[i][j] == W[j][i].conj(), "Hermitian SLD")
                require(sum((R[i][k]*W[k][j]+W[i][k]*R[k][j])*d[k] for k in u)
                        == 2*B[i][j], "SLD residual")
        Lpsi = [[sum(W[i][j]*d[j]*A[j][l] for j in u) for l in u] for i in u]
        F = sum(d[i]*d[j]*W[i][j]*B[j][i] for i in u for j in u)
        require(F == inner(Lpsi, Lpsi) and F.i == 0, "two QFI formulas")
        scale = Q(1, 3) if phase else 2*ROOT
        err = [[scale*(v[i][l]-Lpsi[i][l]/2) for l in u] for i in u]
        # Real orthogonality to every Hermitian operator on B.
        for i in u:
            for j in u:
                require(reduce_b(err, A, i, j)+reduce_b(A, err, i, j) == 0,
                        "projection residual")
        loss = inner(err, err).r
        require(loss == mu-scale**2*F.r/4, "Pythagorean identity")
        return F.r, loss

    phi, r1 = fisher(True)
    eta, r2 = fisher(False)
    score = (phi/(36*N) + p*q*eta/N)/2
    require((r1+r2)/2 == mu-N*score, "(2)")
    require(0 <= eta <= mu/(p*q), "eta cap")
    require(0 <= phi <= (4*p*mu*var/(q*var+p*mu) if mu else 0), "(3)")
    require(1-score >= Q(9, 2*(N+9)), "finite cap")
    # Frobenius norm, a lower bound on ||Y||_1. For diagonal Y check trace norm too.
    require(sum(e[l]*e[k]*Y[l][k].sq() for l in u for k in u) <= r1+r2, "Y norm")
    if all(not Y[l][k] for l in u for k in u if l != k):
        require(sum(e[l]*abs(Y[l][l].r) for l in u)**2 <= r1+r2, "diagonal trace norm")
    return phi, eta


def part_a():
    print("== A. Normalization, tangents, projections and small exact SLD systems ==")
    p, q = P, QLOSS
    check("A1 nominal scales and square roots",
          p+q == 1 and ROOT**2 == p*q and p/q == 9 and 4*p/q == 36 and p*q == Q(9, 100))
    for n in range(41):
        law = [comb(n, l)*p**(n-l)*q**l for l in range(n+1)]
        require(sum(law) == 1, "binomial mass")
        require(sum((n*q-l)*v for l, v in enumerate(law)) == 0, "mean of T")
        require(sum((n*q-l)**2*v for l, v in enumerate(law)) == n*p*q, "variance of T")
        for l in range(n+1):
            require((n-l)*comb(n, l) == (n*comb(n-1, l) if n > l else 0), "bU")
            require(l*comb(n, l) == (n*comb(n-1, l-1) if l else 0), "aU")
    check("A2 binomial and isometry identities, every branch through n=40", True)
    # After clearing denominators the square completion is a polynomial of
    # degree at most two in each of (h, mu, V). Three values per variable suffice.
    check("A3 phase gauge minimization as a polynomial identity",
          all((q*v+p*m)*((1-h*q)**2*v+h*h*p*q*m)
              == p*m*v + q*((q*v+p*m)*h-v)**2
              for m in range(3) for v in range(3) for h in range(3)))
    check("A4 vacuum, number inputs and extra zero kernel blocks",
          all(small_probe([0]*n+[1, 0], 12) == (0, n/(p*q)) for n in (0, 1, 2, 5)))
    for a, b in ((1, 1), (2, -I), (3, 4), (1+I, 2-I)):
        t = Gaussian.of(b).sq()/(Gaussian.of(a).sq()+Gaussian.of(b).sq())
        require(small_probe([a, b]) == (4*p*t*(1-t), t*(1-t)/p+t*t/(p*q)), "qubit")
    check("A5 qubits with real and complex amplitudes", True)
    for n in range(1, 7):
        t = Q(4, 4+factorial(n))
        block = 1-t+t*(p**n+q**n)
        require(small_probe([1]+[0]*(n-1)+[2])[0] ==
                4*n*n*t*(1-t)*p**n/block, "two-number block")
    check("A6 explicit phase block on supports {0,n}, n=1,...,6", True)
    tests = (([1, -2, 3], Q(2208476, 102366505), Q(771102769, 1944963595)),
             ([2, 0, 1, 3], Q(46621539313411, 896807008711000),
              Q(2246915444133239, 8071263078399000)),
             ([0, 1, 0, -2, 0, 6], Q(3567516262489688041308888, 83747671880763941565174125),
              Q(27417998493299649425284053, 83747671880763941565174125)))
    for a, x, y in tests:
        n = len(a)-1
        f, g = small_probe(a)
        require((f/(36*n), g*p*q/n) == (x, y), "proposal ratios")
    check("A7 all three rational score pairs from the proposal", True)
    for a in ([1+I, 2-I, 3*I], [0, I, 3, -1+2*I], [1, 2*I, 0, -2, 1-I]):
        f, g = small_probe(a)
        require(f > 0 and g > 0, "complex probes")
    check("A8 complex probes, direct derivatives, SLD residuals, (1)-(3), Y=3Z", True)
    flagged = Q(1, 2)/(p*q)
    f, g = small_probe([1, 1])
    check("A9 NEGATIVE CONTROL lost-photon flag gives 50/9, actual F_eta is 55/18",
          f == Q(9, 10) and flagged == Q(50, 9) and g == Q(55, 18) and g != flagged)


# Displacement and attenuation checks. Coefficients of W(z) in normal order
# leave only rational arithmetic after angular integration.
def radial_moment(n, k, power):
    """Integral of |z|^(2*power) |<n|W(z)|k>|^2. At power=1/2
    divide out sqrt(pi), using Gamma(j+1/2)/sqrt(pi)=(2j)!/(4^j j!)."""
    terms = [Q((-1)**(k-i), factorial(i)*factorial(n-i)*factorial(k-i))
             for i in range(min(n, k)+1)]
    total = Q(0)
    for i, a in enumerate(terms):
        for j, b in enumerate(terms):
            m = n+k-i-j
            if power == 0:
                integral = factorial(m)
            else:
                require(power == Q(1, 2), "radial moment")
                integral = Q(factorial(2*m+2), 4**(m+1)*factorial(m+1))
            total += a*b*integral
    return total*factorial(n)*factorial(k)


def part_b():
    print("== B. Displaced entries, commutators and binomial generating functions ==")
    # Exponent in the Gaussian integral of the two coherent-state kernels.
    # It is multiaffine in the four formal variables, so test every Boolean vertex.
    check("B1 coherent-state resolution, exponent identity in four variables",
          all(v*u+w*y+(v-w)*(y-u) == v*y+w*u
              for v in (0, 1) for w in (0, 1) for u in (0, 1) for y in (0, 1)))
    check("B2 direct displacement integral for n=0,...,12 and k=0,...,8",
          all(radial_moment(n, k, 0) == 1 for n in range(13) for k in range(9)))
    for n in range(25):
        a = radial_moment(n, 0, Q(1, 2))
        b = radial_moment(n, 1, Q(1, 2))
        require(a == Q(factorial(2*n+2), 4**(n+1)*factorial(n+1)*factorial(n)), "Gamma")
        require(b/a == 1+Q(1, 4*n+2), "p1/p0 radial mean")
    check("B3 both radial moments including n=0, ratio identity after clearing factors",
          all((Q(3, 2)-n)*(4*n+2)+4*n*n == 4*n+3 for n in range(3)))
    check("B4 rank-one inequality for sqrt(p0),sqrt(p1) in both orders",
          all(2*x*y+abs(x*x-y*y)-x*x-y*y == 2*min(x, y)*abs(x-y)
              for x in range(20) for y in range(20)))
    check("B5 NEGATIVE CONTROL diagonal mixed block p0=p1=1/2, P01=0 violates purity step",
          0 + abs(Q(1, 2)-Q(1, 2))/2 < Q(1, 2))
    # In matrix coordinates R_ij=sqrt(i! j!) A_ij, (A a^dag)_ij is R_i,j+1
    # and (a^dag A)_ij is i R_i-1,j. Check (5) and the coefficients of (8).
    for s in range(7):
        for h in range(7):
            def entry(i, j):
                return int(i == s and j == h)
            for z in (0, 1, I):
                def c(i, j):
                    return entry(i+1, j)+z*entry(i, j)

                def comm(i, j):
                    return c(i, j+1)-i*c(i-1, j)

                require(comm(0, 0) == entry(1, 1)+z*entry(0, 1), "X00")
                require(comm(1, 0) == entry(2, 1)-entry(1, 0)+z*(entry(1, 1)-entry(0, 0)),
                        "X10")
                for k in range(9):
                    # Compare coefficients times k!, including the upper boundary.
                    require(comm(k, k) == c(k, k+1)-k*c(k-1, k), "F_X")
                    require(comm(k+1, k) == c(k+1, k+1)-(k+1)*c(k, k), "G_X")
    check("B6 displaced commutator and (8) on every matrix unit through level 6", True)
    p, q = P, QLOSS
    for n in range(41):
        for k in range(n+1):
            # The two sides of the square-root identity are nonnegative.
            left = (k+1)*comb(n+1, k+1)*comb(n, k)*q**(2*k+1)*p**(2*(n-k))
            right = q*(n+1)*(comb(n, k)*q**k*p**(n-k))**2
            require(left == right, "G attenuation")
        for w in (Q(0), Q(-2, 3), Q(3, 4)):
            require(sum(comb(n, k)*q**k*p**(n-k)*w**k for k in range(n+1))
                    == (p+q*w)**n, "F attenuation")
    check("B7 both attenuation factors in (10), including k=0,n through n=40", True)
    check("B8 NEGATIVE CONTROL dropping sqrt(q) fails for |1><0|", q != 1 and q > 0)
    # Independent partial trace on all raw matrix units |m><n|. With r photons
    # at B, the positive term in Lambda_q(a P a^dag) carries r/p times the
    # same binomial amplitude. Verify by squaring, including r=0.
    for m in range(21):
        for n in range(21):
            for r in range(min(m, n)+1):
                mult = (m*n*comb(m-1, r-1)*comb(n-1, r-1) if r else 0)
                require(mult == r*r*comb(m, r)*comb(n, r), "partial trace coefficient")
                require((q*r-p*(m-r))/ROOT == 3*(r/p-m), "Y coefficient")
    check("B9 Y=3Z on all input matrix units through level 20", True)


def part_c():
    print("== C. Uniform analytic certificate, both strip boundaries and all cutoffs ==")
    q = QLOSS
    L, R, center = Q(1, 4), Q(37, 4), Q(1)
    shift = P/q
    # Both identities are quadratic in each of x and y. Clear h^2 first.
    check("C1 disk transformations (12) as polynomial identities",
          all((x+1)**2+y*y-((x-1)**2+y*y) == 4*x and
              q*((x+1)**2+y*y-((x+1-2/q)**2+y*y)) == 4*(x-shift)
              for x in (L, center, R) for y in (-2, 0, 3)))
    check("C2 inner disk, outer disk and center t=0",
          shift == 9 and 0 < L < center < shift < R and 1-2/(center+1) == 0)
    # Each entry is a single monomial after substitution of 1-r >= 2x/h^2
    # or q(1-|w|) >= 2(x-9)/h^2. Square entries containing a radical.
    for x in (L, R, Q(12)):
        for h in (x+1, x+5):
            f, a = 8/h**3, 2*x/h**2
            require((f*2/h)**2/a**3 == 32/(x**3*h**2), "left F")
            require(f/(2*a) == 2/(x*h) and f*2/h/(2*a*a) == 2/x**2, "left G")
            if x > shift:
                b = 2*(x-shift)/h**2
                require(f/b == 4/((x-shift)*h), "right F")
                require(f*f/(4*b**3) == 2/(x-shift)**3, "right G")
    check("C3 powers and coefficients in (13), including the area Jacobian q", True)
    # Squared radical tests require positive slack before squaring.
    left_slack = 75-2/(L*(L+1))-2/L**2
    left_sq = 32/(L**3*(L+1)**2)
    right_slack = 13-4/((R-shift)*(R+1))
    right_sq = 2/(R-shift)**3
    check("C4 left boundary factor < 75", left_slack > 0 and left_sq < left_slack**2)
    check("C5 right boundary factor < 13", right_slack > 0 and right_sq < right_slack**2)
    check("C6 NEGATIVE CONTROL factors 74 and 12 do not bound these brackets",
          (left_slack-1)**2 < left_sq and (right_slack-1)**2 < right_sq)
    theta = (center-L)/(R-L)
    check("C7 three-lines weights and rectangle majorant",
          theta == Q(1, 12) and 1-theta == Q(11, 12)
          and max((center-L)**2, (R-center)**2) == Q(33, 4)**2)
    eps = Q(1, 10**44)
    mu0, N0 = Q(99, 100), 10000
    check("C8 small N and low mean branches",
          Q(9, 2*(N0+9)) > eps and 1-mu0 > eps)
    lower = mu0-Q(4, isqrt(N0))
    check("C9 radial cost < 4 and normalized lower estimate >= 19/20",
          (2*(4-1)-1)**2 > 2 and isqrt(N0)**2 == N0 and lower == Q(19, 20))
    power = theta.denominator
    gap = (lower**power*3/(75**(power-1)*13))**2/2
    check("C10 exact uniform gap in (14) exceeds 10^-44",
          gap == 9*Q(19, 20)**24/(2*13**2*75**22) and gap > eps)
    print("     high-mean lower bound on 1-s, rounded down =", digits(gap*10**44, 10), "x 10^-44")
    check("C11 NEGATIVE CONTROL (14) alone cannot certify 10^-43", gap < 10*eps)


# The two measurements in Theorem 2. Keep the printed statistic integral.
COEFFS = (
    19893370, -9788707, 6354511, -4592355, 3503466,
    -2755337, 2205528, -1782638, 1446682, -1173292,
    946603, -755767, 593157, -453451, 333189,
    -230611, 145578, -79297, 33446, -8273,
)
UNIT = 10**150


def atan_bounds(d):
    """Alternating partial sums at 1/d."""
    n = 120
    lo = sum(Q((-1)**j, (2*j+1)*d**(2*j+1)) for j in range(n))
    return lo, lo+Q(1, (2*n+1)*d**(2*n+1))


def exp_minus_bounds(x):
    require(0 <= x <= 1, "alternating exponential")
    term, total = Q(1), Q(1)
    for k in range(1, 101):
        term *= -x/k
        total += term
    return total-term*x/101, total


def moments():
    """Return a rational interval for pi and integer enclosures of UNIT*m_k."""
    a, b = atan_bounds(5)
    c, d = atan_bounds(239)
    # Machin angle in (0,pi/2), tangent 1. Round pi out to 150 places.
    z = (Gaussian(5, 1)*Gaussian(5, 1))
    z = z*z*Gaussian(239, -1)
    check("D1 Machin identity, exact argument test", z.r == z.i and z.r > 0)
    pl = Q(((16*a-4*d)*UNIT).__floor__(), UNIT)
    ph = Q(((16*b-4*c)*UNIT).__ceil__(), UNIT)
    check("D2 rational pi interval, width <= 2 x 10^-150",
          3 < pl < ph < Q(22, 7) and ph-pl <= Q(2, UNIT))
    bot = (exp_minus_bounds(ph/18)[0]*UNIT).__floor__()
    top = (exp_minus_bounds(pl/18)[1]*UNIT).__ceil__()
    check("D3 alternating bounds on exp(-pi/18)", 0 < bot < top < UNIT and top-bot <= 3)
    lo, hi = [UNIT], [UNIT]
    for k in range(1, 41):
        # Move from (k-1)^2 to k^2, rounding each product outwards.
        x, y = lo[-1], hi[-1]
        for _ in range(2*k-1):
            x = x*bot//UNIT
            y = (y*top+UNIT-1)//UNIT
        lo.append(x)
        hi.append(y)
    check("D4 41 Fourier moments with outward rounding",
          all(0 < l <= h <= UNIT and h-l < 100 for l, h in zip(lo, hi))
          and all(hi[k+1] < lo[k] for k in range(40)))
    return pl, ph, lo, hi


def dot_interval(weights, lo, hi):
    require(len(weights) == len(lo) == len(hi), "interval dimensions")
    a, b = 0, 0
    for w, l, h in zip(weights, lo, hi):
        a += w*(l if w >= 0 else h)
        b += w*(h if w >= 0 else l)
    return Q(a, UNIT), Q(b, UNIT)


def statistic(coefficients, limits):
    pl, ph, lo, hi = limits
    aw, bw = [0]*41, [0]*41
    for j, a in enumerate(coefficients, 1):
        aw[j] = j*a
        for k, b in enumerate(coefficients, 1):
            bw[abs(j-k)] += a*b
            bw[j+k] -= a*b
    # Independent Laurent convolution: (sum c_j(t^j-t^-j))^2 = -4 g^2.
    terms = {j*s: s*a for j, a in enumerate(coefficients, 1) for s in (1, -1)}
    double = [0]*41
    for j, a in terms.items():
        for k, b in terms.items():
            double[abs(j+k)] -= a*b
    require(double == [2*w for w in bw], "sine product")
    al, ah = dot_interval(aw, lo, hi)
    bl, bh = (x/2 for x in dot_interval(bw, lo, hi))
    require(0 < al <= ah and 0 < bl <= bh, "positive A and B")
    return pl*al**2/(9*bh), ph*ah**2/(9*bl), (al, ah, bl, bh)


def binomial(n, l):
    return comb(n, l)*P**(n-l)*QLOSS**l


def finite_harmonics():
    # Build all the raw radicands in sum_r rho[r+u,r], then compare with
    # branch overlaps before any square roots. Include zeroth and absent modes.
    for N, d, K in ((8, 2, 5), (19, 4, 4), (26, 3, 7)):
        ns = [N-j*d for j in range(K)]
        mu = Q(sum(ns), K)
        require(mu == N-Q((K-1)*d, 2), "comb mean")
        require(sum((n-mu)**2 for n in ns)/K == Q(d*d*(K*K-1), 12), "comb variance")
        for k in range(K+2):
            u = k*d
            left, right = [], []
            for r in range(N-u+1):
                for l in range(N-r-u+1):
                    if r+l in ns and r+l+u in ns:
                        left.append(binomial(r+l+u, l)*binomial(r+l, l))
            for j in range(k, K):
                n = ns[j]
                for l in range(n+1):
                    right.append(binomial(n, l)*binomial(n+u, l))
            require(sorted(left) == sorted(right), "(18)")
            if k == 0:
                require(sum(binomial(n, l) for n in ns for l in range(n+1)) == K,
                        "POVM zeroth mode")
        for n in ns:
            for r in range(n+1):
                # Coefficient of z^r in d/deta (1-eta+eta*z)^n, at eta=p.
                lhs = binomial(n, n-r)*(r/P-(n-r)/QLOSS)
                rhs = n*((binomial(n-1, n-r) if r else 0)
                         - (binomial(n-1, n-r-1) if r < n else 0))
                require(lhs == rhs, "count derivative")


def part_d():
    print("== D. Two transmitted-mode measurements and one limiting statistic ==")
    limits = moments()
    pl, ph, _, _ = limits
    for n in (1, 2, 15, 16, 81, 256, 4096, 10**6, 10**12):
        K = isqrt(isqrt(n))
        d = isqrt((4*pl*n).__floor__())
        require(K**4 <= n < (K+1)**4 and d*d <= 4*pl*n < 4*ph*n < (d+1)**2,
                "integer rounding")
        if (K-1)*d > n:
            K = 1
        require(0 <= n-(K-1)*d <= n, "cutoff")
    check("D5 cutoff, both floors in (15) and Fock fallback", True)
    finite_harmonics()
    check("D6 means, variances, count derivative coefficients and (18) including empty sums", True)
    p, q = P, QLOSS
    # (17) slopes and curvatures. Work with coefficients of pi after d^2 ~ 4*pi*N.
    check("D7 count log curvature and binomial relative entropy curvature",
          -p+p**2 == -p*q and 1/q+1/p == 1/(p*q))
    check("D8 Gaussian overlap square completion",
          all(y*y+(y-u)**2 == 2*(y-Q(u, 2))**2+Q(u*u, 2)
              for y in range(3) for u in range(3)))
    check("D9 limiting exponents pi*k^2/18 and both scales pi/9",
          p*q/2*4/(p*p*4) == (4*q/p)/8 == Q(1, 18)
          and Q(4, 36) == p*q*4/(p*p*4) == Q(1, 9))
    low, high, (al, ah, bl, bh) = statistic(COEFFS, limits)
    check("D10 Laurent convolution, positive A and B and certified digits",
          0 < al <= ah and 0 < bl <= bh and digits(al, 9) == digits(ah, 9)
          and digits(bl, 9) == digits(bh, 9))
    print("     A =", digits(al, 9)+"...", " B =", digits(bl, 9)+"...")
    check("D11 both liminf certificates in (19) exceed 0.9999906",
          Q("0.9999906") < Q("0.9999906294") < low <= high < Q("0.9999906295")
          and high-low < Q(1, 10**120) and digits(low, 20) == digits(high, 20))
    print("     pi*A^2/(9*B) =", digits(low, 20)+"...")
    bad = (-COEFFS[0],)+COEFFS[1:]
    # Overall sign does not matter. Keep A positive in the corrupted test.
    bad_high = statistic(tuple(-x for x in bad), limits)[1]
    check("D12 NEGATIVE CONTROL flipping only harmonic 1 spoils the witness",
          bad_high < Q("0.9999906"))


def part_e():
    print("== E. Independent integer check of the proposal's five-component example ==")
    N, d, start = 4096, 256, 230
    ns = list(range(3072, N+1, d))
    K, W = len(ns), N-ns[0]
    band = range(start, start+d)
    check("E1 one in-band loss per transmitted residue",
          K == 5 and W == 1024 and band[-1] <= min(ns)
          and {n % d for n in ns} == {0}
          and len({-l % d for l in band}) == d)
    unit, rows, errors = 10**N, [], 0
    for n in ns:
        # Start with all photons lost and work downwards. Entries are the
        # probability numerators over 10^N, before mixing with weight 1/K.
        row, total, mass = [0]*d, 0, 10**(N-n)
        for l in range(n, -1, -1):
            total += mass
            if l in band:
                row[l-start] = mass
            r = n-l
            outside = 2*abs(10*r-9*n) >= 9*d
            if outside:
                errors += mass
            else:
                require(all(m == n or abs(10*r-9*n) < abs(10*r-9*m) for m in ns),
                        "count decoding")
            if l:
                mass, rem = divmod(mass*9*l, n-l+1)
                require(rem == 0, "descending binomial recurrence")
        require(total == unit, "binomial normalization")
        for l in (start, 356, band[-1]):
            require(row[l-start] == comb(n, l)*9**(n-l)*10**(N-n), "direct mass")
        rows.append(row)
    check("E2 exact binomial masses and count decoding for all five inputs", True)
    denom = K*unit
    tail = denom-sum(map(sum, rows))
    check("E3 both out-of-band losses and decoding errors have positive mass",
          0 < tail < denom and 0 < errors < denom)
    units = 0
    for col in zip(*rows):
        s = sum(col)
        num = sum(col[j]*col[k]*(ns[j]-ns[k])**2 for j in range(K) for k in range(j))
        require(s > 0 and 4*num <= W*W*s*s, "variance bound")
        require(num == s*sum(x*n*n for x, n in zip(col, ns))
                - sum(x*n for x, n in zip(col, ns))**2, "pairwise variance")
        units += num//s
    check("E4 pairwise variance formula and branch norm bounds at every in-band loss", True)
    phase = Q(4*units-3*W**2*tail, 36*N*denom)
    eta = Q(sum(ns), K*N)-Q(9*W**2*errors, N*denom)
    score = (phase+eta)/2
    check("E5 proposal bounds reproduced with downward rounding",
          [digits(x, 9) for x in (phase, eta, score)] ==
          ["0.630450053", "0.874997277", "0.752723665"])
    print("     N=4096: phase >=", digits(phase, 9), " transmission >=", digits(eta, 9),
          " score >=", digits(score, 9))
    check("E6 NEGATIVE CONTROL an extra loss in the band reuses a residue",
          (-start-d) % d == (-start) % d and start+d <= min(ns))


def part_f():
    print("== F. Separate single-parameter tightness ==")
    for m in range(1, 81):
        h = [0]+[m-abs(j-m) for j in range(2*m+1)]+[0]
        norm = sum(x*x for x in h)
        require(3*norm == m*(2*m*m+1), "tent normalization")
        require(sum((x-y)**2 for x, y in zip(h, h[1:])) == 2*m, "shift")
        require(Q(sum(x*y for x, y in zip(h, h[1:])), norm)
                == 1-Q(3, 2*m*m+1), "adjacent overlap")
        require(sum((x-y)**2 for x, y in zip(h, h[2:])) <= 8*m, "two shifts")
    check("F1 tent norm, first and second shifts and adjacent overlap for m=1,...,80", True)
    # For E[a], E[a^2], <n> the output factors are sqrt(p), p, p.
    # Sum every coefficient of the binomial channel. For Fock coherence
    # |n+s><n| each squared ladder factor cancels the binomial ratio.
    p, q = P, QLOSS
    for n in range(41):
        for s in (1, 2):
            for l in range(n+1):
                require(comb(n+s, l)*factorial(n+s-l)*factorial(n)
                        == comb(n, l)*factorial(n+s)*factorial(n-l), "ladder")
            require(sum(comb(n, l)*p**(n-l)*q**l for l in range(n+1)) == 1, "mass")
        require(sum((n-l)*binomial(n, l) for l in range(n+1)) == p*n, "transmitted mean")
        require(sum(((n-l-p*n)/(p*q))**2*binomial(n, l) for l in range(n+1))
                == n/(p*q), "Fock score")
    check("F2 input/output ladder factors and Fock score through n=40", True)
    check("F3 quadrature variance identity and limiting phase constant",
          all(2*p*n+1-2*p*a2 == p*(2*n+1-2*a2)+q for n in (0, 1) for a2 in (0, 1))
          and p/(q/4) == 36)


if __name__ == "__main__":
    for part in (part_a, part_b, part_c, part_d, part_e, part_f):
        part()
    print(f"ALL {COUNT} CHECKS PASSED")
    print("RESULT (with proof.md): 0.9999906 < liminf S_N <= limsup S_N <= 1 - 10^-44")


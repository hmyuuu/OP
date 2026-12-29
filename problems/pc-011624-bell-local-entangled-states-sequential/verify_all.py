#!/usr/bin/env python3
"""PC-11624. Exact certificates, no downloads, no floating point, no dependencies."""
from fractions import Fraction as Q
from itertools import product, permutations
from math import isqrt, prod
from collections import defaultdict


def check(condition, name):
    if not condition:
        raise AssertionError(name)


rejected = []


def reject(name, fn):
    try:
        fn()
    except AssertionError:
        rejected.append(name)
    else:
        raise AssertionError("negative control accepted: " + name)


BETA = Q(223, 200)
BOOST = BETA - 1
TRIPLE = BOOST * Q(2, 3)
rows = [(379, 1869, 2527), (333, 1957, 2985), (-125, 2341, 4987),
        (-441, 2584, 5966), (-913, 2976, 7227)]
# Each index is one-based. Use a/10^5 of row i and the balance of i+1.
weights = [((2, 10813), (2, 95473)), ((3, 100000), (2, 100000)),
           ((4, 100000), (1, 71512)), ((4, 57045), (1, 87603)),
           ((5, 100000), (1, 100000))]


class Interval:
    def __init__(self, lo, hi=None):
        self.l = Q(lo)
        self.h = self.l if hi is None else Q(hi)
        check(self.l <= self.h, "ordered endpoints")

    def __add__(self, other):
        y = iv(other)
        return Interval(self.l + y.l, self.h + y.h)

    __radd__ = __add__

    def __neg__(self):
        return Interval(-self.h, -self.l)

    def __sub__(self, other):
        return self + -iv(other)

    def __rsub__(self, other):
        return iv(other) + -self

    def __mul__(self, other):
        y = iv(other)
        v = [x * t for x in (self.l, self.h) for t in (y.l, y.h)]
        return Interval(min(v), max(v))

    __rmul__ = __mul__

    def sqrt(self):
        def down(x):
            check(x >= 0, "sqrt domain")
            return Q(isqrt(int(x * 10**30)), 10**15)
        return Interval(down(self.l), down(self.h) + Q(1, 10**15))


def iv(v):
    return v if isinstance(v, Interval) else Interval(v)


def gap(a, x, y):
    # Minimum of a+xX+yY on the closed unit disk, via an outward enclosure.
    return (iv(a) - (iv(x)*x + iv(y)*y).sqrt()).l


def pentagon(beta=BETA, sign=1, data=rows):
    c = (1 + iv(5).sqrt()) * Q(1, 4)
    d = c - Q(1, 2)
    s = (1 - c*c).sqrt() * sign
    P = [tuple(Q(v, 10000) for v in p) for p in data]

    def mix(i, a):
        t = Q(a, 100000)
        check(0 <= t <= 1, "mixing probability")
        return [t*x + (1-t)*y for x, y in zip(P[i-1], P[min(i, 4)])]

    gaps = []
    for (a, b, f), (m, n) in zip(P, weights):
        gaps.append(gap(1-a, beta-b, f))
        u, v, w = mix(*m)
        U, V, W = mix(*n)
        # Row vectors times [[-c,s],[-s,-c]] and its transpose.
        gaps.append(gap(u+U-2*d*a, -c*(v+V)+s*(w+W)-2*d*b,
                        s*(v-V)+c*(w-W)-2*d*f))
    check(len(gaps) == 10 and min(gaps) > Q(1, 10000), "disk certificate")
    return [int(10**6*x) for x in gaps]


def run_disk():
    print("Disk gaps [upper, edge] x 5, floored in millionths:", pentagon())
    # A projective split from I/2. The two normalized child points are
    # (+/-1,0). They require a nonzero correction even at the first level.
    def rim(repair):
        c = (1+iv(5).sqrt())*Q(1,4)
        d = c-Q(1,2)
        for x, z in [(iv(1),iv(1)), (d,-c), (-c,d)]:
            y = (1-x*x).sqrt()
            for sign in (-1,1):
                lower = max(((a+b*x*sign+f*y)*Q(1,10000)).l for a,b,f in rows)
                check((z*sign*repair).h <= lower, "projective lift")
    rim(Q(9,50))
    reject("omitted correction at rim", lambda: rim(Q(0)))
    reject("rotation reversed", lambda: pentagon(sign=-1))
    reject("gain 1.116", lambda: pentagon(beta=Q(279, 250)))
    for i in range(5):
        bad = rows[:]
        a, b, f = bad[i]
        bad[i] = (a+30, b, f)
        reject("plane %d raised" % (i+1), lambda: pentagon(data=bad))


# Work with formal characters z^r of the uniform five-point phase.
# The average takes the coefficient of frequency 0 modulo 5.
def fourier(bob_sign=1, correction_frequency=2):
    for k in range(1, 5):
        check(sorted((k*j) % 5 for j in range(5)) == list(range(5)), "phase order")
    for band, coeff in [(0, 1), (1, BETA), (-1, BETA),
                        (correction_frequency, -1), (-correction_frequency, -1)]:
        for i, j in product(range(2), repeat=2):
            got = coeff if (band + bob_sign*(j-i)) % 5 == 0 else 0
            want = int(i == j) if band == 0 else (
                BETA if abs(band) == 1 and band == i-j else 0)
            check(got == want, "circle contraction")


def tree(bad_parent=False):
    # E has equal diagonals t/2 and real off-diagonals x/2. w=(z/t,0).
    # Every lift here lies inside the disk of radius 1/100 in K(u).
    # The two suffix settings must give the same parent for each label.
    def node(t, x, z):
        check(abs(x) <= t/10 and abs(z) <= t/100, "prefix range")
        a, b, _ = rows[0]
        check(Q(a, 10000)*t-Q(b, 10000)*abs(x) >= abs(z), "support membership")
        check(t - BETA*abs(x) - abs(z) > 0, "positive likelihoods")
        return (t, BETA*x, -z)

    root = node(Q(1), Q(0), Q(0))
    parents = []
    for i in (-1, 1):
        t, x, z = Q(1, 2), Q(i, 40), Q(i, 400)
        p = node(t, x, z)
        parents.append(p)
        for j in (-1, 1):
            children = []
            for h in (-1, 1):
                delta = Q(1, 5000) if bad_parent and j == 1 else 0
                children.append(node(t/2, x/2+h*Q(1, 100),
                                     z/2+j*h*Q(1, 1000)+delta))
            check(tuple(map(sum, zip(*children))) == p, "common parent")
    check(tuple(map(sum, zip(*parents))) == root, "root normalized")


def phase_rules(d, modulus=4):
    # Twirl by independent phases, verify all entries. For d=3 additionally
    # compute the actual twirled products as sums in the Gaussian integers.
    cuts = [set(i for i in range(d) if (mask >> i) & 1)
            for mask in range(1 << d) if bin(mask).count("1") == d//2]
    p = Q(2*(d//2)*(d-d//2), d*(d-1))
    for i, j in permutations(range(d), 2):
        check(Q(sum((i in S) != (j in S) for S in cuts), len(cuts)) == p,
              "balanced cut")
    if d > 4:
        return
    for i, j, k, l in product(range(d), repeat=4):
        # |ij><kl| acquires theta_i - theta_j - theta_k + theta_l.
        exps = [int(a == i)-int(a == j)-int(a == k)+int(a == l) for a in range(d)]
        keep = (i == k and j == l) or (i == j and k == l)
        check(all(e % modulus == 0 for e in exps) == keep, "twirl mask")
        if d == 3:
            hist = [0]*4
            for theta in product(range(4), repeat=d):
                hist[(theta[i]-theta[j]-theta[k]+theta[l]) % 4] += 1
            check((hist[0]-hist[2], hist[1]-hist[3]) == (64*keep, 0), "twirl sum")
            if keep:
                m = sum(1 if ((i in S) == (k in S)) else BETA for S in cuts)/Q(3)
                check(m == (1 if i == k else 1+TRIPLE), "qutrit boost")
                hist = [0]*3
                for theta in permutations(range(3)):
                    hist[(theta[i]-theta[k]) % 3] += 1
                check(hist[1] == hist[2] and
                      hist[0]-hist[1] == (6 if i == k else -3), "reverse endpoint")


def run_phases():
    fourier()
    tree()
    for d in range(2, 10):
        phase_rules(d)
    reject("wrong Bob phase", lambda: fourier(-1))
    reject("first harmonic correction", lambda: fourier(1, 1))
    reject("future-dependent parent", lambda: tree(True))
    reject("binary twirl", lambda: phase_rules(3, 2))
    print("Circle Fourier moments, adaptive prefix identities, phase twirls and cuts OK")


# A small exact polynomial ring for identities in arbitrary parameters.
class Poly(dict):
    def __init__(self, x):
        if isinstance(x, dict):
            super().__init__((k, c) for k, c in x.items() if c)
        elif isinstance(x, str):
            super().__init__({(x,): 1})
        else:
            super().__init__({(): x} if x else {})

    def __add__(self, other):
        z = defaultdict(int, self)
        for m, v in Poly(other).items():
            z[m] += v
        return Poly(z)

    __radd__ = __add__

    def __neg__(self):
        return self * -1

    def __sub__(self, other):
        return self + (-other)

    def __rsub__(self, other):
        return (-self) + other

    def __mul__(self, other):
        z = defaultdict(int)
        for m, v in self.items():
            for n, w in Poly(other).items():
                z[tuple(sorted(m+n))] += v*w
        return Poly(z)

    __rmul__ = __mul__

    def __pow__(self, n):
        return prod([self]*n, start=Poly(1))


def witness(bad=False):
    t, u, v, m, q, p, delta = map(Poly, "tuvmqph")
    a = (t-1)**2
    L = t*t-t+1
    r = [u+m, v+m, m]
    M = [(a+L)*r[i]+r[i-1]+t*t*r[(i+1) % 3] for i in range(3)]
    det = prod(M) - L*sum(r[i]*M[i-1]*M[(i+1) % 3] for i in range(3))
    expected = a*((u-t*v)**2*(v+t*t*u) + m*L**2*(u*u-u*v+v*v))
    check(det == expected, "uniform shift determinant")
    # Separately verify the leading (t -> infinity) Choi witness.
    N = [2*r[i]+r[(i+1) % 3] for i in range(3)]
    lim = prod(N) - sum(r[i]*N[i-1]*N[(i+1) % 3] for i in range(3))
    check(lim == u*v*v+m*(u*u-u*v+v*v), "limit witness")
    # Pair contribution with amplitudes (s,1),(1,s), s^2=t.
    s = Poly("s")
    X, Y = [s, 1, 0], [1, s, 0]
    diag = defaultdict(int)
    off = defaultdict(int)
    for h in range(3):
        x = [X[(i-h) % 3] for i in range(3)]
        y = [Y[(i-h) % 3] for i in range(3)]
        for i, j in product(range(3), repeat=2):
            diag[i, j] += (x[i]*y[j])**2
            off[i, j] += x[i]*y[i]*x[j]*y[j]
    for i in range(3):
        check(diag[i, i] == 2*s*s and diag[i, (i+1) % 3] == s**4 and
              diag[i, i-1 if i else 2] == Poly(1), "pair orbit diagonals")
        check(off[i, (i+1) % 3] == s*s, "pair orbit coherence")
    # Multiply by t to clear denominators. Labels are A, B, t*C, D.
    A, B, tC, D = q+2*p, q+t*p, q*t+p, q+p+delta
    score = t*a*A + t*B + t*t*tC - 2*L*t*D
    check(score == (-2 if not bad else -1)*t*L*delta, "exposing functional")
    check(B*tC-t*(q+p)**2 == p*q*(t-1)**2, "strict PPT interval")
    # Verify the derivative sign test for the unique crossing.
    x, y, z = map(Poly, "xyz")
    check((x+y-2*z)**2-4*(x-z)*(y-z) == (x-y)**2, "crossing")
    # Rational expression for the heterogeneous amplification budget.
    k, g, h = map(Poly, "kgb")
    denom = k*h+(k-1)*g
    check((h*g+h*denom)*g == k*h*g*(h+g), "radial endpoint")


def tensor_terms(r, star, corrupt=False):
    # Enumerate actual mixture coefficients. A word uses T, S or at most one R.
    n = len(r)
    norm = prod(1-x for x in r)
    out = []
    for bits in product((0, 1), repeat=n):
        m = sum(bits)
        if m % 2:
            continue
        base = prod(r[i] for i in range(n) if bits[i])
        remaining = base
        for i in range(n):
            if bits[i]:
                continue
            cost = base*r[i]/(star[i]*(m+1))
            w = list(bits)
            w[i] = 2
            out.append((cost*(1-star[i])/norm, tuple(w)))
            remaining -= cost
        out.append((remaining/norm, bits))
    if corrupt:
        out[0] = (out[0][0]/2, out[0][1])
    return out


def verify_words(r, star, corrupt=False):
    terms = tensor_terms(r, star, corrupt)
    recovered = defaultdict(Q)
    for mass, w in terms:
        check(mass >= 0 and w.count(2) <= 1, "admissible word")
        if 2 not in w:
            recovered[w] += mass
        else:
            i = w.index(2)
            for bit, coeff in enumerate((1, -star[i])):
                recovered[w[:i]+(bit,)+w[i+1:]] += mass*coeff/(1-star[i])
    check(sum(v for v, w in terms) == 1, "word normalization")
    dual = Q(0)
    for bits in product(range(2), repeat=len(r)):
        want = prod(-x if b else 1 for b, x in zip(bits, r))/prod(1-x for x in r)
        check(recovered[bits] == want, "all signed coefficients")
        if sum(bits) < 2:
            dual += want*(1 if not any(bits) else 1/star[bits.index(1)])
    check(dual == (1-sum(x/y for x, y in zip(r, star)))/prod(1-x for x in r),
          "dual equality")


def run_words():
    star = Q(23, 473)
    check(star == TRIPLE/(TRIPLE+Q(3, 2)), "triple radial ratio")
    for n in range(1, 11):
        verify_words([star/n]*n, [star]*n)
        s = [star if i % 2 == 0 else BOOST/(BOOST+2) for i in range(n)]
        verify_words([a*Q(2*i+1, n*n) for i, a in enumerate(s)], s)
    reject("budget exceeded", lambda: verify_words([star/2]*3, [star]*3))
    reject("one weight halved", lambda: verify_words([star/2]*2, [star]*2, True))
    print("All word coefficients and dual identities OK for k=1..10, equal and unequal")


def H(e):
    # Sparse density matrix on |ij>, with elements indexed by (i,j,k,l).
    z = {}
    for i, j in product(range(3), repeat=2):
        z[i,j,i,j] = (Q(2),3+e,2-e)[(j-i) % 3]/21
        if i != j:
            z[i,i,j,j] = Q(2,21)
    return z


def pt(z):
    return {(i,l,k,j): v for (i,j,k,l), v in z.items()}


def check_H(e):
    z = H(e)
    check(sum(v for (i,j,k,l),v in z.items() if i == k and j == l) == 1, "trace")
    check(all(z[i,i,j,j] == Q(2,21) for i,j in product(range(3),repeat=2)),
          "rank-one block")
    y = pt(z)
    for i in range(3):
        j = (i+1) % 3
        a,b,c = y[i,j,i,j], y[j,i,j,i], y[i,j,j,i]
        check(a > 0 and b > 0 and a*b >= c*c, "PPT block")
        check((a*b-c*c)*441 == (1-e)*(2+e), "determinant")
    score = sum(z[i,i,i,i]+z[i,(i-1) % 3,i,(i-1) % 3] for i in range(3))
    score -= sum(z[i,i,j,j] for i,j in permutations(range(3),2))
    check(score == -e/7 and score < 0, "strict witness")


def orbit_check(states, q, p, t, residual, wrong=False):
    """Rebuild each endpoint from the underlying phase/cut ensemble.

    Use squared absolute amplitudes and the real products x_i*y_i.
    Twirl mask and the individual Fourier contractions are checked above.
    The common product sqrt(t) on a pair cancels the weight 1/t.
    """
    rebuilt = [defaultdict(Q) for _ in range(3)]
    def add(indices, X, Y, mass, coherence):
        # d=2 or 3: a uniform singleton cut gives the balanced-cut law.
        d = len(indices)
        for i,j in product(indices,repeat=2):
            for m in rebuilt:
                m[i,j,i,j] += X[i]*Y[j]*mass/21
            if i == j:
                continue
            for cut in indices:
                across = (cut == i) != (cut == j)
                for m,gain in zip(rebuilt, [1, Q(-1,d-1),
                                             BETA if across != wrong else 1]):
                    m[i,i,j,j] += gain*coherence/(d*21)
    add(range(3), [1]*3, [1]*3, q, q)
    if p:
        for i in range(3):
            j = (i+1) % 3
            add([i,j], {i:t,j:1}, {i:1,j:t}, p/t, p)
    for i,j in product(range(3),repeat=2):
        for m in rebuilt:
            m[i,j,i,j] += residual[(j-i) % 3]/21
    check(rebuilt == states, "phase model vs matrix endpoints")


def check_two_copy(sharp):
    if sharp:
        e = Q(309,2182)
        p = Q(159,2182)
        q = 2-2*p
        t = (3+e-q)/p
        check(q+p/t == 2-e and e*(1+e) == p*(2+3*p), "pair crossing")
        a, h, G = q+p, 3*q/2+2*p, q*TRIPLE+p*BOOST
        r = (2-a)/(h+2-a)
        star = G/(h+G)
        check(2*r < star and f(2,p) < 0, "sharper two-copy example")
    else:
        e = Q(138, 946*2+23)
        a = 2-e
        h, G = Q(3,2)*a, TRIPLE*a
        r, star = e/(e+h), G/(G+h)
        check(2*r == star, "two-copy equality")
    check_H(e)
    states = []
    for D in (a, a-h, a+G):
        z = H(e)
        for i,j in permutations(range(3),2):
            z[i,i,j,j] = D/21
        states.append(z)
    args = (q,p,t,[Q(0)]*3) if sharp else (a,0,1,[e,1+2*e,Q(0)])
    orbit_check(states, *args)
    if sharp:
        reject("cut classes exchanged", lambda: orbit_check(states, *args, wrong=True))
    terms = tensor_terms([r]*2, [star]*2)
    target = H(e)
    for i,j in product(target, repeat=2):
        v = sum(c*states[w[0]][i]*states[w[1]][j] for c,w in terms)
        check(v == target[i]*target[j], "physical two-copy reconstruction")
    # An entangled cross-copy projector on Alice and one on Bob, |Phi_3>.
    # In the corresponding unnormalized squared overlap all entries must match.
    direct = sum(x*x for x in target.values())/9
    via = sum(c*sum(states[w[0]][i]*states[w[1]][i] for i in target)
              for c,w in terms)/9
    check(via == direct and 0 < direct < 1, "joint projector")
    print("H two-copy check e =", e, "| joint projector probability =", direct)


def design():
    # Sum over ordered fourth moments. The 3 basis vectors have total weight
    # 1/4; equal-modulus fourth-root phase vectors have total weight 3/4.
    for i,j,k,l in product(range(3), repeat=4):
        count = [0]*4
        for r in product(range(4), repeat=3):
            count[(r[i]-r[j]+r[k]-r[l]) % 4] += 1
        got = Q(i == j == k == l, 12)+Q(count[0]-count[2], 12*64)
        want = Q(int(i == j and k == l)+int(i == l and k == j), 12)
        check(count[1] == count[3] and got == want, "design moment")


def ball(radius=Q(1,150)):
    W = {(i,j,k,l): (int((j-i) % 3 != 1) if (i,j) == (k,l) else
                      -int(i == j and k == l))
         for i,j,k,l in product(range(3),repeat=4)}
    check(sum(W[i,j,i,j] for i,j in product(range(3),repeat=2)) == 6 and
          sum(x*x for x in W.values()) == 12, "W trace and norm")
    for i,j,k,l in product(range(3),repeat=4):
        rhs = (2*int(i == k)-1 if i == j and k == l else
               int((i,j) == (k,l) and (j-i) % 3 == 2))
        check(W[i,j,k,l] == rhs, "W block decomposition")
    a = Q(1061,25000)
    check(81*radius**2 < 2*a*a, "separable ball")
    check(-(1-a)/25+Q(2,3)*a+Q(3,2)*radius <= -Q(17,1875000), "robust score")


def f(k,p):
    return (1892*k+69)*p-623*k*p*p-276


def sharper():
    p, k, e = map(Poly, "pke")
    q = 2-2*p
    check((3+e-q)*(2-e-q)-p*p == 2*p+3*p*p-e-e*e, "crossing equation")
    h, G = Q(3,2)*q+2*p, TRIPLE*q+BOOST*p
    check(h == 3-p and 600*G == 23*(4-p), "endpoints")
    check(600*(k*p*(h+G)-3*G) == f(k,p), "sharp budget")
    # The rationalized smaller root is 552/(b+sqrt(discriminant)).
    # Verify the quadratic after multiplying out (b+sqrt(discriminant))^2.
    b = 1892*k+69
    disc = b*b-4*623*k*276
    z = Poly("z")
    numerator = b*552*(b+z)-623*k*552**2-276*(b+z)**2
    check(numerator == 276*(disc-z*z), "radical root")
    check(1892-2*623 > 0 and f(1,Q(1,4)) > 0 and 2*Q(1,4)+3*Q(1,4)**2 < 2,
          "increasing and bracketed")
    p1 = Q(92,623)
    a,c = Q(7,25),Q(69,473)
    check(f(1,p1) == 0 and 2*p1+3*p1*p1 > a+a*a, "one-copy lower bound")
    check(1892*c == 276 and 69-623*c < 0 and 2*c > a and
          2*(2*c-a)+3*c*c-a*a > 0, "uniform lower bound")
    for n in (1,2,3,10,100,10**6):
        b = 1892*n+69
        disc = b*b-4*623*n*276
        sq = iv(disc).sqrt()
        low, high = Q(552)/(b+sq.h), Q(552)/(b+sq.l)
        check(f(n,low) <= 0 <= f(n,high), "root enclosure")
        e0 = (iv(1+8*low+12*low**2).sqrt()-1)*Q(1,2)
        check(e0.l > a/n, "direct bound")
        if n in (1,2):
            m = int(10**6*e0.l)
            e1 = (iv(1+8*high+12*high**2).sqrt()-1)*Q(1,2)
            check(e1.h < Q(m+1,10**6), "upper endpoint enclosure")
            print("K=%d | %d/10^6 < e_K < %d/10^6" % (n,m,m+1))


def run_states():
    witness()
    design()
    ball()
    sharper()
    k = Poly("k")
    check((2*(946*k+23)-138)*69 == 138*(946*k-46), "endpoint polynomial")
    check(TRIPLE == Q(23,300), "triple gain")
    for n in list(range(1, 101))+[1000, 10**6, 10**30]:
        e = Q(138, 946*n+23)
        check_H(e)
        check_H(Q(7, 25*n))
        check(n*e/(e+Q(3,2)*(2-e)) == Q(23,473), "budget saturation")
    check_two_copy(False)
    check_two_copy(True)
    reject("wrong witness slope", lambda: witness(True))
    reject("NPT input", lambda: check_H(Q(11,10)))
    reject("separable endpoint", lambda: check_H(Q(0)))
    reject("inflated ball", lambda: ball(Q(1,149)))
    print("Symbolic determinant, Choi limit, pair orbit, boundary, H and ball checks OK")
    print("H and center matrices checked at k=1..100, 1000, 10^6, 10^30")


if __name__ == "__main__":
    run_disk()
    run_phases()
    run_words()
    run_states()
    print("Rejected %d negative controls:" % len(rejected), ", ".join(rejected))
    print("PASS | PC-11624 partial result | exact arithmetic")


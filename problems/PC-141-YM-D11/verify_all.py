"""Exact finite audits for YM-D11. No external dependencies, files, or network."""
import sys
if sys.flags.optimize or not __debug__:
    raise SystemExit("REFUSED: use Python without -O or -OO")

import os
for key in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "RAYON_NUM_THREADS",
            "MKL_NUM_THREADS", "VECLIB_MAXIMUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ[key] = "1"

from fractions import Fraction as Q
from itertools import product, combinations
from math import factorial


class Failure(Exception):
    pass


def need(test, message):
    if not test:
        raise Failure(message)


def reject(name, run, label):
    try:
        run()
    except Failure as exc:
        need(str(exc) == label, name+" failed at wrong check: "+str(exc))
        print("  REJECTED", name, "-", str(exc))
    else:
        raise Failure("surviving mutation: "+name)


I = (1, 0, 0, 0)
O = (0, 0, 0, 0)
axes = [(0, 1, 0, 0), (0, 0, 1, 0), (0, 0, 0, 1)]
directions = (1, 2, 3, 4)
signed = (1, -1, 2, -2, 3, -3, 4, -4)


def times(t, p):
    return tuple(t*x for x in p)


def plus(*args):
    return tuple(sum(a) for a in zip(*args))


def minus(p, q):
    return tuple(x-y for x, y in zip(p, q))


def star(p):
    return (p[0], -p[1], -p[2], -p[3])


def imag(p):
    return (0, p[1], p[2], p[3])


def dot(p, q):
    return sum(a*b for a, b in zip(p, q))


def norm2(p):
    return dot(p, p)


def mul(p, q):
    a, b, c, d = p
    w, x, y, z = q
    return (a*w-b*x-c*y-d*z, a*x+b*w+c*z-d*y,
            a*y-b*z+c*w+d*x, a*z+b*y-c*x+d*w)


def chain(seq):
    v = I
    for p in seq:
        v = mul(v, p)
    return v


def ad(p, q):
    return mul(mul(p, q), star(p))


def jet(us, vs):
    # Constant and linear coefficient in the dual-number product.
    h, dh = I, O
    for u, v in zip(us, vs):
        h, dh = mul(h, u), plus(mul(dh, u), mul(h, v))
    return h, dh


def random_unit(seed):
    # A deterministic rational point of S^3 by stereographic projection.
    u = ((13*seed+1) % 7-3, (17*seed+4) % 11-5, (3*seed+2) % 5-2)
    t = norm2(u)
    v = times(Q(1, 1+t), (1-t, 2*u[0], 2*u[1], 2*u[2]))
    need(norm2(v) == 1, "unit quaternion")
    return v


def cube(reversed_order=True):
    tests = 0
    for seed in range(1, 23):
        bottom = [random_unit(seed+i*2) for i in range(4)]
        top = [random_unit(seed+i*3+21) for i in range(4)]
        vertical = [random_unit(5*seed+i+4) for i in range(4)]
        v = [chain([vertical[i], top[i], star(vertical[(i+1) % 4])]) for i in range(4)]
        s = [ad(chain(bottom[:i]), mul(bottom[i], star(v[i]))) for i in range(4)]
        h, w = chain(bottom), chain(v)
        need(chain(s[::-1] if reversed_order else s) == mul(h, star(w)), "cube order")
        err = plus(*(imag(q) for q in s), star(imag(h)), imag(w))
        f2 = max(norm2(minus(q, I)) for q in [h, w]+s)
        need(norm2(err) <= 49*f2*f2, "cube remainder")
        chord = minus(h, I)
        need(4*norm2(minus(mul(imag(h), h), chord)) <= 9*norm2(chord)**2,
             "chord replacement")
        tests += 1
    return tests


def step(x, i, n):
    k = abs(i)-1
    return x[:k]+((x[k]+(1 if i > 0 else -1)) % n,)+x[k+1:]


class Lattice:
    def __init__(self, n=3):
        self.n = n
        self.sites = list(product(range(n), repeat=4))
        self.links = list(product(self.sites, directions))
        self.U = {e: random_unit(5*j+j*j+17) for j, e in enumerate(self.links)}
        self.G = {}
        for x, i in self.links:
            self.G[x, i] = plus(*(imag(chain(self.face(x, i, j)))
                                 for j in signed if abs(j) != i))
        self.du = {e: times(-1, mul(self.G[e], self.U[e])) for e in self.links}

    def edge(self, x, i):
        return (x, i) if i > 0 else (step(x, i, self.n), -i)

    def values(self, x, i, field):
        p = field[self.edge(x, i)]
        return p if i > 0 else star(p)

    def gradient(self, x, i, wrong=False):
        e = self.edge(x, i)
        if i > 0:
            return self.G[e]
        return times(1 if wrong else -1, ad(star(self.U[e]), self.G[e]))

    def boundary(self, x, i, j):
        y = step(x, i, self.n)
        z = step(x, j, self.n)
        return [(x, i), (y, j), (step(y, j, self.n), -i), (z, -j)]

    def face(self, x, i, j, field=None):
        f = self.U if field is None else field
        return [self.values(y, k, f) for y, k in self.boundary(x, i, j)]

    def divergence(self, wrong=False):
        for x in self.sites:
            need(plus(*(self.gradient(x, j, wrong) for j in signed)) == O,
                 "vertex divergence")
        return len(self.sites)

    def gradient_audit(self, wrong=False):
        # Independent first variation by inserting +/- generators in each positive face.
        # A reversed occurrence U* varies on its right.
        sums = {e: [0, 0, 0] for e in self.links}
        energy_rate, localized = 0, 0
        weight = lambda x: Q(1+sum(x), 10)
        for x in self.sites:
            for i, j in combinations(directions, 2):
                edges = self.boundary(x, i, j)
                seq = self.face(x, i, j)
                h, dh = jet(seq, self.face(x, i, j, self.du))
                need(norm2(h) == 1 and dot(h, dh) == 0, "tangent jet")
                energy_rate -= dh[0]
                localized -= weight(x)**2*dh[0]
                for r, (y, k) in enumerate(edges):
                    cyclic = chain(seq[r:]+seq[:r])
                    if k < 0 and not wrong:
                        cyclic = chain(seq[r+1:]+seq[:r+1])
                    for m, a in enumerate(axes):
                        sums[self.edge(y, k)][m] -= (1 if k > 0 else -1)*mul(a, cyclic)[0]
        need(all((0,)+tuple(sums[e]) == self.G[e] for e in self.links), "left variation")
        need(energy_rate == -sum(norm2(g) for g in self.G.values()), "dissipation")
        rhs = 0
        for x, i in self.links:
            g = self.G[x, i]
            rhs -= weight(x)**2*norm2(g)
            for j in signed:
                if abs(j) == i:
                    continue
                base = x if j > 0 else step(x, j, self.n)
                rhs -= (weight(base)**2-weight(x)**2)*dot(g, imag(chain(self.face(x, i, j))))
        need(localized == rhs, "weighted energy flux")
        return len(self.links)

    def force(self, miss=False, omit_ad=False):
        count = 0
        for x, i in self.links[::7]:
            y = step(x, i, self.n)
            g = self.G[x, i]
            transverse = [j for j in signed if abs(j) != i]
            exact, approx = O, O
            for j in transverse:
                z = step(x, j, self.n)
                link = self.values(x, j, self.U)
                h, dh = jet(self.face(x, i, j), self.face(x, i, j, self.du))
                gd, gb = self.gradient(y, j), self.gradient(x, j)
                gd0 = ad(self.U[x, i], gd)
                translated = ad(link, self.G[z, i])
                torque = plus(g, gd0, times(-1, ad(h, translated)),
                              times(-1, gb if omit_ad else ad(h, gb)))
                need(plus(mul(torque, h), dh) == O, "force jet")
                linear = minus(plus(g, gd0), plus(translated, gb))
                err = minus(imag(times(-1, dh)), linear)
                ga = max(map(norm2, [g, gd, gb, self.G[z, i]]))
                need(norm2(err) <= 64*norm2(minus(h, I))*ga, "force remainder")
                exact = plus(exact, imag(times(-1, dh)))
                approx = plus(approx, linear)
                count += 1
            dirs = transverse if miss else signed
            lap = plus(*(minus(g, ad(self.values(x, j, self.U),
                                    self.G[step(x, j, self.n), i])) for j in dirs))
            need(approx == lap, "longitudinal completion")
            need(exact[0] == 0, "imaginary gradient derivative")
        return count


def constants(eta=Q(1, 2**14), theta=Q(1, 2**30), eps=Q(1, 2**44)):
    need(4*7+8*Q(3, 2) <= 64 and 6*8 == 48, "geometric errors")
    # Square exactly after isolating sqrt(2*epsilon).
    remain = 1-Q(2048, 4096)*eta-1024*eta
    need(remain > 0 and 32*eps < (eta*remain)**2, "curvature absorption")
    need((2+2*3*16*48)*eps <= 1, "localized integral")
    bracket = (4096+384*2**14)*theta
    need(bracket < Q(1, 2), "force absorption")
    need(24**2 < (2**50)**2*theta**3 and 6*16**3 < 2**50, "force height")
    need(4096*4 == 2**14 and 2**50*4**3 == 2**56, "radius losses")
    for j in range(16*8, 160*8+1):
        rho = Q(j, 8)
        d = rho//4
        need(d >= rho/8 and d+2 <= rho/2, "stopping margin")
    need(Q(1, 16)+Q(1, 32) < Q(1, 8) and Q(21, 1024) < Q(1, 16), "tube margins")
    return bracket


def ribbon(wrong=False):
    # Each signed letter is a coordinate step. Bubble-sort by absolute coordinate.
    # Abelian displacement and the word reduction check use different methods.
    checked = 0
    for k in range(1, 18):
        a = [signed[(j*j+3*j+5*k) % 8] for j in range(2*k+3)]
        b = [signed[(j*3+k) % 8] for j in range(k+1)]
        inv = lambda p: [-i for i in reversed(p)]
        word = a+b+inv(a)+(b if wrong else inv(b))
        need(all(word.count(j) == word.count(-j) for j in directions), "ribbon closure")
        n, swaps = len(word), 0
        for i in range(1, n):
            j = i
            while j and abs(word[j-1]) > abs(word[j]):
                word[j-1], word[j] = word[j], word[j-1]
                j -= 1
                swaps += 1
        stack = []
        for i in word:
            if stack and stack[-1] == -i:
                stack.pop()
            else:
                stack.append(i)
        need(not stack and swaps <= n*n, "ribbon reduction")
        checked += 1
    return checked


def walk():
    # Coefficients of the one-dimensional Poissonized walk at time zero.
    # p'(t)=Delta p(t) and the second moment in 4D is 8t.
    radius = 12
    row = {0: Q(1)}
    for j in range(radius+1):
        need(sum(row.values()) == int(j == 0), "kernel mass")
        need(4*sum(k*k*c for k, c in row.items()) == 8*int(j == 1), "walk variance")
        for k, v in row.items():
            # Expansion of exp(-2t) sum_{m>=0} t^(2m+|k|) / (m! (m+|k|)!).
            l = abs(k)
            exact = sum(Q((-2)**(j-2*m-l),
                          factorial(j-2*m-l)*factorial(m)*factorial(l+m))
                        for m in range((j-l)//2+1))
            need(exact == v, "walk coefficient")
        row = {x: (row.get(x-1, 0)+row.get(x+1, 0)-2*row.get(x, 0))/Q(j+1)
               for x in range(-j-1, j+2)}
    return radius+1


def characters(wrong=False):
    # Normalized Haar moments.  M_{2j}=Catalan(j)/4^j, M_{2j+1}=0.
    def moment(i):
        if i % 2:
            return Q(0)
        j = i//2
        return Q(factorial(2*j), 4**j*factorial(j)*factorial(j+1))

    prev, p = [Q(0)], [Q(1)]
    count = 0
    for n in range(1, 13):
        for m in range(24):
            direct = sum(v*moment(i+m) for i, v in enumerate(p))/factorial(m)
            direct /= (n+1 if wrong else n)
            target = Q(0)
            if m >= n-1 and (m-n+1) % 2 == 0:
                j = (m-n+1)//2
                target = Q(2, 2**(2*j+n)*factorial(j)*factorial(j+n))
            need(direct == target, "character dimension")
            count += 1
        nxt = [Q(0)]+[2*x for x in p]
        for i, v in enumerate(prev):
            nxt[i] -= v
        prev, p = p, nxt
        for j in range(10):
            coeff = lambda n, j: Q(1, 2**(2*j+n)*factorial(j)*factorial(j+n))
            need(2*(j+1)*coeff(n, j+1) == coeff(n+1, j), "Bessel derivative")
            need(coeff(n, j+1)/coeff(n, j) ==
                 Q(2*j+1, 2*j+2*n+2)/((2*j+2)*(2*j+1)), "tilted moments")
    return count


def axis_count(factor=2):
    faces = list(combinations(directions, 2))
    weights = dict(zip(faces, range(1, 7)))
    need(all(Q(factor, 4)*sum(i in p for i in directions) == 1 for p in faces),
         "axis multiplicity")
    need(sum(Q(factor, 4)*w for i in directions for p, w in weights.items() if i in p)
         == sum(weights.values()), "inhomogeneous tilt")
    need(len(faces)*Q(3, 4)*factor == 9, "initial moment budget")


def flux(n, m, seam=True):
    # Link exponents in the cyclic group of order N^2. This also tests the
    # connection at corner seams without approximating any trigonometric function.
    mod = n*n

    def link(i, j, direction):
        if direction == 1:
            return (-n*j*m if seam and i % n == n-1 else 0) % mod
        return (m*i) % mod

    def square(i, j):
        return (link(i, j, 1)+link((i+1) % n, j, 2) -
                link(i, (j+1) % n, 1)-link(i, j, 2)) % mod
    count = 0
    for i, j in product(range(n), repeat=2):
        f = square(i, j)
        need(f == m % mod, "seam curvature")
        count += 1
    for i, j in product(range(n), repeat=2):
        f = square(i, j)
        need((f-square((i-1) % n, j)) % mod == 0 and
             (f-square(i, (j-1) % n)) % mod == 0, "opposite faces")
    # Planar rectangles that cross either or both seams.
    for x, y in [(0, 0), (n-1, n-1), (n-2, 1), (1, n-2)]:
        for r, t in [(1, 1), (2, 3), (n//2, n//3), (n-1, n-1)]:
            hol = sum(link((x+i) % n, y, 1)-link((x+i) % n, (y+t) % n, 1)
                      for i in range(r))
            hol += sum(link((x+r) % n, (y+i) % n, 2)-link(x, (y+i) % n, 2)
                       for i in range(t))
            need((hol-r*t*m) % mod == 0, "flux area")
    return count


def phases(denominator=2):
    # In turns, cos(0)=1 and cos(pi)=-1 exactly.
    for i in range(1, 100):
        m = 16*i
        a = Q(1, 16)
        b = a+Q(1, denominator*m)
        need((m*a) % 1 == 0 and (m*b) % 1 == Q(1, 2), "half-turn discrepancy")
        need((8*a) % 1 == Q(1, 2), "fixed flux subsequences")
    need(Q(5, 6)+Q(1, 6) == 1 and Q(5, 6)-Q(1, 6) == Q(2, 3),
         "signed-axis orbit")


def scales(wrong=False):
    # Length is in units B=beta^(1/4). Check site count and the estimate
    # in (19), including all powers of the time interval, with sqrt(48)<7.
    count = 0
    for B in (2**21+3, 2**23+23, 2**27+991):
        N = B**2
        beta = B**4
        for k in (6, 7, 8, 9, 10):
            r = Q(1, 2**k)
            R = int(B*r)
            for duration_root in (0, 1, 3, 17):
                need(R >= 2048 and 2*R >= r*B, "rescaled radius")
                count_sites = (4*R+5)**4
                need(count_sites <= (5*R)**4, "site count")
                mean = Q(9*N**4, beta)
                window_term = 1+14*Q(R+B*duration_root, R)
                estimate = Q(count_sites, N**(3 if wrong else 4))*mean*window_term
                need(estimate <= 9*625*30*(r**4+duration_root*r**3), "box scaling")
                for length in (1, 4, 11):
                    need(length*B**3*Q(1, R**3) <= 8*length/r**3, "time scaling")
                count += 1
    return count


def main():
    print("PC-141 / YM-D11 | one process, one thread | integer and rational checks")
    print("No Monte Carlo, continuum-limit assumptions or Gibbs tightness tests.")
    print("PASS noncommuting transported cubes =", cube())
    lattice = Lattice()
    print("PASS 3^4 torus, zero divergences =", lattice.divergence())
    print("PASS independent gradients, global and local dissipation, links =", lattice.gradient_audit())
    print("PASS face jets and longitudinal completion, signed faces =", lattice.force())
    print("PASS absorption constants, force bracket =", constants())
    print("PASS walk series orders =", walk(), "closed words =", ribbon())
    print("PASS Haar/character coefficients =", characters())
    axis_count()
    print("PASS axis multiplicity and 9 N^4 / beta mean budget")
    print("PASS flux seam and translation checks, faces =",
          sum(flux(n, m) for n in (5, 8, 11, 16, 25, 32) for m in (-3, 0, 8, 16, 32)))
    print("PASS scaled boxes and time windows =", scales())
    phases()
    print("PASS symmetrized trace limits = 1 and 2/3")
    tests = [
        ("forward product of sides", lambda: cube(False), "cube order"),
        ("wrong reverse sign", lambda: lattice.divergence(True), "vertex divergence"),
        ("wrong side for inverse variation", lambda: lattice.gradient_audit(True), "left variation"),
        ("omit one conjugation", lambda: lattice.force(omit_ad=True), "force jet"),
        ("use transverse neighbors alone", lambda: lattice.force(miss=True), "longitudinal completion"),
        ("larger curvature time", lambda: constants(eta=Q(1, 1024)), "curvature absorption"),
        ("larger force time", lambda: constants(theta=Q(1, 2**22)), "force absorption"),
        ("larger energy threshold", lambda: constants(eps=Q(1, 2**30)), "curvature absorption"),
        ("opposite connector omitted", lambda: ribbon(True), "ribbon closure"),
        ("wrong representation dimension", lambda: characters(True), "character dimension"),
        ("omit doubling of face weight", lambda: axis_count(1), "axis multiplicity"),
        ("remove compensating seam", lambda: flux(11, 8, False), "seam curvature"),
        ("wrong translation volume", lambda: scales(True), "box scaling"),
        ("quarter-turn area", lambda: phases(4), "half-turn discrepancy"),
    ]
    print("Negative controls (expected failures)")
    for name, run, label in tests:
        reject(name, run, label)
    print("PASS all finite checks and", len(tests), "negative controls")
    print("The selected physical Wilson trajectory still requires positive-time control and reference convergence.")


if __name__ == "__main__":
    main()


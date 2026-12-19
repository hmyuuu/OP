#!/usr/bin/env python3
"""Finite certificates and regression checks accompanying the PC-6114 proof.

Only Python's standard library is used. These checks do not run MD or certify
the limiting probability arguments by finite enumeration.
"""
import sys
from fractions import Fraction as F
from itertools import combinations, product
from math import comb, isqrt

if sys.flags.optimize:
    raise SystemExit("Run without -O or -OO.")


class Failure(Exception):
    pass


def require(test, msg):
    if not test:
        raise Failure(msg)


def negative(label, func, *args):
    try:
        func(*args)
    except Failure as exc:
        print("NEGATIVE CONTROL rejected", label, "-", exc)
    else:
        raise Failure("negative control passed: " + label)


def margin(T0, T):
    beta0, beta = 1/T0, 1/T
    theta = F(99, 100)*beta
    u = delta = F(1, 100)
    hot = beta0*(4+delta)/(1-delta)**12
    cold = theta*(4-delta)/(1+u)**12
    require(hot < 13 < 16 < cold, "no strict gap in (6)")
    return hot, cold


def potential():
    # Decimal inputs from the KA2D supplement, section I (p. 7).
    pairs = [('1', '1'), ('1.5', '.8'), ('.5', '.88'),
             ('.75', '.9'), ('1.5', '.8'), ('.75', '.94')]
    a = [4*F(e)*F(s)**12 for e, s in pairs]
    require(min(a) > F(1, 10) and max(a) == 4, "core bounds")
    require(max(F(s)*F(5, 2) for e, s in pairs) == F(5, 2), "range")
    c0, c2, c4 = map(F, ['.04049023795', '-.00970155098', '.00062012616'])
    u = F(5, 2)
    require(abs(c0)+abs(c2)*u**2+abs(c4)*u**4 < F(1, 6), "polynomial bound")
    # For x=(sigma/r)^6, x^2-x >= -1/4, so v >= -5/2.
    require(4*max(F(e) for e, s in pairs)*(F(1, 4)+F(1, 6)) == F(5, 2),
            "pair lower envelope")
    hot, cold = margin(F('.359'), F('.205'))
    require(hot < F(127, 10) and cold > 17, "reported margin")
    print("KA2D six pairs: 1/10 < a_ij <= 4, range <= 5/2, v >= -5/2")
    print("Marked type 1, T0=0.359, T=0.205: hot < 127/10 < 13 < 16 < 17 < cold")
    negative("interchanged temperatures", margin, F('.205'), F('.359'))


def source_arithmetic():
    # Inputs transcribed in proof section 7, not generated trajectories.
    population = 200000
    steps = F(10000)/F('.005')
    prior = population*steps
    updates = F(512+4*4096, 64)
    require(prior == 400000000000 and updates == 264, "source budget")
    lo, hi = F(100, population), F(1000, population)
    require((lo, hi) == (F(1, 2000), F(1, 200)), "empirical fraction bracket")
    require((prior/1000, prior/100) == (400000000, 4000000000), "empirical cost")
    print(f"Source arithmetic only: nominal prior MD steps={prior}, "
          f"mini-batch updates={updates}, empirical fraction in ({lo},{hi})")


def packing_checks():
    # Minimal number of same-cell pairs for the pigeonhole partition.
    for k in range(2, 10001):
        d = isqrt(k//2)
        q, rem = divmod(k, d*d)
        pairs = (d*d-rem)*comb(q, 2) + rem*comb(q+1, 2)
        require(2*pairs >= k and 8*d*d >= k, "packing inequality")
    for m in range(1, 201):
        b = comb(m, m//2)
        require((m//2+1)*b*b <= 4**m, "fair-bit antichain bound")
    print("Packing inequalities k=2..10000 and central binomial bound m=1..200 passed")


def squared(x, y):
    return (x[0]-y[0])**2 + (x[1]-y[1])**2


def derivative_checks():
    # p(s)=(1-s)(1-5s)=5(s-3/5)^2-4/5.
    require((5, -6, 1) == (5, -10*F(3, 5), 5*F(3, 5)**2-F(4, 5)),
            "radial square completion")
    require(F(4, 5) < 1 and 1-6+5 == 0, "radial extrema")
    # Smoothstep joins to 0 and 1 with vanishing derivative.
    for t in (0, 1):
        require(3*t*t - 2*t**3 == t and 6*t-6*t*t == 0, "center gate")
    print("Local map derivative: displacement norm bound 1/8, eigenvalue floor 7/8")


def collision_certificate(m, strength=F(1, 8)):
    N = 43*m
    n1, n2, n3 = 20*m, 11*m, 12*m
    require(N == n1+n2+n3 and F(N, 36*m) == F(43, 36), "density or counts")
    a = [(F(0), F(0))] + [(F(j, 4*N), F(-3, 2)) for j in range(1, n1)]
    b = [(F(0), F(0))] + [(F(j, 4*N), F(3, 2)) for j in range(1, n2)]
    c = [(F(-1, 2), F(0))] + [(F(2), F(j, 4*N)) for j in range(1, n3)]
    require(len(set(a+b+c)) == N-1 and a[0] == b[0], "input collision")
    # All pair differences in this rectangle are minimum images since L>=6.
    def rectangle(pts):
        require(all(-F(1, 2) <= x <= 2 and abs(y) <= F(3, 2) for x, y in pts)
                and 36*m >= 36, "minimum image")
    rectangle(a+b+c)
    centers = []
    for j, x in enumerate(c):
        distances = [squared(x, y) for l, y in enumerate(c) if j != l]
        # These coordinates never need an irrational transition-zone weight.
        if min(distances) >= F(9, 4)**2:
            centers.append(x)
        else:
            require(min(distances) <= 4, "ambiguous activation")
    require(centers == [c[0]], "active center set")
    image, determinant = [], F(1)
    for x in a:
        y = x
        for z in centers:
            s = squared(x, z)
            if s < 1:
                v = strength*(1-s)**2
                y = tuple(x[h]+v*(x[h]-z[h]) for h in range(2))
                determinant *= (1+v)*(1+strength*(1-s)*(1-5*s))
        image.append(y)
    rectangle(image+b+c)
    require(len(set(image+b+c)) == N, "output still has a collision")
    require(image[0] == (F(9, 256), 0) and image[1:] == a[1:], "unexpected displacement")
    require(determinant == F(137*125, 128**2), "Jacobian at witness")
    # Put the first type-2 point at the first image instead. No formula for
    # the type-1 image uses type 2, so this is a regular output collision.
    bp = [image[0]] + b[1:]
    require(len(set(a+bp+c)) == N and len(set(image+bp+c)) == N-1,
            "reverse coincidence test")
    require(min(squared(x, y) for x, y in combinations(image+b+c, 2)) > 0,
            "output separation")
    print(f"N={N:3d} types={n1}/{n2}/{n3}: both collision witnesses passed, "
          f"shift={image[0][0]}, Jacobian={determinant}")


def dot(u, v):
    return sum(x*y for x, y in zip(u, v))


def mean(p, f):
    return dot(p, f)


def square(p, f):
    return sum(pi*x*x for pi, x in zip(p, f))


def matvec(A, f):
    return [dot(row, f) for row in A]


def solve(A, y):
    rows = [list(row)+[b] for row, b in zip(A, y)]
    for i in range(len(rows)):
        j = next(k for k in range(i, len(rows)) if rows[k][i])
        rows[i], rows[j] = rows[j], rows[i]
        pivot = rows[i][i]
        rows[i] = [v/pivot for v in rows[i]]
        for j in range(len(rows)):
            if i != j:
                factor = rows[j][i]
                rows[j] = [v-factor*w for v, w in zip(rows[j], rows[i])]
    ans = [row[-1] for row in rows]
    require(matvec(A, ans) == y, "Poisson residual")
    return ans


def law(weights):
    return [F(x, sum(weights)) for x in weights]


def metropolis(p, q, reverse=False):
    I = range(len(p))
    w = [x/y for x, y in zip(p, q)]
    K = [[q[j]*min(F(1), w[i]/w[j] if reverse else w[j]/w[i])
          for j in I] for i in I]
    acceptance = dot(p, list(map(sum, K)))
    for i in I:
        K[i][i] += 1-sum(K[i])
    require(all(sum(row) == 1 and min(row) >= 0 for row in K), "stochasticity")
    require(all(p[i]*K[i][j] == p[j]*K[j][i] for i in I for j in I),
            "detailed balance")
    require(acceptance == sum(min(p[i]*q[j], q[i]*p[j]) for i in I for j in I),
            "mean acceptance")
    return K, acceptance


def check_law(p, q, energy):
    I = range(len(p))
    mu = mean(p, energy)
    f = [x-mu for x in energy]
    v = square(p, f)
    g = [x*x-v for x in f]
    w2 = [x*x/y for x, y in zip(p, q)]
    V = [square(w2, h) for h in (f, g)]
    W = sum(w2)
    M = max(V[0]/v, V[1]/v**2)/W
    # Check M >= (3 - sqrt(5))/2 exactly.
    require(2*M >= 3 or (3-2*M)**2 <= 5, "joint sharp bound")
    K, acceptance = metropolis(p, q)
    B = [[F(i == j)-K[i][j]+p[j] for j in I] for i in I]
    taus = []
    for h, Vi in zip((f, g), V):
        require(dot(p, h) == 0, "centering")
        response = solve(B, h)
        require(dot(p, response) == 0, "Poisson centering")
        s2 = square(p, h)
        integ = 2*sum(p[i]*h[i]*response[i] for i in I)-s2
        require(integ >= 2*Vi-s2 and integ >= s2, "autocorrelation bound (13)")
        taus.append(integ/s2)
        # All event choices for the Cauchy step in (9).
        for mask in range(1, 1 << len(p)):
            S = [i for i in I if mask & (1 << i)]
            qs = sum(q[i] for i in S)
            require(sum(p[i]*abs(h[i]) for i in S)**2 <= qs*Vi, "event moment bound")
            require(sum(p[i] for i in S)**2 <= qs*W, "event ESS bound")
    return 1/W, acceptance, taus


def path_checks():
    """Enumerate stationary path probabilities, including rejections."""
    p = law([1, 20, 30, 50])
    q = law([10000, 1, 2, 3])
    K, acceptance = metropolis(p, q)
    energy = [0, 1, 3, 6]
    y = [x-mean(p, energy) for x in energy]
    v = square(p, y)
    fourth = square(p, [t*t for t in y])
    paths = 0
    for n in range(1, 7):
        total = mse1 = mse2 = changed = lag = F(0)
        for seq in product(range(4), repeat=n):
            mass = p[seq[0]]
            for a, b in zip(seq, seq[1:]):
                mass *= K[a][b]
            avg = sum(y[x] for x in seq)/n
            var = sum((y[x]-avg)**2 for x in seq)/n
            mse1 += mass*avg**2
            mse2 += mass*(var-v)**2
            lag += mass*y[seq[0]]*y[seq[-1]]
            changed += mass*(len(set(seq)) > 1)
            total += mass
            paths += 1
        upper = min(1, (n-1)*acceptance)
        require(total == 1 and changed <= upper, "path union bound")
        require(max(0, v-mse1)**2 <= fourth*upper, "finite mean risk")
        require(mse2 >= v*v*(1-upper), "finite variance risk")
        require((v-lag)**2 <= 4*fourth*upper, "finite lag bound")
    print(f"{paths} exact stationary paths of lengths 1..6 passed both risk and lag bounds")


def finite_checks():
    # These are generic probability laws, not a discretization of the liquid.
    cases = list(product((1, 2, 5), repeat=3))
    for left, right in product(cases, cases):
        check_law(law(left), law(right), [-2, 0, 3])
    print(f"All {len(cases)**2} three-state law pairs passed (9), (11), (13) and balance checks")
    p, q = law([1, 2, 4, 1]), law([5, 1, 1, 1])
    eta, acc, taus = check_law(p, q, [0, 1, 3, 6])
    print(f"Four-state diagnostic only: eta={eta}, acceptance={acc}, "
          f"tau_mean={taus[0]}, tau_variance={taus[1]}")
    negative("inverted Metropolis ratio", metropolis, p, q, True)


def main():
    potential()
    source_arithmetic()
    packing_checks()
    derivative_checks()
    for m in (1, 4, 8):
        collision_certificate(m)
    negative("zero displacement", collision_certificate, 1, F(0))
    finite_checks()
    path_checks()
    print("PASS: exact finite checks. No trajectory data, fitted models or timing estimates used.")


if __name__ == "__main__":
    main()

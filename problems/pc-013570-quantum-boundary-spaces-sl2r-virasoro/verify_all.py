"""Exact finite checks for the PC-13570 partial result. No file or network I/O."""
from fractions import Fraction as F
from itertools import permutations, product


class FailedCheck(Exception):
    pass


def require(ok, name):
    if not ok:
        raise FailedCheck(name)


def reject(title, test):
    try:
        test()
    except FailedCheck as failure:
        print("REJECT", title, "|", failure)
        return
    raise AssertionError("negative control accepted: " + title)


def transpose(a):
    return tuple(zip(*a))


def dot(x, y):
    return sum(a*b for a, b in zip(x, y))


def mv(a, x):
    return tuple(dot(row, x) for row in a)


def mm(a, b):
    bt = transpose(b)
    return tuple(tuple(dot(row, col) for col in bt) for row in a)


def det3(a):
    (x, y, z), (p, q, r), (u, v, w) = a
    return x*(q*w-r*v) - y*(p*w-r*u) + z*(p*v-q*u)


def coordinates(bad_sign=False, bad_shift=False, bad_tail=False):
    # W has columns from the three differential operators.
    d = ((-1, 1, 1), (0, 1, 1), (0, 0, 0 if bad_shift else 1))
    require(det3(d) == -1, "W translation determinant")
    # (s,t,r) -> (alpha,beta,r) and inverse.
    zmap = ((-1, 1, 0), (0, 1, -1), (0, 0, 1))
    inv = ((-1, 1, 1), (0, 1, 1), (0, 0, 1))
    require(det3(zmap) == -1 and mm(inv, zmap) ==
            ((1, 0, 0), (0, 1, 0), (0, 0, 1)), "slice Jacobian")
    # Unisolvent grid for the two quadratic phase identities.
    for s, t, r in product(map(F, (-1, 0, 1)), repeat=3):
        alpha, beta, r0 = mv(zmap, (s, t, r))
        require((r0+beta, r0+beta-alpha) == (t, s), "momentum order")
        # Integrals of the affine momentum along the two unit-time shifts.
        bphase = beta*(r0+beta/2)
        aphase = alpha*(r0+beta-alpha/2)
        require(bphase == (t*t-r*r)/2 and
                aphase == (-1 if bad_sign else 1)*(t*t-s*s)/2,
                "chirp phases")
    # On each sign cone the large parameter is affine in n.
    # Units of pi Q. Both arguments stay >= R-2, cost comes from alpha.
    for n in (-11, -1, 0, 1, 11):
        for u, v, h in product((-1, 1), repeat=3):
            s, t, r = u, max(n, 0)+8+h, n+v
            alpha, beta, _ = mv(zmap, (s, t, r))
            require(min(alpha, beta) >= 6, "tail separation")
            cost = beta if bad_tail else alpha
            require(6 <= cost-max(n, 0) <= 10, "one-sided exponential cost")
    # Coefficients of x^-1 in the log integrand and the tail residue.
    for b in (F(1), F(2, 3), F(7, 4)):
        q = b + 1/b
        for z in (F(-2), F(0), F(5, 3)):
            residue = (-2*z*z - (b*b+1/(b*b))/6)/4
            require(-2*residue == z*z+(q*q-2)/12, "logarithm chirp")
    require(F(-2, 2) == -1, "first pole order")


# M_3 with theta(x)=Tr(rho x), rho proportional to (1,4,16).
# Orthonormal e_ij=E_ij/sqrt(rho_j). Work in rational coordinates
# v_ij=E_ij/t_j with t=(1,2,4), inner product I/21.
t = (1, 2, 4)
labels = tuple(product(range(3), repeat=2))
dim = len(labels)
one = tuple(F(t[i] if i == j else 0) for i, j in labels)
basis = tuple(tuple(F(i == j) for j in range(dim)) for i in range(dim))


def scale(c, v):
    return tuple(c*x for x in v)


def add(x, y):
    return tuple(a+b for a, b in zip(x, y))


def mul(x, y):
    # Matrix units contract at the shared index, with factor 1/t_k.
    return tuple(sum(x[3*i+k]*y[3*k+j]/t[k] for k in range(3))
                 for i, j in labels)


def modular(x, power=1):
    return tuple(a*F(t[i], t[j])**(2*power)
                 for (i, j), a in zip(labels, x))


def jmap(x):
    return tuple(x[3*j+i] for i, j in labels)


def star(x, power=1):
    return jmap(tuple(a*F(t[i], t[j])**power
                      for (i, j), a in zip(labels, x)))


def inner(x, y):
    return dot(x, y)/21


def triple(x, y, z):
    return inner(star(x), mul(y, z))


def left(x):
    return transpose(tuple(mul(x, y) for y in basis))


def right(x):
    return transpose(tuple(mul(y, x) for y in basis))


def modular_tests(twist=-1, adj=-1, flip=False, reverse=False):
    mixed = tuple(map(F, (1, -2, 1, 4, 0, -1, 1, 3, -2)))
    sample = basis+(mixed, one)
    for x in sample:
        require(star(star(x)) == x and star(star(x), -1) == modular(x),
                "Tomita polar factors")
        require(mul(one, x) == mul(x, one) == x, "unit")
        require(transpose(left(x)) == left(star(x)), "left adjoint")
        require(transpose(right(x)) == right(star(x, adj)), "right adjoint")
        for y in sample:
            require(jmap(mul(x, y)) == mul(jmap(y), jmap(x)), "J reverses")
            if flip:
                require(star(mul(x, y)) == mul(star(x), star(y)),
                        "star reverses products")
            else:
                require(star(mul(x, y)) == mul(star(y), star(x)),
                        "star reverses products")
            for z in sample:
                c = triple(x, y, z)
                require(c == triple(modular(z, twist), x, y), "KMS rotation")
                require(c == triple(star(z), star(y), star(x)), "reality")
                # Expand both complete channels of (2) on this basis.
                # The vector equality tests against every external bra.
                a = mul(x, mul(y, z))
                b = mul(mul(y, x) if reverse else mul(x, y), z)
                require(a == b, "ordered four-point channels")
            # Equation (27) at t=0. The nontracial example distinguishes
            # S and S* already in this specialization.
            require(inner(mul(x, y), mul(x, y)) ==
                    inner(mul(y, star(y, -1)), mul(star(x), x)),
                    "total mass identity")
    # Check the maximality test on matrix units, with known right action.
    for x in sample:
        a = left(x)
        for d in basis:
            require(mv(a, d) == mv(right(d), mv(a, one)), "vacuum transport")
            require(mv(transpose(a), d) == mv(right(d), mv(transpose(a), one)),
                    "adjoint transport")


def compose(a, b):
    return tuple(a[i] for i in b)


def inverse(a):
    return tuple(a.index(i) for i in range(3))


def group_test(wrong_order=False, wrong_output=False):
    # A noncommuting S3 grading of matrix units, g_ij=h_i h_j^{-1}.
    group = tuple(permutations(range(3)))
    h = ((0, 1, 2), (1, 0, 2), (0, 2, 1))
    grades = tuple(compose(h[i], inverse(h[j])) for i, j in labels)
    require(any(compose(a, b) != compose(b, a) for a in grades for b in grades),
            "noncommuting grading")
    count = 0
    for j, w in enumerate(basis):
        a = left(w)
        for i, k in product(range(dim), repeat=2):
            if not a[i][k]:
                continue
            count += 1
            # U^* on e_i has group leg lambda(g_i). U is inverse.
            gi, gk = grades[i], grades[k]
            out = inverse(gi) if wrong_output else gi
            expected = grades[j]
            for s in group:
                actual = (compose(inverse(gk), compose(out, s)) if wrong_order
                          else compose(out, compose(inverse(gk), s)))
                require(actual == compose(expected, s), "weak slice covariance")
    require(count == 27, "nonzero block count")


def quadratic_tests(bad_weight=False, nonhermitian=False):
    x = tuple(map(F, (1, 2, 1, 0, -3, 4, 2, -1, 5)))
    w = x if nonhermitian else add(x, star(x))
    a = left(w)
    require(a == transpose(a), "seed Hermiticity")
    count = 0
    for n in range(1, dim+1):
        v = tuple(tuple(row[:n]) for row in a[:n])
        power = tuple(row[:n] for row in basis[:n])
        weights = tuple(F(1, 2**(i+1)) for i in range(n))
        for k in range(1, 6):
            power = mm(power, v)
            gram = mm(transpose(power), power)
            moment = sum(weights[i]*gram[i][i] for i in range(n))
            for u in tuple(row[:n] for row in basis[:n]) + (x[:n],):
                norm2 = dot(u, u)
                # Homogeneous form of (6) avoids roots.
                first = dot(u, mv(v, u))**(2*k)
                middle = norm2**(2*k-1)*dot(u, mv(gram, u))
                factor = sum(y*y*(p if bad_weight else 1/p)
                             for p, y in zip(weights, u))
                last = norm2**(2*k-1)*factor*moment
                require(first <= middle, "spectral convexity")
                require(middle <= last, "weighted moment bound")
                count += 1
    require(count == 270, "moment count")
    # The escaping last diagonal is visible along N=k.
    for k in range(1, 33):
        top = F(k)**(2*k)
        moment = sum(F(l**(2*k), 2**l) for l in range(1, k+1))
        require(F(1, 2**k)*top <= moment <= top, "diagonal growth")


def contour_checks(wrong_height=False, wrong_pair=False, wrong_cost=False):
    # All forms are homogeneous linear in (a,alpha,beta,gamma,delta).
    # Equality on the five basis vectors therefore checks each coefficient.
    for a, x, y, z, d in (tuple(F(i == j) for j in range(5)) for i in range(5)):
        # Numerator/denominator imaginary offsets, in order 12,23,13.
        top = (a-(x+y)/2+z, a-(y+z)/2+x, 2*a-(x+z)/2)
        bottom = ((x+y)/2, (y+z)/2, a+(x+z)/2+(-y if not wrong_pair else y))
        lo = tuple(-a-u for u in bottom)
        hi = tuple(a-u for u in top)
        rates = tuple(v-u for u, v in zip(bottom, top))
        require((rates[0]+rates[2], rates[0]+rates[1], rates[1]+rates[2])
                == (2*(a-x), 2*(a-y), 2*(a-z)), "pair decay rates")
        height = -a-(x+z)/2 + (d if wrong_height else -d)
        gaps = (hi[0]-lo[0], hi[1]-lo[1], height-lo[2], hi[2]-height,
                height-lo[0]-lo[1], hi[0]+hi[1]-height)
        # Each entry is strictly positive in the stated open regime.
        require(gaps == (a-z+x+y, a-x+y+z, a-y-d, x+z+d, a+y-d, a+y+d),
                "contour margins")
        pos = 2*a+2*height+x+z
        neg = -2*a-2*height+x+z
        sigma = (2*a+x+z+d)/2  # sigma/pi
        require(pos == -2*d and neg == 2*(x+z+d), "packet exponents")
        tail = (a if wrong_cost else 2*a)
        require(tail-sigma == sigma-neg/2 == (2*a-x-z-d)/2,
                "weighted continuation slack")
    for x, y, z in product((F(0), F(1, 2), F(999, 1000)), repeat=3):
        d = min(1-y, 1+y, 2-x-z)/2
        height = -1-(x+z)/2-d
        l12 = max(-1-(x+y)/2, height-(y+z)/2+x)
        u12 = min((x+y)/2-z, height+1+(y+z)/2)
        a12 = (l12+u12)/2
        a23 = height-a12
        require(-1-(x+y)/2 < a12 < (x+y)/2-z and
                -1-(y+z)/2 < a23 < (y+z)/2-x and
                -2-(x+z)/2+y < height < -1+(x+z)/2, "explicit contours")


def mass_checks(bad_cost=False, bad_normal=False):
    # The affine coefficients of the six absolute values in (30),
    # ordered u-,u+,v-,v+,v-u+lambda,v-u. Check both decompositions.
    for a, b, c, eps in (tuple(F(i == j) for j in range(4)) for i in range(4)):
        u = -a+b/2+eps
        v = -a-c/2-eps
        offsets = (u+a-b/2+c, -u-b/2, v+2*a-c/2, -v-a-c/2+b,
                   v-u+a-(b+c)/2, u-v-(b+c)/2)
        e = a-b-c
        original = (c, a-b, a-c, b, e, F(0))
        adjustment = scale(eps, (1, -1, -1, 1, -2, 2))
        require(offsets == add(original, adjustment), "six heights")
        positive = add((c, c, b, b, 0, 0), scale(e, (0, 1, 1, 0, 1, 0)))
        negative = add(original, scale(e, (1, 0, 0, 1, -1, 0)))
        require(original == positive and
                negative == (a-b, a-b, a-c, a-c, 0, 0), "triangle decomposition")
        d = 2*a-b+(c if bad_cost else -c)
        require(d == b+c+2*e == (a-b)+(a-c), "divergence exponent")
    # Strip variables and triangle identities, with last component lambda.
    plus = (F(1), F(0), F(1, 2))
    minus = (F(0), F(1), F(-1, 2))
    third = (F(-1), F(0 if bad_normal else 1), F(1))
    forms = (plus, minus, third)
    for i, j in ((0, 1), (0, 2), (1, 2)):
        require(abs(forms[i][0]*forms[j][1]-forms[i][1]*forms[j][0]) == 1,
                "strip Jacobian")
    require(add(add(plus, scale(-1, minus)), third) == (0, 0, 2),
            "strip separation")
    require(add((0, 1, F(1, 2)), (-1, 0, F(1, 2))) == third,
            "negative coefficient triangle")
    for b, c, lam, u, v in product((0, F(1, 2), F(7, 8)), (0, F(3, 4)),
                                   (0, 1, 12), range(-3, 4), range(-3, 4)):
        r = F(lam, 2)
        vals = (abs(u-r), abs(u+r), abs(v-r), abs(v+r), abs(v-u+lam), abs(v-u))
        h = dot((c, 1-b, 1-c, b, 1-b-c, 0), vals)
        require(h >= (2-b-c)*lam, "absolute cost")
        require(abs(dot((1,-1,-1,1,-2,2), vals)) <= 4*lam, "height perturbation")


def main():
    print("PC-13570 | exact finite checks | rational arithmetic")
    coordinates()
    print("PASS slice coordinates, chirp signs, tail boxes and residue algebra")
    modular_tests()
    print("PASS nontracial M3: modular identities, channels, vacuum transport")
    group_test()
    print("PASS S3 grading: 27 nonzero products x 6 group vectors")
    quadratic_tests()
    print("PASS 270 moment inequalities and 32 growing diagonal sections")
    contour_checks()
    print("PASS contour and weight identities coefficientwise; 27 exact contours")
    mass_checks()
    print("PASS mass obstruction: both sign regimes, pole strips, 882 cost checks")
    reject("singular W", lambda: coordinates(bad_shift=True))
    reject("wrong Fourier phase", lambda: coordinates(bad_sign=True))
    reject("exchange tail costs", lambda: coordinates(bad_tail=True))
    reject("omit modular twist", lambda: modular_tests(twist=0))
    reject("use S for right adjoint", lambda: modular_tests(adj=1))
    reject("preserve order under star", lambda: modular_tests(flip=True))
    reject("reverse one channel", lambda: modular_tests(reverse=True))
    reject("reverse coaction legs", lambda: group_test(wrong_order=True))
    reject("drop coaction adjoint", lambda: group_test(wrong_output=True))
    reject("use weights instead of reciprocals",
           lambda: quadratic_tests(bad_weight=True))
    reject("unpaired seed", lambda: quadratic_tests(nonhermitian=True))
    reject("change denominator shift", lambda: contour_checks(wrong_pair=True))
    reject("reverse contour slack", lambda: contour_checks(wrong_height=True))
    reject("halve tail exponent", lambda: contour_checks(wrong_cost=True))
    reject("change mass exponent", lambda: mass_checks(bad_cost=True))
    reject("parallelize pole strips", lambda: mass_checks(bad_normal=True))
    print("PASS all checks; 16 negative controls rejected")


if __name__ == "__main__":
    main()

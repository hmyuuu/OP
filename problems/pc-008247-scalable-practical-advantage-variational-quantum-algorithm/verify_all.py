"""Deterministic certificate and exact finite tests for PC-8247. Standard library only."""

from fractions import Fraction as F
from math import comb, isqrt, prod
from itertools import product


class Rejected(Exception):
    """A mathematical check failed."""


def need(condition, tag):
    if not condition:
        raise Rejected(tag)


def weight(x):
    return x.bit_count()


def parity(x):
    return weight(x) & 1


def subsets(mask):
    sub = mask
    while True:
        yield sub
        if not sub:
            break
        sub = (sub - 1) & mask


def ceil_frac(x):
    return -(-x.numerator // x.denominator)


def recovery(no_restrictions=False):
    """Check the survival-potential estimate using worst shell contributions."""
    checks = 0
    for n, r, eps, eta in product((6, 9, 16), (1, 2, 3),
                                   (F(1), F(1, 2)), (F(1, 3), F(1, 8))):
        exponent = 0
        while 2**exponent * eps * eta < 16:
            exponent += 1
        L = ceil_frac(4 * exponent / eps)
        t = 0 if no_restrictions else ceil_frac(F(n * L, r))
        a = F(n-r, n)**t
        tau = eps * eta * a / 16
        u = eps * r * tau / (64 * n)
        need(a * 2**(2*L+1) >= 1, "survival")
        values = [((1+eps/2)*r - d) * F(n-d, n)**t for d in range(n+1)]
        need(eta*min(values[:r+1])+(1-eta)*min(values) >= 6*r*tau, "potential")
        need(F(3, 2)*tau + 2*tau < 6*tau, "mask probability")
        need(n*u+4*n*u/tau <= eps*r/4, "ratio error")
        need(1-(1+3*eps/4)/(1+eps) >= eps/8, "rounding")
        checks += 1
    return checks


def rounding():
    # Distance-two mass around zero mixed with an adversarial distant atom.
    n, r, t = 6, 2, 5
    dist = {x: F(1, 30) for x in range(1 << n) if weight(x) == r}
    dist[63] = F(1, 2)
    # Count actual restriction sequences, not just sets.
    hist = {}
    for seq in product(range(n), repeat=t):
        mask = sum(1 << j for j in set(seq))
        hist[mask] = hist.get(mask, 0) + 1
    total = F(0)
    for mask, count in hist.items():
        law = {x: p for x, p in dist.items() if not x & mask}
        p = sum(law.values(), F(0))
        total += count * p
        if not p:
            continue
        probs = [sum((v for x, v in law.items() if x >> j & 1), F(0))/p
                 for j in range(n)]
        independent = [prod(q if x >> i & 1 else 1-q for i, q in enumerate(probs))
                       for x in range(1 << n)]
        need(sum(independent) == 1, "normalization")
        need(sum(weight(x)*v for x, v in enumerate(independent)) ==
             sum(weight(x)*v for x, v in law.items())/p, "mean distance")
        need(sum(v for x, v in enumerate(independent) if weight(x) <= 3)
             >= F(1, 3), "radius rounding")
    need(total/n**t == sum(p * F(n-weight(x), n)**t for x, p in dist.items()),
         "mask survival identity")
    return len(hist)


# Gaussian integers. No floating-point complex arithmetic.
def rotate(pair, turns):
    a, b = pair
    return ((a, b), (-b, a), (-a, -b), (b, -a))[turns % 4]


def norm2(pair):
    return pair[0]**2 + pair[1]**2


def direct(cost, cosine, sine, denominator):
    """Enumerate output amplitudes by summing paths. Mixer (c I - i s X)."""
    n = len(cost).bit_length()-1
    need(len(cost) == 1 << n, "width")
    need(cosine**2+sine**2 == denominator, "unitarity")
    out = []
    for y in range(1 << n):
        real = imag = 0
        for x, value in enumerate(cost):
            d = weight(x ^ y)
            a, b = rotate((cosine**(n-d) * sine**d, 0), -value-d)
            real += a
            imag += b
        out.append((real, imag))
    den = (2*denominator)**n
    need(sum(map(norm2, out)) == den, "state norm")
    return out, den


def marginals(bad_factor=False):
    n = 4
    cost = [(x*x//3 + 3*weight(x) + (x >> 2)) % 8 for x in range(1 << n)]
    amps, den = direct(cost, 3, 4, 25)
    checks = 0
    for mask in range(1 << n):
        s = weight(mask)
        scale = 1 if bad_factor else 2**s
        for b in subsets(mask):
            target = F(sum(norm2(v) for x, v in enumerate(amps) if x & mask == b), den)
            total = second = 0
            for x in range(1 << n):
                for diff in subsets(mask):
                    xp = x ^ diff
                    a, ap = weight((x ^ b) & mask), weight((xp ^ b) & mask)
                    val = scale * 3**(2*s-a-ap) * 4**(a+ap)
                    point = rotate((val, 0), cost[xp] - cost[x] + ap - a)
                    total += point[0]
                    second += norm2(point)
            need(F(total, 2**(n+s)*25**s) == target, "marginal mean")
            need(second == 2**(n+s)*25**(2*s), "second moment")
            checks += 1
    return checks


def affine(wrong_y=False):
    rows, offset = (7, 3, 4, 5, 7), 19  # includes dependencies and a repeated row
    cost = [3, 0, 1, 2, 2, 3, 3, 0]
    image = [offset ^ sum(parity(y & row) << i for i, row in enumerate(rows))
             for y in range(8)]
    tests = 0
    for sign in (-1, 1):
        amps, den = direct(cost, 1, sign, 2)
        for mask in range(1 << len(rows)):
            for b in subsets(mask):
                actual = F(sum(norm2(a) for x, a in zip(image, amps) if x & mask == b), den)
                real = imag = 0
                for selector in subsets(mask):
                    axis = 0
                    for i, row in enumerate(rows):
                        if selector >> i & 1:
                            axis ^= row
                    for z in range(8):
                        phase = (cost[z ^ axis] - cost[z] + sign*weight(axis)
                                 + 2*parity(selector & (b ^ offset)))
                        if not wrong_y:
                            phase += 2*parity(axis & z)
                        a, d = rotate((1, 0), phase)
                        real += a
                        imag += d
                need(imag == 0 and F(real, 8*2**weight(mask)) == actual, "affine parity")
                tests += 1
    return tests


def phase_check(wrong_angle=False, omit_modification=False):
    # Three two-bit groups, two padding bits. Direct amplitudes include all phases.
    n, z, full = 8, 5, 255
    label = lambda x: sum(parity(x & (3 << (2*i))) << i for i in range(3))
    repeated = lambda u: sum(3 << (2*i) for i in range(3) if u >> i & 1)
    raw = [4+(weight(x)+2*parity(z & label(x))) % 4 for x in range(256)]
    for b in (0, 1):
        center = repeated(z) ^ (b*full)
        angle = (2*b-1)*(-1 if wrong_angle else 1)
        a, den = direct(raw, 1, angle, 2)
        need(norm2(a[center]) == den, "mixer orientation")
        changed = [0 if weight(x ^ center) <= 1 else
                   1 if weight(x ^ center) == 2 else v for x, v in enumerate(raw)]
        mod, _ = direct(changed, 1, angle, 2)
        other, _ = direct(changed, 1, -angle, 2)
        error = sum(norm2((u-v, s-t)) for (u, s), (v, t) in zip(a, mod))
        # An independent norm computation before the mixer.
        pre = sum(norm2((rotate((1, 0), u-v)[0]-1, rotate((1, 0), u-v)[1]))
                  for u, v in zip(raw, changed))
        need(F(error, den) == (0 if omit_modification else F(pre, 256)), "phase change")
        need(0 < error*256 <= den*4*sum(comb(n, i) for i in range(3)), "volume bound")
        good = sum(norm2(y) for i, y in enumerate(mod) if changed[i] == 0)
        bad = sum(norm2(y) for i, y in enumerate(other) if changed[i] <= 1)
        need(good*2 > den and bad <= error, "setting selection")
    # Non-character table with multiple peaks, checked at the amplitude level.
    table = (1, 1, 1, -1, -1, -1, 1, -1)
    spectrum = [sum(v*(-1)**parity(u & y) for u, v in enumerate(table)) for y in range(8)]
    raw = [4+(weight(x)+1-table[label(x)]) % 4 for x in range(256)]
    for b in (0, 1):
        out, _ = direct(raw, 1, 2*b-1, 2)
        expected = [(0, 0)]*256
        for y, val in enumerate(spectrum):
            x = repeated(y) ^ (b*full)
            expected[x] = rotate((32*val, 0), (1-2*b)*weight(x))
        need(expected == out, "Fourier amplitudes")


def cyclic_exchange(break_classes=False):
    # Three classes with two independent fair bits each. Across classes
    # the second and third pairs are permutations of the first pair's value.
    a = 3
    shifts = [0, 1, 2]
    if break_classes:
        shifts[1] = 0
    support = [v | ((v ^ 3) << 2) | (((v+1) % 4) << 4) for v in range(4)]
    hist = [[0]*64 for _ in range(a)]
    for X in product(support, repeat=a):
        Y = [sum(X[(t+shifts[j]) % a] & (3 << (2*j)) for j in range(a))
             for t in range(a)]
        for t, y in enumerate(Y):
            hist[t][y] += 1
        for i in range(6):
            need(sum(x >> i & 1 for x in X) == sum(y >> i & 1 for y in Y),
                 "coordinate conservation")
    need(all(h == [1]*64 for h in hist), "product law")
    for center in range(64):
        for r in range(7):
            hits = sum(weight(center ^ x) <= r for x in support)
            product_hits = sum(comb(6, j) for j in range(r+1))
            need(F(hits, 4)**a <= a*F(product_hits, 64), "exact ball transfer")


def diffuse():
    # Section 3.3 uses an unphased final quarter at every mixer angle.
    n, fixed, center = 8, 63, 175
    raw = [4+(weight(x & fixed)+2*parity(center & fixed & x)) % 4 for x in range(1 << n)]
    for c, s, den in ((1, -1, 2), (3, 4, 25), (0, 1, 1)):
        outputs, scale = direct(raw, c, s, den)
        for x, amp in enumerate(outputs):
            need(amp == outputs[x & fixed], "free suffix")
            if s == -1 and amp != (0, 0):
                need(weight(center ^ x) <= 2 and norm2(amp)*4 == scale, "inner ball")


def correction(m, d, step, k, mass, perturb=False):
    """Equation (5) in sparse form."""
    updates = {}
    for e in (0, 1):
        target = m//2-d-e
        nodes = [m//2+i*step-e for i in range(k)]
        updates[target] = mass/2
        for i, x in enumerate(nodes):
            coeff = prod(F(target-y, x-y) for h, y in enumerate(nodes) if i != h)
            updates[x] = -mass*coeff/2
        if perturb and e == 1:
            # Preserve total and parity, break a higher moment.
            updates[nodes[0]] += mass/2
            updates[nodes[1]] -= mass/2
        for degree in range(k):
            need(sum(updates[s]*s**degree for s in [target]+nodes) == 0, "interpolation")
    need(len(updates) == 2*(k+1) and min(updates) >= 0 and max(updates) <= m, "nodes")
    return updates


def poly_values(m, s, order):
    vals = [F(1), F(m-2*s, m)]
    for t in range(1, order):
        vals.append(((m-2*s)*vals[-1]-t*vals[-2])/(m-t))
    return vals


def shell_check(odd_offset=False):
    # Small illustrations with direct character averages, all orders.
    for m, d, step, k, exponent in [(12, 3 if odd_offset else 4, 2, 2, 7), (24, 6, 2, 3, 13),
                                     (48, 10, 2, 4, 18)]:
        mass = F(1, 2**exponent)
        update = correction(m, d, step, k, mass)
        binom = [F(comb(m, s), 2**m) for s in range(m+1)]
        law = [v + update.get(s, 0) for s, v in enumerate(binom)]
        need(sum(law) == 1 and min(law) >= 0, "shell probability")
        need(sum(law[:m//2-d+1]) >= mass, "inner mass")
        P = [poly_values(m, s, m) for s in range(m+1)]
        power = F(0)
        for t in range(m+1):
            for s in range(m+1):
                exact = sum((-1)**v*comb(s, v)*comb(m-s, t-v) for v in range(t+1))
                need(P[s][t]*comb(m, t) == exact, "character recurrence")
                need(P[s][m-t] == (-1)**s*P[s][t], "order complement")
            coeff = sum(v*P[s][t] for s, v in enumerate(law))
            if 0 < t < k or t > m-k:
                need(coeff == 0, "vanishing orders")
            power += comb(m, t)*coeff**2
        need(power == sum(a*a/b for a, b in zip(law, binom)), "Parseval")


def finite_bias(perturb=False, mass_exp=88, rho_exp=232):
    m, d, step, k = 2**48, 24*2**24, 2**21, 8
    mass, rho = F(1, 2**mass_exp), F(1, 2**rho_exp)
    changes = correction(m, d, step, k, mass, perturb)
    need(m == isqrt(m)**2 and m % 4 == 0, "mode assumptions")
    need(sum(v for s, v in changes.items() if s <= m//2-d) == mass, "target injection")
    P = {}
    for s, delta in changes.items():
        offset = abs(s-m//2)
        need(8*offset <= m, "ratio range")
        # 1/(4 sqrt(m))=2^-26 and the ratio penalty is at most 12 offset^2/m bits.
        need(4*isqrt(m) == 2**26 and 26*m+12*offset**2 <= 7000*m, "central scale")
        if s > m//2-d:
            need(26*m+12*offset**2 <= 38*m and abs(delta)*2**38 < 1, "positivity")
        P[s] = poly_values(m, s, 10)
        # The recurrence is non-expanding through m/4 because this
        # affine-in-t inequality holds at its most demanding endpoint.
        need(abs(m-2*s)+2*(m//4) <= m, "recurrence contraction")
    for t in range(11):
        for reflected in (0, 1):
            val = sum(delta*(-1)**(reflected*s)*P[s][t] for s, delta in changes.items())
            if t < k:
                need(val == 0, "tails cancel")
            need(abs(val) <= rho, "low and high bias")
    envelope = sum(abs(v)*max(abs(P[s][9]), abs(P[s][10])) for s, v in changes.items())
    need(envelope < rho, "intermediate orders")
    # (1+2^7000) / 2^(m/2) < 2^(-2*rho_exp), compared by exponents.
    need(7001 + 2*rho_exp <= m//2, "middle orders")
    return m, d, mass, rho


def finite_queries(query_exp=112, padding_error=False, shot_exp=96):
    m, d, mass, rho = finite_bias()
    B = 2**48
    n = 4*B*(m//2-d)
    r = n//4
    R = r+(B*d//2 if not padding_error else B*d)
    need(n >= 2**96 and mass*n >= 16, "inverse mass")
    need(m*B+R < n and 8*R <= 3*n, "padding")
    need(2*R <= m*B-B*d, "center tail")
    # 4 exp(-n/32) <= 4 * 2^(-100)
    need(n >= 3200 and F(1, 2**100)*4 <= mass/1024, "modification bound")
    need((F(1, 2)-F(1, 32))**2 >= F(1, 16), "mass after change")
    need(F(1, 16)-F(1, 1024) >= F(1, 32) and F(2, 1024) <= F(1, 256), "noise")
    # Q^2*rho bound gives log(likelihood factor) <= 2 Q^2 rho < log(2).
    Q = 2**query_exp
    need(2*Q*rho <= 1 and 256*Q*Q*rho <= 1, "adaptive likelihood")
    need(d*d == 288*2*m, "tail exponent")
    cap = (4/mass)*2*(Q+1)*F(1, 2**288)
    need(cap < F(1, 2**84), "classical bound")
    N = 3*2**shot_exp
    need(N*mass >= 3*256 and 1+3+F(9, 2)+F(27, 6) > 12, "training budget")
    need(9*N < 2**101 < Q, "query gap")
    return n, r, R, N


def main():
    print("PC-8247 | exact integer and rational certificate")
    print("PASS restriction potential and error budgets |", recovery(), "parameter sets")
    print("PASS survival and independent rounding |", rounding(), "distinct masks")
    print("PASS two-evaluation mean and second moment |", marginals(), "patterns")
    print("PASS affine parity projections |", affine(), "patterns with mixer signs")
    phase_check()
    print("PASS both mixer orientations, full amplitudes and phase modification")
    diffuse()
    print("PASS diffuse output example | 3 exact settings")
    cyclic_exchange()
    print("PASS cyclic exchange | 64 copy tuples, 448 balls")
    shell_check()
    print("PASS complete shell transforms and Parseval | m = 12, 24, 48")
    n, r, R, N = finite_queries()
    print("PASS finite shells | m = 2^48, 18 nodes, injected mass = 2^-88")
    print("PASS every nonconstant character bounded by 2^-232")
    print("PASS finite geometry | n =", n, "| r =", r, "| R =", R)
    print("PASS quantum | shots per batch =", N, "| calls =", 9*N, "| success >= 2/3")
    print("PASS classical | queries <= 2^112 | success < 2^-84 on average")
    bad = [
        ("drop all pins", "potential", lambda: recovery(True)),
        ("remove marginal scaling", "marginal mean", lambda: marginals(True)),
        ("remove Y input signs", "affine parity", lambda: affine(True)),
        ("swap mixer orientations", "mixer orientation", lambda: phase_check(True)),
        ("ignore changed phases", "phase change", lambda: phase_check(False, True)),
        ("reuse a copy across dependent classes", "product law", lambda: cyclic_exchange(True)),
        ("mix opposite shell parities", "vanishing orders", lambda: shell_check(True)),
        ("shift compensating mass", "interpolation", lambda: finite_bias(True)),
        ("oversize the injected mass", "positivity", lambda: finite_bias(mass_exp=70)),
        ("claim excessive cancellation", "low and high bias", lambda: finite_bias(rho_exp=246)),
        ("extend the outer radius to the mean", "center tail",
         lambda: finite_queries(padding_error=True)),
        ("allow too many classical queries", "adaptive likelihood",
         lambda: finite_queries(query_exp=118)),
        ("halve the training shots", "training budget", lambda: finite_queries(shot_exp=95)),
    ]
    for name, expected, run in bad:
        try:
            run()
        except Rejected as error:
            need(str(error) == expected, "wrong rejection for "+name)
            print("REJECT", name, "|", expected)
        else:
            raise Rejected("invalid control accepted: "+name)
    print("PASS | all positive checks and", len(bad), "expected rejections")


if __name__ == "__main__":
    main()


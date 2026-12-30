"""PC-586. Exact checks of the finite certificates specified in README.md.

No file input, network, runtime randomness, external packages, or parallelism.
This checks algebra and estimates. It is not a formalization of the proof.
"""
from dataclasses import dataclass, replace
from fractions import Fraction as F
from itertools import product
from math import factorial, prod


def require(value, tag):
    if not value:
        raise ValueError(tag)


@dataclass(frozen=True)
class Data:
    cap: F = F(1, 2)
    law: F = F(1, 3)
    B: int = 32768
    retain: F = F(1, 8)
    diagonal: int = 1
    ball_bound: int = 24
    round_direction: int = -1
    shell_gain: F = F(1, 16)
    steps: int = 1024
    scale: int = 65536
    dipole_sign: int = -1
    w_exp: int = 34
    split_exp: int = 6
    neutral_exp: int = 50
    recursion: int = 6
    log_constant: int = 2**25
    reverse_displacement: int = -1


def poly_value(coeff, x):
    return sum(c * x**i for i, c in enumerate(coeff))


def integral01(coeff):
    return sum(F(c, i+1) for i, c in enumerate(coeff))


def derivative(coeff):
    return [i*c for i, c in enumerate(coeff) if i]


def balls(d):
    # x = separation / diameter. Two cap volumes divided by ball volume.
    # Each cap of height r(1-x) has volume pi r^3(1-x)^2(2+x)/3.
    cap = [F(1), -F(3, 2), F(0), d.cap]
    require(cap == [F(2, 2), F(1-4, 2), F(2-2, 2), F(1, 2)], 'cap volume')
    require(poly_value(cap, 1) == poly_value(derivative(cap), 1) == 0,
            'endpoint jets')
    law = [0, d.law, d.law]  # dimensionless density times exp(x)
    moment = lambda m: sum(c*factorial(i+m) for i, c in enumerate(law))
    require(moment(0) == 1, 'diameter mass')
    require(moment(1) == F(8, 3), 'mean diameter')
    # After two derivatives the integral has integrand
    # x * exp(-v) * (v^-2 + v^-1) = -x * d/dv(exp(-v)/v).
    second = derivative(derivative(cap))
    require(second[0] == 0 and [second[1]*c for c in law[1:]] == [1, 1],
            'exponential overlap')
    # 4 pi times the normalization of j is 105/8.
    norm = F(105, 8)
    require(norm*integral01([0, 0, 1, 0, -2, 0, 1]) == 1, 'mollifier mass')
    variation = norm*integral01([0, 0, 0, 4, 0, -4])
    require(variation == F(35, 8) < 5, 'mollifier variation')
    return 'overlap, two moments and mollifier variation ' + str(variation)


def fourier(d):
    # L(t)-1 <= t^2/(1-t^2) for t<=1/2. For larger t the
    # interval [1/2,2] and tail are treated separately in the text.
    require(1/(1-F(1, 4)) <= 2, 'angular series')
    require(1+2+F(2**2, factorial(2)) > 3, 'log(3) < 2')
    angular = 4*2*(2+1) + F(2, 3*2**3)
    require(angular < 25, 'angular integral')
    J_integral = 5 + F(25, 5)
    loss_near = 2*2*J_integral
    loss_far = 2*(4*25)*25
    require((loss_near, loss_far) == (40, 5000), 'loss constants')
    # k<=1: compare coefficients of alpha and alpha^2/(k^2+alpha^2).
    require(2*d.B >= d.B+2 and F(1, 2) >= 2*d.retain > 0, 'low frequency')
    # k>=1: remove the positive factor alpha/k^2. Use alpha<=1.
    margin = F(d.B, 2)-loss_near-loss_far-2*d.retain
    require(margin >= 0, 'high frequency')
    require(d.retain/2 == F(1, 16), 'charge coefficient')
    # Fixed-radius version. Factor (4*pi/3)/(8*pi), then v<=1 or v>=1.
    require(max(F(4, 6), F(4*6**2, 6)) <= d.ball_bound, 'single ball')
    return 'all-frequency envelopes, high-frequency slack ' + str(margin)


def thinning(d):
    # Each row below is a cyclic translation. The rows have total inclusion
    # weight 1 per column. Check both moments by enumerating every subset.
    cases = 0
    for z, k in [(1, 2), (2, 2), (3, 2), (1, 4)]:
        charges = (z,)*k + (-1,)*(z*k)
        m = len(charges)
        base = tuple(F(i+1, m+2) for i in range(m))
        weight = 1/sum(base)
        h0 = weight*sum(x*x for x in base)
        net = atoms = electrons = square = gram = 0
        for j in range(m):
            row = base[j:] + base[:j]
            gram += weight*sum(c*x for c, x in zip(charges, row))**2
            for mask in product((0, 1), repeat=m):
                prob = weight*prod(x if b else 1-x for x, b in zip(row, mask))
                a, n = sum(mask[:k]), sum(mask[k:])
                q = z*a-n
                net += q*prob
                atoms += a*prob
                electrons += n*prob
                square += q*q*prob
                cases += 1
        require((net, atoms, electrons) == (0, k, z*k), 'first moments')
        require(square == gram+d.diagonal*(1-h0)*sum(c*c for c in charges),
                'thinning diagonal')
    return str(cases) + ' weighted subsets, integer counts and charge square'


def round_pair(d):
    # Charge-balanced real lists with 1 or 2 entries. The types satisfy
    # k<=K/16 and |q|<=U. Here 2U+1<=K/4, including neutralization.
    K, U = 128, 6
    tested = 0
    for z in (1, 2, 4):
        pos = [(k, q) for k in range(1, K//16+1) for q in range(1, min(z*k, U)+1)]
        neg = [(k, -q) for k in range(K//16+1) for q in range(1, U+1)]
        neutral = [[(k, 0, F(K, 2*k))] for k in range(1, K//16+1)]
        pairs = []
        for (i, a), (j, b) in product(pos, neg):
            scale = F(K, 2*(-b*i+a*j))
            pairs.append([(i, a, -b*scale), (j, b, a*scale)])
        for piece in neutral + pairs:
            require(sum(k*w for k, q, w in piece) == K//2 and
                    sum(q*w for k, q, w in piece) == 0, 'matching')
            atoms = charge = 0
            for k, q, w in piece:
                r = w.numerator//w.denominator if d.round_direction == -1 else -(-w//1)
                require(0 <= w-r < 1, 'rounding direction')
                atoms += k*r
                charge += q*r
            require(3*K//8 <= atoms <= K//2 and abs(charge) <= 2*U, 'rounding loss')
            new_k = max(0, -(charge//z))
            new_n = charge+z*new_k
            require(new_n >= 0 and charge+z*new_k-new_n == 0 and
                    3*K//8 <= atoms+new_k <= 3*K//4, 'neutral correction')
            tested += 1
    # Exponents for ell=c K^(1/3). Also (5/8)^(2/3)<3/4.
    require(1-4*F(1, 3) < 0 and 1-F(1, 3) == 2*F(1, 3) and
            F(5, 8)**2 < F(3, 4)**3, 'surface recurrence')
    return str(tested) + ' neutral pieces, floors and exact charge repairs'


def shells(d):
    # pi < 22/7: the positive integral x^4(1-x)^4/(1+x^2)
    # on (0,1) is 22/7-pi. Check its polynomial division.
    quotient = [4, 0, -4, 0, 5, -4, 1]
    multiply = [0]*9
    for i, c in enumerate(quotient):
        multiply[i] += c
        multiply[i+2] += c
    multiply[0] -= 4
    require(multiply == [0, 0, 0, 0, 1, -4, 6, -4, 1] and
            integral01(quotient) == F(22, 7), 'pi identity')
    pi2 = F(22, 7)**2
    # Per-electron gain times r. m<=p, r>=1024 p^2.
    require(F(1, 8)-pi2/(32*1024) >= d.shell_gain, 'shell energy')
    require(d.shell_gain-F(1, 32) >= F(1, 32), 'remaining shell gap')
    # At most h_p bad indices and sum over the others <= 9 p h_p.
    require(d.steps-1 > 32*9, 'annulus pigeonhole')
    # p<=2^h, h>=2. 32*r_last/D <= 2^(15+2h+steps*p*h).
    require(d.scale-d.steps >= 17, 'annulus radius')
    # Sufficient for L>=2^80 p^14, as log2 p <= h and h<=p*h.
    require(d.scale >= 80+14, 'scale domination')
    # r>=s/2^16 gives 4p/(g r^2) <= (2^35 p/L)/s.
    require(4*2*2**32 == 2**35 and 80 >= 35 and 14 >= 2, 'tail step')
    # T(s/2)<=p s^-15, so 1-P>=1/2 and E^s-E <=16 p s^-17.
    require(16-1 == 15 and 2*80 >= 4 and 2*14 >= 1 and 17-1 >= 10,
            'tail truncation')
    return 'shell orbitals, annulus averaging and truncation powers'


def dipoles(d):
    # Kinetic upper bound 10 p^3. Dipole squared norm via integration by parts.
    require(2*(4+1) <= 10 and F(1, 4)**2/(4*20) >= F(1, 2**12),
            'dipole lower bound')
    # Mixed axial derivative of (4s+y-x)^-1 at x=y=0, with (4s)^-3 removed.
    mixed = 2*(1)*(-1)
    require(mixed == 2*d.dipole_sign, 'dipole derivative')
    coefficient = F(-mixed, 3**2*4**3*2**24)
    require(coefficient >= F(1, 2**d.w_exp), 'rotation average')
    # Measured in w^2/p^2. t=w/(4p^2), trial norm squared <=4.
    numerator = -2*F(1, 4)+4*F(1, 4)**2
    require(numerator/4 == -F(1, 16), 'Rayleigh quotient')
    gain_power = 2*d.w_exp + 4
    # Multiply net gain by L s^6. L>=2^80 p^14, L/s^4<=1.
    require(2**80 >= 6*2**gain_power and 2*6+2 == 14, 'neutral gain')
    require(F(1, 4)-F(2, 2**9) >= F(1, 16), 'charged attraction')
    return 'mixed derivative, rotational factor and both trial gains'


def fragmentation(d):
    # The IMS constant and gap comparisons are uniform for D>=1, p>=2.
    require(8*F(22, 7)**2+8 <= 100, 'group localization cost')
    require(d.split_exp >= 3 and 2**80 >= 3200 and 14 >= 3, 'split separation')
    # With v=log_L p<=1, j<=p-1 and t=A L^(j*split_exp),
    # the charged lower bound 1/(32 L^2 p t) loses <=4+split_exp*(p-1)
    # powers of L, besides A^-1. The connected bound loses
    # <=19+6*split_exp*(p-1) powers besides A^-6.
    require(d.split_exp <= 10 and 4+d.split_exp <= 2*10, 'opposite exponents')
    require(6*d.split_exp <= d.neutral_exp and
            19+6*d.split_exp <= 2*d.neutral_exp and d.neutral_exp >= 10,
            'neutral exponents')
    require(d.recursion >= 6, 'neutral recursion')
    require(2*2 <= 2**2 and 2 >= 1+F(1, 2), 'dyadic induction')
    # h_p<=p. log(2)<1, h_p log(2)<=2 log(2p).
    require(d.log_constant >= 20*d.scale and
            d.neutral_exp*d.scale + F(d.recursion, 8)*d.log_constant <= d.log_constant,
            'cubic envelope')
    # Recurrence diagnostics in bits. Do not construct towers of trial radii.
    bits = [0, 0]
    for p in range(2, 4097):
        h = (2*p-1).bit_length()
        require(2**(h-1) < 2*p <= 2**h and h <= p, 'ceiling')
        log_L = d.scale*p*h
        bits.append(d.neutral_exp*p*log_L+d.recursion*bits[p//2])
        require(bits[p] <= d.log_constant*p**3, 'bit size envelope')
    require(F(1, 2)*F(1, 2)*3 < 1 and F(1, 2)/2 == F(1, 4), 'root tail exponent')
    return 'uniform exponent margins, 4095 recurrences, -log2(gamma_4096)=' + str(bits[-1])


def rooted_pairs(d):
    # Test (26) on all nonempty subsets of an asymmetric finite point set.
    # A basis of delta tests on (rooted configuration, displacement) checks
    # every test supported on those pairs. Use a nonconstant symmetric weight.
    positions = [(0, 0, 0), (0, 1, 1), (1, 2, 0), (1, 0, 0),
                 (2, 2, 2), (0, 0, 2), (3, 0, 0), (4, 0, 1)]

    def minus(x, y):
        return tuple(a-b for a, b in zip(x, y))

    total = 0
    for flags in product((0, 1), repeat=len(positions)):
        points = [x for x, bit in zip(positions, flags) if bit]
        if not points:
            continue
        lhs, rhs = {}, {}
        for origin in points:
            rooted = tuple(sorted(minus(x, origin) for x in points))
            for x in rooted:
                rerooted = tuple(sorted(minus(y, x) for y in rooted))
                psi1 = sum(1 for y in rooted if sum(t*t for t in y) <= 5)
                psi2 = sum(1 for y in rerooted if sum(t*t for t in y) <= 5)
                weight = F(1, len(points)*(1+psi1+psi2))
                left = (rooted, x)
                right = (rerooted, tuple(d.reverse_displacement*t for t in x))
                lhs[left] = lhs.get(left, 0)+weight
                rhs[right] = rhs.get(right, 0)+weight
                total += 1
        require(lhs == rhs, 'ordered-pair reversal')
    require(total == 8*9*2**6, 'ordered-pair count')
    return str(total) + ' weighted ordered pairs on 255 finite configurations'


CHECKS = (balls, fourier, thinning, round_pair, shells, dipoles, fragmentation, rooted_pairs)
# Each mutation must fail its own named predicate. An unrelated exception is fatal.
MUTANTS = (
    (balls, 'cap', F(1, 3), 'cap volume'),
    (balls, 'law', F(1, 2), 'diameter mass'),
    (fourier, 'B', 8192, 'high frequency'),
    (fourier, 'retain', F(1, 2), 'low frequency'),
    (fourier, 'ball_bound', 23, 'single ball'),
    (thinning, 'diagonal', 0, 'thinning diagonal'),
    (round_pair, 'round_direction', 1, 'rounding direction'),
    (shells, 'shell_gain', F(1, 8), 'shell energy'),
    (shells, 'steps', 128, 'annulus pigeonhole'),
    (dipoles, 'dipole_sign', 1, 'dipole derivative'),
    (dipoles, 'w_exp', 32, 'rotation average'),
    (fragmentation, 'neutral_exp', 35, 'neutral exponents'),
    (fragmentation, 'recursion', 8, 'cubic envelope'),
    (rooted_pairs, 'reverse_displacement', 1, 'ordered-pair reversal'),
)


def main():
    original = Data()
    print('PC-586 | exact arithmetic | finite checks only')
    for check in CHECKS:
        print('PASS', check(original))
    for check, field, value, reason in MUTANTS:
        try:
            check(replace(original, **{field: value}))
        except ValueError as exc:
            if str(exc) != reason:
                raise
            print('REJECTED', field + '=' + str(value), '|', reason)
        else:
            raise RuntimeError('mutation survived: ' + field)
    print('PASS', len(CHECKS), 'groups and', len(MUTANTS), 'negative controls')
    print('Partial Result | analytic proof needs expert review | periodicity open')


if __name__ == '__main__':
    main()

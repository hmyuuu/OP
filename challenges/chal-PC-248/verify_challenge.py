#!/usr/bin/env python3
"""Offline checks of the public PC-248 record. Python 3.9+, standard library.

The paper references and parameter conventions are in sources.md. This checks
the numerical premises of published preprint claims, not the general proofs.
"""
from collections import Counter
from fractions import Fraction as F
from itertools import permutations, product
from math import gcd, isqrt, lcm

LABELS = range(4)
INDICES = tuple(product(LABELS, repeat=5))
OPS = "TRTPRTPRTPRT"


def check(condition, description):
    if not condition:
        raise ValueError(description)


def root_bounds(r):
    """Enclose a nonnegative rational square root by integer comparisons."""
    scale = 10**24
    n = isqrt((r.numerator * scale**2) // r.denominator)
    return F(n, scale), F(n + 1, scale)


def haar_residual(p):
    # Mao & Fang v2, d=2 in Eqs. (101), (102), (113).
    nu = 4*p/3
    gamma, theta = F(3, 4), F(1, 2)
    r = 4*(1-gamma) + 2*nu*gamma
    Lrad = root_bounds((gamma + nu*r)**2 + 16*nu*theta)
    abrad = root_bounds((1-p)*p/3)
    return tuple((2*ab + 2*p/3) * (3 + nu*r - gamma + rad) - (1-nu)**2
                 for ab, rad in zip(abrad, Lrad))


def bhalerao_checks(p):
    # Bhalerao et al. v1, Lemma 9. The two curvature bounds make
    # h_s0 - g concave, with equality at zero and positive value at one.
    b, x = F("0.26745"), F(11, 40)
    s = 1 - 4*p/3
    v = s*x
    check(2*p/3 < b < F(1, 3) and s == F("0.9408"), "parameter convention")
    d63 = (b - 2*p/3)**2 - 4*p*(1-p)/3
    check(d63 == F("0.0000011025") > 0, "Eq. (63)")
    check(2*(x*x-v*v)*(v+v*v) > F("0.005"), "Eq. (67), h")
    check((b-3*x*x)**2/4 < F("0.0005"), "Eq. (67), g")
    d68 = (1-x*x)**2 - (1+b)*(1-v)**2*(1+3*x*x)
    check(d68 == F("0.0000013069706456") > 0, "Eq. (68)")
    print("Bhalerao et al. Lemma 9, Eqs. (63), (67), (68) PASS")
    print(f"  Positive margins in (63), (68) = {d63}, {d68}")


def chi(i, j):
    return 1 if i == 0 or j == 0 or i == j else -1


def channel_check(p):
    # All four Pauli basis elements. Equality on this basis is equality
    # as linear maps, including on inputs entangled with a reference.
    weights = (1-p, p/3, p/3, p/3)
    lam = 4*p/3
    check(sum(weights) == 1 and min(weights) >= 0, "Pauli weights")
    for k in LABELS:
        eig = sum(weights[j]*chi(j, k) for j in LABELS)
        check(eig == (1 if k == 0 else 1-lam), "replacement map mismatch")
    return lam


def log_bounds(t):
    """Natural logarithm for 1 <= t <= 2 using a positive atanh series."""
    check(1 <= t <= 2, "log argument")
    z = (t-1)/(t+1)
    val, power = F(0), z
    for j in range(24):
        val += 2*power/(2*j+1)
        power *= z*z
    return val, val + 2*power/(49*(1-z*z))


def hashing_interval(p):
    # Compute 1 + sum_i w_i log2(w_i), bounding the series remainder.
    ln2_lo, ln2_hi = log_bounds(F(2))
    lo = hi = F(1)
    for w in (1-p, p/3, p/3, p/3):
        shift = 0
        while w*2**shift < 1:
            shift += 1
        a, b = log_bounds(w*2**shift)
        lo += w*(a/ln2_hi-shift)
        hi += w*(b/ln2_lo-shift)
    scale = 10**12
    n = lo*scale // 1
    check(n < lo*scale <= hi*scale < n+1, "hashing enclosure")
    return f"(0.{n:012d}, 0.{n+1:012d})"


def canonical(index):
    # Correia, Appendix A. Pair exchange, simultaneous reversal and
    # simultaneous permutation of the nonzero Pauli labels.
    k, a, b, c, d = index
    pairs = ((a,b,c,d), (c,d,a,b), (b,a,d,c), (d,c,b,a))
    return min(tuple(perm[j] for j in (k, *row))
               for perm in PERMS for row in pairs)


PERMS = [(0, *p) for p in permutations((1, 2, 3))]
REPS = {ix: canonical(ix) for ix in INDICES}
SORTED = sorted(set(REPS.values()))


def certificate(x):
    # Correia, Sections 4.1-4.3, Eq. (4.1) in the J coordinates.
    N = 1 + 3*x*x
    v, u = (1, x, x, x), (-3*x, 1, 1, 1)
    r, s, C = F(-71, 500), F(1, 10), F(9824285426, 10**10)
    J = [[v[i] if j == 0 else -x if i == 0 else int(i == j)
          for j in LABELS] for i in LABELS]
    w = [[s*(i == j) + (1-s)*v[i]*v[j]/N + (r-s)*u[i]*u[j]/(3*N)
          for j in LABELS] for i in LABELS]
    W = [[sum(w[i][t]*J[t][a] for t in LABELS) for a in LABELS] for i in LABELS]
    D = {(k,a,b): sum(chi(k,i)*J[i][a]*J[i][b] for i in LABELS)
         for k,a,b in product(LABELS, repeat=3)}
    K, M = {}, {}
    for ix in INDICES:
        k,a,b,c,d = ix
        K[ix] = sum(N*W[i][a]*W[i^k][b]*W[i][c]*W[i^k][d]/(v[i]*v[i^k])
                    for i in LABELS)
        M[ix] = (1 if k == 0 else C)*D[k,a,b]*D[k,c,d]
    H = [K]
    check(len(SEEDS) == 11 and len(SORTED) == 67, "orbit count")
    for seed in SEEDS:
        check(len(seed) == len(SORTED), "seed count")
        orbit = {key: F(z, 10**10) for key, z in zip(SORTED, seed)}
        H.append({ix: orbit[REPS[ix]] for ix in INDICES})
    H.append(M)

    # Appendix A, steps 1-3. Step 1 reads only from a temporary copy.
    for j in (10, 11):
        G = H[j].copy()
        for k in (LABELS if j == 11 else [0]):
            G[k,0,0,0,0] = M[k,0,0,0,0]
        for ix in INDICES:
            k,a,b,c,d = ix
            f = F(1)
            if a*b == 0:
                f *= D[k,a,b]/D[k,0,0]
                a = b = 0
            if c*d == 0:
                f *= D[k,c,d]/D[k,0,0]
                c = d = 0
            H[j][ix] = f*G[k,a,b,c,d]

    def copy_marked(i, src, dst):
        for ix in INDICES:
            k,a,b,c,d = ix
            marks = {"R": k == 0 and (a+b == 0 or c+d == 0),
                     "T": a+c == 0 or b+d == 0,
                     "P": a+d == 0 or b+c == 0}
            if marks[OPS[i]]:
                H[dst][ix] = H[src][ix]

    for i in range(11, 0, -1):
        copy_marked(i, i+1, i)
    for i in range(11):
        copy_marked(i, i, i+1)
    return H


def psd_rank(matrix):
    """Symmetric elimination over integers, with exact kernel tests."""
    check(all(list(col) == row for col, row in zip(zip(*matrix), matrix)), "symmetry")
    scale = lcm(*(x.denominator for row in matrix for x in row))
    A = [[x.numerator*(scale//x.denominator) for x in row] for row in matrix]
    rank = 0
    while A:
        pivot, *b = A[0]
        check(pivot >= 0, "negative pivot")
        if pivot == 0:
            check(not any(b), "nonzero row at zero diagonal")
            A = [row[1:] for row in A[1:]]
        else:
            rank += 1
            A = [[pivot*x-y*z for x,z in zip(row[1:], b)]
                 for row,y in zip(A[1:], b)]
            divisor = gcd(*(x for row in A for x in row))
            if divisor > 1:
                A = [[x//divisor for x in row] for row in A]
    return rank


def ranks(x):
    H = certificate(x)
    counts = Counter()
    for i, op in enumerate(OPS):
        for sign in (-1, 1):
            blocks = [[[F(0)]*16 for _ in range(16)] for _ in LABELS]
            for ix in INDICES:
                k,a,b,c,d = ix
                val = H[i+1][ix] + sign*H[i][ix]
                if op == "R":
                    blocks[k][4*a+b][4*c+d] = val
                elif op == "T":
                    for ell in LABELS:
                        blocks[ell][4*a+c][4*b+d] += chi(ell,k)*val
                else:
                    for ell in LABELS:
                        sigma = 1 if k == 0 else -chi(ell,k)
                        blocks[ell][4*a+d][4*b+c] += sigma*val
            counts.update(psd_rank(block) for block in blocks)
    check(counts == {9: 1, 10: 7, 15: 35, 16: 53}, "rank census")
    return dict(sorted(counts.items()))


def main():
    print("PC-248 | Exact low-noise interval | Total nonidentity Pauli error")
    left, right = F("0.04317166"), F("0.04317167")
    check(haar_residual(left)[1] < 0 < haar_residual(right)[0], "Haar signs")
    print("Mao and Fang v2, Eq. (113) signs (-,+) at (0.04317166, 0.04317167)")
    b = F(111, 2500)
    bhalerao_checks(b)
    q = F(22968867, 422968867)
    check(channel_check(q) == F(30625156, 422968867), "Correia replacement parameter")
    for x in [F(2767, 20000), F(864691, 6250000)]:
        endpoint = 3*x*x/(1+3*x*x)
        if x == F(2767, 20000):
            check(endpoint == q and F("0.054303918779") < q < F("0.054303918780"), "Theorem 1")
        else:
            check(F("0.05430433452038") < endpoint < F("0.05430433452039"), "Section 4.3")
            check(F("4.15e-7") < endpoint-q < F("4.16e-7"), "slack")
        print(f"Correia x = {x}, total error = {endpoint}")
        counts = ranks(x)
        print(f"  {sum(counts.values())}/96 PSD blocks, rank counts {counts}")
    check(right < F(11,250) < b < F(1,20) < q < F(1,4), "strict comparison")
    for p in (F(11,250), b, F(1,20)):
        print(f"p = {p}, each Pauli = {p/3}, replacement = {channel_check(p)}")
        print(f"  Hashing rate in {hashing_interval(p)} qubits/use")
    print("PASS | Preprint intervals extend beyond the recorded Haar endpoint.")
    print("Scope: finite certificate and arithmetic only. No positivity threshold inferred.")


# Numerical certificate data from T. Correia, Zenodo 25260795, Appendix A,
# pp. 12-14, arrays H1-H11. Each integer represents a multiple of 10^-10.
SEEDS = (
    (  # H1
        11181416403, 0, 2526168182, 251173983, 145648838, 39906621, -47702376, -49038514,
        -71440954, -49734377, -41446109, -53079000, -73458844, 2000623686, 180419910, 1953662863,
        172563719, 203228296, 184339307, 140268696, 146442686, 3330683623, -2846060, -913973870,
        630761946, 40961020, -507823073, -1003553723, 166748089, -66317132, -130689180, -143836564,
        43584545, 142007627, 61684046, 253025693, 316375636, 570669345, 464927128, -30938827,
        46331349, 143870, 101858191, 49362858, 138417758, 133547185, 104784307, 43961817,
        147203812, 76733775, 140470557, 44430338, 143425347, 172817276, 67782231, 23143021,
        3756217, 143145763, 227418070, 5970472, 244164979, 96208278, 340767010, 327695947,
        263267248, 532997445, 488303423,
    ),
    (  # H2
        11181416403, 0, 2526168182, 251173983, 294294938, 188522248, -15461966, 127248375,
        66874138, -17493965, 96868671, 123198829, 64842027, 2948888613, 553225834, 2101257940,
        96317712, 1721176335, 120224121, 708838060, -103716676, 3330708139, -2735422, -914028834,
        630767875, 40952535, -507848707, -1003600765, 1565494382, -761193172, 323407905, -94471731,
        -3610456, -83580421, -33714198, 38309510, -77411540, 915904805, 810136119, -55463311,
        69783866, 23582853, 213926666, 96749016, 245086973, 329172506, 216852781, 91361985,
        342839266, 183403389, 1465614156, 342108222, -476865787, -586132085, 1320326968, -23289458,
        -214717146, 413330778, -176034656, 689836164, 405554963, 180158898, 1544146454, 885997448,
        703891894, 1944262904, 1151701812,
    ),
    (  # H3
        11181416403, 0, 6247646101, 1354611449, 294294938, 188522248, 35144096, 115930997,
        104530988, -5138648, 37733896, 60472426, -25509372, 4455388262, 1026558348, 3553232139,
        -10570682, 1464109812, -195848575, 1198810097, -2768640, 3330708139, -2735422, -914028834,
        1723185249, -120517059, -1963359953, -2731923386, 1565494382, -761193172, -6417468, -290563713,
        -22012408, -25547906, -226297711, 44605192, -37946275, 915904805, 810136119, -341500716,
        14813469, -46034888, 204994322, -1819781, 354251151, 614900281, 240574230, 126429418,
        670907909, 421459620, 1049216005, -153261227, -811536154, -1113628164, 905346699, -642871197,
        -581557081, 50187470, -328287287, 737425179, 711548965, 128546764, 1338012640, 1494645431,
        1188296022, 2892743255, 1992021978,
    ),
    (  # H4
        11181416403, 0, 6573668306, 1510116515, 153042075, 216952311, 35144096, 38253508,
        36749549, -5138648, 433827, -15567028, -84664277, 4676325893, 1050992955, 3753534105,
        -48940808, 1379667164, -104500342, 1172918414, 77672449, 3330708139, -2735422, -914028834,
        1458156434, -197562655, -1852422163, -2790366307, 1645904309, -868138265, -6417468, -214879240,
        46645388, -25547906, -156197767, 107583345, 53473175, 620503102, 684412036, -297854303,
        64226639, -18554124, 204994322, 66436749, 428165751, 686026841, 240574230, 186054693,
        740297223, 464996205, 893108601, -184330285, -792423408, -1211423198, 774262852, -599091769,
        -571079538, 38000344, -417880568, 641723367, 683635130, 106550239, 1220052577, 1473839100,
        1125969841, 2846555560, 1922435643,
    ),
    (  # H5
        11181416403, 0, 6573668306, 1510116515, 521999780, 32485723, -45240909, 103527646,
        50494230, 35053865, -1499700, -48204091, -96475453, 4714008534, 1058431903, 3734712089,
        -63825811, 1492427320, -210524216, 1084795800, 171393430, 3333515850, -14328612, -926630813,
        1458099653, -199920719, -1856748414, -2800823565, 1720348582, -827657438, 55759753, -196816980,
        44379506, 21187127, -114927484, 127876911, 130746506, 949999911, 480148615, -305305316,
        91397950, -10893195, 332823123, 46827955, 437162327, 670304798, 231564256, 196005232,
        821797652, 492487813, 1128271091, -283331354, -729363813, -1124499703, 987586469, -533326216,
        -531424995, -57534716, -426781390, 561896321, 696028336, 144181388, 1402953883, 1402982188,
        1174361799, 3109219705, 2129571440,
    ),
    (  # H6
        11181416403, 0, 6726926363, 1481224991, 521999780, 32485723, 45315744, 137839308,
        54003792, -56274442, -19668104, -42964005, -106078674, 4750345992, 1066510708, 3755158070,
        -60768858, 1475508026, -225659588, 1079076389, 161426816, 3333515850, -14328612, -926630813,
        1545053841, -185154197, -1914168025, -2676588878, 1720348582, -827657438, 80041507, -194511210,
        40897364, -26485378, -112552931, 124483705, 138716574, 949999911, 480148615, -307056209,
        76519793, -17229803, 212733743, 41703238, 418853261, 671939223, 293357286, 203975559,
        852470008, 495854133, 1099587803, -291055692, -717018010, -1121094813, 997671943, -521471322,
        -545185125, -52797319, -430035486, 552248372, 697695248, 153980785, 1399177351, 1397855821,
        1181547172, 3105945313, 2110652709,
    ),
    (  # H7
        11181416403, 0, 6775361205, 1501201332, 530986461, 68540233, 45315744, 85442004,
        8249049, -56274442, -316562, 5897189, -63349178, 4997885914, 927983101, 4341496377,
        185907263, 1308633422, -272536865, 1261369098, -61652546, 3333515850, -14328612, -926630813,
        1520226661, -207950556, -1934947300, -2723080506, 1687783269, -860894188, 80041507, -142114203,
        86652255, -26485378, -138097165, 92325314, 65982112, 913385674, 470608143, -349724876,
        40465374, -29954092, 212733743, 87458142, 471250380, 717693989, 293357286, 161246220,
        796993672, 483117575, 852085870, -152533413, -894300963, -1199194454, 755532578, -643174626,
        -727475897, 85724782, -206954308, 775329714, 535301294, 116572161, 1151675071, 1536378308,
        1283554854, 2584514174, 1928362563,
    ),
    (  # H8
        11181416403, 0, 6775361205, 1501201332, 714545799, -23227181, 173615647, 78392856,
        47082748, -120424394, -63711388, 9421761, -38788048, 4998242700, 928532115, 4341334301,
        184805147, 1729706532, -501455642, 848084413, 163386331, 3334907735, 0, -940776105,
        1527197113, -214526049, -1955348957, -2695409350, 2067559956, -1125445764, 3058386, -77733934,
        45453855, -59623933, -226802814, -104646398, 335594483, 1265916847, 528629810, -417501873,
        48440743, 70092920, 194059839, 159510717, 623906564, 447374124, 488060517, 245356802,
        515158427, 735748779, 1727694792, -603401385, -727416326, -914608444, 1412043938, -816574235,
        -82240408, -273405298, -406429983, 603297422, 337634884, 390703356, 2387013070, 845819345,
        1504977812, 3481113390, 2824409482,
    ),
    (  # H9
        11181416403, 0, 7209280266, 1317953550, 714545799, -23227181, 0, 27827718,
        20001983, 0, 17583711, 116623627, -169610984, 5182083287, 846672326, 4653324210,
        222360225, 1731023208, -422122827, 811108411, 26529955, 3334907735, 0, -940776105,
        1727179205, -264521676, -2255263179, -2429194407, 2067559956, -1125445764, 0, -111129810,
        31274941, 0, -298335352, -157004799, 494677877, 1265916847, 528629810, -379288964,
        155081987, -35355362, 265392553, 132910815, 665887338, 488598597, 265392553, 322547869,
        398754340, 669324287, 1574777023, -540699885, -842574778, -769341724, 1341673606, -809069831,
        -211320813, -141832057, -330384800, 574109017, 294256747, 306229249, 2371615001, 733356098,
        1451285252, 3620501784, 3091767831,
    ),
    (  # H10
        11181416403, 0, 9706132754, 405110127, 0, 0, 0, 0,
        0, 0, 0, 0, 0, 8845624430, 254313441, 8504746930,
        259042083, 300401933, -140187587, 635343964, -140983591, 3334907735, 0, 0,
        2017307875, -503334662, -3022566222, -1287125317, 0, 0, 0, 0,
        0, 0, 0, 0, 0, 0, 0, 0,
        0, 0, 0, 0, 0, 0, 0, 0,
        0, 0, 785431532, -391091030, -1902334622, -1442561830, 120020339, -321011704,
        -412407049, 434994035, -31238531, 363930200, -35884048, 434112547, 2434801402, 1375232195,
        2769640270, -19349914, -360331716,
    ),
    (  # H11
        11181416403, 0, 9706132754, 405110127, 0, 0, 0, 0,
        0, 0, 0, 0, 0, 8845653112, 254312091, 8504746723,
        259042896, 635380225, -140982642, 300395470, -140190237, 9451796880, 0, 0,
        8893910761, 173127024, -8547655688, -97603506, 0, 0, 0, 0,
        0, 0, 0, 0, 0, 0, 0, 0,
        0, 0, 0, 0, 0, 0, 0, 0,
        0, 0, 8855372705, 200788474, -8117625029, 65348766, 623533125, -152832239,
        -263343625, -176893091, 17419163, 177687157, 12772914, -176012760, 8100014063, -35231140,
        7765144697, 626259441, 285251657,
    ),
)

if __name__ == "__main__":
    main()

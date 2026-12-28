#!/usr/bin/env python3
"""Verifier for the proposal "Can LOCC verify every W state as fast as the separable limit?"

Python standard library only.  One thread.  All pass/fail decisions use exact integers and
fractions, or bounds rounded in the safe direction.  Exit code 0 means that every check holds and
every negative control is rejected.

    python3 -I verify_proposal.py                    run all checks
    python3 -I verify_proposal.py --candidate FILE   certify the gap of a JSON protocol
    python3 -I verify_proposal.py --show N           print the built-in protocol for N qubits

Notation: s = sqrt(2n/(n-1)), beta = 1/(1+s), conjectured optimal gap nu* = 1 - beta = s/(1+s).

Protocol format.  A protocol is a finite LOCC tree with real measurements.
  * With probability mix/2^bits: measure Z on all qubits, pass if there is exactly one "1".
  * Otherwise run the tree.  An angle is the integer t = 2^bits * tan(angle/2), so that its cosine
    and sine are rational and every measurement is complete exactly.
  * Weak rounds: party weak[k] applies the two-outcome measurement with Kraus operators
    M0 = diag(cos a, cos b) R(r),  M1 = diag(sin a, sin b) R(r),  R(r) = [[cos r, sin r],
    [-sin r, cos r]].  Each node stores the three integers for (a, b, r).
  * Final rounds: parties final[0..n-2] apply rank-one projective measurements.  The last party
    then passes exactly the conditional state of the target.
  * Integers are stored round by round, node by node, in binary-tree order.
"""
import json
import random
import sys
from fractions import Fraction as F
from itertools import combinations
from math import comb, isqrt

TREES = {
    3: dict(n=3, weak=[0, 1], final=[2, 0, 1], bits=26, mix=8990816, tau=[
        -67108875, 67108874, 68050374, 70091690, -65298031, 12305888, 67112387, 119036082, -3419,
        59894366, 177317092, -1317257827034, 27797413, 197125589, -86895381, -33104965, -23946568,
        68043440, -14065670, 28345908, -27251977,
    ]),
    4: dict(n=4, weak=[0, 1, 2, 0], final=[3, 1, 2, 0], bits=26, mix=696941, tau=[
        -174352825, -67097718, 67123916, 54, -67108864, -67123916, 67, 67108955, -30052806,
        -354708, 67331605, 8604613, 67108864, 900, 598484136482, 67109585, -67109766, 1672899781,
        -26447240498396272, 115861441, 30047763, -66352689, 67873620, 1362504042, -269497988,
        16711295, 297567257, -34865247, -34864511, 61988527, 39675772, -33946157, 1920211479,
        -8165626, 18248528, 344985303, 614823596598, 891601223066, 232518014, -276427115,
        -72838677, -45741326, -61803889, -12903459, -2664, 249160979, 9175429, 118905831,
        -118816024, -277146138, -50851405, -67123382, -7606, 43860888, -26767211, 175941760,
        224440599, -40614772, 170028795, 1813, -24622604, -41277864, 97727495, 69498483, 176221895,
        1013291307, -15835943, -48554420, -9102324, 11019479, 79851248, 388162133, -67051788,
        488751332, 31082226, -13111851, -3870702, 9974290, -1047654140, 61793452, -8631949,
        -72547086, -600386956873945, -9204679, 1580367, -12016660750, 67109790, -371877994,
        78641628, 104193966, 1944888222, -35763347, 40636515, 54129412, 50265512, 148217986,
        290613445, -238594372, -52238946, -195831055, -143858191, -69532966, -547338392, 145615593,
        71866277, -45230909, 1137683, 173710345, -85694339, -58583418, -2064801, -59311120,
        97172627, -100240190, -65056509, -7931, -82712184, -12295748, -586755638, 77441, -13540324,
        96270120, 393132, -46776397, 2510573228, -131211442, -99778394, 352206079, 136610162,
        204970282, 61596095, -32037985, -72175892, 12937008, -348109670, 61931069, 402138324,
        -38854799, -13306330, 116531827, 954245, -98613130, 45603887, -78413681, -9269613,
        48168355, -11024461, 1654940553, -72785810, -36078752, -336440234, 9401785, -34726834,
        35231866, 48902165, -24128700, -64005289,
    ]),
    5: dict(n=5, weak=[0, 1, 2, 3, 0, 1], final=[4, 1, 2, 3, 0], bits=18, mix=0, tau=[
        -514921, -4722, -273818, 262121, 262142, 732589, -262138, 262143, 435094, -250343, -187268,
        -99216, 2, -262144, -569376, -430536, -256948, 225735, -262144, -262144, -268716, -290761,
        518297, 383696, 4286, 31067, -56946, -262159, 0, 539632, -262081, 35856745574, -605673,
        -1201165, -84257, 511869, -4386833, 549729, 103700, -28875, -28839, 242496, 262143,
        -44992955759, -251009, -417548, 32122, -301834, -397131, 149187, -855457, -50882, 1256854,
        647098, 168203, -889920, 113500, -262397, 262353, 5516258, -191385, -3908, -284494, 262146,
        262144, 1056499, -68420, -192916, 5366, 167773, 214323, 12421053, 609968, 769088, -75968,
        3094253, 6261818, -4290112, -100101, 130995, -85585, 34066, 211076, 843857, -3224014,
        -353710, 88097, 0, -58732795690, -914323, 157611, -436391, 156055, 359282, 1953442, 79632,
        -433101, -110299, -262642, 1676302, 120571, 27021, 50715, -542083, -982838, 389081, 253984,
        335722, 998210, -456743, 1632, -29142, 18336, -435000, -119190, 1052509, 85200, 363824,
        72344, -4968354, -180187, -1821600980, -399485, 192940725, -253356, -6015748, 5, 12,
        -10839, 65502, -369903, 63156, 262397, -33726762985, -2712198, 483786, -262033, 230288,
        918532, 262148, -869375, 293478, 353290, 609248, -62341, 167401, 230622908, 55974, -279149,
        -2504897, -128872, 449300, -856125, 1412498, 27895, 28724, -47893, -2909113, -1087691,
        27892342, -51, -2990632, -182056, 634285, -940674, -260942, -1483890, -3383, 268762,
        387563, 121549, -680573, 120553, -168633, -328597, 943566, 244975, -2, -47, 55804, 116761,
        72248, -219229, -785313, 90597, 345115, 234953, 444042, -60207, -220446, 56041, -148995,
        -8979922, -993802, 766392, -126252, -282545, 37478, -143138, 205526, -31185020, 218838,
        91008, 2300169, 1025216, -669216, -721617, -353177, -1331321, 139217, -83098, 279467,
        -130510, 2595190, 164202, -3168, 1293830, 497447, -738942, -5965, 647577, -194117, 2301551,
        15418707, 186204, 131931, 265791, 336331, -5297942, -811835, 168844, -499894, -12669,
        -180818, -109868, -753232, 155612, -156693, -60761, 118736, -499245, -697659, 829845, 4760,
        -391949, -12055923, -296404, 9729, 33863, -55881, -849493, 578686, 1467786, 756290,
        -122453, 117087, -146358, 212325, 841483, -222733, 1358312, 41576151, -271252, 2171125,
        312366, -304795, -721889, -202734, 397796, 69393855, 403877, -173274, 2805999, 135398,
        -479113, -53461, -9033049, -200178, 650328, -71189, -190061, -572250, 746385, 644859,
        -297498, 1394918, 122557, -371357, 509336, -124177, -324423, 456800, 190323, 509204,
        100856, -3640, -2276895, 96638, -616230, 6549020, 1288083, -83060, 1226770, 2729477,
        -3116864, 714993205, 452851, 9664324, -702146012, -70416, 1020129, 320752, 28424,
        -10867696, 895609, -1053143, -62818, 1215397, 57211, -6079668, 39143, -97068, -152794,
        -589219, -185023, 348498, 35265, 185228, 578347, -69164, -400999, 829669, -425058, 14342,
        83376, 369036, 127041, 152375, 59160, -404617, -463, 80642, 536307, 639644, -96311, 40895,
        -335207, -321208, -112746, 870576, 165062, 125399, -148801, 57164, 988745, 10946642,
        -331391, -61258, 100169, -483078, 90404, -701509, 4177328, 6671609, 237896, 3044, 473383,
        -379366, -124631, 156190, 123794, 1741399, 27368, 151304, -372546, 144451, -2141072,
        -215995, 238232, 2001227, 19399, -41805, -24763, 193550, 19275, -753196, -9318, -316998,
        26647763, -210857, -97073, -112889, -161598, -115219, -9040598, -568035, -435997, -2330035,
        -1700511, -43184, -319853, 283950, 167478, -69733, -558745, 1567368, -309957, -404896,
        -500302, 881448, 395772, 17404, -82621, -255813, -108765, 116132, -98910, 126492, -259545,
        -2906852, 734603, -240071, 197003, 261520, 167796, 2246466, 815210, -602358, -104532,
        85349, -308383, -287013, -378920, -364407, 160850, -401623, -569946, -647734, 316007,
        -202741, 141071, -1294496, -64166, 696353, 141089, -1182181, -1576442, -43484, 392444,
        -73223, -804836, 433452, -828950, -272689, 66099, 176170, -832228, 41909, 573770, 299091,
        -38362, -258839, -7240, 176801, 509681, -1977648, 146633, -223455, -137662, -153912,
        -404876, -223010, -47801, -750518, 24716, 68995, 132429, -249451, -376638, -480578, 509907,
        -268126, 3621624, 149167, 354526, 186195, 262379, 651154, 513121, 50815, 433313, -99995715,
        -147920, -97855, -128463, 73682, 166897, 423406, 22605623, 40708, 260604, -91156, -283683,
        -63486, -315343, -7491952, 462337, 360649, 1143159, -61999, -683790, 462239, -1005378,
        -477228, -1786118, 60301, 107524, -51867, 209591, -2572317, 407820, 50282, -70132, -86880,
        5370432, -352012, -232816, -211871, 21895, 26490, -76453, -377596, -1574949, -69739,
        217357, -56302696, 1371540, 55361, -242016, -539714, -15671624, 337101, 724204, 113496,
        -136403, -5396, 51854, -234373, 296578, -334566, -493830, -44024, -590216, -531642, 126969,
        156049, 356024, 1434454, -525897, -200573, -192324, 526671, 392298, -265336, -1294795,
        -83124, 345384, 95921, 793319, -156553, -7171402, 427498, -288857, -809091, -324161,
        137759, 103812, 518169, -1879884, -471076, 146669, -201428, 565457, 59228, -141195,
        -837886, -548954, -4072776, 312780, 15203188, -125331, 636887, -58070, 3026571, -516089,
        -316045, -105251, -1425341, 825681, -7848260, -770622, -1759392, -175457, -398703, 371030,
        184029, 8974, 161565, 184321, -59726, 474943, -16534412, -18665618, 175843, -68479,
        -323028, -1476619, -185089, -250075, 288062, -178390, -59198, -418497, 10493, -13629,
        -244721, -95632, -91421, 118655, -1040279, 58749, 218926, 277036, -347392, 73063, -163959,
        -29882, 126924, 181741, 284797, 508397, 210721, 372017, -48741, 1027379, -475749, -159221,
        -1100090, -405017, 27801, 119983, -893329, 1679082, -648629, -415188, 53638, -97161, 82103,
        18108, -505916, 607597, 1618200, -129750376, 43441, 300231, -42284, -438942, 300035,
        -838089, 409852, 49850, 1187029, -562333, -440016, 816130, 176402, 513002, 74971, 383489,
        1469428, -255248, -38045, -20540, 184654, 46743, -153830, -40491, -1832181, -351892,
        233974, -709557, 166223, -753242, 78348, 196085, 254853, 160383, -29969, -1770578,
        -1071927, 55329, 505303, -303577, -86720, -52621, -856027, -760861, 409117, -840321, 73115,
        -2717959, -957550, 62111, -63716, 68689, -255415, 277023, 496764, -708580, -702390,
        2122239, -491308, 672817, -438909, -9133705, -13794263, -803016, -171046, 767053, -434098,
        -1659264, -566022, -797109, -219154, -1645033, 237827, 287756, -160795, -353268, -1869716,
        -33182, 1540120, 300473, -163146, -350803, 260338, -787008, -28235, 3697, -477184, 68321,
        312433, -72862, 227306, -60151, -68586, -139749, 55074, 1131702, -140582, -469510, -106652,
        23329, -149601, -187794, 156585, 97353, -225126, -150369, 42238, -52292, 981663, 116797,
        -97373, 2233152, 907906, -33051, -396217, -127991, 1352549, 653477, -239670, 4633795,
        -274840, -521213, -2410786, -118031, 201680, 671937, 182142, -415659, -7896266, -211007,
        -141384, 113204, 272225, -35854, -45108, -67085, 118263, 295382, -158432, 527862, -404175,
        346728, -217308, -124351, 2581386, 126854, -28391, 131510, -329002, 109423, 58676, -102679,
        -452839, 495663, 1887358, 23373087, 1813223, -108931, 106119, 174210, 147272, 189857,
        -107724, 834257, -294365, 486163, 1037908, 310031, -2555, 238029, 2108650, 24045, -1271192,
        -192973, -269887, -284054, -23376, -634058, -24112877, 12490758, 2595614, 249336, -335384,
        -416001, -17013630622, -589361, 4455392, -7983, 4737966, 273074, 182286, 152627, -367682,
        245303, -506505, 234726, 588717, -257049, -229308, -1821109, 562453, 546923, -189826,
        935383, -413153, 54310, 909101, 244528, -107960, -154659, -233680, -81584, 261300, -151580,
        -54354, 339163, 135238, -375365, -60524, 130217, -441531, -145395, -175221, -415704, -1975,
        -803652, 148575, 134269, 3884874, 104649, 83973, -121221, -364626, 469770, 329971,
        -1306729, 284698, 80813, 113083, -116062, -382054, -5892, -772320, 50331, -240033, 201334,
        57069, 206446, -819858, -393915, -44708, -260191, -560795, 458544, 304026, 44703, 695451,
        -2229308, 576621, -254304, -206234, -542991, -320975, -68922, -76109, 612636, 12842,
        -580101, 327112, 204594, -34869, -102642, 1088, 16513, -626419, 88174, 292043, 161822,
        -581858, -72115, 119838, 560045, 122021, -170017, 40600, 91964, 175867, 109106, 464090,
        48428, 4171246, 64081, 1277481, -620066, -277611, -109363, 88047, -165680, -153152, 334833,
        -15797348, -305578, 229298, 716257, 295195, 24349, -327544, 93275, -658304, 915555, 269484,
        2721616, -65264, 38965, 38941, -204241, 309518, -219087, 105139, 545196, 210899, -109768,
        210316, -42223, 400374, -1018953, -101625, 183815, -142016, -917084, 34653, -23664,
        -8549484, 65320, 143955, -2819241, -1867497, 79444, -16729052, -173382, -3125677, 895737,
        408716, -325903, 150440, 1652711, -5496216, -155923, -598154, -157873, -111200, 202236,
        -114062, -622650, 92428, -229920, 300576, 487721, -113851, 7954, -528825, -1332360,
        -338877, 178128, 240544, -405250, 79882, -123701, 106530, -10373, 375745, 143486, 457408,
        -671932, 175845, -377489, -111713, 799719, 764707, -195128, -505299, -951207, 14031682,
        -281040, -147876, -170206, 9919535, -160797, 386593, -193699, -403644, 770806, -320448,
        71011, 57673, 11897, -121569, 113079, 259115, -6992033, 98624, 129646, 84140, 60686,
        898176, 11669883, 147496, 1177079, 149455, -1093166, 180953, 485740, 23196, -3617167,
        -849333, 199223, -100048, 258949, -18470, 133645, 695552, 18513, -195873, -273550,
        -22195231, 170473, -144143, -1000398, 239332, 24028, 389835, -386705, -100234, 126619,
        -18193, 163276, 45824, 97122771, -617780, -246244, 372059, -1492671, 4515529, 81323,
        -220427, -728075, -565647, -146505, -211739, -169205, 228919, -165233, 268426, -140560,
        96977, 118359, -318952, 167663, 880751, 854710, 153174, -393572, 648986, 71480, -251113,
        2017613, 857363, 51328, -211793, 402907, -177803, 33537, -153325, 28086, -587593, 12641,
        -208433, -127122, 94952, 626343, 18104, 211273, -15664, 404776, 270749, -159100,
    ]),
}
PREC = 220                     # bits kept when leaf contributions are rounded upwards
RESULTS = []
SLACK = {3: F(1, 10 ** 7), 4: F(1, 10 ** 7), 5: F(1, 1000)}   # claimed distance to nu*


def check(name, ok, control=False):
    RESULTS.append((control, bool(ok)))
    tag = "CONTROL REJECTED" if control and ok else "PASS" if ok else "FAIL"
    print(f"  [{tag}] {name}")


# ---------------------------------------------------------------- exact helpers

def s2(n):
    return F(2 * n, n - 1)


def beats_limit(lam, n):
    """True if lam < 1/(1+s), decided exactly from (1/lam - 1)^2 > s^2."""
    return lam <= 0 or (lam < 1 and (1 / lam - 1) ** 2 > s2(n))


def dec(x, digits=10, up=False):
    """Decimal string of a positive rational, rounded down (or up)."""
    q = 10 ** digits
    v = x.numerator * q // x.denominator
    if up and F(v, q) != x:
        v += 1
    return f"{v // q}.{v % q:0{digits}d}"


def limit_dec(n, digits=10):
    """nu* = s/(1+s) = (s^2 - s)/(s^2 - 1), rounded down."""
    sc = 10 ** (digits + 20)
    v = s2(n)
    root = F(isqrt(v.numerator * sc * sc // v.denominator) + 1, sc)   # upper bound on s
    return dec((v - root) / (v - 1), digits)


def cs(t, bits):
    q = 1 << bits
    d = q * q + t * t
    return F(q * q - t * t, d), F(2 * t * q, d)


def mm(a, b):
    return tuple(tuple(sum(a[i][k] * b[k][j] for k in range(2)) for j in range(2)) for i in range(2))


def gram(k):
    return tuple(tuple(sum(k[m][i] * k[m][j] for m in range(2)) for j in range(2)) for i in range(2))


ID = ((F(1), F(0)), (F(0), F(1)))


class Sectors:
    """Projections onto the irreducible sectors (k, j) of permutations x common phase rotations.

    k is the number of ones, j = 0..min(k, n-k).  The dimension of (k, j) is C(n,j) - C(n,j-1).
    The projectors are polynomials in the Johnson-graph adjacency matrix, so they are rational."""

    def __init__(self, n):
        self.n = n
        self.data = {}
        for k in range(n + 1):
            base = [frozenset(c) for c in combinations(range(n), k)]
            m = min(k, n - k)
            theta = [(k - j) * (n - k - j) - j for j in range(m + 1)]
            nb = [[b for b, y in enumerate(base) if len(x & y) == k - 1] for x in base]
            self.data[k] = (base, theta, nb)

    def dim(self, j):
        return comb(self.n, j) - (comb(self.n, j - 1) if j else 0)

    def weights(self, vecs):
        """<v|P_kj|v>/dim for the real product vector v = tensor of vecs."""
        out = {}
        for k, (base, theta, nb) in self.data.items():
            v = []
            for x in base:
                p = F(1)
                for i in range(self.n):
                    p *= vecs[i][1 if i in x else 0]
                v.append(p)
            for j, th in enumerate(theta):
                w = v
                for i, ti in enumerate(theta):
                    if i != j:
                        w = [(sum(w[b] for b in nb[a]) - ti * w[a]) / (th - ti) for a in range(len(w))]
                out[k, j] = sum(a * b for a, b in zip(v, w)) / self.dim(j)
        return out


def ceil_fix(x):
    return -((-x.numerator << PREC) // x.denominator)


def run_tree(t, spoil_last=False):
    """Certified upper bound on the second eigenvalue of the symmetrized pass operator.

    Returns (lambda2_upper, completeness_ok, passes_target_exactly)."""
    n, bits, tau = t["n"], t["bits"], list(t["tau"])
    weak, fin = t["weak"], t["final"]
    need = sum(3 * 2 ** k for k in range(len(weak))) + sum(2 ** (len(weak) + j) for j in range(n - 1))
    if (n < 2 or sorted(fin) != list(range(n)) or any(p not in range(n) for p in weak)
            or len(tau) != need or not 0 <= t["mix"] < 1 << bits):
        raise ValueError("malformed protocol")
    complete = True
    nodes = [[ID] * n]
    o = 0
    for p in weak:
        new = []
        for K in nodes:
            (ca, sa), (cb, sb), (cr, sr) = (cs(tau[o + i], bits) for i in range(3))
            o += 3
            R = ((cr, sr), (-sr, cr))
            M0 = mm(((ca, F(0)), (F(0), cb)), R)
            M1 = mm(((sa, F(0)), (F(0), sb)), R)
            g0, g1 = gram(M0), gram(M1)
            complete &= all(g0[i][j] + g1[i][j] == ID[i][j] for i in range(2) for j in range(2))
            for M in (M0, M1):
                L = list(K)
                L[p] = mm(M, K[p])
                new.append(L)
        nodes = new
    leaves = [(K, {}) for K in nodes]
    for p in fin[:-1]:
        new = []
        for K, vec in leaves:
            c, s = cs(tau[o], bits)
            o += 1
            complete &= c * c + s * s == 1
            for row in ((c, s), (-s, c)):
                a = tuple(row[0] * K[p][0][j] + row[1] * K[p][1][j] for j in range(2))
                new.append((K, {**vec, p: a}))
        leaves = new
    r = fin[-1]
    others = [q for q in range(n) if q != r]
    sec = Sectors(n)
    tot = {}
    target = F(0)
    for K, vec in leaves:
        g = gram(K[r])
        zeros = F(1)
        for q in others:
            zeros *= vec[q][0]
        ones = F(0)
        for q in others:
            x = vec[q][1]
            for q2 in others:
                if q2 != q:
                    x *= vec[q2][0]
            ones += x
        psi = (ones, zeros)            # conditional state of the last party, times sqrt(n)
        gp = tuple(g[i][0] * psi[0] + g[i][1] * psi[1] for i in range(2))
        nn = psi[0] * gp[0] + psi[1] * gp[1]
        if nn == 0:
            continue                   # the target never gives this record: reject
        # The last effect is |gp><gp|/nn.  It obeys 0 <= effect <= g, so {effect, g-effect} is a
        # valid completion of the last party's measurement.
        rest = tuple(tuple(g[i][j] - gp[i] * gp[j] / nn for j in range(2)) for i in range(2))
        complete &= (rest[0][0] >= 0 and rest[1][1] >= 0
                     and rest[0][0] * rest[1][1] - rest[0][1] * rest[1][0] >= 0)
        if spoil_last:
            gp = (gp[0], -gp[1])
        vs = [vec[q] if q != r else gp for q in range(n)]
        w = sec.weights(vs)
        for key, x in w.items():
            tot[key] = tot.get(key, 0) + ceil_fix(x / nn)
        target += w[1, 0] / nn
    q = F(t["mix"], 1 << bits)
    mu = {k: (1 - q) * F(v, 1 << PREC) + (q if k == (1, 1) else 0) for k, v in tot.items() if k != (1, 0)}
    return max(mu.values()), complete, target == 1


# ---------------------------------------------------------------- checks

def part_bound():
    print("1. Upper bound nu <= s/(1+s) for every separable pass operator, all n")
    rng = random.Random(61)
    ok = tight = True
    for n in range(2, 9):
        for _ in range(150):
            z = [(F(rng.randint(-9, 9), rng.randint(1, 5)), F(rng.randint(-9, 9), rng.randint(1, 5)))
                 for _ in range(n)]
            S = (sum(a for a, _ in z), sum(b for _, b in z))
            P = sum(a * a + b * b for a, b in z)
            e = [F(0), F(0)]
            for (a, b), (c, d) in combinations(z, 2):
                e[0] += a * c - b * d
                e[1] += a * d + b * c
            E2 = e[0] ** 2 + e[1] ** 2
            C = (S[0] ** 2 + S[1] ** 2 - P) / 2
            ok &= C <= 0 or C * C <= E2
            # form >= 0  <=>  (s/2)(1 + 2 E2/(n(n-1))) >= C/(n-1)*... compared after squaring
            lhs = F(1, n - 1) * 2 * C
            rhs = 1 + F(2, n * (n - 1)) * E2          # times s/2
            tight &= lhs <= 0 or lhs * lhs <= s2(n) / 4 * rhs * rhs
    check("|sum z|^2 - sum |z|^2 <= 2|e2(z)| on 1,050 random complex rational vectors", ok)
    check("the witness is nonnegative on the same product vectors", tight)
    check("AM-GM discriminant is exactly zero, n = 2..200",
          all(F(2, n - 1) ** 2 - 4 * (s2(n) / 4) * F(2, n * (n - 1)) == 0 for n in range(2, 201)))
    check("a separable pass operator reaches the bound: C(n,k)^2 <= C(n,2)^k, 2 <= k <= n <= 80",
          all(comb(n, k) ** 2 <= comb(n, 2) ** k for n in range(2, 81) for k in range(2, n + 1)))
    # n = 9 has rational s = 3/2: full rational evaluation of that operator
    n, s = 9, F(3, 2)
    b = 1 / (1 + s)
    x2 = F(1, 6)                                      # x^2, x^4 = 2/(n(n-1)) = 1/36
    check("n = 9 (s = 3/2, beta = 2/5): sector values beta, 1, beta, beta, then <= beta",
          x2 * x2 == F(2, n * (n - 1)) and b == F(2, 5) and b * n * x2 + b == 1
          and b * comb(n, 2) * x2 ** 2 == b and all(b * comb(n, k) * x2 ** k <= b for k in range(3, 10)))


def rank1(v):
    m = sum(a * a for a in v)
    return [[a * b / m for b in v] for a in v]


def kron(a, b):
    return [[x * y for x in ra for y in rb] for ra in a for rb in b]


def lin(*terms):
    d = len(terms[0][1])
    return [[sum(c * m[i][j] for c, m in terms) for j in range(d)] for i in range(d)]


def sector_values(op, n):
    """Sector averages of a real matrix (qubit 0 is the leftmost tensor factor)."""
    sec = Sectors(n)
    out = {}
    for k, (base, theta, nb) in sec.data.items():
        idx = [sum(1 << (n - 1 - i) for i in x) for x in base]
        m = len(base)
        for j, th in enumerate(theta):
            P = [[F(int(a == b)) for b in range(m)] for a in range(m)]
            for i, ti in enumerate(theta):
                if i != j:
                    P = [[(sum(P[c][b] for c in nb[a]) - ti * P[a][b]) / (th - ti) for b in range(m)]
                         for a in range(m)]
            out[k, j] = sum(P[a][b] * op[idx[b]][idx[a]] for a in range(m) for b in range(m)) / sec.dim(j)
    return out


def part_published():
    print("2. Published protocols, rebuilt in exact arithmetic")
    one, zero = F(1), F(0)
    Z0, Z1 = [[one, zero], [zero, zero]], [[zero, zero], [zero, one]]
    I2 = lin((1, Z0), (1, Z1))
    xp, xm = rank1((one, one)), rank1((one, -one))
    gp, gm = rank1((F(2), one)), rank1((F(2), -one))
    k3 = lambda a, b, c: kron(kron(a, b), c)
    P1 = lin((1, k3(Z0, Z0, Z1)), (1, k3(Z0, Z1, Z0)), (1, k3(Z1, Z0, Z0)))
    P2 = lin((1, k3(xp, xp, gp)), (1, k3(xm, xm, gm)), (1, k3(xp, xm, Z1)), (1, k3(xm, xp, Z1)))
    P3 = lin((1, k3(Z1, Z0, Z0)), (1, k3(Z0, xp, xp)), (1, k3(Z0, xm, xm)))
    om = lin((F(1, 8), P1), (F(5, 8), P2), (F(1, 4), P3))
    v = sector_values(om, 3)
    check("Li et al. 2021, n = 3: target value 1, every other sector exactly 3/8, gap 5/8",
          v.pop((1, 0)) == 1 and set(v.values()) == {F(3, 8)})
    check("5/8 is strictly below nu*(3), and nu*(3) is below the published bound (9-3*sqrt2)/7",
          not beats_limit(F(3, 8), 3) and beats_limit(F(3660, 10000), 3)
          and F(6340, 10000) < F(9, 7) - F(3, 7) * F(141422, 100000))
    h = lambda m: F(1, 2 ** m) * sum(F(comb(m, k), 1 + (m - 2 * k) ** 2) for k in range(m + 1))
    g = lambda n: (1 + (n - 2) * h(n - 1)) / (n + (n - 2) * h(n - 1))
    check("Li et al. 2021, general formula at n = 4 gives gap 3/8", g(4) == F(3, 8))
    # Cha-Lee: reject if exactly one party finds the tilted outcome b; n = 5 has a rational basis
    n = 5
    a, b = rank1((F(2), one)), rank1((one, F(-2)))
    R = None
    for i in range(n):
        m = [[one]]
        for q in range(n):
            m = kron(m, b if q == i else a)
        R = m if R is None else lin((1, R), (1, m))
    v = sector_values(R, n)
    c = F(4, 5) ** 3
    check("Cha-Lee 2026 (Zenodo), n = 5: rejection is 0 on the target, c_n on its sector, gap c/(1+c)",
          v[1, 0] == 0 and v[1, 1] == c and all(0 <= x <= 1 for x in v.values()))
    print(f"     gaps: Li et al. n=3 {dec(F(5, 8), 6)}, n=4 {dec(g(4), 6)}, n=5 {dec(g(5), 6)};"
          f" Cha-Lee n=4 {dec(F(9, 25), 6)}, n=5 {dec(c / (1 + c), 6)}")


def part_trees():
    print("3. New explicit LOCC protocols, certified in exact arithmetic")
    for n, t in TREES.items():
        lam, comp, tgt = run_tree(t)
        slack = SLACK[n]
        check(f"n = {n}: measurements complete, target always passes", comp and tgt)
        check(f"n = {n}: certified gap >= {dec(1 - lam)}  (limit nu* = {limit_dec(n)}), within {float(slack):.0e}",
              not beats_limit(lam, n) and beats_limit(lam - slack, n))


def part_controls():
    print("4. Negative controls")
    t3 = TREES[3]
    lam, _, _ = run_tree(t3)
    check("claim 'n = 3 protocol beats the separable limit'", not beats_limit(lam, 3), True)
    bad = dict(t3, tau=list(t3["tau"]))
    bad["tau"][-1] += 1 << (bad["bits"] - 1)
    check("claim 'one changed angle keeps the gap within 1e-6'",
          not beats_limit(run_tree(bad)[0] - F(1, 10 ** 6), 3), True)
    check("claim 'the last party may accept the sign-flipped state'", not run_tree(t3, True)[2], True)
    check("claim 'the tree alone, without the Z test, has the same gap'",
          not beats_limit(run_tree(dict(t3, mix=0))[0] - F(1, 10 ** 6), 3), True)
    # smaller witness constant: a0 = a4 = 0.99 s/2 fails at equal real amplitudes, n = 9, x^2 = 1/6
    n, s, x2 = 9, F(3, 2), F(1, 6)
    C = comb(n, 2) * x2
    val = F(99, 100) * s / 2 * (1 + F(2, n * (n - 1)) * C * C) - F(2, n - 1) * C
    check("claim 'the bound holds with a 1% smaller constant' (n = 9)", val < 0, True)
    # witness expectation for sector values (v0, target, v1, v2), n = 9; >= 0 if separable
    wit = lambda v0, tg, v1, v2: s / 2 * v0 + v1 + s / 2 * v2 - tg
    b = F(2, 5)
    check("witness is exactly 0 on the separable operator at beta = 2/5", wit(b, 1, b, b) == 0)
    check("claim 'the projector on W is a separable pass operator' (n = 9)", wit(0, 1, 0, 0) < 0, True)
    check("claim 'W + 0.39 (1 - W) is separable' (n = 9)", wit(*[F(39, 100), 1] + [F(39, 100)] * 2) < 0, True)
    try:
        run_tree(dict(t3, tau=t3["tau"][:-1]))
        rejected = False
    except ValueError:
        rejected = True
    check("truncated protocol file", rejected, True)
    ztest = [[F(int(i == j and bin(i).count("1") == 1)) for j in range(8)] for i in range(8)]
    v = sector_values(ztest, 3)
    tg = v.pop((1, 0))
    check("claim 'the Z test alone verifies W'", tg == 1 and max(v.values()) == 1, True)


def main(argv):
    if len(argv) == 2 and argv[0] == "--candidate":
        with open(argv[1]) as fh:
            t = json.load(fh)
        lam, comp, tgt = run_tree(t)
        n = t["n"]
        print(f"n = {n}: complete {comp}, target always passes {tgt}")
        print(f"certified gap >= {dec(1 - lam, 12)}, separable limit {limit_dec(n, 12)}")
        return 0 if comp and tgt else 1
    if len(argv) == 2 and argv[0] == "--show":
        print(json.dumps(TREES[int(argv[1])]))
        return 0
    if argv:
        print(__doc__)
        return 2
    part_bound()
    part_published()
    part_trees()
    part_controls()
    good = sum(ok for _, ok in RESULTS)
    ctl = sum(c for c, _ in RESULTS)
    print(f"RESULT: {'PASS' if good == len(RESULTS) else 'FAIL'}"
          f" ({len(RESULTS) - ctl} checks, {ctl} negative controls, {len(RESULTS) - good} failures)")
    print("Scope: this run does not decide whether LOCC reaches nu* for every n.")
    return 0 if good == len(RESULTS) else 1


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))

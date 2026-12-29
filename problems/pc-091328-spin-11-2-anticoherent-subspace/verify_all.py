#!/usr/bin/env python3
"""Verifier for OP-0067: no five-dimensional anticoherent subspace exists at spin 11/2.

Standard library only.  Run:  python3 -I -B verify_all.py

Exact part (integers and fractions only):
  A. a four-dimensional anticoherent subspace exists at spin 11/2;
  B. every recoupling coefficient used in proof.md is recomputed from explicit
     Clebsch-Gordan matrix elements and compared with its 6j / 9j formula;
  C. the certificate polynomial is expanded and its sign is proved.
Floating-point part (a cross-check only, the proof does not use it):
  D. the certificate identity is evaluated on explicit 12 x 12 matrices.
E. Negative controls.  Every wrong input must be rejected.
"""
import random
import sys
from fractions import Fraction as Q
from functools import lru_cache
from math import factorial as fac, isqrt, sqrt

RESULTS = []


def report(name, ok):
    ok = bool(ok)
    RESULTS.append(ok)
    print(("PASS  " if ok else "FAIL  ") + name, flush=True)


# ---------------------------------------------------------------- certificates
# "X J : L:x_L ..."  is one square: X = P or Q = 1-P, total spin J, vector x_L.
# "e K : lam"        is a multiplier of  E_K   = Tr(P^2 P_K) - Tr(P_K^2) = 0.
# "g K,R : mu"       is a multiplier of  G_K,R = 0, a consequence of P J_a P = 0.
# Every decimal is an exact rational number.
CERT_11 = """
P 3/2 : 4:7.6857214160e-01 5:-2.0329825970e+00 6:1.1035061695e-01 7:-3.5273418462e+00
P 3/2 : 4:1.0638797494e+00 5:-9.5872806464e-02 6:-2.7065356876e-01 7:1.7354599094e+00
P 7/2 : 2:5.9857618011e-02 3:-2.4457666855e-01 4:-5.0014883760e-02 5:-9.0057489460e-02 6:-3.1839595515e-02 7:-1.2620677873e-02 8:4.2332218994e-02 9:1.8149289287e-02
P 7/2 : 2:8.2619843952e-02 3:-3.1387697214e-02 4:9.6474736546e-02 5:3.1293220604e-02 6:4.4429202759e-02 7:1.8328777586e-02 8:-6.0906029334e-02 9:-1.0769681974e-01
P 7/2 : 2:-2.4951152534e-02 3:1.4887476636e-02 4:5.2824186262e-02 5:-7.0584118134e-02 6:-1.7985510942e-02 7:-1.5255295799e-02 8:2.0920109009e-02 9:5.1874637014e-02
P 9/2 : 2:1.2810518629e-01 3:-9.6817660298e-02 4:5.6614801550e-02 5:-1.6948884347e-02 6:-1.9492500359e-02 7:6.5937231551e-02 8:-2.1322009510e-02 9:-3.4888916248e-03 10:-2.3109543274e-02
P 9/2 : 2:-4.2748572619e-02 3:-2.6590395142e-02 4:-2.1723832612e-02 5:-1.0800606055e-01 6:-1.8960034511e-02 7:-2.8367464649e-03 8:-2.5763834741e-02 9:1.9244482811e-02 10:-3.5672243624e-02
P 9/2 : 2:-3.0039424729e-02 3:-3.3461627005e-02 4:5.6305893466e-03 5:1.5352809591e-02 6:-2.6341092262e-03 7:-7.9993043262e-03 8:-3.9460067938e-03 9:-3.1626514020e-03 10:-5.1168936822e-03
P 13/2 : 2:3.1474880611e-02 3:-8.8845590854e-02 4:-3.1759822104e-03 5:-1.2930947306e-02 6:8.5463118538e-04 7:-4.4787293573e-04 8:-4.7599187221e-03 9:4.3850293085e-03 10:-2.3913150353e-03 11:9.8773456412e-04
P 13/2 : 2:-3.6195422330e-02 3:1.6151708777e-03 4:3.3376424327e-02 5:-2.1487779813e-02 6:-3.9784440539e-03 7:4.5948089822e-03 8:-2.1737388043e-03 9:8.9690297779e-04 10:-1.1724808488e-03 11:8.1302378585e-04
P 15/2 : 2:-9.0691800234e-02 3:3.7968621977e-02 4:-8.0298191124e-03 5:-1.1555875148e-02 6:1.8293600276e-02 7:-2.3032812312e-03 8:7.6239649908e-03 9:-2.1505070459e-03 10:3.0025973982e-04 11:6.1087414823e-04
P 15/2 : 2:3.6182988805e-02 3:-6.2269441954e-02 4:-1.2282317373e-02 5:-2.9213074005e-02 6:4.4223752847e-03 7:5.0697384410e-03 8:2.0194238830e-03 9:-5.4131820254e-04 10:2.9837220506e-04 11:1.7022580923e-04
P 17/2 : 3:3.3052786266e-02 4:5.4178537569e-02 5:-6.8531171583e-03 6:-1.5638490628e-02 7:2.5556703472e-03 8:-5.5790055338e-03 9:3.1887409709e-03 10:-2.0821174977e-03 11:4.9147915202e-04
P 17/2 : 3:-4.7050266535e-03 4:1.2990322184e-02 5:-4.4193157302e-04 6:1.6917317898e-03 7:1.0862124238e-03 8:5.2109164712e-04 9:-1.5504431409e-04 10:1.3976795142e-04 11:-4.2109198197e-05
P 19/2 : 4:9.3507771275e-03 5:-2.8186603366e-03 6:-3.9291552554e-03 7:-7.8425447758e-03 8:-4.7133892682e-03 9:-2.6369170926e-03 10:-1.0477869440e-03 11:-1.5975307989e-04
Q 13/2 : 2:8.4554698146e-03 3:1.3136263427e-02 4:1.8441160449e-02 5:-3.1182372772e-02 6:3.5745935632e-02 7:-3.3012620922e-02 8:1.9329222003e-02 9:-1.4686468935e-02 10:8.1365095094e-04 11:1.8852376980e-03
Q 15/2 : 2:-9.3637985589e-02 3:4.0888405817e-02 4:1.2469611915e-02 5:4.0639628041e-03 6:1.7722630324e-02 7:-1.4713465687e-02 8:1.0274545490e-02 9:-6.0551119242e-03 10:4.1498320066e-03 11:-1.2494163076e-03
Q 15/2 : 2:1.2617924993e-03 3:1.0101087687e-02 4:7.3092577320e-03 5:-1.6528567815e-04 6:-2.6634004361e-04 7:7.7505511703e-04 8:-2.6861631646e-04 9:2.1511928428e-04 10:-1.0128624442e-04 11:2.8618293704e-05
e 0 : -8.5906269495e-03
e 2 : -5.9797512362e-04
e 3 : 2.6277824831e-03
e 4 : 3.1574258459e-03
e 5 : 1.5095918460e-03
e 6 : 9.6644915601e-04
e 7 : -5.3556889559e-05
e 8 : -1.4567426916e-03
e 9 : -1.6920582003e-03
e 10 : -1.0908391911e-03
e 11 : 4.8000182215e-04
g 1,0 : -8.4114837523e-05
g 1,2 : 4.4378064641e-04
g 2,3 : -4.7278182794e-04
g 3,2 : 1.3547344230e-05
g 3,4 : -2.6355216918e-04
g 4,3 : -2.3402994696e-06
g 4,5 : 6.2566726434e-05
g 5,4 : 3.4619377715e-06
g 5,6 : -7.0676471698e-05
g 6,5 : -1.6772436288e-06
g 6,7 : 3.3751196686e-05
g 7,6 : -8.7612234369e-06
g 7,8 : -1.6608276119e-05
g 8,7 : 1.5356134584e-05
g 8,9 : 4.1729152226e-06
g 9,8 : -1.5059749600e-05
g 9,10 : 1.1009012139e-05
g 10,9 : 1.6524199876e-05
g 10,11 : -1.0262058622e-05
g 11,10 : 9.9115082793e-06
"""

CERT_13 = """
P 17/2 : 2:-4.2480085e-03 3:7.4360512e-03 4:6.4619903e-03 5:2.2254605e-03 6:8.9980952e-03 7:1.6449478e-03 8:7.3773299e-03 9:4.0892729e-04 10:4.7714306e-03 11:1.8521371e-03 12:1.9260797e-03 13:4.3288433e-04
P 17/2 : 2:2.7474527e-02 3:-1.9355440e-02 4:-3.7765718e-03 5:3.5730362e-03 6:7.4865591e-04 7:1.4028981e-03 8:-1.5788187e-03 9:7.1120545e-04 10:-6.6782040e-04 11:1.1737186e-03 12:3.7391461e-04 13:-2.2299552e-05
P 17/2 : 2:1.4311514e-02 3:-3.3672099e-03 4:-2.9691794e-03 5:-1.5488170e-03 6:-4.8603304e-03 7:1.2001191e-03 8:2.8648705e-04 9:2.0598990e-03 10:1.0266434e-03 11:-1.0592263e-03 12:2.7657910e-04 13:6.1886835e-05
P 17/2 : 2:-1.1137088e-03 3:-2.4957664e-03 4:5.8347497e-03 5:-4.9210683e-03 6:-8.8364017e-04 7:-7.5779548e-04 8:-2.2357085e-04 9:6.8706654e-04 10:-1.1487568e-05 11:4.1710729e-04 12:-4.1093510e-05 13:-6.0382054e-06
Q 13/2 : 0:-1.0523247e-02 2:7.4311022e-02 3:-6.9875789e-02 4:6.1682923e-02 5:-4.6544899e-02 6:2.8639214e-02 7:-1.3979096e-02 8:-2.7131578e-03 9:1.3112238e-02 10:-3.0072587e-02 11:3.6316999e-02 12:-1.9852167e-02 13:8.9230779e-03
Q 13/2 : 0:-2.9532564e-03 2:-1.6348458e-02 3:-8.2907267e-03 4:-1.1421319e-02 5:-1.8729359e-02 6:-9.8909765e-03 7:-1.2317237e-02 8:-9.4793845e-03 9:-4.2330916e-03 10:-3.5237592e-03 11:-9.0913066e-04 12:3.6604087e-03 13:3.3498872e-03
Q 13/2 : 0:-2.0101735e-03 2:1.0631237e-02 3:7.1593073e-03 4:-1.3462400e-03 5:-6.5056414e-03 6:-7.4097897e-04 7:2.5553030e-03 8:6.3281318e-04 9:1.2383451e-04 10:-3.0904088e-03 11:-7.2881173e-03 12:-2.8907787e-03 13:1.9028925e-03
Q 13/2 : 0:-2.6584306e-04 2:6.7676247e-04 3:-6.2460362e-03 4:-4.5712010e-03 5:-2.0021535e-04 6:1.7674087e-03 7:3.4477461e-03 8:-2.0050015e-04 9:-8.5784752e-04 10:7.0167132e-04 11:-5.5361767e-04 12:-4.6319676e-04 13:2.9410701e-04
Q 15/2 : 2:2.9906206e-02 3:-4.2953858e-02 4:4.5982319e-02 5:-4.9520198e-02 6:4.7589203e-02 7:-4.3883613e-02 8:3.5343105e-02 9:-2.8370366e-02 10:1.7121326e-02 11:-7.5937084e-03 12:1.4854969e-03 13:2.1946188e-03
Q 15/2 : 2:1.7632870e-02 3:9.7333945e-03 4:-3.1659133e-03 5:8.8890065e-03 6:-3.9448911e-03 7:-9.2652702e-04 8:9.2394094e-05 9:-3.7548037e-03 10:-4.6794369e-04 11:-5.7369410e-03 12:-5.4665239e-05 13:-2.4604161e-05
Q 15/2 : 2:1.7445399e-02 3:-5.2230954e-03 4:1.6931134e-03 5:2.8106138e-03 6:3.6919765e-04 7:-4.5134535e-04 8:4.6745956e-04 9:1.3034799e-03 10:-4.0754946e-04 11:9.9065584e-04 12:6.2758402e-04 13:2.8007186e-05
Q 15/2 : 2:-2.2373425e-03 3:7.6729877e-04 4:9.8139163e-04 5:2.5307965e-03 6:3.3121229e-03 7:2.0898633e-04 8:-1.6658434e-04 9:7.5861423e-04 10:-1.0496231e-05 11:-3.1532028e-04 12:-4.0622622e-06 13:-2.6121322e-06
Q 15/2 : 2:-4.8924869e-04 3:2.1146643e-04 4:-1.0051374e-03 5:-1.1272973e-04 6:-4.3153476e-04 7:-1.6124633e-03 8:7.6802022e-05 9:9.4888794e-04 10:8.9999572e-05 11:-1.7595961e-04 12:-6.7750336e-05 13:2.0892272e-06
Q 17/2 : 2:-6.2220231e-03 3:-1.0219788e-02 4:1.0247391e-02 5:-9.1239185e-03 6:1.4599682e-02 7:-1.1712074e-02 8:1.4290180e-02 9:-1.0452772e-02 10:1.0963904e-02 11:-7.4776734e-03 12:4.5674752e-03 13:-1.5721027e-03
Q 17/2 : 2:-7.0634296e-03 3:-1.0916278e-02 4:-1.9303110e-03 5:-4.7696368e-03 6:-5.3011924e-03 7:-4.2802889e-03 8:-3.7300025e-03 9:-2.0143778e-03 10:-1.9464080e-03 11:-2.6269070e-03 12:-4.7684172e-04 13:2.7797059e-04
Q 17/2 : 2:3.4736314e-02 3:-2.1070373e-02 4:-2.2381819e-04 5:-1.5517765e-03 6:-4.4371991e-03 7:-3.9523509e-04 8:6.4364551e-06 9:-3.1989797e-03 10:4.2359268e-04 11:1.3498375e-03 12:1.5062166e-05 13:-2.5097481e-05
Q 17/2 : 2:-1.6588221e-02 3:-1.7663516e-02 4:2.8089444e-03 5:3.8934317e-03 6:-5.0595964e-04 7:1.9036727e-03 8:1.1540890e-03 9:7.5976374e-04 10:-9.4889837e-05 11:-2.7061667e-04 12:-3.8884154e-05 13:-8.1931891e-06
Q 17/2 : 2:2.7660418e-02 3:2.3765114e-04 4:2.9220289e-03 5:3.5534040e-03 6:1.1031390e-03 7:7.5729636e-04 8:-6.4305334e-05 9:5.4685803e-04 10:-1.0654604e-04 11:-5.4330808e-04 12:-8.3021349e-05 13:1.5531415e-05
Q 17/2 : 2:3.0630955e-03 3:-1.5816792e-03 4:-1.2210007e-03 5:-2.3951678e-03 6:3.4719003e-04 7:3.4585651e-04 8:4.4733967e-04 9:3.5435921e-04 10:-1.0906570e-04 11:-5.1597009e-05 12:-8.8655872e-06 13:2.0423229e-06
e 0 : -5.7032716e-03
e 2 : 5.1803504e-03
e 3 : 4.9269771e-03
e 4 : 3.8793728e-03
e 5 : 2.9169115e-03
e 6 : 1.9876562e-03
e 7 : 9.3910011e-04
e 8 : -1.5817652e-05
e 9 : -1.0646620e-03
e 10 : -1.6668744e-03
e 11 : -2.2121762e-03
e 12 : -2.0349342e-03
e 13 : -1.2604577e-03
g 1,0 : -4.1666590e-05
g 1,2 : -4.7730360e-04
g 2,3 : 3.1955156e-04
g 3,2 : -3.7278622e-06
g 3,4 : -1.9684562e-04
g 4,3 : 1.1342179e-05
g 4,5 : 1.2378803e-04
g 5,4 : -1.1783128e-05
g 5,6 : -8.1740439e-05
g 6,5 : 1.6320415e-05
g 6,7 : 5.3560063e-05
g 7,6 : -1.7373874e-05
g 7,8 : -2.5847974e-05
g 8,7 : 1.8373945e-05
g 8,9 : 1.2215538e-05
g 9,8 : -1.7578268e-05
g 9,10 : 4.4533474e-06
g 10,9 : 1.5566750e-05
g 10,11 : -1.1769237e-05
g 11,10 : -1.3363651e-05
g 11,12 : 1.0721127e-05
g 12,11 : 9.2404189e-06
g 12,13 : -8.6372305e-06
g 13,12 : 2.1847164e-06
"""


def load(text, n, k):
    squares, mult = [], []
    for line in text.strip().splitlines():
        left, right = line.split(" : ")
        kind, arg = left.split()
        if kind in "PQ":
            squares.append((kind, int(arg.split("/")[0]),
                            {int(t.split(":")[0]): Q(t.split(":")[1]) for t in right.split()}))
        else:
            mult.append((kind, tuple(int(t) for t in arg.split(",")), Q(right)))
    return {"n": n, "k": Q(k), "squares": squares, "mult": mult}


# ------------------------------------------------ Racah sums; arguments doubled
def tri(a, b, c):
    return (a + b + c) % 2 == 0 and abs(a - b) <= c <= a + b


def delta(a, b, c):
    """Square of the triangle coefficient Delta(a b c)."""
    return Q(fac((a + b - c) // 2) * fac((a - b + c) // 2) * fac((b + c - a) // 2),
             fac((a + b + c) // 2 + 1))


@lru_cache(None)
def r3(a, b, c, x, y, z):
    """3j(a b c; x y z) = Delta(abc) * sqrt(prod (a+x)!(a-x)!...) * r3."""
    if x + y + z or not tri(a, b, c) or abs(x) > a or abs(y) > b or abs(z) > c:
        return Q(0)
    s = Q(0)
    lo = max(0, (b - c - x) // 2, (a - c + y) // 2)
    for t in range(lo, min(a + b - c, a - x, b + y) // 2 + 1):
        s += Q((-1) ** t, fac(t) * fac((c - b + x) // 2 + t) * fac((c - a - y) // 2 + t)
               * fac((a + b - c) // 2 - t) * fac((a - x) // 2 - t) * fac((b + y) // 2 - t))
    return sgn((a - b - z) // 2) * s


@lru_cache(None)
def w6(a, b, c, d, e, f):
    """6j{a b c; d e f} = Delta(abc)Delta(aef)Delta(dbf)Delta(dec) * w6."""
    if not (tri(a, b, c) and tri(a, e, f) and tri(d, b, f) and tri(d, e, c)):
        return Q(0)
    lo = [(a + b + c) // 2, (a + e + f) // 2, (d + b + f) // 2, (d + e + c) // 2]
    hi = [(a + b + d + e) // 2, (b + c + e + f) // 2, (a + c + d + f) // 2]
    s = Q(0)
    for t in range(max(lo), min(hi) + 1):
        p = 1
        for x in lo:
            p *= fac(t - x)
        for x in hi:
            p *= fac(x - t)
        s += Q((-1) ** t * fac(t + 1), p)
    return s


@lru_cache(None)
def w9(a, b, c, d, e, f, g, h, i):
    """9j = (product of the six Delta of its rows and columns) * w9."""
    s = Q(0)
    for x in range(abs(a - i), a + i + 1):
        if tri(a, i, x) and tri(h, d, x) and tri(b, f, x):
            v = w6(a, d, g, h, i, x) * w6(b, e, h, d, x, f) * w6(c, f, i, x, a, b)
            if v:
                s += (-1) ** x * (x + 1) * v * delta(a, i, x) * delta(h, d, x) * delta(b, f, x)
    return s


def sgn(e):
    return -1 if e % 2 else 1


# ------------------------------- coefficients of the certificate polynomial
def coef_W(n, J, L, M, K):
    return sgn((n + J) // 2 + L + M) * w6(2 * L, 2 * M, 2 * K, n, n, J)


def coef_E(n, a, b, K):
    return sgn(n + a + b + K) * w6(2 * a, 2 * b, 2 * K, n, n, n)


def coef_G(n, a, b, K, R):
    return sgn(b + R) * w9(2 * a, 2 * b, 2 * R, n, n, 2, n, n, 2 * K)


# ------------------------------- the same coefficients from matrix elements
def rt(n, L, mu, c):
    """[T_{L,mu}]_{c,d}, d = c - 2 mu (doubled), without the common factor
    sqrt(2L+1) Delta(j L j) sqrt((L+mu)!(L-mu)!) sqrt((j+c)!(j-c)!(j+d)!(j-d)!)."""
    return sgn((n - c) // 2) * r3(n, 2 * L, n, -c, 2 * mu, c - 2 * mu)


def ff(n, m):
    return fac((n + m) // 2) * fac((n - m) // 2)


def direct_W(n, J, L, M, K, p, q):
    """(1/(2J+1)) sum <Lp,jc|JM><L'q,jd|JM>[T_K]_{cd}, coefficient of c_{Lp} c_{L',-q} c_{K,q-p}.
    The factor sqrt(2K+1) D(LjJ) D(L'jJ) D(jKj) sqrt((L+-p)!(L'+-q)!(K+-(q-p))!) is removed."""
    s = Q(0)
    for mj in range(-J, J + 1, 2):
        c, d = mj - 2 * p, mj - 2 * q
        if abs(c) <= n and abs(d) <= n:
            c1 = sgn((2 * L - n + mj) // 2) * r3(2 * L, n, J, 2 * p, c, -mj)
            c2 = sgn((2 * M - n + mj) // 2) * r3(2 * M, n, J, 2 * q, d, -mj)
            if c1 and c2:
                s += c1 * c2 * rt(n, K, q - p, c) * ff(J, mj) * ff(n, c) * ff(n, d)
    return sgn(q) * s


def trace_T(n, ops):
    """Tr of a product of T_{L,mu}; common radicals of the L-factors removed."""
    s = Q(0)
    for c0 in range(-n, n + 1, 2):
        c, v = c0, Q(1)
        for L, mu in ops:
            d = c - 2 * mu
            if abs(d) > n:
                v = 0
                break
            v *= rt(n, L, mu, c) * ff(n, c)
            if not v:
                break
            c = d
        s += v
    return s


def points(a, b, c, count):
    """Component triples with nonzero 3j(a b c; x y z)."""
    out = []
    for x in range(a, -a - 1, -1):
        for y in range(-b, b + 1):
            if abs(x + y) <= c and r3(2 * a, 2 * b, 2 * c, 2 * x, 2 * y, -2 * x - 2 * y):
                out.append((x, y, -x - y))
                if len(out) == count:
                    return out
    return out


def same(a, b):
    """Equality of two exact numbers.  A float is never accepted."""
    return isinstance(a, Q) and isinstance(b, Q) and a == b


def check_W(cert, coef=coef_W, points_per=2):
    n, seen = cert["n"], 0
    for J in sorted({s[1] for s in cert["squares"]}):
        labels = [L for L in range(n + 1) if tri(2 * L, n, J)]
        for L in labels:
            for M in labels:
                for K in range(abs(L - M), min(n, L + M) + 1):
                    for p, mq, z in points(L, M, K, points_per):
                        lhs = direct_W(n, J, L, M, K, p, -mq)
                        rhs = (coef(n, J, L, M, K) * delta(2 * L, 2 * M, 2 * K)
                               * r3(2 * L, 2 * M, 2 * K, 2 * p, 2 * mq, 2 * z))
                        seen += 1
                        if not same(lhs, rhs):
                            return 0
    return seen


def check_E(n, coef=coef_E):
    seen = 0
    for a in range(n + 1):
        for b in range(n + 1):
            for K in range(abs(a - b), min(n, a + b) + 1):
                for x, y, z in points(a, b, K, 2):
                    lhs = trace_T(n, [(a, x), (b, y), (K, z)])
                    rhs = coef(n, a, b, K) * delta(2 * a, 2 * b, 2 * K) * r3(
                        2 * a, 2 * b, 2 * K, 2 * x, 2 * y, 2 * z)
                    seen += 1
                    if not same(lhs, rhs):
                        return 0
    return seen


def check_G(cert, coef=coef_G):
    """-G_{K,R} is given by the 9j formula."""
    n, seen = cert["n"], 0
    for kind, arg, _ in cert["mult"]:
        if kind != "g":
            continue
        K, R = arg
        for a in range(n + 1):
            for b in range(abs(a - R), min(n, a + R) + 1):
                for x, y, z in points(a, b, R, 1):
                    lhs = Q(0)
                    for s in (-1, 0, 1):
                        q = z - s
                        if abs(q) <= K:
                            v = r3(2 * K, 2, 2 * R, 2 * q, 2 * s, -2 * z)
                            if v:
                                lhs += v * ff(2 * K, 2 * q) * ff(2, 2 * s) * trace_T(
                                    n, [(a, x), (1, s), (b, y), (K, q)])
                    lhs *= -sgn(z)
                    rhs = coef(n, a, b, K, R) * delta(2 * a, 2 * b, 2 * R) * r3(
                        2 * a, 2 * b, 2 * R, 2 * x, 2 * y, 2 * z)
                    seen += 1
                    if not same(lhs, rhs):
                        return 0
    return seen


# ------------------------------------------------ expansion of the certificate
def expand(cert, k=None, coef_w=coef_W, coef_g=coef_G):
    """Coefficients of the polynomial Phi in 1, B_L and hat-y_{abc} (a<=b<=c)."""
    n = cert["n"]
    k = cert["k"] if k is None else Q(k)
    dim = n + 1
    out = {}

    def add(key, v):
        out[key] = out.get(key, Q(0)) + v

    def add_b(L, v):
        if L == 0:
            add(1, v * k * k / dim ** 2)              # B_0 = k^2/D^2
        elif L != 1:                                  # B_1 = 0
            add(L, v)

    def add_y(q, v):
        if 1 in q or not v:                           # P_1 = 0
            return
        t = tuple(sorted(q))
        if sum(q) % 2:                                # antisymmetric invariant
            if len(set(q)) < 3:
                return
            v *= sgn(sum(q[i] > q[l] for i in range(3) for l in range(i + 1, 3)))
        if t[0] == 0:                                 # y_{0LL} = (-1)^L (k/D) B_L
            add_b(t[1], sgn(t[1]) * v * k / dim)
        else:
            add(t, v)

    for kind, J, x in cert["squares"]:
        s = 1 if kind == "P" else -1
        for L, u in x.items():
            if kind == "Q":
                add_b(L, u * u / delta(2 * L, n, J))
            for M, v in x.items():
                for K in range(abs(L - M), min(n, L + M) + 1):
                    add_y((L, M, K), s * u * v * coef_w(n, J, L, M, K))
    for kind, arg, m in cert["mult"]:
        K, R = arg[0], arg[-1]
        if kind == "e":
            add_b(K, -m / delta(n, n, 2 * K))
        for a in range(dim):
            for b in range(abs(a - R), min(n, a + R) + 1):
                add_y((a, b, R), m * (coef_E(n, a, b, K) if kind == "e" else coef_g(n, a, b, K, R)))
    return out


def root_up(q):
    """Rational upper bound for sqrt(q), relative error below 1e-15 or so."""
    s = 10 ** 60
    return Q(isqrt(q.numerator * s // q.denominator) + 1, 10 ** 30)


def bound(cert, out, k=None):
    """(constant, bound of all other terms) from sum A_L = k and |y| <= sqrt(A A A)."""
    n = cert["n"]
    k = cert["k"] if k is None else Q(k)
    err = Q(0)
    for key, v in out.items():
        if key == 1 or v == 0:
            continue
        if isinstance(key, int):
            err += abs(v) * k * delta(n, n, 2 * key)
        else:
            b = k ** 3 * delta(*[2 * z for z in key])
            for z in key:
                b *= (2 * z + 1) * delta(n, n, 2 * z)
            err += abs(v) * root_up(b)
    return out.get(1, Q(0)), err


def excludes(cert, k=None, **kw):
    const, err = bound(cert, expand(cert, k, **kw), k)
    return const + err < 0


def odd_terms_vanish(out):
    return all(isinstance(v, Q) for v in out.values()) and all(v == 0 for q, v in out.items() if isinstance(q, tuple) and sum(q) % 2)


# -------------------------------------------- a four-dimensional subspace
# {i: (sign, r)} means the entry sign*sqrt(r) on |m = 11/2 - i>.
FOUR = [{0: (1, 4), 3: (1, 1), 9: (1, 7)}, {2: (1, 7), 8: (-1, 1), 11: (1, 4)},
        {1: (1, 8), 4: (-1, 11), 7: (1, 35)}, {4: (-1, 35), 7: (1, 11), 10: (1, 8)}]


def surd_zero(terms):
    """Is sum q*sqrt(r) zero?  Square roots of distinct squarefree integers are independent."""
    total = {}
    for q, r in terms:
        s, p = 1, 2
        while p * p <= r:
            while r % (p * p) == 0:
                r //= p * p
                s *= p
            p += 1
        total[r] = total.get(r, Q(0)) + q * s
    return all(v == 0 for v in total.values())


def anticoherent(vs, n):
    for u in vs:
        for v in vs:
            z = [(Q(n - 2 * i, 2) * s * v[i][0], r * v[i][1]) for i, (s, r) in u.items() if i in v]
            m = [(Q(s * v[i - 1][0]), r * v[i - 1][1] * i * (n + 1 - i))
                 for i, (s, r) in u.items() if i - 1 in v]
            if not surd_zero(z) or not surd_zero(m):
                return False
    # independence: every vector has a coordinate where all the others vanish
    return all(any(all(i not in w for b, w in enumerate(vs) if b != a) for i in u)
               for a, u in enumerate(vs))


# ------------------------------------ floating-point check on explicit matrices
def cg(a, b, c, x, y, z):
    """<a x, b y | c z>, doubled arguments."""
    v = r3(a, b, c, x, y, -z)
    if not v:
        return 0.0
    f = ff(a, x) * ff(b, y) * ff(c, z)
    return sgn((a - b + z) // 2) * sqrt(c + 1) * sqrt(float(delta(a, b, c) * f * v * v)) * (1 if v > 0 else -1)


def tensors(n):
    out = {}
    for L in range(n + 1):
        for mu in range(-L, L + 1):
            t = {}
            for i in range(n + 1):
                l = i + mu                               # m_i - m_l = mu
                if 0 <= l <= n:
                    c, d = n - 2 * i, n - 2 * l
                    v = rt(n, L, mu, c)
                    if v:
                        f = (2 * L + 1) * delta(n, 2 * L, n) * ff(2 * L, 2 * mu) * ff(n, c) * ff(n, d)
                        t[i, l] = sqrt(float(f * v * v)) * (1 if v > 0 else -1)
            out[L, mu] = t
    return out


def mul(a, b):
    r = range(len(a))
    return [[sum(a[i][l] * b[l][q] for l in r) for q in r] for i in r]


def tr_t(a, t):
    return sum(a[l][i] * v for (i, l), v in t.items())


def direct_values(cert, p, T):
    """Squares, E_K and hat-G_{K,R} from the matrix p, by their definitions."""
    n = cert["n"]
    dim = n + 1
    r = range(dim)
    c = {q: sum(p[i][l] * v for (i, l), v in t.items()) for q, t in T.items()}
    q_ = [[(i == l) - p[i][l] for l in r] for i in r]
    squares = []
    for kind, J, x in cert["squares"]:
        m, s = p if kind == "P" else q_, 0
        w = {L: float(v) * sqrt(float((2 * L + 1) * delta(n, n, 2 * L) / delta(2 * L, n, J)))
             for L, v in x.items()}
        for mj in range(-J, J + 1, 2):
            u = [0j] * dim
            for i in r:
                mi = n - 2 * i
                for L, v in w.items():
                    pp = (mj - mi) // 2
                    if abs(pp) <= L:
                        u[i] += v * cg(2 * L, n, J, 2 * pp, mi, mj) * c[L, pp]
            s += sum(u[i] * m[i][l] * u[l].conjugate() for i in r for l in r)
        squares.append(s / (J + 1))
    p2 = mul(p, p)
    pj = {}
    for a in (-1, 0, 1):
        t = [[T[1, a].get((i, l), 0.0) for l in r] for i in r]
        pj[a] = mul(mul(p, t), p)
    rel = []
    for kind, arg, _ in cert["mult"]:
        if kind == "e":
            K = arg[0]
            rel.append(sum(tr_t(p2, T[K, z]) * c[K, z] for z in range(-K, K + 1))
                       - sum(abs(c[K, z]) ** 2 for z in range(-K, K + 1)))
        else:
            K, R = arg
            s = 0
            for z in range(-R, R + 1):
                for a in (-1, 0, 1):
                    q = z - a
                    if abs(q) <= K:
                        v = r3(2 * K, 2, 2 * R, 2 * q, 2 * a, -2 * z)
                        f = sqrt(float(ff(2 * K, 2 * q) * ff(2, 2 * a) * ff(2 * R, 2 * z)))
                        s += float(v) * f * tr_t(pj[a], T[K, q]) * sgn(z) * c[R, z]
            # G = -N_1 N_K Delta(R1K)/N_R * hat-G, and Delta(K1R) was left out of v
            nn = lambda L: float((2 * L + 1) * delta(n, n, 2 * L))
            rel.append(-s * sqrt(nn(R) / (nn(1) * nn(K))))
    return squares, rel


def invariant_terms(out, p, T, n):
    """(coefficient, value) for every B_L and hat-y_{abc}, evaluated on the matrix p."""
    c = {q: sum(p[i][l] * v for (i, l), v in t.items()) for q, t in T.items()}
    norm = lambda L: float((2 * L + 1) * delta(n, n, 2 * L))
    for key, v in out.items():
        if key == 1 or v == 0:
            continue
        if isinstance(key, int):
            yield v, float(delta(n, n, 2 * key)) * sum(abs(c[key, z]) ** 2 for z in range(-key, key + 1))
        else:
            a, b, d = key
            y = 0
            for i in range(-a, a + 1):
                for l in range(-b, b + 1):
                    if abs(i + l) <= d:
                        f = ff(2 * a, 2 * i) * ff(2 * b, 2 * l) * ff(2 * d, 2 * (i + l))
                        y += float(r3(2 * a, 2 * b, 2 * d, 2 * i, 2 * l, -2 * (i + l))) * sqrt(f) * (
                            c[a, i] * c[b, l] * c[d, -i - l]).real
            yield v, y * float(delta(2 * a, 2 * b, 2 * d)) * sqrt(norm(a) * norm(b) * norm(d))


def random_hermitian(n, k, T, seed):
    """Trace k, no rank-1 part, otherwise random.  It is not a projector."""
    g = random.Random(seed)
    dim = n + 1
    h = [[complex(g.gauss(0, 1), g.gauss(0, 1)) for _ in range(dim)] for _ in range(dim)]
    p = [[(h[i][l] + h[l][i].conjugate()) / dim for l in range(dim)] for i in range(dim)]
    for a in (-1, 0, 1):
        c = sum(p[i][l] * v for (i, l), v in T[1, a].items())
        for (i, l), v in T[1, a].items():
            p[i][l] -= c * v
    shift = (k - sum(p[i][i] for i in range(dim))) / dim
    for i in range(dim):
        p[i][i] += shift
    return p


def projector(vs, n):
    basis = []
    for u in vs:
        x = [0.0] * (n + 1)
        for i, (s, r) in u.items():
            x[i] = s * sqrt(r)
        for b in basis:
            d = sum(s * t for s, t in zip(x, b))
            x = [s - d * t for s, t in zip(x, b)]
        z = sqrt(sum(s * s for s in x))
        basis.append([s / z for s in x])
    return [[sum(b[i] * b[l] for b in basis) for l in range(n + 1)] for i in range(n + 1)]


def main():
    c11, c13 = load(CERT_11, 11, 5), load(CERT_13, 13, 6)

    print("-- A. Lower bound (exact)")
    report("spin 11/2: a four-dimensional anticoherent subspace exists", anticoherent(FOUR, 11))

    print("-- B. Recoupling coefficients against explicit matrix elements (exact)")
    for c in (c11, c13):
        n = c["n"]
        for name, seen in (("block coefficients (6j)", check_W(c)), ("P^2 = P relation (6j)", check_E(n)),
                           ("P J_a P = 0 relation (9j)", check_G(c))):
            report("spin %d/2: %s, %d comparisons" % (n, name, seen), seen > 0)

    print("-- C. Certificates (exact)")
    for c in (c11, c13):
        n, k = c["n"], c["k"]
        out = expand(c)
        const, err = bound(c, out)
        report("spin %d/2: all coefficients are exact, odd invariants cancel" % n, odd_terms_vanish(out))
        report("spin %d/2: all K >= 0, K != 1 and |K-R| = 1, R != 1 in the relations" % n,
               all((a[0] != 1 and a[0] >= 0) if t == "e" else (abs(a[0] - a[1]) == 1 and a[1] != 1)
                   for t, a, _ in c["mult"]))
        report("spin %d/2, k = %s: %d squares sum to %.6e, all other terms at most %.2e"
               % (n, k, len(c["squares"]), float(const), float(err)), const < 0 and const + err < 0)

    print("-- D. Cross-check on explicit matrices (floating point, not used in the proof)")
    T = tensors(11)
    keys = list(T)
    gram = max(abs(sum(v * T[b].get(q, 0.0) for q, v in T[a].items()) - (a == b)) for a in keys for b in keys)
    report("spin 11/2: the 144 matrices T_{L,mu} are orthonormal", gram < 1e-12)
    const = float(bound(c11, expand(c11))[0])
    p = random_hermitian(11, 5.0, T, 1)
    sq, rel = direct_values(c11, p, T)
    phi = sum(sq) + sum(float(m[2]) * r for m, r in zip(c11["mult"], rel))
    report("random Hermitian matrix, trace 5: Phi = %.6e" % phi.real,
           abs(phi - const) < 2e-9 and max(map(abs, rel)) > 1e-3)
    p4 = projector(FOUR, 11)
    sq, rel = direct_values(c11, p4, T)
    report("the 4-dimensional subspace: all relations hold, all squares >= 0",
           max(map(abs, rel)) < 1e-10 and min(s.real for s in sq) > -1e-12)
    phi4 = float(bound(c11, expand(c11, 4), 4)[0]) + sum(
        float(v) * val for v, val in invariant_terms(expand(c11, 4), p4, T, 11))
    report("the 4-dimensional subspace: squares sum to the k = 4 polynomial, %.6e" % phi4,
           abs(sum(sq) - phi4) < 1e-10 and phi4 > 0)

    print("-- E. Negative controls (each must be rejected)")
    report("the certificate at k = 4, where a subspace exists", not excludes(c11, 4))
    report("the certificate at k = 49/10", not excludes(c11, Q(49, 10)))
    report("the spin-13/2 certificate at k = 5", not excludes(c13, 5))

    def changed(f):
        c = load(CERT_11, 11, 5)
        f(c)
        return not excludes(c)

    def entry(c):
        c["squares"][5][2][2] += Q(1, 1000)

    def swap(c):
        c["squares"][15] = ("P",) + c["squares"][15][1:]

    def spin(c):
        c["squares"][14] = ("P", 21, c["squares"][14][2])

    def drop_g(c):
        c["mult"] = [m for m in c["mult"] if m[0] != "g"]

    def drop_e(c):
        c["mult"] = [m for m in c["mult"] if m[0] != "e"]

    def flip(c):
        t, a, m = c["mult"][12]
        c["mult"][12] = (t, a, -m)

    report("one vector entry changed by 1/1000", changed(entry))
    report("one square with 1-P replaced by P", changed(swap))
    report("one square moved from spin 19/2 to 21/2", changed(spin))
    report("one square removed", changed(lambda c: c["squares"].pop(0)))
    report("relations from P J_a P = 0 removed", changed(drop_g))
    report("relations from P^2 = P removed", changed(drop_e))
    report("one multiplier with the wrong sign", changed(flip))
    bad_w = lambda n, J, L, M, K: w6(2 * L, 2 * M, 2 * K, n, n, J)
    bad_g = lambda n, a, b, K, R: w9(2 * a, 2 * b, 2 * R, n, n, 2, n, n, 2 * K)
    report("6j formula without its sign: matrix elements disagree", check_W(c11, bad_w) == 0)
    report("6j formula without its sign: certificate fails", not excludes(c11, coef_w=bad_w))
    report("9j formula without its sign: matrix elements disagree", check_G(c11, bad_g) == 0)
    report("9j formula without its sign: certificate fails", not excludes(c11, coef_g=bad_g))
    report("P^2 = P formula with a wrong sign: matrix elements disagree",
           check_E(11, lambda n, a, b, K: -coef_E(n, a, b, K)) == 0)
    bad = [dict(u) for u in FOUR]
    bad[0][9] = (1, 6)
    report("four-dimensional subspace with a wrong weight", not anticoherent(bad, 11))
    bad = [dict(u) for u in FOUR]
    bad[2][4] = (1, 11)
    report("four-dimensional subspace with a wrong sign", not anticoherent(bad, 11))
    report("a repeated fifth vector", not anticoherent(FOUR + [FOUR[0]], 11))
    report("a coherent state as fifth vector", not anticoherent(FOUR + [{0: (1, 1)}], 11))

    print()
    good = sum(RESULTS)
    if good != len(RESULTS):
        print("RESULT: %d OF %d CHECKS FAILED" % (len(RESULTS) - good, len(RESULTS)))
        return 1
    print("Proved: no five-dimensional anticoherent subspace at spin 11/2, so k_max(11/2) = 4.")
    print("Proved: no six-dimensional anticoherent subspace at spin 13/2, so k_max(13/2) <= 5.")
    print("RESULT: ALL %d CHECKS PASSED" % len(RESULTS))
    return 0


if __name__ == "__main__":
    sys.exit(main())

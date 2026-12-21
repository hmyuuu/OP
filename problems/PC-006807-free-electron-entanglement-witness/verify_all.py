#!/usr/bin/env python3
"""PC-6807. Exact finite certificates. Run without arguments, or also pass
the original Zenodo ZIP or the extracted coincidence_maps_2c.npy to audit
the two embedded tables. No network or third-party modules are used.
"""
import hashlib
import struct
import sys
import zipfile
import zlib
from fractions import Fraction as F
from math import comb, factorial, isqrt

if sys.flags.optimize:
    raise SystemExit("Run without -O or -OO")


def require(ok, reason):
    if not ok:
        raise ValueError(reason)


# Fig. 2c, 0 and nominal 1 mW. Integer weights, not claimed event totals.
# https://doi.org/10.5281/zenodo.18762359
A = [
    0, 0, 43, 598, 657, 280, 1363, 2583,
    0, 34, 58, 945, 1434, 4466, 6971, 1228,
    43, 58, 354, 6343, 44561, 28619, 3964, 300,
    598, 945, 6343, 12712, 266671, 40920, 1545, 700,
    657, 1434, 44561, 266671, 10770, 3876, 734, 677,
    280, 4466, 28619, 40920, 3876, 518, 75, 161,
    1363, 6971, 3964, 1545, 734, 75, 72, 60,
    2583, 1228, 300, 700, 677, 161, 60, 62,
]
B = [
    14, 126, 888, 2871, 5011, 5603, 7163, 6505,
    126, 718, 3738, 16358, 38442, 31033, 18397, 6245,
    888, 3738, 17598, 72974, 192092, 109679, 30135, 5281,
    2871, 16358, 72974, 184420, 372810, 174337, 34301, 5020,
    5011, 38442, 192092, 372810, 222784, 84706, 15859, 2755,
    5603, 31033, 109679, 174337, 84706, 19380, 3679, 1201,
    7163, 18397, 30135, 34301, 15859, 3679, 758, 360,
    6505, 6245, 5281, 5020, 2755, 1201, 360, 216,
]
RAW = [
    42, 642, 1000, -625, 1000, 994, 990, 1000,
    642, 969, 1000, -362, 1000, 848, 866, 864,
    1000, 1000, 1000, -375, 1000, 878, 892, 893,
    -625, -362, -375, -1000, 368, 235, 266, 132,
    1000, 1000, 1000, 368, 1000, 1000, 1000, 1000,
    994, 848, 878, 235, 1000, 1000, 999, 1000,
    990, 866, 892, 266, 1000, 999, 995, 1000,
    1000, 864, 893, 132, 1000, 1000, 1000, 1000,
]
EVEN = [
    1000, 1000, 1000, -474, 312, 1000, 1000, 1000,
    1000, 1000, 1000, -229, 415, 1000, 1000, 1000,
    1000, 1000, 1000, -219, 400, 1000, 1000, 1000,
    -474, -229, -219, -1000, -164, 400, 415, 312,
    312, 415, 400, -164, -1000, -219, -229, -474,
    1000, 1000, 1000, 400, -219, 1000, 1000, 1000,
    1000, 1000, 1000, 415, -229, 1000, 1000, 1000,
    1000, 1000, 1000, 312, -474, 1000, 1000, 1000,
]
NARROW = [
    -42, -76, 90, -1000, 1000, 914, -1000, 1000,
    -76, -281, -87, -1000, 787, 568, -1000, 595,
    90, -87, 135, -1000, 827, 630, -980, 667,
    -1000, -1000, -1000, -1000, 1000, 758, -845, 828,
    1000, 787, 827, 1000, 800, 948, -713, 1000,
    914, 568, 630, 758, 948, 1000, -686, 1000,
    -1000, -1000, -980, -845, -713, -686, -1000, 646,
    1000, 595, 667, 828, 1000, 1000, 646, 1000,
]
ODD = [1000 * ((k // 8 >= 4) + (k % 8 >= 4) - 1) for k in range(64)]
# Rectangles lexicographically by (span, low A, low B).
# Edges join (i,j+d) to (i+d,j), with opposite corners (i,j), (i+d,j+d).
EDGES = [(8*i+j+d, 8*(i+d)+j, 8*i+j, 8*(i+d)+j+d)
         for d in range(1, 8) for i in range(8-d) for j in range(8-d)]
# Real off-diagonals in billionths for the main example.
COH = [
    0, -29914, -28037, 658249, -294007, -2790950, 63052, -29982, 60227, 605708,
    951039, 620452, -444852, -1960894, -28014, 605995, 3573403, -4114482, 3972728, -1060703,
    455575, 658664, 947264, -4113039, -51132820, 9855252, 59544, -828620, -295512, 623925,
    3971145, 9858052, 1026873, 712806, 29127, -2791416, -446288, -1061425, 52905, 712806,
    -5175, 121422, 61762, -1962305, 454396, -828620, 27646, 119635, -69360, -3980,
    -61495, 527963, -1522178, -2189404, 9620066, -60966, 705757, -799418, 5556001, 1386204,
    -2553320, 527889, -802026, 1637520, -13974667, -1530348, 354769, -1521524, 5585588, -13947758,
    -6987236, 464958, -696101, -2184318, 1387351, -1534696, 404978, 848505, -83958, 9619621,
    -2557905, 349756, -696101, -60557, 163250, -628673, 904192, -586156, -2842649, -6331179,
    903891, 836483, -2968356, 4268406, -917548, -585003, -2995883, 721973, 3730325, -717884,
    -2859674, 4291779, 3718636, -1697037, -828620, -6337989, -931786, -738697, -828620, 507444,
    602867, 144411, 1524657, -2589798, 141801, 954548, -1095948, -3093511, 1540449, -1067390,
    1765236, -476528, -2581604, -3125504, -460491, 809201, 89710, -406691, 492216, -408215,
    -2433988, -732427, 494055, -755993, -308835, 165193, -485508, -493374, 303604, 182010,
]
# Millionths for the reflection-averaged example.
REF_COH = [
    0, 0, 0, 0, 0, 0, 0, 0, 0, 0,
    4, -143, -2910, 0, 0, 0, 3139, 555, 6524, -143,
    0, 0, 4, 555, -54657, 555, 4, 0, 0, -143,
    6524, 555, 3139, 0, 0, 0, -2910, -143, 4, 0,
    0, 0, 0, 0, 0, 0, 0, 0, 0, 0,
    0, 0, 0, 665, 1, 0, 0, 576, 2537, -667,
    665, 0, 576, -5698, 10009, 2537, 0, 0, 2537, 10009,
    -5698, 576, 0, 665, -667, 2537, 576, 0, 0, 1,
    665, 0, 0, 0, 0, 0, 0, 0, -704, 390,
    0, -1393, 115, 2464, -704, 0, 115, 9199, 115, 0,
    -704, 2464, 115, -1393, 0, 390, -704, 0, 0, 0,
    0, 0, 6516, -7476, 0, -3227, 1046, 6516, 6516, 1046,
    -3227, 0, -7476, 6516, 0, 0, 0, 0, 2243, 0,
    -5527, 0, 2243, 0, 0, 0, 0, 0, 0, -1511,
]
# (edge index, signed billionths, ratio code on direct pair, code on crossed pair)
TILES = [
    [3,47132,60,48], [14,-12439,-48,48], [29,232859,-72,-384], [71,-520721,16,72],
    [17,-12943497,36,-192], [21,27699,-48,36], [29,86460,-96,-384], [10,316572,-24,12],
    [6,-299336,48,12], [44,-13056,36,-18], [45,-15506,-16,16], [26,45029,16,-60],
    [35,-1131792,18,-48], [24,-98620,12,-16], [31,-2388834,-48,24], [23,-914871,-36,-120],
    [23,-12703792,-36,-192], [42,-515014,-48,-16], [38,45022,-16,-60], [22,335419,24,12],
    [16,546178,12,-16], [42,-269372,-36,12], [12,-1073407,-24,12], [25,-1877835,48,18],
    [27,-238842,16,12], [25,-512203,48,24], [57,-306347,-24,-192], [37,-155955,-48,24],
    [3,60250,48,48], [66,298431,-24,36], [36,-1073414,24,12], [27,-431911,12,12],
    [20,-16661,-36,-18], [62,-442645,18,-384], [21,45165,-60,36], [44,-3803,24,-18],
    [6,-269177,36,-16], [27,-17553,16,16], [17,-1114065,48,-192], [31,-2020389,-60,24],
    [76,-520721,-16,72], [45,-240317,-16,12], [25,-3911953,60,24], [5,-205980,-18,-60],
    [23,-1140289,-48,-192], [84,6364,12,-24], [42,-30190,-48,12], [2,-12439,48,48],
    [31,-1892679,-60,18], [57,-1021088,-24,-384], [82,-11246,12,-192], [35,-205280,18,-60],
    [48,27771,12,12], [48,41657,12,16], [43,-11213,16,48], [37,-159570,-36,24],
    [13,-10028,-16,48], [70,-17929,12,-384], [22,944821,24,-16], [21,105907,-48,48],
    [30,9004367,-24,-24], [11,89142,96,-384], [19,-271071,48,36], [17,-705152,36,-120],
    [10,876932,-24,-16], [37,-406728,-48,36], [81,297219,24,36], [57,-414386,-18,-384],
    [18,9004670,24,-24], [5,-1131232,-18,-48], [3,70897,48,36], [19,-290921,48,24],
    [56,3934,12,120], [11,229250,72,-384], [6,-246015,48,-16], [62,-278717,24,-192],
    [72,-11246,12,-192], [24,-6380918,12,-18], [10,93313,-18,-16], [45,-432375,12,12],
    [19,-160544,36,36], [43,-568440,16,36], [62,-1048090,24,-384], [13,-569612,-16,36],
]


def read_source(path):
    if zipfile.is_zipfile(path):
        with zipfile.ZipFile(path) as z:
            sel = [n for n in z.namelist()
                   if n.endswith("Data/fig_2c/coincidence_maps_2c.npy")]
            require(len(sel) == 1 and z.getinfo(sel[0]).file_size == 247936,
                    "wrong member")
            data = z.read(sel[0])
    else:
        with open(path, "rb") as f:
            data = f.read(247937)
    require(len(data) == 247936 and data[:10] == b"\x93NUMPY\x01\x00v\x00"
            and b"(2, 2, 88, 88)" in data[:128] and b"'<f8'" in data[:128]
            and b"'fortran_order': False" in data[:128], "array format")
    require(zlib.crc32(data) == 0x0557084c and hashlib.sha256(data).hexdigest()
            == "9f78d98fcb0e645ee81be6f71ae1e94a2108ea7a3e06ff9504d6e08da542b030",
            "member fingerprint")
    for k, (scale, expected) in enumerate(((3848476, A), (13235064, B))):
        tab = [0]*64
        total = 0
        for z, x in enumerate(struct.unpack_from("<7744d", data, 128+61952*k)):
            v = F(x)*scale
            require(v >= 0 and abs(v-round(v)) < F(1, 10**8), "integer reconstruction")
            total += round(v)
            i, j = divmod(z, 88)
            if 3 <= i % 11 <= 7 and 3 <= j % 11 <= 7:
                tab[8*(i//11) + j//11] += round(v)
        require(total == scale and tab == expected, "data table differs")
    print("Zenodo member fingerprint and both reductions match")


def reflection(a):
    return [x+y for x, y in zip(a, reversed(a))]


def normalized(a):
    n = sum(a)
    return [F(x, n) for x in a]


def dot(a, b):
    require(len(a) == len(b), "dimension mismatch")
    return sum(x*y for x, y in zip(a, b))


def decimal(x, digits=8):
    # For display only. Floor, never used for decisions.
    t = x*10**digits
    return ("-" if x < 0 else "") + str(abs(x)//1) + "." + str(
        abs(t)//1 % 10**digits).zfill(digits)


# Every J_n(2g) is approximated by its terms of degree <= 14 in g.
# An absolute tail bound from the exponential series works on [0, .57].
L = 14
GMAX = F(57, 100)
ERR = F(1, 10**10)
PRODUCT_ERR = 5*ERR
R = range(8)
I = range(64)
DEG = 2*L


def bessel_coeff(n, a, b):
    # Polynomial in u with g = a*u/b. Common denominator L! b^L.
    k = abs(n)
    out = [0]*(L+1)
    for t in range(k, L+1, 2):
        h = (t-k)//2
        sign = (-1)**(h + (k if n < 0 else 0))
        out[t] = (sign * (factorial(L)//(factorial(h)*factorial(h+k)))
                  * a**t * b**(L-t))
    return out


def convolution(x, y):
    z = [0]*(len(x)+len(y)-1)
    for i, a in enumerate(x):
        if a:
            for j, b in enumerate(y):
                if b:
                    z[i+j] += a*b
    return z


def response_polynomials():
    # For each diagonal/edge and output, multiply four amplitude polynomials.
    # Store even powers only, in s = u^2.
    amp = {k: bessel_coeff(k, 57, 100) for k in range(-7, 8)}
    pair = {(i,j,x): convolution(amp[x-i], amp[x-j])
            for i in R for j in range(i, 8) for x in R}
    cache = {}
    for a,b in [(i,i) for i in I] + [e[:2] for e in EDGES]:
        mats = []
        for k in I:
            i,j = divmod(a,8)
            r,t = divmod(b,8)
            x,y = divmod(k,8)
            first = pair[min(i,r),max(i,r),x]
            second = pair[min(j,t),max(j,t),y]
            key = (tuple(first),tuple(second))
            if key not in cache:
                z = convolution(first,second)
                require(not any(z[1::2]), "odd power survived")
                cache[key] = z[::2]
            mats.append(cache[key])
        yield mats


def bernstein(poly, lo, hi):
    # Return Bernstein coefficients of poly(lo+(hi-lo)x) on [0,1].
    # Denominator for input coefficients is supplied by the caller.
    if lo == 0 and hi == 1:
        c = poly
    else:
        c = [sum(poly[j]*comb(j,k)*lo**(j-k) for j in range(k, DEG+1))
             * (hi-lo)**k for k in range(DEG+1)]
    return [sum(F(c[k]*comb(j,k), comb(DEG,k)) for k in range(j+1))
            for j in range(DEG+1)]


def response_scores():
    # Remove the empirical on mean. Centering compensates for the output crop.
    qs = [B, B, reflection(B), B]
    ws = [ODD, RAW, EVEN, NARROW]
    weights = [[x*sum(q)-dot(w,q) for x in w] for q,w in zip(qs, ws)]
    polys = [[] for _ in ws]
    for mats in response_polynomials():
        cols = list(zip(*mats))
        for i,w in enumerate(weights):
            polys[i].append([dot(w,col) for col in cols])
    for pp,q in zip(polys,qs):
        yield pp, 1000*sum(q)*(factorial(L)*100**L)**4

def allocation(a, i, j, limit):
    if a[i] == 0:
        t = F(limit if a[j] else 1)
    else:
        t = F(isqrt(10**6*a[j]//a[i]), 1000)
    t = max(F(1,limit), min(t, F(limit)))
    return (t*a[i]+a[j]/t, i, j, t)


def dual(label, data, counts, limit, ppt, gmin, target, maxosc, maxneg):
    poly, den = data
    lo = (gmin/GMAX)**2
    row = [bernstein(p,lo,F(1)) for p in poly]
    coeff_error = 128*PRODUCT_ERR
    alloc = []
    for i,j,k,l in EDGES:
        direct = allocation(counts,i,j,limit)
        cross = allocation(counts,k,l,limit)
        use_cross = ppt and cross[0] < direct[0]
        _,a,b,t = cross if use_cross else direct
        alloc.append((a,b,t,use_cross))
    require(max(sum(i in (a,b) for a,b,t,x in alloc) for i in I) <= 14,
            "too many incident terms")
    # D is diagonal, H includes either direct or crossed AM-GM charges.
    # Z bounds the absolute row sums of the positive matrix on the transpose.
    err_h = (1+14*limit)*coeff_error
    err_z = 14*(limit+1)*coeff_error
    gaps, spans, costs = [], [], []
    for col in zip(*row):
        D = list(col[:64])
        H = D[:]
        Z = [F(0)]*64
        for x,(a,b,t,cross) in zip(col[64:],alloc):
            u = abs(x)
            H[a] += u*t
            H[b] += u/t
            if cross:
                Z[a] += u*(t+1)
                Z[b] += u*(1/t+1)
        gaps.append(-F(dot(counts,H),sum(counts)*den)-err_h)
        spans.append(F(max(H)-min(D),den)+err_h+coeff_error)
        costs.append(F(max(Z),den)+(err_z if ppt else 0))
    eta,osc,neg = min(gaps),max(spans),max(costs)
    print(label, "margin >",decimal(eta), "off span <",decimal(osc+F(1,10**8)),
          "negativity coefficient <=",decimal(neg+F(1,10**8)) if ppt else "0")
    require(eta > target and osc < maxosc and neg <= maxneg,
            label+" dual failed")


def check_psd(p, c):
    require(len(c) == len(EDGES) and len(p) == 64 and sum(p) == 1
            and min(p) >= 0, "invalid trace or dimensions")
    pairs = {}
    for (i,j,k,l),x in zip(EDGES,c):
        require(i < j and i//8+i%8 == j//8+j%8 and (i,j) not in pairs,
                "malformed sector")
        require(x*x <= p[i]*p[j], "violated direct minor")
        pairs[i,j] = x
    # Exact LDL by Schur complements after deleting zero diagonal rows.
    for total in range(15):
        ids = [i for i in I if i//8+i%8 == total and p[i]]
        M = [[p[i] if i==j else pairs[min(i,j),max(i,j)] for j in ids]
             for i in ids]
        for k in range(len(ids)):
            pivot = M[k][k]
            require(pivot > 0, "failed strict positivity on occupied support")
            for i in range(k+1,len(ids)):
                for j in range(k+1,len(ids)):
                    M[i][j] -= M[i][k]*M[k][j]/pivot


def check_ppt_minors(p,c):
    for (_,_,i,j),x in zip(EDGES,c):
        require(x*x <= p[i]*p[j], "violated transpose minor")


def negative(test, why):
    try:
        test()
    except ValueError as ex:
        require(str(ex) == why, "unexpected failure")
        print("Negative control rejected:", why)
        return
    raise ValueError("negative control passed")


def tile_state(p):
    def decode(n):
        return F(n,12) if n>0 else F(-12,n)
    left = p[:]
    c = [F(0)]*len(EDGES)
    for idx,weight,u,v in TILES:
        i,j,k,l = EDGES[idx]
        s = F(weight,10**9)
        r,t = decode(u),decode(v)
        require(min(r,t)>0, "bad tile")
        for a,w in ((i,r),(j,1/r),(k,t),(l,1/t)):
            left[a] -= abs(s)*w
        c[idx] += s
    require(min(left)>=0, "tile budget exceeded")
    check_ppt_minors(p,c)
    return c


def forward(p,c,g):
    a,b = g.numerator,g.denominator
    require(0 <= g <= GMAX, "amplitude out of range")
    den = (factorial(L)*b**L)**4
    J = {i:sum(bessel_coeff(i,a,b)) for i in range(-7,8)}
    # Sum coherences independently of the Bernstein implementation.
    out = []
    for x in R:
        for y in R:
            amp = [J[x-i//8]*J[y-i%8] for i in I]
            z = sum(v*t*t for v,t in zip(p,amp))
            z += sum(2*v*amp[i]*amp[j] for v,(i,j,k,l) in zip(c,EDGES))
            out.append(z/den)
    return out


def trial(label,p,q,c,dist,threshold):
    check_psd(p,c)
    require(sum(t for t,g in dist)==1 and all(t>0 for t,g in dist),
            "not a mixture")
    y = [F(0)]*64
    for t,g in dist:
        y = [x+t*z for x,z in zip(y,forward(p,c,g))]
    mass = sum(y)
    err = 64*PRODUCT_ERR*(1+2*sum(map(abs,c)))
    require(mass>err and min(y)>=0, "invalid approximate output")
    tv = sum(abs(v/mass-z) for v,z in zip(y,q))/2
    upper = tv+err/(mass-err)
    print(label,"crop mass (polynomial)",decimal(mass),
          "TV upper (rounded up)",decimal(upper+F(1,10**8)))
    require(upper < threshold, label+" upper bound failed")


def two_mode():
    # J_n(2g), n=0,1 and 0<=g<=3/4. Alternating remainder.
    def box(n,g):
        a = [(-1)**h*g**(n+2*h)/(factorial(h)*factorial(n+h))
             for h in range(11)]
        return sum(a[:10]),sum(a)
    x,y = box(0,F(3,4)),box(1,F(3,4))
    require(0 < x[0] < x[1] < y[0], "balanced setting not bracketed")
    a,b = box(0,F(11,20)),box(1,F(11,20))
    require(0 < b[0] < b[1] < a[0], "bad two-mode bounds")
    success = (a[0]**2+b[0]**2)**2
    z = (a[1]**2-b[0]**2)/(a[1]**2+b[0]**2)
    score = 1-2*z*z
    require(success > F(".547") and score > F(".679"), "Bell performance")
    # Independent samples, n=256 per setting. Threshold 1/4.
    for gap,inv in ((F(1,4),100),(F(2,5),10**6)):
        exponent = 2*256*gap**2/5
        require(sum(exponent**k/factorial(k) for k in range(40)) > inv,
                "two-mode tail")
    require(1-GMAX**2 > GMAX and success*score > F(".37"), "herald score")
    for gap,limit in ((F(1,5),F(".001")),(F(".17"),F(".003"))):
        exponent = 2*512*gap**2/5
        require(limit*sum(exponent**k/factorial(k) for k in range(40))>1,
                "all-herald test tail")
    print("Two-mode Bell prediction: acceptance > 0.547, correlation > 0.679")
    print("256+256 accepted iid trials: size < 0.01, example miss < 1e-6")
    print("512+512 iid heralds: size < 0.001, example miss < 0.003")


def main():
    require(len(sys.argv)<=2,"pass at most one archive or NPY path")
    if len(sys.argv)==2:
        read_source(sys.argv[1])
    require(len(A)==len(B)==64 and min(A+B)>=0
            and (sum(A),sum(B))==(864186,2941026), "figure weight totals")
    require(all(v[8*i+j]==v[8*j+i] for i in R for j in R for v in [A,B]),
            "unexpected asymmetry")
    require(len(EDGES)==140 and all(len(w)==64 and min(w)>=-1000
            and max(w)<=1000 for w in [RAW,EVEN,ODD,NARROW]), "score dimensions")
    require(EVEN==EVEN[::-1], "not reflection invariant")
    x = 2*GMAX
    require(x**(L+1)/factorial(L+1)/(1-x/(L+2)) < ERR
            and (1+ERR)**4-1 < PRODUCT_ERR, "series error")
    print("Figure weights",sum(A),sum(B),"/ exact integer and rational checks")
    p,q = normalized(A),normalized(B)
    c = [F(v,10**9) for v in COH]
    invalid = c[:]
    invalid[24] = F(1,2)
    negative(lambda: check_psd(p,invalid), "violated direct minor")
    negative(lambda: check_ppt_minors(p,c), "violated transpose minor")
    trial("NPT",p,q,c,[(F(1),F(55,100))],F("0.01502"))
    trial("Separable",p,q,tile_state(p),
          [(F(53,500),F(0)),(F(447,500),GMAX)],F("0.01904"))
    trial("Reflected NPT",normalized(reflection(A)),normalized(reflection(B)),
          [F(v,10**6) for v in REF_COH],[(F(1),F(557,1000))],F("0.00270"))
    data = list(response_scores())
    dual("All states",data[0],A,1,False,F(0),F(".0276"),F("2.001"),F(0))
    dual("PPT",data[1],A,4,True,F(0),F(".03416"),F("2.001"),F(".63"))
    dual("Reflected PPT",data[2],reflection(A),3,True,F(0),
         F(".0168"),F("2.001"),F("10"))
    dual("Narrow PPT",data[3],A,2,True,F(".55"),
         F(".0486"),F("1.5"),F("10"))
    # Prospective narrow-range test. exp(9) > 3000 by a partial sum.
    require(sum(F(9**k,factorial(k)) for k in range(16))>3000, "log bound")
    require(2*F("3.5")*F("0.0022") < F(".0486")-2*F(".01502")
            and F(".0022")**2 > F(9,2*10**6), "power inequality")
    print("Prospective narrow-range iid test: size <= 0.01, example power >= 0.99")
    two_mode()
    print("PASS. Deterministic model comparisons only. No experimental p-value.")


if __name__ == "__main__":
    main()

"""Exact, self-contained checks for proof.md. Run with Python 3.10+."""
import itertools as it
from collections import Counter, defaultdict
from fractions import Fraction
from functools import reduce
from operator import xor
from math import comb

if not __debug__:
    raise RuntimeError("Run without -O so assertions are checked.")


def wt(e):
    return ((e | (e >> 9)) & 511).bit_count()


def sign(e, f):
    return (-1) ** ((e & (((f & 511) << 9) | (f >> 9))).bit_count() % 2)


def span(seq):
    out = [0]
    for x in seq:
        if x not in out:
            out += [x ^ y for y in out]
    return out


PAT = [('11','0'), ('12','0'), ('11','246'), ('11','247'), ('12','146'),
       ('12','147'), ('12','344'), ('12','345'), ('12','347'), ('12','447'),
       ('12','456'), ('01','1'), ('01','2')]
LINES = [t for t in it.combinations(range(1,8),3) if reduce(xor,t) == 0]


def sites(h, i):
    if h == 2:
        return [(0,j,j) for j in {5:(0,0,1), 6:(0,1,2)}[i]] + [(1,2,3)]*6
    M, R = PAT[i]
    d = [4 - 2*M.count(str(j)) - 2*R.count(str(j)) for j in range(8)]
    out = [(0, int(r), int(r)) for r in R]
    for line in LINES:
        twice = sum(d[j] for j in line) - (9-len(R))
        assert twice >= 0 and twice % 2 == 0
        out += [line]*(twice//2)
    assert len(out) == 9
    return out


def checks(h, i):
    R = sites(h, i)
    cols = [(1<<j, x) for j,(x,z,y) in enumerate(R)]
    cols += [(512<<j,z) for j,(x,z,y) in enumerate(R)]
    gens = [sum(((e>>9) or (e<<9)) for e,s in cols if s>>j & 1) for j in range(h)]
    H = span(gens)
    assert len(H)==1<<h and all(sign(x,y)==1 for x,y in it.product(H, repeat=2))
    groups = [[] for _ in H]
    groups[0].append(0)
    for j,t in enumerate(R):
        for f,s in zip((1<<j,512<<j,513<<j),t):
            assert sum(1<<k for k,g in enumerate(gens) if sign(g,f)<0) == s
            groups[s].append(f)
    return gens, H, groups


def logical(h, i):
    gens, H, groups = checks(h,i)
    def rep(x):
        return min(x ^ g for g in H)
    classes = [f for f in range(1<<18) if all(sign(f,g)==1 for g in gens) and rep(f)==f]
    assert len(classes)==(512>>h)**2
    return H, groups, rep, classes


def gl3():
    for g in it.permutations(range(1,8),3):
        p = [reduce(xor,(a for j,a in enumerate(g) if x>>j&1),0) for x in range(8)]
        if len(set(p))==8:
            yield p


def patterns():
    gl = list(gl3())
    assert len(gl)==168
    def canon(R):
        return min(tuple(sorted(tuple(sorted(p[x] for x in t)) for t in R)) for p in gl)
    # Counts 0..4, zero first and second moments, total 28.
    counts = []
    for deficits in it.combinations_with_replacement(range(8),4):
        if any(sum((s>>a&1)*(s>>b&1) for s in deficits)%2
               for a in range(3) for b in range(a,3)):
            continue
        assert all(deficits.count(j)%2==0 for j in range(8))
        counts.append(tuple(4-deficits.count(j) for j in range(8)))
    assert len(counts)==36
    found=set()
    for n in counts:
        if n[0]==0: continue
        choices = [(0,)] if n[0]==4 else []
        choices.extend(it.combinations_with_replacement(range(1,8), n[0]-1))
        for R in choices:
            d=[n[j]-2*R.count(j) for j in range(8)]
            m=[sum(d[j] for j in t)-(9-len(R)) for t in LINES]
            if min(m)<0 or any(x%2 for x in m):
                continue
            L=[(0,j,j) for j in R]+[t for t,c in zip(LINES,m) for _ in range(c//2)]
            assert len(L)==9
            assert Counter([0]+sum(map(list,L),[]))==Counter(dict(enumerate(n)))
            found.add(canon(L))
    assert len(found)==13 and found=={canon(sites(3,i)) for i in range(13)}
    print("Syndromes   36 deficit multisets, 168 basis changes, 13 patterns")


def check_scalar(h,i,cert):
    H, groups, rep, C = logical(h,i)
    N = 512 >> h
    # Coefficients of diagonal terms and character sums in units of 1/169.
    diag = Counter()
    chars = Counter()
    shadow = Counter()
    allowed = {rep(e^f) for g in groups for e,f in it.combinations_with_replacement(g,2)}
    quads = set()
    for g in groups:
        if len(g)!=4 or not all(sign(e,f)==1 for e,f in it.combinations(g,2)):
            continue
        products = [g[0]^f for f in g[1:]]
        assert len(span(H+products))==8*len(H)
        quads.add(rep(reduce(xor,g)))
    for name, block in cert.items():
        for coeff, keys in block.items():
            assert name=='K' or coeff>0
            c=169*coeff
            for f in keys:
                j=rep(f)
                assert j in C
                if name=='K':
                    assert j in allowed and wt(f)<=2
                    chars[j]+=13*c
                    diag[j]-=N*c
                elif name=='Q':
                    assert N==64 and j in quads
                    chars[j]+=c
                    diag[0]-=10*N*coeff
                elif name=='S':
                    assert all(wt(g)%2==0 for g in H)
                    shadow[j]+=c
                elif name=='T':
                    assert i==2 and h==3 and f==0
                    fs=[rep(reduce(xor,g)) for g in groups if len(g)==4]
                    assert len(set(fs))==7 and 0 not in fs
                    assert all(sign(x,y)==1 for x,y in it.product(fs,repeat=2))
                    assert len(span(H+fs))==64
                    diag[0]+=(7*13-15)*N*coeff
                    for x in fs:
                        diag[x]+=N*c
                        chars[x]-=c
                else:
                    raise ValueError(name)
    def total(x):
        return (diag[x]+sum(sign(x,f)*w for f,w in chars.items())
                + (-1)**wt(x)*sum(sign(x,f)*w for f,w in shadow.items()))
    peak=max(total(x) for x in C)
    assert peak<0, (h,i,peak)
    if (h,i)==(3,2):
        assert peak==-4394 and cert["T"]=={169:[0]}
        assert 15+Fraction(13*peak,169**2)==13
    print(f"Scalar     h={h} row {i:2d}   {len(C):5d} labels   max coefficient {peak}")


# Keys (number of checks, pattern). Each multiplier applies to every label
# in its list. See Section 5 for the definitions of K, S, T and Q.
SCALAR = {
    (3, 1): {
        'K': {
            -13: [0],
            -2: [6, 24, 5120, 6152, 9218, 10260, 17408, 18468, 20480, 24624, 33792, 34884,
                 36864, 41040, 66562, 67712, 69768, 73728, 132098, 133376, 135432, 139264,
                 49152, 49248, 196608, 196992],
        },
    },
    (3, 2): {
        'K': {
            -431: [0],
            -52: [1, 2, 4, 96, 384, 12288, 12312, 49248, 196608, 160, 192, 288, 320,
                  20520, 24624, 36936, 41040, 69632, 73728, 135168, 139264, 520, 521, 528,
                  529, 17408, 17410, 33792, 33794, 67712, 67716, 133376, 133380],
            -156: [24, 49152, 196992],
        },
        'S': {
            845: [0, 7],
            169: [25, 49154, 49180, 30, 49157, 49179],
        },
        'T': {
            169: [0],
        },
    },
    (3, 4): {
        'K': {
            -13: [0],
            -2: [2, 4, 12288, 12312, 17408, 17410, 33792, 33794, 67712, 67716, 133376,
                 133380, 20520, 24624, 36936, 41040, 69632, 73728, 135168, 139264, 49152,
                 196992, 49248, 196608],
            -4: [6],
        },
    },
    (3, 5): {
        'K': {
            -13: [0],
            -2: [2, 4, 5120, 5122, 10256, 10260, 17408, 17410, 18464, 18468, 20480, 24624,
                 36936, 40960, 69768, 73728, 135432, 139264, 98304, 98496, 163840, 164160,
                 196608, 196992],
            -4: [6],
        },
    },
    (3, 6): {
        'K': {
            -13: [0],
            -8: [384, 12312, 49248, 20520, 24624, 36936, 41040],
        },
    },
    (3, 7): {
        'K': {
            -719: [0],
            -52: [2, 4, 17408, 17410, 34816, 34820, 66560, 66562, 133120, 133124, 81920,
                  163840],
            -169: [24],
            -104: [96],
        },
        'Q': {
            3549: [7],
            2873: [82021, 82042],
        },
    },
    (3, 8): {
        'K': {
            -329: [0],
            -52: [2, 4, 24, 96, 5120, 5122, 10256, 10260, 17408, 17410, 34880, 34884,
                  20480, 41040],
        },
        'Q': {
            1352: [7],
            676: [20509, 20581],
        },
    },
    (3, 9): {
        'K': {
            -13: [0],
            -8: [192, 320, 384, 24624, 4168, 4232, 4360],
        },
    },
    (3, 10): {
        'K': {
            -329: [0],
            -52: [2, 4, 24, 4128, 10240, 10244, 17408, 17410, 139520, 147456, 132096,
                  132098, 133376, 133380],
        },
        'Q': {
            1352: [7, 102457],
        },
    },
    (3, 11): {
        'K': {
            -1437: [0],
            -507: [1],
            -52: [6, 24, 96, 384, 3072, 3078, 12288, 12312, 49152, 49248, 196608, 196992,
                  10, 12, 18, 20, 160, 192, 288, 320, 17408, 18432, 20520, 24624, 33792,
                  34816, 36936, 41040, 66690, 67716, 69632, 73728, 132354, 133380, 135168,
                  139264],
        },
        'Q': {
            5239: [30, 52224, 52255],
        },
    },
    (3, 12): {
        'K': {
            -377: [0],
            -8: [1, 96, 384, 160, 192, 288, 320],
            -104: [24],
            -56: [5120, 6152, 9218, 10260, 17408, 18468, 33792, 34884, 66562, 67712,
                  132098, 133376, 20480, 24624, 36864, 41040, 69768, 73728, 135432,
                  139264, 49152, 49248, 196608, 196992],
        },
    },
    (2, 5): {
        'K': {
            -13: [0],
            -8: [24, 40, 48, 72, 80, 96, 136, 144, 160, 192, 264, 272, 288, 320, 384],
        },
    },
    (2, 6): {
        'K': {
            -377: [0],
            -56: [2, 4, 24, 40, 48, 72, 80, 96, 136, 144, 160, 192, 264, 272, 288, 320,
                  384, 12288, 20480, 24576, 36864, 40960, 49152, 69632, 73728, 81920,
                  98304, 135168, 139264, 147456, 163840, 196608, 1032, 1034, 1040, 1042,
                  1056, 1058, 1088, 1090, 1152, 1154, 1280, 1282, 6144, 6148, 10240,
                  10244, 18432, 18436, 34816, 34820, 67584, 67588, 133120, 133124],
            -104: [6],
            -8: [12312, 20520, 24624, 36936, 41040, 49248, 69768, 73872, 82080, 98496,
                 135432, 139536, 147744, 164160, 196992],
        },
    },
}

# Row 3. Weights scaled by SCALE per class in the listed orbit.
SCALE = 100000000
DUAL = {
    'pure': {7: 135596473,
     522: -31581852,
     524: 19125171,
     526: 1811353,
     618: 10850718,
     620: -7162647,
     622: -7752198,
     3104: 21789412,
     3137: 6149046,
     3161: 5185283,
     3624: -15173313,
     3656: 5633427,
     5144: 64929009,
     5145: 69396296,
     5216: -18311983,
     5217: -26293909,
     5652: 17865851,
     5736: -2356479,
     5744: 7115029,
     17432: -1826143,
     17505: 7183243,
     17508: -8739520,
     17528: 372983,
     17529: -7360039,
     18024: 4891202,
     18036: 6418959,
     20576: 2905941,
     21096: -5514941,
     21098: 9880102,
     21104: -14572902,
     21108: -7060921,
     23617: 5642098,
     24112: 28740474,
     24136: -7787737,
     24144: 5094732,
     33928: 875837,
     33929: 3602299,
     33933: -3802580,
     33936: -7476610,
     33937: 12445681,
     33941: -2449530,
     34432: 16387866,
     34460: 1911074,
     37003: -51011803,
     37004: 71304933,
     37528: 1236682,
     37530: 5895082,
     37534: 34614470,
     40608: 12772807,
     40632: -7968811,
     49296: 38321891,
     49300: 34851939,
     52401: -5559917},
    'KL': {0: -3710623071,
     1: -1120409257,
     3: -542312862,
     24: -535624525,
     96: -589543889,
     126: -594766760,
     520: -563338681},
    'mixed': {0: -367937608,
     1: -218650800,
     3: -139985614,
     24: -180368277,
     96: -77716963,
     126: -62083806,
     520: -122283037},
    'equalA': {1: -4420277, 3: -2513997, 24: -1911963, 96: -1735155, 126: -4990981, 520: -1540851},
    'equalC': {1: 75185817, 3: 44615058, 24: 37542483, 96: 27878958, 126: 70806384, 520: 28888548},
    'shadowP': {0: 293758128, 7: 304725112, 25: 279625667, 30: 271998161, 17432: 1961086},
    'shadowR': {522: 121777, 524: 4162673, 17432: 22571108},
    'shadowCross': {0: 29987929, 7: 22005990, 25: 63440266, 30: 82272477, 5144: 1328463},
    'shadowp': {1: 4639760,
     7: 31423449,
     25: 68804917,
     26: 720213,
     30: 96821370,
     97: 3100396,
     121: 483460,
     122: 5635317,
     127: 8110544,
     522: 1129343,
     3104: 109233,
     3128: 179497,
     3129: 42506676,
     3624: 644032,
     17504: 201502,
     20581: 4346147,
     24112: 1558168,
     24136: 15929697,
     37530: 20545971,
     40608: 1545877,
     49297: 2769475,
     49299: 12357482,
     52401: 557089},
    'odd': {7: 151948349, 25: 148055474, 30: 176424726},
}


def representatives(H, rep, C, codes=None):
    """Orbit minima (row 3 by default). Verify all permutations on the quotient."""
    # Each triple encodes target site (0-based), images of X,Z in 1=X,2=Z,3=Y.
    codes = codes or [
        "013 112 212 312 412 512 612 712 812",
        "012 113 212 312 412 512 612 712 812",
        "012 112 213 312 412 512 612 712 812",
        "012 112 212 312 412 512 712 612 812",
        "012 112 212 312 412 512 612 812 712",
        "012 212 112 413 313 513 613 713 813",
        "112 012 212 321 521 421 621 721 821",
    ]
    adj = defaultdict(set)
    for code in codes:
        rules = [tuple(map(int,r)) for r in code.split()]
        assert sorted(j for j,_,_ in rules)==list(range(9))
        assert all(1<=x<=3 and 1<=z<=3 and x!=z for j,x,z in rules)
        def perm(f):
            y=0
            for k,(j,x,z) in enumerate(rules):
                r=(x if f>>k&1 else 0) ^ (z if f>>(9+k)&1 else 0)
                y |= (0,1,512,513)[r]<<j
            return y
        assert {perm(g) for g in H}==set(H)
        for x in C:
            y=rep(perm(x))
            adj[x].add(y)
            adj[y].add(x)
    orbit={}
    for f in C:
        if f in orbit: continue
        stack=[f]
        while stack:
            j=stack.pop()
            if j not in orbit:
                orbit[j]=f
                stack.extend(adj[j])
    assert set(orbit)==set(C)
    return orbit


def matrix_certificate():
    H, groups, rep, C=logical(3,3)
    assert all(wt(g)%2==0 for g in H)
    orbit=representatives(H,rep,C)
    assert len(set(orbit.values()))==119
    F={rep(reduce(xor,g)) for g in groups if len(g)==4}|{0}
    assert len(F)==8 and F=={rep(x) for x in span(F)}
    assert {x for x in F if all(sign(x,y)==1 for y in F)}=={0,7}
    low={rep(e^f) for g in groups for e,f in it.combinations_with_replacement(g,2)}
    D={}
    for k,weights in DUAL.items():
        assert set(weights)<=set(orbit.values())
        D[k]={j:weights[orbit[j]] for j in C if orbit[j] in weights}
        if k in ('KL','mixed','equalA','equalC'):
            assert set(D[k])<=low
        if k.startswith('shadow') or k=='odd':
            assert min(D[k].values())>=0
    # Objective sum_F (B_P + B_cross) - a_P(7) - 103.
    # Variables ordered as P^2, p^2, P*p for unnormalized Pauli traces.
    # Evaluate after subtraction of the dual rows, scaled by 64*13*SCALE.
    def residual(j):
        def r(k):
            return D[k].get(j,0)
        def b(k):
            return 13*sum(sign(j,f)*v for f,v in D[k].items())
        def s(k):
            return (-1)**wt(j)*b(k)
        g=64*13
        h=13*SCALE*sum(sign(j,f) for f in F)
        x=h-g*SCALE*(j==7)
        y=-103*g*SCALE*(j==0)
        z=h
        x-=b('KL')-64*r('KL')+g*r('equalA')
        y-=b('pure')-g*r('pure')-g*r('mixed')-169*g*r('equalA')-13*g*r('equalC')
        z-=b('mixed')+g*r('equalC')
        x-=s('shadowP')+s('shadowR')
        y-=s('shadowR')-s('shadowCross')+s('shadowp')
        z-=-2*s('shadowR')+s('shadowCross')
        x-=g*r('odd')-b('odd')
        y-=12*g*(j==0)*sum(D['odd'].values())
        return x,y,z
    scale=64*13*SCALE
    # Allow a small, explicitly bounded loss for integer rounding.
    # Add eps*(a_P + a_p) at nonidentity labels, costing < 0.02.
    eps=scale//50000
    coeffs={f:residual(f) for f in C}
    x,y,z=coeffs[0]
    margin=169*x+y+13*z-(64*14-170)*eps
    assert Fraction(169*x+y+13*z,scale)==Fraction(74145037,400000000)
    assert Fraction(margin,scale)==Fraction(68337037,400000000)
    assert margin>0
    for f in C[1:]:
        x,y,z=coeffs[f]
        assert x+eps>=0 and y+eps>=0 and 4*(x+eps)*(y+eps)>=z*z,(f,x,y,z)
    print("Matrix     h=3 row  3    4095 PSD tests   lower bound",Fraction(margin,scale))

    # Independent expansion check. Use binary coordinates for C and transform
    # coefficient arrays by 12 butterflies, not by summation over dual entries.
    # The 3 entries of each vector are coefficients of (x^2, y^2, xy).
    coords=[0]
    seen={0}
    basis=[]
    for f in C:
        if f not in seen:
            basis.append(f)
            more=[rep(f^j) for j in coords]
            coords.extend(more)
            seen.update(more)
    assert len(basis)==12 and len(seen)==len(C)==len(coords)
    # Compute the signs a second way by iterating over the nine sites.
    def anticommute(f,h):
        odd=0
        for i in range(9):
            a=(f>>i)&513
            b=(h>>i)&513
            if a and b and a!=b:
                odd^=1
        return odd
    chars=[sum(anticommute(f,h)<<i for i,h in enumerate(basis)) for f in C]
    assert sorted(chars)==list(range(4096))
    def walsh(coefs):
        vals=[coefs.get(j,0) for j in coords]
        for i in range(12):
            b=1<<i
            for k in range(4096):
                if not k&b:
                    vals[k],vals[k+b]=vals[k]+vals[k+b],vals[k]-vals[k+b]
        return [vals[k] for k in chars]
    # Build the constant, direct, b-transform and shadow-transform terms
    # separately, with scale 64*13*10^8, following the tables in proof.md.
    direct=[Counter() for _ in range(3)]
    fourier=[Counter() for _ in range(3)]
    shadow=[Counter() for _ in range(3)]
    for f in F:
        for i in (0,2):
            fourier[i][f]+=13*SCALE
    direct[0][7]-=scale
    direct[1][0]-=103*scale
    rows={
        'pure':[(fourier,1,13),(direct,1,-832)],
        'KL':[(fourier,0,13),(direct,0,-64)],
        'mixed':[(fourier,2,13),(direct,1,-832)],
        'equalA':[(direct,0,832),(direct,1,-832*169)],
        'equalC':[(direct,2,832),(direct,1,-832*13)],
        'shadowP':[(shadow,0,13)],
        'shadowR':[(shadow,0,13),(shadow,1,13),(shadow,2,-26)],
        'shadowCross':[(shadow,2,13),(shadow,1,-13)],
        'shadowp':[(shadow,1,13)],
        'odd':[(direct,0,832),(fourier,0,-13)]
    }
    assert rows.keys()==D.keys()
    for name,spec in rows.items():
        for f,weight in D[name].items():
            for arr,i,factor in spec:
                arr[i][f]-=factor*weight
            if name=='odd':
                direct[1][0]-=12*832*weight
    for i in range(3):
        transformed=walsh(fourier[i])
        reflected=walsh(shadow[i])
        for k,f in enumerate(C):
            parity=sum(bool((f>>j)&513) for j in range(9))%2
            assert (direct[i][f]+transformed[k]+(-1)**parity*reflected[k]
                    ==coeffs[f][i])
    print("Cross-check row 3 Walsh transform agrees on all 12288 coefficients")



def row_zero():
    H,groups,rep,C=logical(3,0)
    forbidden={rep(x^y) for g in groups for x,y in it.combinations(g,2)}
    spectator={1,512,513}
    assert len(forbidden)==39 and spectator<=forbidden
    F=[0,30,52224,52254]
    L=52344
    axes=[6,3072,3078]
    table=[(30,6,96,10,160), (52224,3072,12288,17408,69632),
           (52254,3078,12312,66690,20520)]
    diag=H+[30,52224,L,6,3072]
    assert F[1]^F[2]==F[3] and axes[0]^axes[1]==axes[2]
    assert len(span(diag))==256 and all(sign(j,k)==1 for j in diag for k in diag)
    assert all(not (j & 513) and ((j>>9)&j).bit_count()%2==0 for j in diag)
    assert all(wt(j)%2==0 for j in H)
    quads = [g for g in groups if len(g)==4 and not set(g)&spectator]
    assert len(quads)==6
    assert Counter(rep(reduce(xor,g)) for g in quads)==Counter({f:2 for f in F[1:]})
    for g in quads:
        assert all(sign(x,y)==1 for x,y in it.combinations(g,2))
        assert len(span(H+[g[0]^f for f in g[1:]]))==64
    assert {rep(x^y) for g in quads for x,y in it.combinations(g,2)}==forbidden-spectator
    for f,d,t,e,h in table:
        assert rep(d^t^L) in F
        assert all(rep(j) in forbidden-spectator for j in (d,t,d^f,t^f,e,h,e^d,h^t))
        assert sign(e,d)==sign(h,t)==sign(e,h)==1
        for j in (e,h):
            assert j&513==0 and sign(j,L)==-1
            assert all(sign(j,k)==(1 if k==f else -1) for k in F[1:])
        r=e^h
        assert ((r>>9)&r).bit_count()%2==0
        assert all(sign(r,k)==(1 if k==d else -1) for k in axes)
    for bits in it.product((1,-1),repeat=4):
        assert not all(bits[x]*bits[y]==-1 for x,y in it.combinations(range(4),2))
    # Possible ranks after the intersection bound, and the rank-three trace test.
    assert [r for r in range(14) if 13<=r+3*(8-r) and 13-r-8<=3]==[2,3,4,5]
    # Possible support dimensions of two complementary effects in dimension 3.
    assert {(3-z,3-o) for z in (1,2) for o in (1,2) if z+o<=3}=={(2,2),(1,2),(2,1)}
    assert all(rep(x) in forbidden for x in range(1,1<<18) if wt(x)<=2 and
               all(sign(x,g)==1 for g in H))
    # All possible dimension triples in the final rank count.
    for r,s,t in it.product(range(5),repeat=3):
        for j,k,l in it.product(range(5),repeat=3):
            if 2*r-4<=j+k and 2*s-4<=j+l:
                assert r+s+t-j-max(k,l)<=8
    def coeff(j):
        v=64*169*(j in F[1:])+64*143*(j==0)-4*169*sum(sign(j,f) for f in F[1:])
        v+=4*169*(-1)**wt(j)*sum(sign(j,f) for f in F)
        for f in [0]+sorted(forbidden):
            w=28 if f==0 else 8 if f in spectator else 4
            v-=w*(169*sign(j,f)-64*13*(j==f))
        return v
    counts=Counter(coeff(j) for j in C)
    assert max(counts)==0 and counts[0]==1752
    print("Row 0       6 commuting quadruples, 36 zero compressions, 3 matchings")
    print("Row 0       dimension bound 8, defect certificate max 0 on",counts[0],"labels")



def row_zero_relaxation():
    """Feasible rational point for the relaxation in the last section."""
    H,groups,rep,C=logical(3,0)
    codes=[
        "021 112 212 312 412 512 612 712 812",
        "032 112 212 312 412 512 612 712 812",
        "012 212 112 312 412 512 612 712 812",
        "012 112 212 412 312 512 612 712 812",
        "012 112 212 312 412 612 512 712 812",
        "012 112 212 312 412 512 612 812 712",
        "012 312 412 112 212 712 812 512 612",
        "012 113 213 313 413 713 813 513 613",
        "012 512 612 712 812 112 212 312 412",
        "012 121 221 521 621 321 421 721 821",
    ]
    orbit=representatives(H,rep,C,codes)
    assert len(set(orbit.values()))==50
    # Values in units of 1/144, keyed by the minimum integer of each orbit.
    weights={0:169*144,3243:182,17517:13,17579:13,52345:720,
             52394:234,52395:610,54333:210}
    low={rep(e^f) for g in groups for e,f in it.combinations_with_replacement(g,2)}
    a={f:weights.get(orbit[f],0) for f in C}
    entries=[(f,w,(-1)**wt(f)) for f,w in a.items() if w]
    assert len(entries)==868 and min(a.values())==0 and a[0]==169*144
    assert sum(a.values())==64*13*144
    B={}
    for e in C:
        b=s=0
        for f,w,t in entries:
            term=sign(e,f)*w
            b+=term
            s+=t*term
        assert s>=0 and 13*b>=64*a[e] and b<=13*64*144
        assert 12*64*144+64*a[e]>=b
        if e in low:
            assert 13*b==64*a[e] and (e==0 or a[e]==0)
        B[e]=Fraction(b,64*144)
    F=[0,30,52224,52254]
    T=[rep(f) for f in span([30,52224,52344])]
    assert all(B[f]==Fraction(143,12) for f in F[1:])
    assert all(B[f]==10 for f in T if f not in F)
    assert all(a[f]==0 for f in T if f)
    assert 13-sum(B[f] for f in F)/4==Fraction(13,16)
    assert sum(13-B[f] for f in T)==Fraction(61,4)>=15
    print("Barrier     row 0 scalar witness, 4096 classes, defect 13/16, rounding sum 61/4")



def calibrate():
    # Coefficients after multiplying the shadow LP identity by 512.
    def K(i,j):
        return sum((-1)**t*3**(j-t)*comb(i,t)*comb(9-i,j-t) for t in range(j+1))
    q=[10+2*K(i,1)+K(i,2)-4*(-1)**i for i in range(10)]
    assert q==[8*(i-7)**2-4-4*(-1)**i for i in range(10)]
    v=[Fraction(x,512) for x in q]
    v[1]-=Fraction(2,13)
    v[2]-=Fraction(1,13)
    assert v==[Fraction(3,4),Fraction(85,208),Fraction(31,104),Fraction(1,4),
               Fraction(1,8),Fraction(1,16),0,0,0,Fraction(1,16)]
    slack=130-169*v[0]
    assert slack==Fraction(13,4)
    assert slack*max(4/v[1],2/v[2])/169==Fraction(16,85)<1
    assert max(slack/a for a in v[1:] if a)==52<169
    # The proposal's feasible scalar vector tests the normalization.
    w=(169,0,0,0,0,0,1924,3120,1443,0)
    for j in range(10):
        b=sum(K(i,j)*x for i,x in enumerate(w))
        s=sum((-1)**i*K(i,j)*x for i,x in enumerate(w))
        assert s>=0 and 13*b>=512*w[j] and (j>2 or 13*b==512*w[j])
    print("Slack       13/4, Gram bound 16/85, proposal LP witness passes")
    # Numerical values in the rank and odd-dimension arguments.
    assert min((2*j-13)**2 for j in range(14))==1
    costs={0:0}
    for _ in range(8):
        costs={s:min(costs[s-j]+j*j for j in range(9) if s-j in costs)
               for s in range(0,min(13,max(costs)+8)+1)}
    assert costs[13]==23 and 8*costs[13]-169==15
    # Check the signs, including the balanced and unbalanced branches
    # in the repeated-eigenvalue estimate, on a rational grid.
    for i in range(201):
        a=Fraction(i,100)
        if a<=1:
            assert 1-2*(1+a)/4 == 8-(13+a)/2-1 == (1-a)/2 >= (1-a*a)/8
        else:
            assert 0>=(1-a*a)/8
    print("Rounding    odd minimum 1, eight-cell minimum 23, excess 15")


def cycle_controls():
    def nb(x):
        return (((x<<1)|(x>>8)) ^ ((x>>1)|(x<<8))) & 511
    def shift(e):
        return (e>>9)^nb(e&511)
    W={sum(1<<(int(c)-1) for c in digits) for digits in
       ('','267','459','2368','3589','23456789','147','1246','1579',
        '1234678','1345789','1235689')}
    assert len(W)==12
    errors=[f for f in range(1<<18) if wt(f)<=2]
    assert len(errors)==352
    def bad(words):
        # The cycle has no nonidentity stabilizer at these weights.
        result=[]
        for e in errors[1:]:
            h=shift(e)
            assert h
            if any(x^h in words for x in words):
                result.append(e)
        return result
    assert not bad(W)
    assert wt(1|(nb(1)<<9))==3 and {x&1 for x in W}=={0,1}
    H={x|(nb(x)<<9) for x in range(512)
       if all((x&w).bit_count()%2==0 for w in W)}
    gens=[43554,86800,169092]
    assert H==set(span(gens)) and len(H)==8
    assert all(any(g & (513<<j) for g in gens) for j in range(9))
    def synd(e):
        return sum(1<<i for i,g in enumerate(gens) if sign(e,g)<0)
    ts=[tuple(synd(e<<j) for e in (1,512,513)) for j in range(9)]
    def canon(R):
        return min(tuple(sorted(tuple(sorted(p[x] for x in t)) for t in R)) for p in gl3())
    assert canon(ts)==canon(sites(3,2))
    print("Positive    Yu et al. K=12 passes all 352 Paulis, 3 checks cover 9 sites (row 2)")
    # Pick a new word in the very same sector. It must fail detection.
    new=next(x for x in range(512) if x not in W and all(((g&511)&x).bit_count()%2==0 for g in gens))
    failures=bad(W|{new})
    assert failures
    e=failures[0]
    assert new^shift(e) in W
    print(f"Negative    added same-sector word {new}, K=13 fails on {len(failures)} errors")
    print(f"            Pauli label {e} (weight {wt(e)}) connects {new} and {new^shift(e)}")


if __name__=="__main__":
    calibrate()
    cycle_controls()
    patterns()
    assert set(SCALAR)=={(3,i) for i in range(1,13) if i!=3}|{(2,5),(2,6)}
    for key,cert in SCALAR.items():
        check_scalar(*key,cert)
    matrix_certificate()
    row_zero()
    row_zero_relaxation()
    print("PASS        12 of 13 three-check patterns excluded, plus two two-check cases.")
    print("            Row 0 and unrestricted existence remain open.")

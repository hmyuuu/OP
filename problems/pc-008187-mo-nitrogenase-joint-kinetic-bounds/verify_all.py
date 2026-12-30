#!/usr/bin/env python3
"""PC-008187. Offline rational certificates. See proof.md for the analytic steps."""
from fractions import Fraction as Q
from functools import lru_cache
from itertools import permutations

KB, PLANCK, NA = map(Q, ("1.380649e-23", "6.62607015e-34", "6.02214076e23"))
R = KB * NA / 4184
T = tuple(Q("283.15") + 10*i for i in range(5))
X = tuple((1/t - 1/T[2])/R for t in T)
IDX = range(5)
SCALE = 10**40


class Failure(Exception):
    pass


def need(test, label):
    if not test:
        raise Failure(label)


def fmt(q, digits, up=False):
    q = Q(q)
    m = 10**digits
    v = -((-q*m)//1) if up else (q*m)//1
    a, b = divmod(abs(v), m)
    return ("-" if v < 0 else "") + str(a) + "." + str(b).zfill(digits)


class I:
    """Closed rational intervals, rounded outward to 40 places after operations."""
    def __init__(self, a, b=None):
        a, b = Q(a), Q(a if b is None else b)
        need(a <= b, "empty interval")
        self.lo = Q((a*SCALE)//1, SCALE)
        self.hi = Q(-((-b*SCALE)//1), SCALE)

    def __add__(self, y):
        y = iv(y)
        return I(self.lo+y.lo, self.hi+y.hi)

    __radd__ = __add__

    def __neg__(self):
        return I(-self.hi, -self.lo)

    def __sub__(self, y):
        return self + (-iv(y))

    def __rsub__(self, y):
        return iv(y) + (-self)

    def __mul__(self, y):
        y = iv(y)
        z = (self.lo*y.lo, self.lo*y.hi, self.hi*y.lo, self.hi*y.hi)
        return I(min(z), max(z))

    __rmul__ = __mul__

    def __truediv__(self, y):
        y = iv(y)
        need(y.lo*y.hi > 0, "interval denominator")
        return self * I(1/y.hi, 1/y.lo)

    def __rtruediv__(self, y):
        return iv(y) / self

    def show(self, n=7):
        return "[" + fmt(self.lo,n) + ", " + fmt(self.hi,n,True) + "]"


def iv(x):
    return x if isinstance(x, I) else I(x)


@lru_cache(None)
def ex(x):
    """exp of an exact rational. Tail after term n is <= twice term n+1."""
    x = Q(x)
    if x < 0:
        return 1 / ex(-x)
    s = 0
    while x > Q(1,8):
        x /= 2
        s += 1
    a = p = Q(1)
    for j in range(1,25):
        a *= x/j
        p += a
    z = I(p, p+2*a*x/25)
    for _ in range(s):
        z = z*z
    return z


@lru_cache(None)
def log_small(x):
    need(1 <= x <= 2, "log range")
    z = (x-1)/(x+1)
    tot = sum(z**j/j for j in range(1,80,2))
    return I(2*tot, 2*(tot + z**81/81/(1-z*z)))


def ln(x):
    x = Q(x)
    need(x > 0, "positive log argument")
    n = 0
    while x < 1:
        x *= 2
        n -= 1
    while x >= 2:
        x /= 2
        n += 1
    return n*log_small(Q(2)) + log_small(x)


def narrow(z, lo, hi, label):
    z = iv(z)
    need(Q(lo) < z.lo <= z.hi < Q(hi), label)


# PMC13812686, Table S1 and Table 1, Mo only. Exact printed decimals.
# H2(Ar), H2(N2), NH3(N2), total electrons(Ar), total electrons(N2).
# Each value is followed by its printed +/- entry.
DATA = tuple(tuple(map(Q, line.split())) for line in (
    "0.75 0.03 0.25 0.01 0.21 0.01 1.5 0.1 1.1 0.1",
    "4.24 0.02 1.29 0.02 1.26 0.04 8.5 0.1 6.4 0.2",
    "10.45 0.20 3.18 0.05 2.89 0.03 20.1 0.4 15.0 0.2",
    "19.21 0.62 6.88 0.09 4.87 0.03 38.4 1.2 28.4 0.3",
    "27.29 1.06 10.49 0.61 5.84 0.15 54.6 2.1 38.5 1.7",
))


def row(i, source="S", direction=0, width=0, pad=0, data=DATA, sites=2):
    a, da, h, dh, n, dn, f, df, g, dg = data[i]
    d, pad = direction*Q(width), direction*Q(pad)
    n = n-d*dn-pad
    if source == "M":
        A, N = f+d*df+10*pad, g-d*dg-10*pad
    else:
        A, N = 2*(a+d*da+pad), 2*(h-d*dh-pad)+3*n
    J = n/(2*sites)
    C = 1/J
    B = C*(1-N/A)
    m = B*A/sites
    need(J > 0 and A > 0 and N > 0, "physical inputs")
    return J, C, A, N, B, m


def budgets(source, width=0, pad=0):
    # Independent rectangles. A 'C' call uses only the ammonia value.
    j = 1 if source == "C" else 4
    out = []
    for i in IDX:
        lo, hi = (T[i]*row(i,source,d,width,pad)[j] for d in (-1,1))
        need(0 < lo <= hi, "positive budgets")
        out.append((lo,hi))
    return out


def check_data(data=DATA, sites=2):
    for i in IDX:
        J, C, A, N, B, m = row(i,data=data,sites=sites)
        need(4*J == data[i][4], "site or stoichiometry")
        need(N >= 4*data[i][4] and 0 < B < C, "electron balance")
        need(2*m*J == A-N, "loss units")
    need(row(2,data=data)[2]-row(2,"M",data=data)[2] == Q(".80"), "Ar mismatch")
    need(row(2,data=data)[3] == Q("15.03"), "Mo N2 flux")


def cap(t, time):
    return R*t*ln(KB*t*time/PLANCK)


def exp_interval(z):
    return I(ex(z.lo).lo, ex(z.hi).hi)


def flat_barriers():
    print("Constant rate-equivalent barriers: 20 C simplex and other-temperature bounds")
    for s in ("C","S","M"):
        y = [p[0] for p in budgets(s)]
        g = [cap(t,v/t) for t,v in zip(T,y)]
        g_equal = g[1]-R*T[1]*ln(2)
        print(s,"20 C equal split G",g_equal.show(7))
        prof = []
        for i in (0,2,3,4):
            # One nearly exclusive wait maximizes the cold value, equal split the warm.
            extra = I(0) if i==0 else (1-T[1]/T[i])*ln(2)
            f = exp_interval((g[1]-g[i])/(R*T[i])+extra)
            need(f.hi<1, "20 C simplex suffices")
            prof.append(f.show())
        print("  maxima at 10,30,40,50 C", *prof)
    print("Nonincreasing effective barriers, 50 C maximum share and rise needed for half")
    for w,p in [(0,0),(1,".005"),(2,".005")]:
        y = budgets("C",w,p)
        cold = cap(T[1],y[1][1]/T[1])
        hot = cap(T[4],y[4][0]/T[4])
        d = (cold-hot)/(R*T[4])+(1-T[1]/T[4])*ln(2)
        f = exp_interval(d)
        rise = R*T[4]*(-ln(2)-d)
        need(f.hi<Q(".294") and rise.lo>Q(".34"), "warm envelope")
        print("  width",w,"pad",p,f.show(8),rise.show(8))
    print("Fast-pair witness G=16 each. Worst W/B in one-spread padded box")
    for s in ("S","M"):
        times = budgets(s,1,".005")
        demand = [2*PLANCK/KB*ex(16/(R*t))/times[i][0] for i,t in enumerate(T)]
        worst = I(max(a.lo for a in demand), max(a.hi for a in demand))
        need(worst.hi < Q(".576"), "strict slack")
        print(" ",s,worst.show(8))


def nominal():
    print("C, B_S, B_M in s. m_S, m_M in cycles. G(C), G(B_S), G(B_M) in kcal/mol.")
    for i, t in enumerate(T):
        J, C, A, N, B, m = row(i)
        D, b = row(i,"M")[4:]
        print(10*(i+1), "C", *(iv(v).show(6) for v in (C,B,D,m,b)),
              *(cap(t,v).show(6) for v in (C,B,D)))
    for j in (1,4):
        caps = [cap(t,row(i)[j]) for i,t in enumerate(T)]
        need(all(caps[1].hi < caps[i].lo for i in IDX if i != 1), "cold cap")
        print(("C" if j==1 else "B_S"), "minimum cap at 20 C", caps[1].show(8))
        for e in (26,29,32,36):
            print("  E", e, "required lowering", (e-caps[1]).show(6))
    print("Apparent Eyring secants from total time (kcal/mol)")
    y = [z[0] for z in budgets("C")]
    print(*( (ln(y[i]/y[i+1])/(X[i]-X[i+1])).show(5) for i in range(4)))
    print("20 C throughput bounds on a branch fixing N2 via both gates")
    for w,p in [(0,0),(1,".005")]:
        t = T[1]
        for dc,dl in [(0,0),(8,14),(9,15)]:
            time = PLANCK/(KB*t)*(ex((26-dc)/(R*t))+ex((32-dl)/(R*t)))
            limit = budgets("C",w,p)[1][1]/t/time
            need((limit.hi<1) if dc<9 else (limit.lo>1), "branch example")
            print("  width",w,"pad",p,"lowerings",dc,dl,
                  "raw time ratio C/W",limit.show(14))


def polygon(width, pad, floors=(26,32)):
    # Most permissive rectangle for the fractional times at 50 C.
    box = budgets("C",width,pad)
    y = [v[1] for v in box]
    y[4] = box[4][0]
    mat = [[y[4]/y[i]*ex(e*(X[i]-X[4])) for e in floors] for i in IDX]
    for j,k in enumerate((1,0)):
        need(all(mat[k][j].lo > mat[i][j].hi for i in IDX if i != k), "active row")
    need(all(mat[1][j].lo > mat[i][j].hi for i in (2,3,4) for j in (0,1)), "domination")
    return mat, y[4]


def rates():
    for w,p in [(0,0),(1,".005")]:
        mat, y = polygon(w,p)
        print("50 C test. Width", w, "pad", p, "rows 10,20,30,40,50 C")
        for line in mat:
            print(" ", *(u.show(6) for u in line))
        a,b = mat[0]
        c,d = mat[1]
        need(c.hi < d.lo and b.lo > a.hi, "sum bound")
        det = b*c-a*d
        need(det.lo > 0, "vertex")
        print("  vertex", ((b-d)/det).show(), ((c-a)/det).show())
        print("  max combined fraction", (1/c).show(8), "max cleavage", (1/b).show(8))
        print("  min rates", (c*T[4]/y).show(6), (b*T[4]/y).show(6))
        test = [sum(line[j]*T[4]/(y*k) for j,k in enumerate((30,100))) for line in mat]
        need(test[4].hi < 1 and test[1].lo > 1 and test[0].lo > 1, "pair control")
        print("  example (30,100) time ratios", *(v.show(5) for v in test))
    print("Residual comparison 20 to 50 C. m20_max, m50_min, max slope, max share at H>=26")
    for s in ("S","M"):
        for w,p in [(0,0),(1,0),(1,".005")]:
            B,m = row(1,s,1,w,p)[4:]
            D,n = row(4,s,-1,w,p)[4:]
            ratio = B*T[1]/(D*T[4])
            dx = X[1]-X[4]
            h = ln(ratio)/dx
            v = ratio*ex(-26*dx)
            need((m<n) == (s=="S" or p==0), "constant-loss test")
            need(h.hi < Q("10.77") and v.hi < Q(".089"), "slope ceiling")
            print(s, w,p, *(iv(x).show(6) for x in (m,n,h,v)), "m separated", m<n)

# Each string specifies a rational trial function. Pair order H1,H2,a1,a2.
# Band order Hmid,a0,amid,a36. No optimizer is required for verification.
TRIALS = (
    ("C",0,"0",
     "4.13158431715 34.49467589559 304.70961561369 77.37262969505", "0.910619899",
     "8.08131001546 108.53191455019 213.82839304180 63.05295509377", "0.918558741"),
    ("C",1,"0.005",
     "3.83415894238 32.53400899764 296.81719349006 94.49246231598", "0.943906270",
     "12.00714124890 149.85216658198 190.35599348293 57.23892588075", "0.958710809"),
    ("C",2,"0.005",
     "3.58497003800 31.16905007179 289.73804006494 110.07935203148", "0.974319968",
     "14.30847085069 163.50058815452 190.77010667392 52.80907275895", "0.992017741"),
    ("S",0,"0",
     "3.32461260209 32.17999025271 75.28162515180 22.92202287874", "0.833328212",
     "12.55029143765 42.78994880882 43.85581553656 13.10135839544", "0.846425699"),
    ("M",0,"0",
     "2.31498251012 34.03027718831 71.71067409472 21.57133102972", "0.876201582",
     "10.93718570947 47.53858612967 30.37242635677 16.40301550393", "0.885895414"),
)

# Critical half-width multipliers. Each is tested on BOTH sides.
THRESHOLDS = (
    ("C",2,"0.005","2.8025023", "3.32047750027 30.07352484875 282.18851490940 124.85057347024"),
    ("C",3,"0.005","2.2390833", "14.82124962610 166.03438052684 191.71107069476 51.61625907100"),
    ("S",2,"0","0.6653997", "4.45795868220 30.89522866830 86.10638313932 24.51160831946"),
    ("S",3,"0","0.6057748", "12.33861594897 39.00237935665 60.66982611164 11.59609442686"),
    ("M",2,"0","0.4186531", "2.28158599815 30.80769671354 73.25192136496 28.37500701623"),
    ("M",3,"0","0.3696549", "16.19086964702 52.60409211171 36.60568892096 12.98464377884"),
)


def trial(kind, spec):
    a,b,c,d = map(Q,spec.split())
    terms = [(a,c),(b,d)] if kind==2 else [(0,b),(a,c),(36,d)]
    need(all(v>0 for h,v in terms), "positive weights")
    if kind==3:
        need(0<a<36, "interior exponent")
    return [sum(v*ex(h*x) for h,v in terms) for x in X]


def determinant(m):
    acc = I(0)
    for p in permutations(range(4)):
        term = I(1)
        for i,j in enumerate(p):
            term *= m[i][j]
            if sum(k>j for k in p[:i])%2:
                term = -term
        acc += term
    return acc


def dual(h, flip=False):
    # An EXACT null vector is defined by signed minors of the real matrix.
    # Intervals enclose its entries, without treating rounded numbers as zeros.
    v = [ex(h*x) for x in X]
    rows = [[I(1)]*5, v, [a*x for a,x in zip(v,X)], [ex(36*x) for x in X]]
    minors = [(-1)**j*determinant([r[:j]+r[j+1:] for r in rows]) for j in IDX]
    lam = [z/minors[-1] for z in minors]
    if flip:
        lam[1] = -lam[1]
    need(all((lam[i]*(-1)**i).lo > 0 for i in IDX), "dual signs")
    return lam


def upper(kind, spec, box):
    if kind == 2:
        f = trial(kind,spec)
        return I(max(f[i].hi/box[i][0] for i in (0,2,4)) /
                 min(f[i].lo/box[i][1] for i in (1,3))), None
    lam = dual(Q(spec.split()[0]))
    pos = sum(lam[i]*box[i][0] for i in (0,2,4))
    neg = -sum(lam[i]*box[i][1] for i in (1,3))
    return neg/pos, (lam,pos)


def coverage(kind, spec, box, expected):
    f = trial(kind,spec)
    scale = max(f[i].hi/box[i][1] for i in IDX)
    low = min(f[i].lo/box[i][0] for i in IDX)/scale
    up, cert = upper(kind,spec,box)
    need(0 < low <= up.hi < 1, "ordered fraction")
    enclosure = I(low,up.hi)
    need(enclosure.hi-enclosure.lo < Q("1e-9"), "tight coverage")
    narrow(enclosure,Q(expected)-Q("1e-9"),Q(expected)+Q("1e-9"),"reported coverage")
    return enclosure,cert


def critical(s,kind,pad,mid,spec):
    mid,eps = Q(mid), Q(".000001")
    left, right = (budgets(s,w,pad) for w in (mid-eps,mid+eps))
    up,_ = upper(kind,spec,left)
    need(up.hi < 1, "no exact fit at left")
    f = trial(kind,spec)
    need(all(a < u.lo <= u.hi < b for (a,b),u in zip(right,f)), "fit at right")
    return I(mid-eps,mid+eps)


def global_tests():
    print("Optimal minimum fraction, pair then [0,36] spectrum")
    for s,w,pad,pair,q2,band,q3 in TRIALS:
        box = budgets(s,w,pad)
        a,_ = coverage(2,pair,box,q2)
        b,(lam,pos) = coverage(3,band,box,q3)
        print(s,w,pad, a.show(9), b.show(9))
        print("  signed minors normalized", *(l.show(7) for l in lam))
        if s != "C":
            z = [2*T[i]/row(i,s)[2] for i in IDX]
            mmax = min(row(i,s)[5] for i in IDX)
            dot = sum(a*t for a,t in zip(lam,z))
            need(dot.lo>0,"baseline sign")
            bound = b + mmax*dot/pos
            need(bound.hi < (Q(".888") if s=="S" else Q(".953")), "baseline bound")
            print("  upper certificate allowing constant cycle loss",bound.show(8))
    print("Critical width for exact fit. 2 = pair, 3 = spectrum.")
    for args in THRESHOLDS:
        print(*args[:3], critical(*args).show(7))


def negative_controls():
    # A control succeeds only when the target check rejects for the intended reason.
    def reject(label, reason, fn):
        try:
            fn()
        except Failure as err:
            need(str(err)==reason, "unexpected rejection: "+label)
            print("REJECT",label,"|",reason)
        else:
            raise Failure("mutation survived: "+label)

    def altered(j,new):
        v = [list(r) for r in DATA]
        v[2][j] = Q(new)
        return v

    box = budgets("C")
    p,q,b,r = TRIALS[0][3:]
    reject("one site per dimer","site or stoichiometry",lambda: check_data(sites=1))
    reject("silently repair Ar to 10.05","Ar mismatch",lambda: check_data(altered(0,"10.05")))
    reject("change 30 C H2 under nitrogen","Mo N2 flux",lambda: check_data(altered(2,"3.19")))
    reject("exchange step floors","active row",lambda: polygon(0,0,(32,26)))
    reject("perturb pair weight","tight coverage",
           lambda: coverage(2,p.replace("304.7","303.7"),box,q))
    reject("promote band optimum to 0.95","reported coverage",lambda: coverage(3,b,box,".95"))
    reject("flip a dual coefficient","dual signs",lambda: dual(Q(b.split()[0]),True))
    reject("move exact fit to smaller box","fit at right",
           lambda: critical("C",2,".005","2.79",THRESHOLDS[0][4]))


def main():
    print("PC-008187 | rational interval audit | no statistical inference")
    check_data()
    nominal()
    flat_barriers()
    rates()
    global_tests()
    negative_controls()
    print("PASS | analytic implications and source transcription require human review")


if __name__ == "__main__":
    main()

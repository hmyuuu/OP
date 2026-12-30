"""PC-14231. Integer enclosures of contour integrals, no data files or network."""
from fractions import Fraction as F
from itertools import accumulate
from math import factorial


class Failure(Exception):
    pass


def need(test, msg):
    if not test:
        raise Failure(msg)


S = 10**12
P = 3141592653589  # floor(pi*S)
U = 10**6
A = 3866  # lattice constant times 1000
# k00, k40 (thousandths), omega*tau, err, alpha+beta, err (hundredths)
TABLE = {
    '15a': (730, 38, 27, 1, 31, 2),
    '15b': (730, 34, 28, 2, 32, 3),
    '17':  (729, 35, 29, 2, 29, 3),
    '20':  (728, 33, 26, 2, 36, 4),
    '32':  (726, 37, 21, 2, 42, 3),
    '35':  (725, 30, 21, 2, 45, 3),
}


def check_pi(p):
    def atan(q):
        a = sum(F((-1)**j, (2*j+1)*q**(2*j+1)) for j in range(16))
        return a, a + F(1, 33*q**33)
    lo, hi = atan(5)
    a, b = atan(239)
    need(p < S*(16*lo-4*b) < S*(16*hi-4*a) < p+1, "pi enclosure")
    need(F(4, 5)**19 / factorial(19) < F(1, S), "Taylor tail")


def cs(x):
    # Input an integer in units 1/S. Reduce by nearest multiple of pi/2.
    k = (4*x + P)//(2*P)
    y = x - (k*P)//2
    need(abs(k) <= 17 and 5*abs(y) <= 4*S, "trig domain")
    u, v = S, 0
    for j in range(18, 0, -1):
        u, v = S - (v*y)//(j*S), (u*y)//(j*S)
    return ((u,v), (-v,u), (-u,-v), (v,-u))[k % 4]


def angle(deg):
    return P*deg//180


def basis(t):
    x, y = cs(t)
    c, s = cs(4*t)
    return x, y, c, s


def point(row, b):
    x, y, c, s = b
    k, h = TABLE[row][:2]
    r = A*(k*S - h*c)//U
    dr = 4*A*h*s//U
    return (r*x//S, r*y//S, (dr*x-r*y)//S, (dr*y+r*x)//S,
            -A*c*x//(1000*S), -A*c*y//(1000*S))


def jet(d, gx, gy, ux, uy, vx, vy, width, err):
    # Derivative w.r.t. k40, error from angle bin and curvature.
    return (d, (gx*ux+gy*uy)//S,
            abs(gx*vx+gy*vy)*width//(S*S)+err)


def jets(row, deg, grid):
    # At each midpoint form D, derivative with respect to k40 and total
    # remainder including the whole angle bin. Units 1/S.
    n = len(grid)
    w = (P+n)//n
    dp = 8*S*3//1000 + 4*w
    nonlinear = 3*w*w//S + 20*3*w//1000
    err = dp*dp//(2*S) + 5*nonlinear + 100000
    out = [[], []]
    ax, ay, _, _, hx, hy = point(row, basis(angle(deg)))
    for b in grid:
        x, y, vx, vy, dx, dy = point(row, b)
        x, y = ax-x, ay-y
        ux, uy = hx-dx, hy-dy
        cx, sx = cs(x)
        cy, sy = cs(y)
        out[0].append(jet(2*S+cx+cy, -sx, -sy, ux, uy, -vx, -vy, w, err))
        ex = x-P if x >= 0 else x+P
        ey = y-P if y >= 0 else y+P
        if min(abs(x),abs(y)) <= dp+100000:
            # May cross a seam. The nearest-image distance is Lipschitz.
            out[1].append(((ex*ex+ey*ey)//(2*S), 0, 5*dp+100000))
        else:
            out[1].append(jet((ex*ex+ey*ey)//(2*S), ex, ey, ux, uy,
                              -vx, -vy, w, err))
    return out


def grid_data(n):
    need(n >= 4096, "angular mesh")
    return [basis((2*i+1)*P//n) for i in range(n)]


def weights(grid, beta):
    # beta in hundredths. Bounds on n times the normalized cell mass.
    n = len(grid)
    e = 2 + (3*U*10)//(n*n)
    return [(U+beta*b[2]//(100*U)-e, U+beta*b[2]//(100*U)+e) for b in grid]


def bound(j, side, l=-3000, r=3000):
    # side = -1 lower, +1 upper. Offsets in millionths of inverse Angstrom.
    d, g, err = j
    h = r if side*g>=0 else l
    return max(0, d+g*h//U+side*err)


def events(arr, weights_at_beta, coeff):
    # For a lower bound, put positive mass late and negative mass early.
    positive = coeff > 0
    side = 1 if positive else -1
    return [(bound(j,side), coeff*w[0 if positive else 1])
            for j,w in zip(arr,weights_at_beta)]


def prefix(data):
    # Negatives before positives at ties only strengthens this test.
    lev = 0
    low = None
    for d, step in sorted(data):
        lev += step
        if lev < 0:
            raise Failure("cap deficit at %d, signed mass %d" % (d,lev))
        if step < 0 and (low is None or lev < low):
            low = lev
    need(low is not None, "empty cap test")
    return low


def dopetest(hi, lo, wh, wl, penalty):
    # In percent, (100 + penalty)*L10 - 100*L38 - 100*H12 + 100*H38
    data = (events(lo[10], wl, 100+penalty) + events(lo[38], wl,-100)
            + events(hi[12], wh,-100) + events(hi[38], wh,100))
    return prefix(data)


def contour(row, grid, angles):
    pairs = {a:jets(row,a,grid) for a in angles}
    return [{a:pair[i] for a,pair in pairs.items()} for i in range(2)]

def polytest(cont, weights_at_beta, threshold, l, r, mesh=800, limit=80):
    # P(z) lower bound on 100*(G10+G45)-threshold*G0.
    # Round positive exponents up, negative ones down.
    p = [0]*(20*mesh+1)
    for a, c in [(10,100),(45,100),(0,-threshold)]:
        pos = c>0
        for j,w in zip(cont[a], weights_at_beta):
            d = bound(j, 1 if pos else -1, l,r)
            i = (d*mesh+(S-1 if pos else 0))//S
            p[i] += c*w[0 if pos else 1]
    need(sum(p)>0,"polynomial at one")
    for k in range(1,limit+1):
        p = list(accumulate(p))
        need(p[-1] >= 0, "negative tail")
        if min(p)>=0:
            return k
    raise Failure("polynomial unresolved")

def vertices(drift):
    b = [(-10,-10),(10,10)]
    if drift:
        b.extend([(-10+drift,-10),(-10,-10+drift),
                  (10-drift,10),(10,10-drift)])
    return b


def fitbox(h, l, penalty, drift, central=False):
    def cos_bounds(deg):
        c = cs(angle(4*deg))[0]
        return F(c-100,S), F(c+100,S)
    c10, c12, c38 = map(cos_bounds, (10,12,38))
    p = 1+F(penalty,100)
    margins, ratios = [], []
    for bh,bl in vertices(drift):
        _,_,x,dx,a,da = TABLE[h]
        _,_,y,dy,b,db = TABLE[l]
        if central:
            dx = dy = da = db = 0
        need(a-da > bh and b-db > bl and y > dy, "rate box domain")
        u = (a-da-bh)*(c12[0]-c38[1])/(x+dx)
        v = (100*(p-1)+(b+db-bl)*(p*c10[1]-c38[0]))/(y-dy)
        need(u>0 and v>0, "fit signs")
        margins.append(u-v)
        ratios.append(u/v)
    return min(margins), min(ratios)


def fitcheck(h, l, penalty, drift, margin, ratio):
    m, r = fitbox(h,l,penalty,drift)
    need(m > F(margin,1000), "fit excess")
    need(r > F(ratio,1000), "scale gap")
    return m, r


# All printed decimals are rounded down by integer division.
def down(q):
    z = q*10000//1
    return "%d.%04d" % (z//10000,z%10000)


def reject(label, why, fn, *args):
    try:
        fn(*args)
    except Failure as e:
        need(str(e).startswith(why), "unexpected failure: "+str(e))
        print("REJECT",label,"("+why+")")
        return
    raise Failure("mutation survived: "+label)


def cap_suite():
    g = grid_data(8192)
    weights_at = {b:weights(g,b) for b in [-10,-7,7,10]}
    low = {row:contour(row,g,[10,38]) for row in ('17','15a','15b')}
    print("Caps: 8192 cells, D=L,E, k40 +/-0.003")
    for h, p, drift in [('35',7,3),('32',10,0)]:
        high = contour(h,g,[12,38])
        for l in low:
            masses = [dopetest(high[i],low[l][i],weights_at[bh],weights_at[bl],p)
                      for i in range(2) for bh,bl in vertices(drift)]
            print("PASS caps %s/%s penalty=%d%% drift=%d/100 vertices x metrics=%d min_after_loss=%d"
                  % (h,l,p,drift,len(masses),min(masses)))
            if h=='32' and l=='15b':
                m,r = fitbox(h,l,p,drift,True)
                need(m>0 and r>1, "central values")
                print("  central only: excess > %s, ratio > %s" % (down(m),down(r)))
            else:
                m,r = fitcheck(h,l,p,drift,0,1000)
                print("  box: excess > %s, ratio > %s" % (down(m),down(r)))
        if h=='35':
            m,r = fitcheck(h,'17',7,3,323,1137)
            m,r = fitcheck(h,'17',7,0,512,1206)
            print("PASS 35/17 common beta: excess > %s, ratio > %s" % (down(m),down(r)))
            wh,wl = weights_at[10],weights_at[-10]
            reject("delete cap allowance", "cap deficit", dopetest,
                   high[0],low['17'][0],wh,wh,0)
            reject("allow opposite beta extremes", "cap deficit", dopetest,
                   high[0],low['17'][0],wh,wl,7)
            reject("replace 12 degrees by 0", "cap deficit", dopetest,
                   {12:jets('35',0,g)[0],38:high[0][38]},low['17'][0],wh,wh,7)


def slowtest(numerator):
    # Lower bound I_tanh(2) by a finite geometric expansion on [0,1].
    lower = 2*sum(F((-1)**j,4*j+1) for j in range(128))-1
    upper = F(P+1,2*S)-1
    need(lower > F(numerator,100)*upper, "doubling bound")
    need(1-F(1,10)/(2*F(numerator,100)-2) >= F(23,28), "slow fraction")


def thermal_suite():
    g = grid_data(4096)
    ws = [weights(g,b) for b in (-10,10)]
    print("Laplace: 4096 cells, mesh=800, D=L,E, bounds=0.93,0.90")
    for row in TABLE:
        arrays = contour(row,g,[0,10,45])
        gap = min(bound(j,-1) for cont in arrays for j in cont[0])
        need(gap > 98*S//1000, "antinodal detuning")
        counts = []
        for i,threshold in enumerate([93,90]):
            v = [polytest(arrays[i],w,threshold,l,l+1000)
                 for w in ws for l in range(-3000,3000,1000)]
            counts.append(max(v))
        print("PASS %s 24 polynomials, max prefix orders L=%d E=%d"
              % (row,counts[0],counts[1]))
        if row=='15a':
            reject("raise shape constant to 1.25", "negative tail", polytest,
                   arrays[0],ws[1],125,-3000,-2000)
    slowtest(128)
    print("PASS antinodal D > 0.098, fast doubling > 2.56, slow fraction >= 23/28")
    reject("increase fast doubling to 2.60", "doubling bound", slowtest,130)
    # cos^2(20 degrees) = (1+cos(40 degrees))/2
    q = (1+F(cs(angle(40))[0]+100,S))/2
    need(q<F(884,1000), "harmonic value")
    for c,err in [(93,15),(90,5)]:
        need(F(c,100)-q > (2+F(c,100))*F(err,1000), "shape separation")
    print("PASS harmonic and relative sup error floors L=0.015 E=0.005")


def main():
    check_pi(P)
    print("PC-14231 | exact integer and rational verification")
    print("PASS Machin enclosure and Taylor remainder")
    cap_suite()
    reject("overstate common-beta gain", "scale gap", fitcheck,
           '35','17',7,0,0,1250)
    reject("claim box separation for 32/15b", "fit excess", fitcheck,
           '32','15b',10,0,0,1000)
    thermal_suite()
    reject("shift pi enclosure", "pi enclosure", check_pi,P+1)
    print("PASS all certificates and 8 rejected mutations")


if __name__ == "__main__":
    main()

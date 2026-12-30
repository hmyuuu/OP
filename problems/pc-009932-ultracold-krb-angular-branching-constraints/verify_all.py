#!/usr/bin/env python3
"""PC-009932. Offline certificates. No external files, libraries or random numbers."""
from fractions import Fraction as F
from math import isqrt, factorial as fac, prod
from functools import lru_cache
from itertools import combinations

# arXiv 2012.15842v1 Fig S4, object 891, and Table S4.
# K R  blue cm-x cm-y  red cm-y  screened n  background  background SD
DATA = """
0 1 788.1524885 49.3090616 60.6393572 2 0.2 0.4
0 3 771.3210499 59.4594237 60.6393572 11 0.6 0.7
0 5 741.0246927 51.3622346 60.6393572 2 0.6 0.7
0 7 697.2641496 66.0532401 60.6393572 11 0.5 0.8
0 9 640.0417416 69.1408679 60.6393572 16 1.1 1
0 11 569.3574077 75.0644308 60.6393572 24 1.4 1.3
0 13 485.2142626 68.7352935 60.6393572 31 1.2 1.1
0 15 387.6146578 64.263249 60.6393572 29 2 1.4
0 17 276.5616167 65.4521661 60.6393572 12 0.4 0.7
0 19 152.0574447 66.5633785 60.6393572 21 0.2 0.4
2 1 762.8780602 58.152009 81.0088026 5 0.3 0.6
2 3 746.0466216 102.342362 101.3782174 12 0.5 0.8
2 5 715.7502644 93.9275397 101.3782174 21 1.7 1.2
2 7 671.9905153 76.3158051 101.3782174 13 1.4 1.3
2 9 614.7673133 103.2704196 101.3782174 26 1.9 1.5
2 11 544.0830404 91.1524117 101.3782174 25 3.1 1.7
2 13 459.9406588 106.7850724 101.3782174 53 2.6 1.6
2 15 362.3410235 92.222373 101.3782174 39 3 1.6
2 17 251.2872342 93.0403054 101.3782174 47 2 1.2
2 19 126.7830699 109.2878516 101.3782174 144 2 1.3
4 1 703.9070407 70.7752356 81.0088026 7 0.4 0.8
4 3 687.0756633 104.6233938 121.7476628 28 2.3 1.5
4 5 656.7793061 159.5786888 142.1170777 43 3.8 2
4 7 613.018763 121.4607998 142.1170777 42 3.2 1.6
4 9 555.7962939 160.7899274 142.1170777 44 3.2 1.7
4 11 485.112021 171.7957604 142.1170777 112 8.8 2.8
4 13 400.9689065 131.9390621 142.1170777 67 4.4 2
4 15 303.3692712 139.4123668 142.1170777 101 8.2 2.8
4 17 192.31623 151.6483222 142.1170777 112 3.6 1.9
4 19 67.8118291 178.1950093 142.1170777 207 2.6 2
6 1 611.242484 90.2609301 81.0088026 17 0.6 0.7
6 3 594.4111066 120.8302694 121.7476628 18 1 1
6 5 564.1147494 156.3444517 162.4865078 34 2.8 1.7
6 7 520.3550003 181.3012765 182.8559379 91 3.4 1.7
6 9 463.1317678 171.0980977 182.8559379 73 4.1 1.8
6 11 392.4474643 168.3800338 182.8559379 86 7 2.7
6 13 308.3051132 126.6600854 182.8559379 56 3.3 1.7
6 15 210.7054932 224.4003399 182.8559379 220 8.7 2.7
6 17 99.6517573 140.2405051 182.8559379 123 3.3 1.9
8 1 484.8920857 79.8216883 81.0088026 30 2.4 1.6
8 3 468.0607082 120.3651406 121.7476628 52 4.2 2.2
8 5 437.764351 149.5628817 162.4865078 74 10.1 3.8
8 7 394.0038384 228.4244741 203.225368 137 6.1 2.2
8 9 336.7806059 278.1449388 223.5947981 228 10.5 3
8 11 266.0970659 213.5559056 223.5947981 145 10.5 3.1
8 13 181.9539514 248.9955761 223.5947981 254 7.2 2.2
8 15 84.354255 369.6589334 223.5947981 684 17.6 3.9
10 1 324.8627777 62.0393882 81.0088026 33 2.8 1.7
10 3 308.0313697 86.8239821 121.7476628 26 2.7 1.6
10 5 277.7350125 157.7660249 162.4865078 122 8.9 3
10 7 233.9744847 183.7267175 203.225368 151 4.8 2.5
10 9 176.7520615 241.4523585 243.9642282 287 9.7 3
10 11 106.0679718 279.5824166 264.3336583 428 11.1 3.3
12 1 131.166806 85.341999 81.0088026 106 1.2 1
12 3 114.335566 100.8674986 121.7476628 119 2 1.4
12 5 84.0392164 238.0489002 162.4865078 311 4 2
12 7 40.2789978 54.3076531 203.225368 31 5.3 2.1
"""
# Sparse bases found by exploratory linear programming. j.row means the
# cumulative step at the recoil of that zero-based row. After /, signed
# ONE-based rows identify upper (+) and lower (-) equalities.
BASES = {
    'raw': '7.55 15.55 4.51 11.24 7.31 3.52 14.55 6.22 3.42 19.46 12.55 22.29 5.31 17.55 13.43 10.55 8.55 16.29 6.32 20.52 9.4 4.22 2.32 10.46 1.52 6.42 / 3 11 14 37 39 49 -1 -2 -4 -5 -6 -7 -8 -10 -12 -20 -30 -31 -32 -40 -41 -43 -44 -47 -53 -54 -56',
    'all': '6.51 5.12 11.5 7.31 13.41 5.52 19.46 12.55 22.29 10.55 3.11 17.55 4.52 15.55 8.55 16.29 13.35 7.55 9.4 4.22 2.32 10.46 1.22 3.31 / 3 11 14 37 39 49 -1 -2 -5 -6 -7 -10 -12 -20 -21 -30 -31 -32 -40 -43 -44 -47 -53 -54 -56',
    'noA': '7.43 14.42 14.55 20.29 9.40 7.31 10.55 17.55 19.19 11.55 16.29 11.26 8.55 4.52 3.23 12.55 15.29 2.42 5.12 13.34 9.23 2.52 7.55 3.1 4.21 11.15 1.52 / 11 14 18 19 37 48 -1 -2 -3 -5 -6 -7 -9 -10 -12 -21 -25 -30 -31 -32 -40 -41 -42 -43 -44 -50 -54 -56',
    'two': '12.54 14.55 8.55 10.55 17.29 11.5 20.46 19.46 5.30 7.46 12.52 22.29 12.55 1.22 15.7 13.25 3.23 4.31 9.23 12.43 2.33 / 37 39 48 49 -1 -2 -6 -7 -8 -10 -12 -20 -22 -23 -30 -31 -32 -44 -47 -53 -54 -56',
    'twoB': '9.33 5.51 6.35 10.55 12.55 13.55 16.29 15.17 4.52 11.24 8.24 19.29 17.29 8.55 7.3 3.12 22.29 9.47 10.43 4.20 20.29 / 18 37 48 -2 -4 -5 -6 -8 -10 -12 -17 -20 -22 -23 -30 -31 -40 -43 -44 -50 -53 -56',
    'r0': '7.46 6.43 3.52 15.29 8.46 16.55 11.32 9.14 20.46 5.43 22.29 1.0 14.17 17.19 19.52 22.46 6.21 13.55 8.55 10.55 / 18 37 39 49 -1 -3 -5 -6 -10 -12 -20 -22 -23 -30 -31 -43 -44 -47 -53 -54 -56',
    'r1A': '11.5 19.29 4.42 5.52 14.55 3.52 16.29 1.42 14.42 3.43 17.29 20.19 7.55 6.52 11.55 20.29 13.55 15.29 13.41 12.55 9.14 / 1 18 19 37 -3 -5 -6 -7 -8 -9 -10 -20 -26 -30 -43 -44 -48 -50 -53 -54 -55 -56',
    'r1C': '16.43 20.19 8.55 20.45 5.52 2.10 9.55 3.52 11.32 19.19 17.55 16.29 22.29 15.55 12.55 13.16 1.51 20.46 7.55 10.55 7.13 4.52 / 14 37 39 48 -1 -2 -5 -6 -7 -9 -10 -11 -20 -22 -30 -31 -38 -43 -44 -47 -53 -54 -56',
    'r1D': '13.43 14.42 10.47 5.52 2.11 9.55 3.10 11.32 19.19 17.55 16.29 22.29 15.55 12.55 7.55 1.51 20.46 22.46 / 8 18 37 48 55 -1 -2 -6 -7 -10 -11 -20 -23 -30 -43 -44 -47 -53 -56',
    'r2A': '6.52 9.54 2.52 9.36 11.43 17.45 11.53 15.27 9.37 16.29 12.51 12.52 20.29 5.52 13.52 17.29 14.52 8.43 7.43 14.43 19.29 4.52 15.29 11.5 15.7 22.29 8.52 1.52 16.43 3.1 7.3 10.43 / 1 11 14 16 18 20 22 24 27 37 49 -2 -3 -4 -5 -6 -7 -8 -9 -10 -19 -26 -30 -31 -38 -41 -44 -46 -50 -52 -53 -54 -55',
    'r2D': '22.46 17.44 8.43 16.29 15.43 13.44 4.52 7.3 13.34 7.43 9.43 15.29 4.51 2.51 1.51 10.46 13.16 14.46 20.29 13.25 11.52 11.43 13.42 5.52 12.46 6.52 22.29 19.46 3.1 11.51 19.9 / 11 14 16 17 18 20 21 22 24 27 29 35 37 48 55 -1 -2 -4 -5 -6 -7 -9 -10 -19 -30 -31 -44 -47 -50 -52 -53 -54',
    'new': '8.23 15.29 4.43 14.55 8.43 9.31 4.20 10.55 11.5 17.29 13.42 7.55 5.43 16.29 18.19 3.20 13.6 3.1 1.43 20.29 12.55 22.46 19.9 / 18 19 27 49 55 -1 -2 -3 -5 -6 -7 -9 -10 -11 -12 -20 -22 -23 -30 -33 -43 -44 -47 -56',
}


def check(ok, label):
    if not ok:
        raise AssertionError(label)


def nearest(x, unit):
    return (2*x*unit + 1) // 2


def dec(x, places=6):
    u = 10**places
    v = nearest(abs(x), u)
    return ('-' if x < 0 else '') + str(v//u) + '.' + str(v % u).zfill(places)


def ceilroot(x):
    s = isqrt(x.numerator // x.denominator)
    return s + (s*s < x)


A, B, C, D, E, H, I, F1, G, J = 46, 55, 48, 38, 36, 53, 9, 17, 39, 47
R = tuple(range(56))  # last row is the exceptional threshold
Y0, SY = F('47.0597371'), F('48.27555')
X0, SX = F('37.5989646'), F('76.8943')
alpha = F(11, 100)
err = F(1, 1000)
pairs, T, dim, channels, p, sd, counts = {}, {}, {}, {}, {}, {}, {}


def load_data(data):
    for i, line in enumerate(data.strip().splitlines()):
        a, b, x, y, red, n, m, sig = line.split()
        a, b, n = int(a), int(b), int(n)
        x, y, red, m, sig = map(F, (x, y, red, m, sig))
        check(a % 2 == 0 and b % 2 == 1, 'rotor parity')
        pairs[i] = a, b
        u, v = a*(a+1), b*(b+1)
        T[i] = (F('9.7711') - F('.05478155')*u + F('.000000078641')*u*u
                - F('.02188943')*v + F('.0000000129507')*v*v)
        channels[i] = {(j, L) for j in range(abs(a-b), a+b+1)
                       for L in range(0, a+b+2, 2) if abs(j-L) <= 1 <= j+L}
        dim[i] = len(channels[i])
        check(dim[i] == 3*min(a, b)+2, 'channel count')
        check(abs((red-Y0)/SY-F(100*dim[i],711)) < F(2,10**6), 'red height')
        check(abs((x-F('2.0013448')-X0)/SX-T[i]-F('.0075')) < F(7,10**6), 'energy label')
        p[i] = F(nearest((y-Y0)/SY, 10000), 10000)
        counts[i] = n, m, sig
        check(n > m and sig > 0, 'signal')
        sd[i] = F(ceilroot((10000*p[i])**2 * ((n+sig**2)/(n-m)**2 + alpha**2)), 10000)
    check(list(pairs.values()) == [(2*r,2*k+1) for r,length in
          enumerate((10,10,10,9,8,6,4)) for k in range(length)], 'ordering')
    check(len(set(T.values())) == 57 and min(T.values()) > 0, 'recoils')
    check(sum(dim.values()) == 711 and sum(p.values()) == F('100.0036'), 'totals')
    check([pairs[i] for i in (A,B,C,D,E,H,I,F1,G,J)] ==
          [(8,15),(12,5),(10,3),(6,17),(6,13),(12,1),(0,19),(2,15),(8,1),(10,1)], 'index')


load_data(DATA)


def eta(i, eps=err):
    return 1-dim[i]*eps


def bounds(b, delta=err):
    low = {i:max(F(0),p[i]-delta-b*sd[i]) for i in R}
    high = {i:p[i]+delta+b*sd[i] for i in R}
    return low, high


# Each side counts incidences in EVERY upper recoil set at fixed j,L.
def dominance(left, right):
    for c in set.union(*(channels[i] for i in left)):
        pos = sorted((T[i] for i in left if c in channels[i]), reverse=True)
        neg = sorted((T[i] for i in right if c in channels[i]), reverse=True)
        if len(pos) > len(neg) or any(x > y for x,y in zip(pos,neg)):
            return False
    return True


WA = ((A,H),(C,D))
WB = ((B,I),(E,))
WQ = ((4,6,30,43),(13,15,17,21))
WN = ((B,),(C,F1))
WAC = ((A,),(C,D))
WAG = ((A,),(G,J,D))
WBE = ((B,),(E,))
witnesses = (WA, WB, WQ, WN, WAC, WAG, WBE)


def cap(w, b, delta=err, eps=err):
    left, right = w
    check(dominance(left,right), 'dominance')
    lo, hi = bounds(b,delta)
    return sum(lo[i] for i in left) / sum(hi[i]/eta(i,eps) for i in right)


def crossing(w):
    left, right = w
    check(dominance(left,right), 'crossing dominance')
    gap = sum(p[i]-err for i in left) - sum((p[i]+err)/eta(i) for i in right)
    speed = sum(sd[i] for i in left) + sum(sd[i]/eta(i) for i in right)
    b = gap/speed
    check(b>0 and cap(w,b)==1 and all(p[i]-err-b*sd[i]>0 for i in left), 'crossing')
    return b


def solve(mat):
    # Gauss-Jordan on a small nonsingular rational basis.
    n = len(mat)
    for c in range(n):
        h = next((i for i in range(c,n) if mat[i][c]), None)
        check(h is not None, 'basis rank')
        mat[c], mat[h] = mat[h], mat[c]
        pivot = mat[c][c]
        mat[c] = [v/pivot for v in mat[c]]
        for i in range(n):
            if i != c and mat[i][c]:
                s = mat[i][c]
                mat[i] = [x-s*y for x,y in zip(mat[i],mat[c])]
    return [r[-1] for r in mat]


def feasible(name, omit, b, rho, delta=err, eps=err, changed=None):
    use = set(R)-set(omit)
    lo, hi = bounds(b,delta)
    raw, active = (changed or BASES[name]).split('/')
    keys = [tuple(map(int,t.split('.'))) for t in raw.split()]
    for j, r in keys:
        check(r in use and any(k == j for k,L in channels[r]), 'bad step')
    def row(i):
        return [F(int(T[i]>=T[r] and any(k == j for k,L in channels[i]))) for j,r in keys]
    mat = []
    for a in map(int,active.split()):
        i = abs(a)-1
        check(i in use, 'bad active row')
        mat.append(row(i)+([F(0),hi[i]/eta(i,eps)] if a>0 else [-lo[i],F(0)]))
    check(len(mat)==len(keys)+1, 'basis dimension')
    x = solve(mat)
    check(x[-1]*rho==1 and min(x)>=0 and rho>=1, 'basis objective or sign')
    for i in use:
        v = sum(t*u for t,u in zip(row(i),x[:-1]))
        check(lo[i] <= rho*v and eta(i,eps)*v <= hi[i], 'primal row '+str(i))
    return len(keys)


def hit_sets(b, size):
    forbidden = [set(a+c) for a,c in witnesses if cap((a,c),b)>1]
    return {s for s in combinations(R,size) if all(w.intersection(s) for w in forbidden)}


def main_tables():
    print('PC-009932 | exact rational checks | rounded displays')
    print('57 pairs, 711 channels, sum of rounded observations',dec(sum(p.values())))
    print('row  pair       D  recoil     pp         relative to counting     scale_pp')
    for i in (A,B,C,D,E,H,I,F1,G,J,56):
        print('%2d   %-9s %2d  %s   %s   %s                 %s' %
              (i,str(pairs[i]),dim[i],dec(T[i]),dec(p[i]),dec(p[i]*711/(sum(p.values())*dim[i])),dec(sd[i],4)))
    print('For each objective both a dual obstruction and a feasible primal are checked.')
    for name, drop, b, w, delta, eps in [
            ('raw',(),0,WA,0,0),('all',(),0,WA,0,err),('noA',(A,),0,WB,0,err),
            ('two',(),2,WA,err,err),('twoB',(A,),2,WB,err,err)]:
        r = cap(w,b,delta,eps)
        n = feasible(name,drop,b,r,delta,eps)
        print(name,'rho =',r,'~',dec(r),'steps',n)
    for w in witnesses:
        print('crossing',w,dec(crossing(w),9))
    r0,r1,r2,stop = map(crossing,(WA,WB,WQ,WN))
    check(0<r2<2<stop<r1<r0, 'radii')
    check(not set(sum(WA,())).intersection(sum(WB,())), 'disjoint')
    check(crossing(WAC)>r1 and crossing(WAG)>stop and crossing(WBE)>stop, 'hits')
    check(set(sum(WQ,())).isdisjoint({A,B,D}), 'third obstruction')
    check(hit_sets(r1,1)=={(A,),(C,),(D,)}, 'single masks')
    check(hit_sets(F(2),2)=={(A,B),(D,B)}, 'two masks')
    for name, drop, b in [('r0',(),r0), ('r1A',(A,),r1), ('r1C',(C,),r1), ('r1D',(D,),r1),
                          ('r2A',(A,B),r2), ('r2D',(D,B),r2), ('new',(D,E),stop)]:
        n = feasible(name,drop,b,F(1))
        print('attained',name,'omit',drop,'b =',dec(b,9),'steps',n)
    lo, hi = bounds(2)
    for i, w in [(A,WA),(B,WB)]:
        ceil = sum(hi[j]/eta(j) for j in w[1])-sum(lo[j] for j in w[0] if j!=i)
        print('b=2',pairs[i],'observed lower',dec(lo[i]),'covered ceiling',dec(ceil))
    print('b=2 D required lower if A kept',dec(eta(D)*(lo[A]+lo[H]-hi[C]/eta(C))),
          'D box upper',dec(hi[D]))


# Fixed scan diagnostic. u=signed min(1/2,z/sqrt(s+b+alpha^2*s^2)).
# The following enclose e-factors over bins of the nuisance parameters.
GRID, LIMIT, UNIT = 100, 16, 10**8
MIX = 3*(1+F(1,10**15))


def explow(x):
    # Return an integer <= UNIT*exp(x), by repeated squaring with floors.
    if x < -20:
        return 0
    h = 1 << 64
    a = h + (min(x, F(24))*h // (1 << 26))
    for _ in range(26):
        a = a*a//h
    return a*UNIT//h


def loglow(u):
    # log(1+u) = 2 atanh(u/(2+u))
    x = u/(2+u)
    y = x*x
    return 2*x*(1+y/3 + y*y/(5 if x>=0 else 5*(1-y)))


def tilt(z, v, upper):
    if v <= 4*z*z:
        return F(1,2)
    h = 10**7
    return F(isqrt(z*z*h*h//v) + int(upper), h)


def grid(i, target):
    n, m, _ = counts[i]
    # Use worst relative exposure, including the escape slack for a control.
    scale = (n-m)/p[i] * (F(201,200) if target else F(199,200)*eta(i))
    b0, b1 = m-F(1,20), m+F(1,20)
    check(b0>=0, 'background domain')
    vals = []
    for h in range(GRID*LIMIT):
        l, r = h*scale/GRID, (h+1)*scale/GRID
        val = UNIT
        v0, v1 = b0+l+(alpha*l)**2, b1+r+(alpha*r)**2
        for z in (2,4):
            corners = []
            for mag in (tilt(z,v1,False),tilt(z,v0,True)):
                u = mag if target else -mag
                k = n*loglow(u)-u*(b1 if target else b0)
                # Concave separately in u and s. Positive u decreases in s.
                for s in ((r,) if target else (l,r)):
                    corners.append(k-s*u-(alpha*s*u)**2/2)
            val += explow(min(corners))
        vals.append(val)
    if target:
        return vals, UNIT
    S = LIMIT*scale
    check(S>80 and alpha**2+1/S+b1/S**2 <= F(1,64), 'tail domain')
    tail = UNIT + explow(32-40*n/(S-40)-(40*alpha)**2/2)
    return vals, tail


def scan_count():
    ones, twos = [], []
    for i in R:
        larger = [j for j in R if T[j] > T[i]]
        part = []
        for j in larger:
            if channels[i] <= channels[j]:
                ones.append({i,j})
            elif channels[i] & channels[j]:
                part.append(j)
        for j,k in combinations(part,2):
            if channels[i] <= (channels[j] | channels[k]):
                twos.append({i,j,k})
    # Lists, not distinct support sets: each oriented cover counts.
    return len(ones),len(twos),sum(i.isdisjoint(j) for i in ones for j in twos)


def e_bound(i, ctrls):
    check(dominance((i,),ctrls) and len(ctrls) in (1,2), 'scan cover')
    pfx, _ = grid(i,True)
    for j in range(1,len(pfx)):
        pfx[j] = min(pfx[j], pfx[j-1])
    pfx.append(UNIT)  # possible unbounded target
    cnt = [grid(c,False) for c in ctrls]
    best = min(t for _,t in cnt)*UNIT**len(ctrls)
    ix = len(pfx)-1
    if len(cnt)==1:
        for j,x in enumerate(cnt[0][0]):
            best = min(best,x*pfx[j+1])
    else:
        for j,x in enumerate(cnt[0][0]):
            for k,y in enumerate(cnt[1][0]):
                # If control bins are j,k, a covered target lies below
                # (j+k+2)/GRID. Include one extra bin at a boundary.
                h = j+k+2
                val = x*y*pfx[h if h<ix else ix]
                if val < best:
                    best = val
    return best / (MIX*UNIT)**(len(ctrls)+1)


def diagnostic():
    print('Exploratory fixed scan under the stated independent count model')
    o,t,total = scan_count()
    print('single, irreducible double, disjoint combinations:',o,t,total)
    ea, eb = e_bound(A,(C,D)), e_bound(B,(E,))
    print('lower e-values (floors):',ea//1,eb//1)
    print('family bound (ceiling to 1e-6):', -((-10**6*total)//(ea*eb)), 'x 1e-6')
    check((o,t,total)==(139,440,53863), 'scan size')
    check(total/(ea*eb)<F(16,1000), 'scan bound')


# Condon-Shortley angular algebra. Signed squared CGs retain interference.


def tri(a,b,c):
    if abs(a-b)>c or c>a+b:
        return F(0)
    return F(fac(a+b-c)*fac(a-b+c)*fac(b+c-a),fac(a+b+c+1))


@lru_cache(maxsize=12000)
def cg(a,u,b,v,c):
    w = u+v
    if abs(u)>a or abs(v)>b or abs(w)>c or not tri(a,b,c):
        return F(0)
    s = sum(F((-1)**z,prod(map(fac,(z,a+b-c-z,a-u-z,b+v-z,c-b+u+z,c-a-v+z))))
            for z in range(max(0,b-c-u,a+v-c),min(a+b-c,a-u,b+v)+1))
    return s*abs(s)*(2*c+1)*tri(a,b,c)*prod(map(fac,(a+u,a-u,b+v,b-v,c+w,c-w)))


def sumsq(parts):
    # Each number r denotes sign(r)*sqrt(abs(r)); output the square of their sum.
    nonzero = [r for r in parts if r]
    if not nonzero:
        return F(0)
    d = abs(nonzero[0])
    total = F(0)
    for r in nonzero:
        v = abs(r)/d
        y = F(isqrt(v.numerator),isqrt(v.denominator))
        check(y*y==v,'surds')
        total += y if r>0 else -y
    return total**2*d


@lru_cache(maxsize=10000)
def six(a,b,c,d,e,f):
    factor = tri(a,b,c)*tri(a,e,f)*tri(d,b,f)*tri(d,e,c)
    if not factor:
        return F(0)
    h = (a+b+c,a+e+f,d+b+f,d+e+c)
    k = (a+b+d+e,b+c+e+f,c+a+f+d)
    s = sum(F((-1)**z*fac(z+1),prod(fac(z-i) for i in h)*prod(fac(i-z) for i in k))
            for z in range(max(h),min(k)+1))
    return s*abs(s)*factor


@lru_cache(maxsize=12000)
def rot(j,t,a,b,k):
    # M=j, M'=t. q = t-j. Return the squared reduced rotor matrix element.
    if not tri(j,k,t) or not tri(a,b,k):
        return F(0)
    v = []
    for u in range(j-17,7):
        for w in range(t-5,min(12,t+5)+1):
            r,s = w-u,t-w-j+u
            if abs(r)<=a and abs(s)<=b:
                v.append(cg(6,u,17,j-u,j)*cg(12,w,5,t-w,t)*cg(a,r,b,s,k)*
                         cg(6,u,a,r,12)*cg(17,j-u,b,s,5))
    overlap = sumsq(v)/abs(cg(j,j,k,t-j,t))
    if a==6 and b==12:
        # Independent 9j recoupling, DLMF 34.6.2 (x <= 6+t).
        nine = sumsq([(2*x+1)**2*six(6,a,12,5,t,x)*six(17,b,5,a,x,k)*
                      six(j,k,t,x,6,17) for x in range(6+t+1)])
        check(overlap==(2*j+1)*(2*k+1)*25*11*nine,'9j cross-check')
    return (2*t+1)*overlap*F(13*35,25*11)*abs(cg(6,0,a,0,12)*cg(17,0,b,0,5))


def coupling(d,e,a,b,k):
    j,L = d
    t,l = e
    return rot(j,t,a,b,k)*(2*L+1)*abs(cg(L,0,k,0,l)*six(j,L,1,l,t,k))


def angular():
    donors = sorted(channels[D]-channels[E]-channels[19])
    best = bestmin = (F(0),)
    tested = 0
    for d in donors:
        for e in sorted(channels[B]):
            for a in range(6,19,2):
                for b in range(12,23,2):
                    for k in range(abs(a-b),a+b+1,2):
                        if tri(d[0],e[0],k) and tri(d[1],e[1],k):
                            val = coupling(d,e,a,b,k)
                            tested += 1
                            best = max(best,(val,d,e,a,b,k))
                            if a==6 and b==12:
                                bestmin = max(bestmin,(val,d,e,a,b,k))
    example = coupling((22,22),(17,18),6,12,6)
    check(example==F(6592858272,1791350279609375),'tensor allowed')
    check(best==bestmin==(F(87741990336,43065710046875),(23,24),(17,18),6,12,6),
          'angular maximum')
    check(tested==19740, 'angular coverage')
    print('Angular scan: squared matrix elements,',tested,'triangle-allowed terms')
    print('example (6,12,6)',example,dec(example,12))
    for label,r in [('minimal rotor ranks',bestmin),('all ranks',best)]:
        print(label,r[1:],r[0],dec(r[0],12))
    lo,hi = bounds(2)
    q = p[A]+lo[H]-hi[C]
    prob = (q-hi[D])/q
    t = F(87,100)
    check((t-t**3/6+t**5/120)**2 < prob, 'sine')
    print('isolated incoherent transfer probability >=',dec(prob,8))
    print('action lower (floor to .001)',isqrt((t**2*10**6)//best[0]),'x .001')


# Explicit unit-escape solutions. Triples j.r.n encode a step of size n/den
# shared by all eligible pairs with T >= T[r], on the smaller allowed L.
OPT = F(7332,5117)
SWAPS = {
    OPT: (153510000, '1.52.15753540 2.52.45191928 3.1.59034693 4.52.102841353 5.2.9799006 5.12.6709097 5.51.19539108 6.52.47002288 7.3.14543587 7.46.15999137 8.46.16992177 9.46.40081416 10.43.2697635 10.46.3829975 11.5.34422072 11.43.3219913 11.47.19361456 12.46.77391033 13.25.24747159 13.34.196809 13.35.3686889 13.46.18409575 14.43.44992950 15.29.16281732 15.43.6163837 15.46.50741573 16.43.10593611 17.46.39844969 19.29.39912522 20.19.76844403 20.45.80440477 20.46.80842838 22.29.247915934 22.46.343118596 23.29.34469098'),
    F(2): (140000, '2.42.7301 2.52.57491 3.1.11074 4.22.10972 4.44.96245 4.52.13414 5.12.33019 5.51.7875 6.51.27144 7.33.20202 7.46.317 8.35.2616 8.55.53141 9.46.32793 10.55.9831 11.33.19804 11.46.20670 12.43.55312 12.46.22338 13.46.35056 14.17.14721 14.46.15759 15.17.73360 16.46.28670 17.46.18620 18.29.49595 19.29.28476 20.29.129388 20.52.4697 22.29.73073 22.46.417823'),
}


def swap(b, donor=(22,22), sink=(17,18), changed=None, relabel=False):
    den, data = SWAPS[b]
    steps = [tuple(map(int,s.split('.'))) for s in (changed or data).split()]
    for j,r,n in steps:
        check(n>0 and r in R and (j,j-j%2) in channels[r], 'step type')
    q = {i:{c:F(0) for c in channels[i]} for i in R}
    for i in R:
        for j,r,n in steps:
            c = j,j-j%2
            if c in q[i] and T[i]>=T[r]:
                q[i][c] += F(n,den)
    if relabel:
        for i in R:
            a,c = (22,22),(23,24)
            check((a in q[i])==(c in q[i]), 'support 22 vs 23')
            if a in q[i]:
                q[i][a],q[i][c] = q[i][c],q[i][a]
    before = {i:sum(q[i].values()) for i in R}
    check(donor in q[D] and sink in q[B], 'swap kinematics')
    check(q[B][sink]==0 and q[D][donor]>0, 'swap source')
    move = q[D][donor]
    q[D][donor],q[B][sink] = q[B][sink],q[D][donor]
    after = {i:sum(q[i].values()) for i in R}
    lo,hi = bounds(b)
    check(after[A]==p[A] and after[B]==p[B], 'target centers')
    check(sum(after.values())==sum(before.values())==sum(p[i] for i in R), 'total flux')
    for i in R:
        check(lo[i]<=after[i]<=hi[i], 'transfer row '+str(i))
    high = sum(v for (j,L),v in q[A].items() if j>=20)
    check(move==p[A]+lo[H]-hi[C]-hi[D], 'sharp transfer')
    check(high==p[A]-hi[E], 'sharp high j')
    return (before[D],before[B],move,after[D],high,high/p[A],move/p[B])


def transfer():
    print('Unit escape, one conservative two-pair interaction')
    k = 19  # row (2,19) includes j=20 and j=21
    lo,hi = bounds(2)
    delta = lo[A]+lo[H]-hi[C]-hi[D]
    check(delta>hi[k] and lo[A]>hi[E]+hi[D], 'forced donor')
    check(T[k]>T[D] and T[E]>T[D]>T[A] and T[A]>T[B], 'cover order')
    candidates = sorted(c for c in channels[D] if c not in channels[E] | channels[k])
    check(candidates==[(22,22),(23,22),(23,24)], 'donor list')
    check(min(x[1]-y[1] for x in candidates for y in channels[B])==4, 'orbital jump')
    print('b=2, targets free in boxes, min transfer bound',dec(delta),
          'row 19 upper',dec(hi[k]),'single-mode donors',candidates)
    print('A >=20 minimum at centers',dec(p[A]-hi[E]),'row 29 upper',dec(hi[29]))
    check(p[A]-hi[E]>hi[29] and T[29]<T[A], 'recoil variation')
    check(all((j,L) in channels[29] for j,L in channels[A] if j>=20), 'lower recoil coverage')
    check(cap(WQ,OPT,err,0)==1 and all(p[i]>err+OPT*sd[i] for i in WQ[0]), 'unit lower')
    check(crossing(WQ)<OPT<2<crossing(WN), 'interval')
    print('b, D_in, B_in, transfer, D_out, A_high, A_high/A, transfer/B')
    for b in SWAPS:
        result = swap(b)
        check(swap(b,(23,24),relabel=True)==result, 'alternate swap')
        print(b,*(dec(x,7) for x in result))


def negative_controls():
    def reject(label, action, why):
        try:
            action()
        except AssertionError as ex:
            check(str(ex)==why, 'wrong rejection '+label)
            print('rejected:',label,'|',why)
            return
        raise AssertionError('mutation survived '+label)
    # Do not edit input files. Every mutant is checked by the same predicates.
    reject('omit high-j cover',lambda:cap(((A,H),(C,)),0),'dominance')
    reject('wrong recoil direction',lambda:cap(((E,),(B,)),0),'dominance')
    reject('raise claimed optimum',lambda:feasible('all',(),0,cap(WA,0,0)+err,0),
           'basis objective or sign')
    reject('remove basis column',lambda:feasible('raw',(),0,cap(WA,0,0,0),0,0,
           BASES['raw'].split(' ',1)[1]),'basis dimension')
    reject('lower orbital parity violation',lambda:swap(2,sink=(17,17)),'swap kinematics')
    reject('empty donor channel',lambda:swap(2,donor=(23,24)),'swap source')
    reject('wrong transfer intensity',lambda:swap(2,changed=SWAPS[2][1].replace(
           '22.46.417823','22.46.417824')),'target centers')
    reject('false scan comparison',lambda:e_bound(A,(E,)),'scan cover')
    reject('shifted marker energy',lambda:load_data(DATA.replace('788.1524885','788.8524885')),
           'energy label')
    load_data(DATA)


if __name__ == '__main__':
    main_tables()
    transfer()
    angular()
    diagnostic()
    negative_controls()
    print('PASS')

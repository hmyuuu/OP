#!/usr/bin/env python3
"""PC-008364. Rational certificates for the local parity Eliashberg problem.

All numbers in a matrix enclosure are integers in units 1/S. No scientific
libraries, random trials, input files, subprocesses, or network connections.
"""
from fractions import Fraction as Q
from functools import lru_cache

S = 10**16
KB = Q(1380649 * 100, 1602176634)  # exact meV/K
PI = 31415926535897932  # lower, units 1/S
C = Q("0.23070")
CLOW = Q("0.23063")
ZERO = Q(0)
ONE = Q(1)


class Invalid(Exception):
    pass


def require(test, msg):
    if not test:
        raise Invalid(msg)


def divup(a, b):
    return -((-a) // b)


def down(x):
    return (x.numerator * S) // x.denominator


def up(x):
    return divup(x.numerator * S, x.denominator)


def fmt(x, digits=5, upper=False):
    d = 10**digits
    a = x.numerator*d
    v = divup(a, x.denominator) if upper else a//x.denominator
    return ('-' if v < 0 else '') + str(abs(v)//d) + '.' + str(abs(v) % d).zfill(digits)


def bracket(l, h, digits=5):
    return '[' + fmt(l, digits) + ', ' + fmt(h, digits, True) + ']'


def machin():
    def atan(q):
        a = sum(Q((-1)**j, (2*j+1)*q**(2*j+1)) for j in range(18))
        return a, a+Q(1, 37*q**37)
    l, h = atan(5)
    a, b = atan(239)
    require(PI <= down(16*l-4*b) and up(16*h-4*a) <= PI+1, "pi")


@lru_cache(maxsize=2048)
def thermal(x):
    """Enclose e^(-x), x in fixed point. The 161st and later terms of
    e^x sum to less than the 160th for 0<=x<=48. Above 48 use monotonicity."""
    require(x >= 0, "energy")
    if x > 48*S:
        return 0, thermal(48*S)[1]
    a = b = low = high = S
    for k in range(1, 161):
        a = (a*x)//(k*S)
        b = divup(b*x, k*S)
        low += a
        high += b
    return S*S//(high+b), divup(S*S, low)


def tanh_half(x):
    a, b = thermal(x)
    return (S-b)*S//(S+b), divup((S-a)*S, S+a)


def triplet(x):
    a, b = thermal(x)
    return a*S//(S+3*a), divup(b*S, S+3*b)


def mode(xl, xh, M):
    """Bound f_ell for ell=0..2M. Input endpoints in fixed point."""
    require(0 <= xl <= xh, "mode domain")
    tl, th = tanh_half(xl)[0], tanh_half(xh)[1]
    # f0 = tanh(x/2)/(x/2) decreases.
    lo = [2*S*tanh_half(xh)[0]//xh if xh else S]
    hi = [min(S, divup(2*S*tanh_half(xl)[1], xl)) if xl else S]
    for j in range(1, 2*M+1):
        a = 2*PI*j
        b = 2*(PI+1)*j
        # h(x,z)=2x/(x^2+z^2), maximum at x=z, decreasing in z.
        z = min(xh, max(xl, a))
        lo.append(min(2*S*y*tl//(y*y+b*b) for y in (xl, xh)))
        hi.append(divup(2*S*z*th, z*z+a*a))
    return lo, hi


def pack(M, terms, penalty=(0, 0)):
    """Enclose K = sum w_i B(x_i) - penalty I.
    Each term is (lower weight, upper weight, low x, high x)."""
    lo, hi = [0]*(2*M+1), [0]*(2*M+1)
    mass = 0
    for a, b, xl, xh in terms:
        require(0 <= a <= b, "weight")
        if not b:
            continue
        l, h = mode(xl, xh, M)
        for j in range(2*M+1):
            lo[j] += l[j]*a//S
            hi[j] += divup(h[j]*b, S)
        mass += b
    L, H, tail = [], [], []
    sl = sh = 0
    for n in range(M):
        row = [lo[abs(n-j)]+lo[n+j+1] for j in range(M)]
        col = [hi[abs(n-j)]+hi[n+j+1] for j in range(M)]
        tail.append(mass-sum(row))
        # Cancel the common f0 exactly before taking interval bounds.
        row[n] = lo[2*n+1]-2*sh-penalty[1]
        col[n] = hi[2*n+1]-2*sl-penalty[0]
        L.append(row)
        H.append(col)
        sl += lo[n+1]
        sh += hi[n+1]
    cross = [hi[M-j]+hi[M+j+1] for j in range(M)]
    require(min(tail) >= 0, "tail mass")
    return L, H, tail, cross, mass-penalty[0]


def single(M, l, h):
    return pack(M, [(S, S, down(l), up(h))])


def dot(r, v):
    return sum(a*b for a, b in zip(r, v))


def upper(data, c, rounds=32):
    """Positive supersolution. Infinite tail has a single constant weight."""
    _, H, tail, cross, tmax = data
    m = len(H)
    k = down(c)
    d = [k*(2*i+1)-row[i] for i, row in enumerate(H)]
    td = k*(2*m+1)-tmax
    if min(d) <= 0 or td <= 0:
        return False
    v = [S]+[0]*(m-1)
    t = 0
    for _ in range(rounds):
        # Generate a witness only. Acceptance uses the separate test below.
        for i in range(1, m):
            r = H[i]
            q = divup(dot(r, v)-r[i]*v[i]+tail[i]*t, d[i])
            v[i] = q + q//10**8 + 1
        q = divup(dot(cross, v), td)
        t = q + q//10**8 + 1
        if dot(H[0], v) + tail[0]*t >= k*S:
            return False
        if (t > 0 and td*t > dot(cross, v)
                and min(v) > 0 and all(dot(r, v)+tail[i]*t < k*(2*i+1)*v[i]
                                     for i, r in enumerate(H))):
            return True
    return False


def lower(data, c):
    """Finite test vector with zero extension, evaluated against K_lower."""
    L = data[0]
    m = len(L)
    k = up(c)
    v = [S]+[0]*(m-1)
    for _ in range(16):
        for i in range(1, m):
            r = L[i]
            d = k*(2*i+1)-r[i]
            if d <= 0:
                return d < 0  # one-coordinate trial vector when strict
            v[i] = (dot(r, v)-r[i]*v[i])//d
    return sum(v[i]*(dot(r, v)-k*(2*i+1)*v[i]) for i, r in enumerate(L)) > 0


def cover(l, h, test, depth=0):
    if test(l, h):
        return 1
    require(depth < 25, 'coverage failed at '+bracket(l, h, 9))
    mid = (l+h)/2
    return cover(l, mid, test, depth+1)+cover(mid, h, test, depth+1)


def universal():
    # For x>=64, use w_n = max(1/(2n+1),1/33). Head F_nm<=4/x.
    tail = Q(4, 64)*sum(Q(1, 2*j+1) for j in range(16))+Q(1, 33)
    require(tail < C, "large energy bound")
    x = Q("7.65")
    require(lower(single(24, x, x), CLOW), "peak lower")
    count = cover(ZERO, Q(64), lambda l, h: upper(single(24, l, h), C))
    print("Universal single-line constant in", bracket(CLOW, C),
          "| closed cells on [0,64]:", count, "| tail >=64 certified")


def dimer(Tl, Th, J, h, p, M=48, b=Q(400), Jhi=None):
    """T in K, J, b in meV. h is the z hole count per site and p=P1."""
    require(0 < Tl <= Th and J > 0 and (b is None or b > 0), "domain")
    p2 = 1-h-p/2
    require(0 <= p <= 2*h and p2 >= 0, "charge simplex")
    l = down(J/(Th*KB))
    u = up((J if Jhi is None else Jhi)/(Tl*KB))
    tlo, thi = triplet(u)[0], triplet(l)[1]
    terms = [(down(p2*(S-2*thi)/S), up(p2*(S-2*tlo)/S), l, u)]
    if b is None:  # Upper comparison only. K1 <= -I/4 for every splitting.
        loss = p/4
    else:
        loss = p/2
        if p:
            terms.append((down(p/4), up(p/4), down(b/(Th*KB)), up(b/(Tl*KB))))
    return pack(M, terms, (down(4*p2*tlo/S+loss), up(4*p2*thi/S+loss)))


def required(T, J, h, p, gl, gh, M=48):
    data = dimer(T, T, J, h, p, M)
    require(upper(data, T*KB/gl), "G lower at "+str((T,J,h,p,gl)))
    require(lower(data, T*KB/gh), "G upper at "+str((T,J,h,p,gh)))


T0, T1, T2 = map(Q, ("43.2", "45.3", "35.3"))
JMIN, JMAX = Q("44.4"), Q("88.8")


def trial_value(L):
    """Exact lower bound on sup K/D using any nonnegative head vector."""
    v = [S]+[0]*(len(L)-1)
    for _ in range(14):
        w = [max(0, dot(row, v)//(2*i+1)+S*v[i]//5) for i, row in enumerate(L)]
        require(w[0] > 0, "trial vector")
        v = [a*S//w[0] for a in w]
    return Q(sum(v[i]*dot(row, v) for i, row in enumerate(L)),
             S*sum((2*i+1)*a*a for i, a in enumerate(v)))


def common_J(l, r):
    # The same unknown J is used in the parent and both tests in this cell.
    M = 28
    v0 = trial_value(dimer(T0, T0, l, ZERO, ZERO, M, Jhi=r)[0])
    if v0 <= 0:
        return False
    gmax = T0*KB/v0
    if not upper(dimer(T1, T1, l, ZERO, ZERO, M, Jhi=r), T1*KB/(Q("1.020")*gmax)):
        return False
    for h, p in [(Q(".130"), ZERO), (Q(".034"), Q(".068"))]:
        if not upper(dimer(T2, T2, l, h, p, M, b=None, Jhi=r), T2*KB/gmax):
            return False
    return True


def calibration():
    # Entries are outward brackets, tested individually, not fitted polynomial curves.
    rows = [
        ("44.4", "17.2475", "17.2477", "17.8615", "17.8617",
         "15.0373", "15.0375", ".02253", ".02255"),
        ("60", "19.1118", "19.1121", "19.6725", "19.6729",
         "17.0377", "17.0382", ".01821", ".01823"),
        ("88.8", "22.8678", "22.8690", "23.4132", "23.4142",
         "20.8002", "20.8023", ".01397", ".01401")]
    print('Clean parent calibration | G in meV | h is holes per z site')
    for row in rows:
        j, a, b, d, e, f, g, l, r = map(Q, row)
        for t, x, y in [(T0,a,b), (T1,d,e), (T2,f,g)]:
            required(t,j,ZERO,ZERO,x,y)
        require(lower(dimer(T2,T2,j,l,2*l), T2*KB/a), "split low")
        require(upper(dimer(T2,T2,j,r,2*r), T2*KB/b), "split high")
        print('J='+row[0], 'G0='+bracket(a,b,4), 'G1='+bracket(d,e,4), 'G2='+bracket(f,g,4))
        print('  G1/G0='+bracket(d/b,e/a), 'h(empty)='+bracket(1-g/a,1-f/b),
              'h(split)='+bracket(l,r))
    cells = cover(JMIN,JMAX,common_J)
    print('Shared J in [44.4,88.8] meV:', cells, 'cells | G1/G0 > 1.020')
    print('At 35.3 K with unchanged G: h < 0.130, split h < 0.034 (all b)')


G = Q(26)
JD = Q("70.4")
B = Q(400)
WITNESS = [
    ("0", T0, Q(".05"), Q(".027295")),
    ("0.09", T1, Q(".06"), Q(".015406")),
    ("0.21", T2, Q(".07"), Q(".048157")),
]


def all_temperature(p2, p, g, j, b, target):
    """Prove log(1+c*M/loss)/c < target via a lower polynomial for exp."""
    mass = p2+p/4
    c = 1 + 1/(2*g*(p2/j+p/(4*b)))
    term = est = ONE
    for i in range(1, 24):
        term *= c*target/i
        est += term
    return est > 1 + c*mass/(p/2)


def static_difference(t, j, h, p):
    """theta (chi_odd(0)-chi_even(0)), no Cooper or normal-state factors."""
    x, y = j/(t*KB), B/(t*KB)
    # The population of each triplet sublevel decreases with x.
    l, u = triplet(up(x))[0], triplet(down(x))[1]
    f, r = mode(down(x),up(x),1)
    a, b = mode(down(y),up(y),1)
    p2 = 1-h-p/2
    return (p2*(Q((S-2*u)*f[0],S*S)-Q(2*u,S))+p/4*(Q(a[0],S)-1),
            p2*(Q((S-2*l)*r[0],S*S)-Q(2*l,S))+p/4*(Q(b[0],S)-1))


def broadened_even():
    # For at least 4/5 of the one-electron even weight below 2 theta.
    # sech(1) = 2 exp(-1)/(1+exp(-2)).
    sech_lo = Q(2*thermal(S)[0], S+thermal(2*S)[1])
    f_lo = Q(tanh_half(2*S)[0], S)
    require(Q(4,5)*(sech_lo+f_lo) > Q(11,10), "relaxation")
    print('80% even weight below 2 kBT | one-electron K <= -I/40')


def film():
    print('Necessary G times unmatched odd moment (meV) >',
          ', '.join(fmt(t*KB/C, 3) for t in (T0,T1,T2)))
    print('Constructed populations | G=26 meV, b=400 meV')
    require(70*KB > G*C, "high temperature")
    for sr, t, h, p in WITNESS:
        a, r = t-Q(".04"), t+Q(".04")
        require(lower(dimer(a,a,JMAX,h,p), a*KB/G), "low side")
        n = cover(r,Q(70),lambda x,y: upper(dimer(x,y,JMAX,h,p), x*KB/G))
        require(upper(dimer(t,t,JMAX,h,2*h),t*KB/G), "split endpoint")
        require(lower(dimer(t,t,JMAX,h,ZERO),t*KB/G), "empty endpoint")
        print('Sr='+sr, 'h='+fmt(h,2), 'p1='+fmt(p,6), 'highest K='+bracket(a,r,2),
              '| upper cells to 70 K:',n,'| endpoints straddle')
    h, p = Q(".15"), Q(".30")
    require(all_temperature(1-p,p,G,JD,B,Q(".957")), "all-T exclusion")
    require(lower(dimer(Q(40),Q(40),JD,h,ZERO), 40*KB/G), "same h")
    print('Sr=0.38 h=0.15 p1=0.30 | all T>0 excluded, row bound <0.957')
    print('Same h,J,G at p1=0 | unstable at 40 K')
    positive = static_difference(T1,JD,h,p)
    require(positive[0] > Q('.004'), "positive static")
    t, h, p = Q(6), Q(".035"), Q(".07")
    negative = static_difference(t,JMAX,h,p)
    require(negative[1] < Q('-.006'), "negative static")
    require(lower(dimer(t,t,JMAX,h,p,80),t*KB/G), "dynamic pairing")
    print('Zero-transfer test | stable at 45.3 K with difference',
          bracket(*positive,7), '| unstable at 6 K with difference', bracket(*negative,7))


def charge_check():
    """Equilibrated t-J charge sectors, and energy cost of imitating the fits."""
    def ratio(h, p):
        return (h-p/2)*(1-h-p/2)/p**2

    require(ratio(Q(".0355"),Q(".068")) > Q(9,32), "equilibrium filling")
    print('Equilibrated t-J rungs, b >= J | parent calibration at 35.3 K: h < 0.0355')
    intervals = [(330,331),(337,338),(324,325)]
    for (sr,t,h,p),(ul,uh) in zip(WITNESS, intervals):
        theta = t*KB
        def expminus(y):
            return (
                Q(thermal(up(y))[0], S), Q(thermal(down(y))[1], S))
        al, au = expminus(JMAX/theta)
        bl, bu = expminus(B/theta)
        r = 4*ratio(h,p)
        # exp(-(U-b+J)/theta) = (1+3 exp(-J/theta))/(4R (1+exp(-b/theta))^2)
        lo = (1+3*al)/(r*(1+bu)**2)
        hi = (1+3*au)/(r*(1+bl)**2)
        require(expminus((uh-B+JMAX)/theta)[1] < lo <= hi <
                expminus((ul-B+JMAX)/theta)[0], "equilibrium offset")
        print('Sr='+sr, 'required empty-sector lowering at target K (meV)', str((ul,uh)))
    # Up to 70 K, p1 exceeds 0.29 at h=0.15 on equilibrated rungs.
    q = Q(thermal(down((B-JD)/(70*KB)))[1], S)
    require(q < ratio(Q(".15"), Q(".29")), "equilibrium split limit")
    require(all_temperature(Q(".705"),Q(".29"),G,JD,B,Q(".99")), "equilibrium exclusion")
    require(70*KB > G*C, "high temperature")
    print('Equilibrated last composition, h=0.15 | all T>0 excluded')


def controls():
    # Each mutated statement is refuted by an opposite strict certificate.
    count = 0

    def reject(name, refutation):
        nonlocal count
        require(refutation, 'missed mutation: '+name)
        count += 1
        print('REJECT', count, name)

    x = Q("7.65")
    peak = single(24,x,x)
    reject('decrease universal ceiling to 0.23060', lower(peak,Q(".23060")))
    f = mode(down(x),up(x),24)[0]
    for i, row in enumerate(peak[0]):
        row[i] += f[0]+2*sum(f[1:i+1])
    reject('omit odd normal term but keep ceiling', lower(peak,C))

    h, j = Q(".034"), Q(60)
    case = dimer(T2,T2,j,h,2*h)
    require(upper(case,T2*KB/Q("19.1121")), "control reference")
    for i, row in enumerate(case[0]):
        row[i] += down(h)  # remove p1/2 from the subtracted diagonal
    reject('delete one-electron even spin at split exclusion', lower(case,T2*KB/Q("19.1118")))

    a = T1-Q(".04")
    reject('swap 0.21 population into 0.09 low-side test',
           upper(dimer(a,a,JMAX,Q(".06"),WITNESS[2][3]),a*KB/G))
    reject('keep all-T exclusion after p1 falls from 0.30 to 0.02',
           lower(dimer(T2,T2,JD,Q(".15"),Q(".02")),T2*KB/G))
    reject('replace J=60 by J=88.8 at calibrated upper G0',
           upper(dimer(T0,T0,JMAX,ZERO,ZERO),T0*KB/Q("19.1121")))
    reject('claim unchanged parent G0 suffices at 45.3 K, J=44.4',
           upper(dimer(T1,T1,JMIN,ZERO,ZERO),T1*KB/Q("17.2477")))
    require(count >= 5, "negative control count")


def test():
    machin()
    print('PC-008364 | exact integer and rational certificates')
    universal()
    broadened_even()
    calibration()
    film()
    charge_check()
    controls()
    print('PASS | numerical statements only, conditional on proof.md')


if __name__ == '__main__':
    test()

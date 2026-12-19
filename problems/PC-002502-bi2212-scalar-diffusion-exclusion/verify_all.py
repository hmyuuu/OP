#!/usr/bin/env python3
"""Offline PC-2502 certificates. Python >=3.8, stdlib, no floating-point tests.
Optional argument: a local copy of https://arxiv.org/pdf/2411.11164 (v1).
Run without arguments for the recorded transcript. See proof.md for hypotheses.
"""
import hashlib
import sys
import zlib
from fractions import Fraction as F
from math import factorial

if not __debug__:
    raise SystemExit("Refusing optimized Python (-O)")


def check(ok, message):
    if not ok:
        raise ValueError(message)


def display(x, places=7):
    n = x * (10 ** places)
    a = n.numerator // n.denominator
    return ("-" if a < 0 else "") + str(abs(a) // (10 ** places)) + "." + \
        str(abs(a) % (10 ** places)).zfill(places)


# Extended Data Fig. 1f, exact RGB extrema inside the indicated windows.
RECT = ((3053, 3062, 1292, 1315), (3175, 3184, 1306, 1320),
        (3065, 3075, 1206, 1258), (3248, 3257, 1268, 1284))
BANDS = ((350, 385), (1150, 1185), (430, 465), (1630, 1665))  # 0.01 meV
R = (F(3, 2), F(131, 125))
SHA = '582323f5ee36c4276c2471d68aa4b455097ae05f9795ea7cd73eabdce237d97d'


def source(path):
    with open(path, "rb") as f:
        pdf = f.read()
    check(hashlib.sha256(pdf).hexdigest() == SHA, "source hash")
    start = pdf.index(b"stream\n", pdf.index(b"\n245 0 obj")) + 7
    rgb = zlib.decompress(pdf[start:start + 397533])
    check(len(rgb) == 4000 * 2100 * 3, "raster dimensions")

    def color(x, y):
        i = (4000*y + x)*3
        return rgb[i:i+3]

    for j, (a, b, lo, hi) in enumerate(RECT):
        ink = bytes((39, 108, 158) if j < 2 else (50, 152, 69))
        ys = [y for y in range(1040, 1380)
              if any(color(x, y) == ink for x in range(a, b+1))]
        check((min(ys), max(ys)) == (lo, hi), "error bar")
    for l, r in [(2539, 2550), (2996, 3007), (3453, 3464)]:
        check([x for x in range(l-2, r+3) if color(x, 1790) == bytes(3)]
              == list(range(l, r+1)), "x tick")
    check([y for y in range(1375, 1400) if color(3510, y) == bytes(3)]
          == list(range(1382, 1394)), "zero tick")
    print("Source hash, raster, ticks and four bars verified.")


def data():
    for (l, r, _, _), (lo, hi) in zip(RECT, BANDS):
        xc = F(l+r, 2)
        check(lo/F(100) <= (xc-F(3, 2)-3002)/F('15.27') and
              (xc+F(3, 2)-3001)/F('15.21') <= hi/F(100), "horizontal padding")
    for y in (1386, 1389):
        check(F(y-RECT[0][2]+2, y-RECT[1][3]-2) <= R[0], "A ratio")
        check(F(y-RECT[2][3]-2, y-RECT[3][2]+2) >= R[1], "B ratio")
    print("Padded bars imply A_low/A_high <= 3/2, B_low/B_high >= 131/125.")


# Fixed-point elementary functions. Inputs in [-256,256], exact rational.
# Scale by 2^-10, 18 Taylor terms after the constant, then ten squarings.
S = 10**20


def elementary(x, trig=False):
    check(-256 <= x <= (256 if trig else 1), "elementary range")
    p, q = x.numerator, x.denominator*1024
    term = real = S
    imag = 0
    for k in range(1, 19):
        term = term*p//(q*k)
        if not trig:
            real += term
        elif k % 2:
            imag += term if k % 4 == 1 else -term
        else:
            real += term if k % 4 == 0 else -term
    for _ in range(10):
        real, imag = (real*real-imag*imag)//S, (2*real*imag)//S
    return (real, imag) if trig else real


def exp_bound(x, upper):
    return F(elementary(x), S) + (1 if upper else -1)*F(1, 10**13)


def positive_measure_lemma():
    # sinc(z) >= 1 - 1.5*(1-J), and sinc(z) >= -0.22 + J/4,
    # J = average of cos(v z) from v=1 to v=2.4. For 0<=z<=1,
    # monotonicity suffices; for z>=7 use the triangle inequality.
    check(F(1, 7)+F(3, 2)*F(10, 49) < F(1, 2), "first tail")
    check(F(1, 7)+F(1, 4)*F(10, 49) < F(22, 100), "second tail")
    floor = F(1)
    for i in range(4000, 28000):
        z = F(2*i+1, 8000)
        s = F(elementary(z, True)[1], S)/z
        j = (F(elementary(z*F(12, 5), True)[1], S)/z-s)*F(5, 7)
        floor = min(floor, s+F(1, 2)-F(3, 2)*j, s+F(22, 100)-j/4)
    check(floor > F(4, 8000)+F(1, 10**11), "sinc inequality")
    print("Both early-time inequalities verified on [0,infinity).")


C = F(1934086, 10**8)
HMIN = F('5.24')
N = 512
END = 3*N
U = tuple(F(j, N) for j in range(END+1))
GA = F('3.16')
GB = F('9.35')
H = tuple(HMIN+F(11*i, 100) for i in range(5))


def kernel(x, h, normal):
    # K = exp(-hu^2/2) [(2 exp(cx)-exp(-cx))cos((x+ch)u)
    #                     - exp(-cx)cos((x-ch)u)].
    em = elementary(-C*x)
    cp = 2*elementary(C*x)-em
    wp, wm = x+C*h, x-C*h
    return [((cp*elementary(wp*u, True)[0]-em*elementary(wm*u, True)[0])
             *w)//(S*S) for u, w in zip(U, normal)]


def precompute(k):
    # Signed, weighted Simpson integrands.
    out = []
    for h in H:
        normal = [elementary(-h*u*u/2) for u in U]
        sides = []
        for j in (2*k, 2*k+1):
            sign = (-1)**(j+k)
            sets = []
            for v in range(BANDS[j][0], BANDS[j][1]+1, 7):
                w = kernel(F(v, 100), h, normal)
                sets.append([sign*(1 if i in (0, END) else 4 if i % 2 else 2)*a
                             for i, a in enumerate(w)])
            sides.append(sets)
        out.append(sides)
    return out


def mesh(k):
    if k == 0:
        return [F(j, 25) for j in range(80)]
    return ([GB+F(j, 5) for j in range(27)] +
            [F('14.75')+F(j, 2) for j in range(21)] +
            [F('25.75')+j for j in range(41)] + [F(66)])


def vertex(k, g, table, epsilons):
    # For fixed h take the independent minima over the two energy grids.
    eg = [elementary(-g*u) for u in U]
    best = [F(100*N*S*S)]*len(epsilons)
    for sides in table:
        sums = [F(0)]*len(epsilons)
        for side, scale in zip(sides, (1, R[k])):
            dots = []
            for column in side:
                pos = neg = 0
                for v, e in zip(column, eg):
                    if v >= 0:
                        pos += v*e
                    else:
                        neg += v*e
                dots.append((pos+neg, pos-neg))
            for i, eps in enumerate(epsilons):
                sums[i] += scale*min(a-eps*b for a, b in dots)
        best = [min(a, b) for a, b in zip(best, sums)]
    return [v/(3*N*S*S) for v in best]


def errors(l, r, eps):
    # Bounds in L^1 on the whole positive axis.
    moments = [F('0.55'), 1/HMIN]
    for j in range(2, 6):
        moments.append((j-1)*moments[j-2]/HMIN)
    if l:
        moments = [min(v, factorial(j)/l**(j+1)) for j, v in enumerate(moments)]
    def m(j):
        return F('1.8')*moments[j]+F('0.66')*moments[j+1]
    xx = m(2)+m(0)/2500+F('0.48')*moments[1]
    hh = m(4)/4+F('0.12')*moments[3]+m(2)/2500
    gg = m(2)
    interp = (xx*F('0.07')**2+hh*F('0.11')**2+gg*(r-l)**2)/8
    cpad = (17*12*moments[0]+6*6*moments[1])/10**8
    z = r+36
    quad = 3*6*(z**4+36*z*z+108)/F(180*N**4)
    variation = F('1.8')+F('1.32')*moments[0]+17*m(0)
    # Simpson weights on each panel move Lebesgue mass by <= one step
    # in the bounded-variation estimate (see proof).
    return ((1+eps)*(interp+cpad)+quad+eps*variation/N+F(1, 10**9))


def penalties(k, l, r, eps, a, b, mono, delta):
    tail = ((1+exp_bound(-l*b, True)) * exp_bound(-HMIN*b*b/2, True)
            * (F('1.8')/b+F('0.66'))/HMIN)
    if k == 0:
        return tail + F('1.14')*r*a*a/2
    if mono:
        return tail + F('1.06')*min(a*(eps+r*a/2),
            (1-exp_bound(-l*a, False))/l-a*(1-eps)*exp_bound(-r*a, False))
    # Early B loss is bounded via the two inequalities for sinc.
    avg = (1-eps)*exp_bound(-F('1.7')*r*a, False)-delta
    deficit = min(F('1.5')*(1-avg), F('1.22')-avg/4)
    integral = a-(1-exp_bound(-l*a, False))/l
    return tail + F('1.06')*a*deficit-F('0.92')*integral


def fast(l, r, eps, a, b, delta):
    # Direct lower bound in the fast part of B.
    avg = (1-eps)*exp_bound(-F('1.7')*r*a, False)-delta
    early = F('1.05')*a*(avg/4-F('0.22'))-210*a**3/3
    d = (F('0.98')-210*(a*a+2*a/l+2/l**2)
         -eps*(F('1.8')+F('0.66')*(a+1/l)))
    check(d > 0 and avg < F('0.88'), "fast signs")
    late = exp_bound(-r*a, False)*d/r
    tail = ((1+exp_bound(-l*b, True)) * exp_bound(-HMIN*b*b/2, True)
            * (F('1.8')/b+F('0.66'))/HMIN)
    return early+late-tail


def audit(k, cases):
    grid = mesh(k)
    check(grid[0] == (0 if k == 0 else GB) and grid[-1] == (GA if k == 0 else 66)
          and all(x < y for x, y in zip(grid, grid[1:])), "rate mesh")
    table = precompute(k)
    es = list(dict.fromkeys(case[0] for case in cases))
    scores = [vertex(k, g, table, es) for g in grid]
    for eps, a, b, mono, delta, cap in cases:
        check(0 < a <= F('.0304') and (mono or a <= F('.0152')) and
              (not mono or not delta) and F('2.4')*a < b and b == F('1.8'),
              'window configuration')
        j = es.index(eps)
        margin, where = min(
            (fast(l, r, eps, a, b, delta) if k and l > 50 and not mono else
             min(scores[i][j], scores[i+1][j])-errors(l, r, eps)
             -penalties(k, l, r, eps, a, b, mono, delta), l)
            for i, (l, r) in enumerate(zip(grid, grid[1:])) if l < cap)
        margin -= F("1.12")*delta
        print("AB"[k], "eps", eps, "abs", delta, "cap", cap, "a", a, "b", b, "mono", mono,
              "margin >=", display(margin), "worst cell starts", where)
        check(margin > F("0.0001"), "nonpositive or too small margin")


def constants():
    # SI definitions, Planck's constant in meV fs, e in C.
    pl, el, kb = F("6.62607015e-34"), F("1.602176634e-19"), F("1.380649e-23")
    c = el/(2000*kb*300)
    dc = F(1, 10**8)
    check(abs(c-C) < dc and (C+dc)*H[-1] < F(".11"), "thermal factor")
    check(F("1.8")*F(".55")+F(".66")/HMIN < F("1.12"), "absolute error")
    for k in (0, 1):
        amp = strength = spread = jump = top = bottom = F(0)
        for j in (0, 1):
            l, r = (F(i, 100) for i in BANDS[2*k+j])
            hi, lo = r*(C+dc), l*(C-dc)
            w = R[k] if j else 1
            d = 2*exp_bound(hi, True)
            p = d-2*exp_bound(-hi, False)
            z = 2*(exp_bound(lo, False)-exp_bound(-lo, True))
            amp += w*p
            strength += w*d
            top += w*(p if j else -z)
            bottom += w*(z if j else -p)
            change = p*(r*r+F(".11")**2+H[-1])/2+d*r*F(".11")
            spread += w*change
            if j == 0:
                jump = change
        check(amp < F('1.8') and strength < 6 and jump < 7, "kernel envelope")
        check(spread < (115, 210)[k], "quadratic envelope")
        check((F('1.04'), F('0.98'))[k] < bottom <= top <
              (F('1.12'), F('1.05'))[k], "kernel at zero")
    check(F('.98') - 210*F('.0152')**2 > F('.92'), "early sign")
    check(210*F('.0304')**2 < F('.98') and 7*F('.0304')**2 < F('.01'),
          "extended early sign")
    # Machin identity with an alternating remainder.
    def arc(n, terms):
        return sum(F((-1)**j, (2*j+1)*n**(2*j+1)) for j in range(terms))
    pi0, pi1 = F('3.14159265'), F('3.14159266')
    check(pi0 < 16*arc(5, 8)-4*arc(239, 3) <
          16*arc(5, 9)-4*arc(239, 2) < pi1, "pi bounds")
    h0, h1 = (pl*10**18/(2*pi*el) for pi in (pi1, pi0))
    check(10 < h0*F('.0152') < h1*F('.0152') < F('10.005')
          and F("1184.78") < h0*F('1.8') < h1*F('1.8') < F("1184.79"),
          "time conversion")
    qa = 2*pi1*19/381
    qb = 2*pi0*36/381
    dq = F('.02')
    lower, upper = GA/(qa+dq)**2, GB/(qb-dq)**2
    check(lower > F('28.43') > F('28.41') > upper, "no common diffusion")
    check(1/(2*pi1*36/381+dq) > F('1.629'), "length")
    check(GB/GA*F(19, 36)**2 < F('.825'), "central ratio")
    print("Kernel bounds and SI units verified. For q padding 0.02/A:")
    print("Required hbar*D > 28.43 AND < 28.41 meV A^2 (incompatible).")


def compatible_spectra():
    # Non-vacuity: two even Gaussian regulated spectra, at the nominal q.
    c = F("1.602176634e-19")/(2000*F("1.380649e-23")*300)
    h, y0 = F('5.45'), F('1387.5')
    for i, v, high in ((0, 42, 74), (2, 70, 111)):
        def signal(j, up):
            x = F(sum(BANDS[j]), 200)
            return ((2-exp_bound(-2*c*x, not up))
                    * exp_bound(-(x-c*v)**2/(2*(v+h)), up)
                    - exp_bound(-(x+c*v)**2/(2*(v+h)), not up))
        check(signal(i, False) > 0 and signal(i+1, False) > 0, "Gaussian signal")
        lo = high*signal(i, False)/signal(i+1, True)
        hi = high*signal(i, True)/signal(i+1, False)
        check(RECT[i][2] < y0-hi <= y0-lo < RECT[i][3] and
              RECT[i+1][2] < y0-high < RECT[i+1][3], "Gaussian fit to four points")
    print("Positive control: detailed-balance Gaussian examples satisfy the four unpadded bars.")


def example(retention):
    # Measured normalized residuals. The gate requires a certified prefix.
    gate = -1
    for n in range(10):
        if 1-retention**n + F('.0002') > F('.01'):
            check(1-retention**n - F('.0002') > F('.01'), "ambiguous cutoff")
            break
        gate = n

    def worst(i, n):
        return max(1-F('.9999')**(n*i**4), 1-retention**n,
                   F('.30')/2**n, F(1, 10**n))

    def windows(sign):
        return {(start, m) for start in range(gate+1) for m in range(1, 5)
                if all(worst(i, n)+sign*F('.003') <= F('.05')
                       for i in range(m+1) for n in range(start, gate+1))}
    sure, possible = windows(1), windows(-1)
    check(sure == possible, "ambiguous frontier")
    return gate, sure


def controls():
    gate, windows = example(F('.9988'))
    check(gate == 8 and windows == {(n, m) for n in range(3, 9) for m in (1, 2)},
          "synthetic windows")
    print("Synthetic test: first passing delay 30 fs, last safe delay 80 fs,"
          " q_max 0.02/A, length 50 A.")
    # A deliberately false claim about a rapidly cooling trace must fail.
    try:
        check(bool(example(F('.98'))[1]), "no pre-cooling window")
    except ValueError as exc:
        if str(exc) != "no pre-cooling window":
            raise
        print("NEGATIVE CONTROL rejected as expected:", exc)
    else:
        raise ValueError("fast cooling escaped detection")


def main():
    if len(sys.argv) == 2:
        source(sys.argv[1])
    else:
        check(len(sys.argv) == 1, "usage: verify_all.py [arxiv-v1.pdf]")
    data()
    positive_measure_lemma()
    constants()
    compatible_spectra()
    cases = [(F('.01'), F('.0152'), F('1.8'), False, 0, 66),
             (F('.008'), F('.0152'), F('1.8'), False, F('.0005'), 66),
             (F('.005'), F('.0152'), F('1.8'), False, F('.001'), 40),
             (0, F('.0152'), F('1.8'), False, F('.0015'), 40),
             (F('.005'), F('.0304'), F('1.8'), True, 0, 66)]
    for k in (0, 1):
        audit(k, cases)
    controls()
    print('All conditional certificates passed.')


if __name__ == '__main__':
    main()

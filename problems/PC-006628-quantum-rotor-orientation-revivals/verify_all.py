#!/usr/bin/env python3
"""Local certificate for PC-6628. Run with Python 3.10+ and no packages."""
import os
import sys

if not __debug__ or sys.flags.optimize:
    raise SystemExit("refusing optimized Python (-O or -OO)")
for variable in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "RAYON_NUM_THREADS"):
    os.environ[variable] = "1"

from fractions import Fraction as F
from math import comb, factorial, isqrt


def check(condition, reason):
    if not condition:
        raise ValueError(reason)


J0 = 99846
TIMES = (905, 920, 935, 951, 966, 981, 996, 1012, 1028, 1043)
SPINS = tuple((J0 + 129*(h-6), comb(12, h)) for h in range(13))
S = 1 << 72
# Approximate positive frequencies, in units of 1/10000. The first list
# includes zero. These and Newton iterates are untrusted search hints.
SEEDS = (
    (0, 1934, 3976, 6161, 8465, 10855, 13306, 15803, 18338, 20904,
     23498, 26116, 28758, 31420, 34101, 36801, 39518, 42252, 45001,
     47766, 50544, 53336, 56141, 58959, 61789, 64631, 67484, 70348),
    (959, 2937, 5051, 7300, 9651, 12074, 14550, 17067, 19618, 22198,
     24804, 27434, 30086, 32758, 35449, 38158, 40883, 43625, 46382,
     49153, 51938, 54737, 57549, 60373, 63209, 66056, 68915, 71785)
)


def link_floors(j):
    return [isqrt((2*i+1)*(2*i+2)*(2*j-2*i)*(2*j-2*i-1)*S*S)//(4*j)
            for i in range((j+1)//2)]


def guess(j, links, reflection, hint):
    if hint == 0:
        return 0
    e = hint / 10000 * (1 - .08*(j-J0)/J0)
    for _ in range(3):
        x, y, dx, dy = 0., 1., 0., 0.
        for b in links:
            x, y, dx, dy = b*y, (e*y-x)/b, b*dy, (e*dy+y-dx)/b
        if j % 2:
            f, df = y-reflection*x/b, dy-reflection*dx/b
        elif reflection == 1:
            f, df = e*y-2*x, y+e*dy-2*dx
        else:
            f, df = y, dy
        e -= f/df
    return round(e*S)


def trial_vector(j, b, e, reflection):
    # Generate from the endpoint and reflect about the centre.
    x, y, left = 0, S, []
    for bi in b:
        left.append(y)
        x, y = bi*y, (e*y-x)//bi
    center = y if j % 2 == 0 and reflection == 1 else 0
    norm2 = 2*sum(v*v for v in left) + center*center
    # Approximate the spectral projection of the initial endpoint.
    u = [(v*S*S)//norm2 for v in left]
    return u, (center*S*S)//norm2


def certify_mode(j, b, e, reflection, u, center):
    check(len(u) == len(b) == (j+1)//2 and reflection in (-1, 1), "shape")
    check(0 <= e <= 8*S, "energy range")
    check(center == 0 or (j%2 == 0 and reflection == 1), "center")
    check(2*sum(v*v for v in u)+center*center <= S*S, "mode norm")
    prev = total = 0
    mirror = reflection*u[-1] if j % 2 else center
    for bi, vi, nxt in zip(b, u, u[1:]+[mirror]):
        err = prev + bi*nxt - e*vi
        total += err*err
        prev = bi*vi
    mid = 0 if j%2 else (1+reflection)*prev-e*center
    check((2*total + mid*mid)*10**20 <= (S*S-2*S*10**10)**2,
          "mode residual exceeds 1e-10")


def modes(j, corrupt=False):
    b = link_floors(j)
    floats = [v/S for v in b]
    out = []
    for h, hint in enumerate(SEEDS[j%2]):
        reflection = (-1)**(h+(j+1)//2+j%2)
        e = guess(j, floats, reflection, hint)
        u, center = trial_vector(j, b, e, reflection)
        if corrupt and h == 0:
            u[0] += S//1000
        certify_mode(j, b, e, reflection, u, center)
        out.append((e, reflection, u, center))
    check(sum(1 if e == 0 else 2 for e, *_ in out) <= 56, "mode count")
    return out


def phase(e, t, j):
    # Return fixed-point cosine and sine. Reduce by powers of two only.
    x = F(e*t*j, S*J0*65536)
    check(abs(x) <= F(1, 6), "phase outside small-angle bound")
    c = sum((-1)**(k//2)*x**k/factorial(k) for k in range(0, 21, 2))
    s = sum((-1)**(k//2)*x**k/factorial(k) for k in range(1, 21, 2))
    c, s = int(c*S), int(s*S)
    for _ in range(16):
        c, s = (c*c-s*s)//S, (2*c*s)//S
    return c, s


def sample(j, data, t):
    # If e>0 its partner has vector (-1)^i u_i. Hence even sites
    # are real, odd sites imaginary. Handle a possible zero mode by
    # checking its odd entries vanish.
    left = [0]*((j+1)//2)
    right = left.copy()
    middle = 0
    for e, r, u, center in data:
        if e:
            c, s = phase(e, t, j)
            c, s = 2*c, 2*s
        else:
            check(j%2 == 0 and not any(u[1::2]) and
                  (j%4 == 0 or center == 0), "zero mode parity")
            c, s = S, 0
        dc, ds = (r*s, r*c) if j%2 else (r*c, r*s)
        for i in range(0, len(u), 2):
            v = u[i]
            left[i] += c*v
            right[i] += dc*v
        for i in range(1, len(u), 2):
            v = u[i]
            left[i] += s*v
            right[i] += ds*v
        middle += (c if (j//2)%2 == 0 else s)*center
    if t == 0:
        left[0] -= S*S
        err2 = sum(x*x for x in left)+sum(x*x for x in right)+middle**2
        check(err2*500**2 <= S**4, "initial state norm error exceeds .002")
        return
    return F(sum((j-2*i)*(x*x-y*y) for i, (x,y) in enumerate(zip(left,right))),
             (j+1)*S**4)


def quantum():
    vals = [F(0) for _ in TIMES]
    for j, w in SPINS:
        data = modes(j)
        sample(j, data, 0)
        for i,t in enumerate(TIMES):
            vals[i] += w*sample(j, data, t)/4096
        print(f"j={j}  weight={w}/4096  modes and initial state OK", flush=True)
        del data
    return vals


def exp_lower(x):
    check(0 <= x <= 40, "exponential argument")
    term = total = F(1)
    for k in range(1, 101):
        term *= F(x)/k
        total += term
    return total


def exp_upper(x):
    # From term 101 onward the ratio is at most x/102.
    return exp_lower(x) + F(x)**101/factorial(101)/(1-F(x)/102)


def negexp(x):
    return 1/exp_lower(x)


def classical():
    lo, hi = min(j for j,w in SPINS), max(j for j,w in SPINS)
    check((lo,hi) == (99072,100620), "j range")
    check(900*lo > 893*J0 and 1050*hi < 1059*J0, "time range")
    check(893-4-6 >= 882 and 314**2 < lo, "phase and tilt")
    check(2*(exp_upper(F(40,2*lo+1))-1) < F(1,2400), "Y cutoff")
    check(exp_lower(8) > 2000, "zeta cutoff")
    check(exp_upper(F('9.8')) < F(8*lo,40), "lower period")
    check(F(1063)/F('9.8')+F(1,2) < 110, "period multiplier")
    check(F('27.5')+F(1,2*lo)+F(1,2400) < 28, "log bound")
    check(F(3,2)+30*F(1,2400)/(1-F(1,2400)**2) < F('1.52'),
          "mean absolute period correction")
    # pi > 3.14 by Machin's identity and the alternating arctan series.
    pi0 = F('3.14')
    check(16*(F(1,5)-F(1,3*5**3))-F(4,239) > pi0, "pi")
    angle = F(6,5)
    check(1-angle**2/2+angle**4/24-angle**6/720 > F(9,25), "cos(1.2)")
    pieces = [(F('.001'), F('27.5'), F('.009')),
              (F('.01'), F('25.2'), F('.09')),
              (F('.1'), F('22.9'), F('.9')),
              (F(1), F('20.6'), F(25,9))]
    ray = F(0)
    for a, p, mass in pieces:
        check(exp_lower(p)*a*F('.001') > 8*hi, "upper period")
        k = pi0*882*angle/(p*p+angle*angle)
        z = negexp(k)
        ray += (4/pi0)*mass*z/(1-z*z)
    arc = (8/pi0)*(F('27.5')**2+angle**2)/(pi0*882)*(
        F('.001') + 40*negexp(F('14.4')))
    tails = F('.002') + negexp(40) + 2*negexp(12)
    shape = (530+110*F('1.52')+F('1.5'))/lo
    tilt = F(1,314)
    total = ray+arc+tails+shape+tilt
    check(total < F('.0173') and total + F(2,lo+1) < F('.0173'),
          "classical bound")
    print("Classical bounds for all 900 <= u <= 1050 (rounded upward)")
    for label,v in zip(("ray","arcs","tails","waveform","tilt","sum"),
                       (ray,arc,tails,shape,tilt,total)):
        print(f"  {label:8} <= 0.{-((-v*10**8)//1):08d}")
    print("  absolute mean < 0.0173, also for Gaussian transverse momenta")


def moment_counterexample():
    lo, hi = SPINS[0][0], SPINS[-1][0]
    for j,w in SPINS:
        p = F(1534*j, 100*J0)
        check(F('15.2') < p < F('15.5'), "chosen classical period")
        check(F('.15')*exp_upper(p) < 8*j < F('.20')*exp_lower(p),
              "chosen separatrix energy")
    check(max(abs(t-(59+i)*F('15.34')) for i,t in enumerate(TIMES)) <= F('1.1'),
          "classical period match")
    pi0 = F('3.14')
    check(F('.204')-F('.204')**3/6 > F('.2') and 2*F('.204')/pi0 < F('.13'),
          "excluded transverse angles")
    check(lo*(exp_upper(F('7.9')/(2*lo))-1) < 4 and negexp(F('7.9')) < F('.001'),
          "excluded radial tail")
    check(exp_lower(F('2.31')) > 10 and
          (4/pi0-1)/2 + F('.20')*2*F('2.31')/pi0 < F('.5'), "moment budget")
    y = F(9,lo)
    s = F(1,5*lo)
    check(y < F('.01')**2 and exp_lower(F('4.9')) > 120, "tilt and phase")
    check(F('2.45')+y/2 < F('2.5'), "initial phase")
    check(y+18*s*s/(1-s*s) < F('.0001'), "period accuracy")
    check(F('1.1')*hi/J0+1059*y/2+68*F('.0001')+F('2.5') < F('3.7'),
          "distance from crest")
    check((F('15.2')-F('.0001'))/2-F('3.7') > F('3.8'), "distance from flip")
    check(1-2*negexp(F('7.6'))-s > F('.998'), "body sign")
    check(F('.869')*F('.988')-F('.131') > F('.72'), "mimic threshold")
    print("Classical counterexample with matched pose law and moments: all signs > 0.72")


def certificate_constants():
    check(sum(w for j,w in SPINS) == 4096 and
          sum(w*(j-J0) for j,w in SPINS) == 0 and
          sum(2*w*(j-J0)**2 for j,w in SPINS) == 4096*J0, "spin moments")
    check(J0 == 6*129**2, "variance")
    check(len(TIMES) == 10 and min(TIMES) >= 901 and max(TIMES) <= 1049,
          "delay margins")
    check(6*8*1060 < 65536 and 1059 <= 1060, "Taylor range")
    # Taylor remainder plus initial rounding, then 16 complex squarings.
    err = F(1,6**21*factorial(21)) + F(2,S)
    for _ in range(16):
        check(err < 1, "squaring range")
        err = 3*err + F(2,S)
    check(err < F(1,10**12), "phase accuracy")
    delta = F(1,500) + 56*(F(1060,10**10)+F(1,10**12))
    check(delta*(2+delta)+F(1,200000) < F('.0041'), "expectation error")
    print("Spin moments, phase accuracy and propagation error OK")


CENTERS = (-47138, 53123, -56413, 59227, -62696,
           62756, -60201, 56683, -53142, 47559)


def results(vals):
    check(len(vals) == len(CENTERS) == len(TIMES), "table length")
    print("Signed orientation, rigorous intervals")
    for i,(t, v, m) in enumerate(zip(TIMES, vals, CENTERS)):
        check(abs(v-F(m,100000)) <= F(1,200000), "reference rounding")
        check((-1)**(i+1)*m-410 > 46700, "alternating contrast")
        print(f"  u={t:4d}  [{(m-410)/100000:+.5f}, {(m+410)/100000:+.5f}]")
    print("All 10 signed contrasts exceed 0.467")


def protocol():
    check(F('.0173')+F('.04') < F('.06'), "classical readout")
    check(F('.467')-F('.025')-F('.04') >= F('.40'), "quantum readout")
    check(F('.23')-F('.06') == F('.40')-F('.23') == F('.17'), "test margins")
    risk = 10*negexp(512*F('.17')**2/2)
    check(risk < F('.0062'), "familywise risk")
    print("10 x 512 independent releases: each familywise error < 0.0062")


def negative_control():
    try:
        modes(J0, corrupt=True)
    except ValueError as exc:
        if str(exc) != "mode residual exceeds 1e-10":
            raise
        print(f"Negative control rejected as required: {exc}")
        return
    raise RuntimeError("corrupted mode was accepted")


def main():
    if sys.argv[1:] == ["--negative-control"]:
        modes(J0, corrupt=True)
        raise RuntimeError("corrupted mode was accepted")
    if sys.argv[1:]:
        raise SystemExit("usage: python3 verify_all.py [--negative-control]")
    certificate_constants()
    classical()
    moment_counterexample()
    negative_control()
    results(quantum())
    protocol()
    print("PASS: conditional model certificate only, no experimental data")


if __name__ == "__main__":
    main()


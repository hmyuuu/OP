"""Exact, offline checks for PC-008934. Python 3.9+ with the standard library."""
from fractions import Fraction as F
from itertools import combinations, product
from math import isqrt


class Rejected(Exception):
    """A particular certificate obligation failed."""


def check(condition, message):
    if not condition:
        raise Rejected(message)


def enclosure(x, places=6):
    scale = 10**places
    left = x * scale // 1
    right = -(-x * scale // 1)

    def show(n):
        a, b = divmod(abs(n), scale)
        return ("-" if n < 0 else "") + f"{a}.{b:0{places}d}"

    return "[" + show(left) + ", " + show(right) + "]"


def sqrt_box(q):
    scale = 10**16
    x = isqrt(q * scale**2 // 1)
    a, b = F(x, scale), F(x + 1, scale)
    check(a*a <= q < b*b, "sqrt enclosure")
    return a, b


# Fig2, DataS1.xls, doi:10.5281/zenodo.7247988. See proof for rounding.
FIELD = (4437, 4487, 4507, 4527, 4546, 4577, 4605, 4644, 4676, 4695)
BIND = (1477720, 855740, 659968, 513983, 407358, 223805, 144192, 74494, 39533, 26105)
SEM = (4834, 3281, 3504, 5672, 3167, 8327, 5708, 4013, 5623, 4871)
X = [F(n, 100) for n in FIELD]
LOW = [F(b - 3*s - 1, 1000) for b, s in zip(BIND, SEM)]
HIGH = [F(b + 3*s + 1, 1000) for b, s in zip(BIND, SEM)]
# Zero-based active triples. End with the zero line.
ACTIVE = ((0, 4, 9), (0, 3, 9), (0, 2, 9), (0, 2, 8),
          (0, 2, 7), (0, 2, 6), (0, 2, 4), None)


def line(t):
    if t is None:
        return F(0), F(0)
    i, j, k = t
    a, b = X[j]-X[i], X[k]-X[j]
    return ((b*LOW[i]+a*LOW[k])/(a+b)-HIGH[j])/4, a*b/4


def value(t, curvature):
    w, z = line(t)
    return w - z * curvature


def knots():
    ks = [F(0)]
    for first, second in zip(ACTIVE, ACTIVE[1:]):
        w, z = line(first)
        a, b = line(second)
        ks.append((w-a)/(z-b))
    return ks


def field_certificate(mutation="", emit=False):
    # Both halves of the minimax proof: supporting contrasts and feasible
    # difference curves. Feasibility between knots follows by convexity.
    all_t = list(combinations(range(10), 3)) + [None]
    ks = knots()
    check(all(a < b for a, b in zip(ks, ks[1:])), "knot order")
    if emit:
        print("Binding-energy test, 120 triples and the zero line")
        print("K (kHz/G^2)                  E* (kHz)                      next triple (0-based)")
    for n, K in enumerate(ks):
        E = value(ACTIVE[n], K)
        if mutation == "cutoff" and n == 2:
            E -= F(1, 1000)
        check(E == max(value(t, K) for t in all_t), "contrast envelope")
        if n:
            check(value(ACTIVE[n-1], K) == E, "adjacent supports")
        i, _, k = ACTIVE[n] if n < 7 else ACTIVE[6]
        # h''=2u, h(0th field)=L_0-2E, h(kth field)=L_k-2E.
        y = LOW[i]-2*E
        slope = (LOW[k]-LOW[i])/(X[k]-X[i]) - K*(X[k]-X[i])
        us = [K]*9
        if n in (5, 6) and mutation != "tail":
            us[7:] = [K-300]*2
        if n == 7:
            us[4:] = list(map(F, (150, 330, 200, 0, 0)))
        if mutation == "curvature" and n == 7:
            us[5] = K + 1
        check(all(abs(u) <= K for u in us), "difference curvature")
        for j in range(10):
            check(LOW[j]-2*E <= y <= HIGH[j]+2*E, "ambiguity witness")
            if j < 9:
                dx = X[j+1]-X[j]
                y += slope*dx + us[j]*dx*dx
                slope += 2*us[j]*dx
        if emit:
            print(f"{enclosure(K):28} {enclosure(E):29} {ACTIVE[n]}")
    E100 = max(value(t, 100) for t in all_t)
    check(F("68.65023") < E100 < F("68.65024"), "field threshold")
    w = F(28, 43) if mutation != "weights" else F(15, 43)
    check(X[3] == w*X[0]+(1-w)*X[9], "slope cancellation")
    C = (X[3]-X[0])*(X[9]-X[3])*50
    free = C + 120
    bound = w*LOW[0]+(1-w)*LOW[9]-HIGH[3]-C-120
    check(free == F("195.6") and bound > F("230.2"), "numerical separator")
    check(bound-free == 4*(E100-60), "gap")
    if emit:
        print("K=100  E* =", enclosure(E100), "kHz")
        print("E=60   free upper =", enclosure(free), "bound lower =", enclosure(bound))


# Polynomial checks. Exact evaluation on boxes larger than the individual
# degrees is a polynomial identity test, not a sampling of possible spectra.
def spectral_certificate(mutation="", emit=False):
    # k=x+i*y in normalized coordinates. Q_t = determinant times four.
    # min/max of weak loss are eigenvalues of the associated real form.
    for x, y, t in product(range(-2, 3), repeat=3):
        lo, hi = 1-x*x, 1+y*y
        if mutation == "height":
            hi = 1-y*y
        diag = 1-x*x+y*y
        check(diag+1 == lo+hi and diag-x*x*y*y == lo*hi, "scan eigenvalues")
        lhs = 4*t-(1+t)**2*x*x-(1-t)**2*y*y
        rhs = (1+t)**2*lo-(1-t)**2*hi
        if mutation == "determinant":
            lhs += t
        check(lhs == rhs, "spectral determinant")
    # Directional formula with |b|=p, |c|=q, Re(bc)=r.
    for p, q, r, t in product(range(4), repeat=4):
        m2, M2 = 2-r-p*q, 2-r+p*q
        check(2*p*q*(4*t-p*p*t*t-q*q-2*t*r)
              == (q+p*t)**2*m2-(q-p*t)**2*M2, "directional identity")
    # Inverse-response determinant identity for a complex symmetric 2x2
    # matrix L=(a+i*b,c+i*d;c+i*d,e+i*f). Z=adj(L)/det(L).
    # det(Re Z)*|det L|^4 = det(Re L)*|det L|^2, deg <= 6 per variable.
    for a, b, c, d, e, f in product(range(-3, 4), repeat=6):
        u, v = a*e-b*f-c*c+d*d, a*f+b*e-2*c*d
        check((e*u+f*v)*(a*u+b*v)-(c*u+d*v)**2 == (a*e-c*c)*(u*u+v*v),
              "inverse identity")
    split = 1000*(F("189.4122")-F("189.4101"))  # THz to GHz, Table I rows 6, 7
    check(split == F("2.1"), "frequency subtraction")
    limits = []
    for target, contrast, q2 in ((F(1, 2), 9, 8), (F(4, 5), 81, 80),
                                 (F(9, 10), 361, 360)):
        check(((1+target)/(1-target))**2 == contrast == 1+q2, "efficiency ratio")
        lo, hi = sqrt_box(split*split*10**6 / q2)
        limits.append((lo, hi))
    check(F("234.78") < limits[1][0] < limits[1][1] < F("234.79"), "doublet bound")
    if emit:
        print("Scan eigenvalues, spectral and directional determinants, inverse identity OK")
        print("Equal-width balanced doublet with 2.1 GHz splitting, FWHM ceilings in MHz")
        for name, (lo, hi) in zip(("50%", "80%", "90%"), limits):
            check(enclosure(lo) == enclosure(hi), "printed precision")
            print(name, enclosure(lo))


def log10_box():
    # log(10) = 2 atanh(9/11). Geometric majorant for omitted terms.
    x = F(9, 11)
    n = 110
    a = 2 * sum(x**(2*j+1)/(2*j+1) for j in range(n))
    return a, a + 2*x**(2*n+1)/((2*n+1)*(1-x*x))


def pi_box():
    # Machin identity with alternating-series bracketing.
    def atan_pair(x):
        p = sum((-1)**j*x**(2*j+1)/(2*j+1) for j in range(14))
        return p, p + x**29/29
    a, b = atan_pair(F(1, 5))
    c, d = atan_pair(F(1, 239))
    return 16*a-4*d, 16*b-4*c


def pulse_certificate(mutation="", emit=False):
    # Checks the uniform family, not only the central design.
    R, D, A = 10**6, 20*10**6, 5*10**6
    if mutation == "power":
        A = 4*10**6
    if mutation == "decay":
        D = 10**6
    eps, s = F(1, 10000), F(4, 5)
    x2 = F(80, 81) if mutation != "contrast" else F(79, 81)
    check(s*x2 == (2*s/(1+s))**2, "dip threshold")
    # q advances from 0 to 1-eps. z'/z = R(1-eps-2q)/2.
    for j in range(5):
        q = F(j, 4)
        check((1-q)*(q+eps) == eps+(1-eps)*q-q*q, "flow polynomial")
        check((1-eps-2*q)**2 == (1-eps)**2-4*(1-eps)*q+4*q*q,
              "derivative polynomial")
    h = 1-eps
    check((h**3-2*h**3+4*h**3/3)/4 == h**3/12, "integrated forcing")
    a, b = sqrt_box(s)
    cap = R/(2*(1-b)*A)
    check(cap < F("0.948"), "power cap")
    penalty = F(R, 2*D)*eps + F(R*R, 48*D*D)*h**3
    check(penalty <= eps, "dissipative error budget")
    l, u = log10_box()
    tmin, tmax = (8*j/(R*(1+eps)) for j in (l, u))
    check(F("18.4188") < 10**6*tmin <= 10**6*tmax < F("18.4189"), "duration")
    check(enclosure(10**6*tmin) == enclosure(10**6*tmax), "time rounding")
    drift = 1000*tmax
    check(drift < F("0.01842"), "drift")
    pi_lo, pi_hi = pi_box()
    check(F("3.14159265") < pi_lo < pi_hi < F("3.14159266"), "pi")
    mass, kb, temp = F("1.708e-25"), F("1.380649e-23"), F("1e-7")
    var = kb*temp/mass
    width = pi_hi/F("1.19e-6")
    if mutation == "geometry":
        width += pi_hi/F("1.583e-6")
    dv = var*(width*tmax)**2/2
    check(dv < F("0.00957"), "Doppler budget")
    amp = a-F("0.01")-drift-dv
    p = F("0.733")
    check(amp > 0 and amp**2 > p, "population floor")
    t_ratio = 1+5*dv/(3*p)
    t_simple = (2+1/p)/3
    check(t_ratio < F("1.022") and t_simple < F("1.122"), "kinetic bound")
    psd = F("0.709") if mutation != "psd" else F("0.711")
    check(p*p > psd**2 * F("1.022")**3, "PSD floor")
    check(p*p > F("0.616")**2 * F("1.122")**3, "second moment PSD")
    planck = F("6.62607015e-34")
    freq = 1/F("1.212e-6") - 1/F("1.583e-6")
    recoil = planck*freq*freq/(2*mass)
    rms2 = freq*freq*var
    check(72 < recoil < 73 and 549**2 < rms2 < 550**2, "nominal geometry")
    if emit:
        print("Conditional finite pulse, family of admissible responses")
        print("Duration (us)", enclosure(tmin*10**6), "peak fractions squared <=", enclosure(cap))
        print("Nonseed coefficient <=", enclosure(penalty, 9), "seed plus forcing norm <= 0.01")
        print("Drift <=", enclosure(drift, 9), "Doppler amplitude penalty <=", enclosure(dv, 9))
        print("Population lower certificate", enclosure(amp**2, 8))
        print("Kinetic temperature ratio upper certificate", enclosure(t_ratio, 8))
        print("PSD ratio > 0.709 with fourth moment, > 0.616 with second moments")
        print("Nominal recoil Hz", enclosure(recoil), "rms Doppler Hz < 550")


def readout_certificate(mutation="", emit=False):
    # The quartic error of the quadratic majorant of sqrt(x), x=p^2,
    # after clearing 2*s*(1+s)^2. Variables have degree <= 4.
    for p, s in product(range(5), repeat=2):
        d = p*p-s*s
        diff = (2*s*(s-p)+d)*(1+s)**2 - d*d
        check(diff == (p-s)**2*(1-p)*(1+p+2*s), "moment majorant")
    r, t = F(1, 2), F(3, 8)
    # Atoms are probabilities squared, with probability weights.
    z = (r-t)/(1-r)
    a = (r-z)/(1-z)
    if mutation == "readout":
        a += F(1, 1000)
    upper = ((z, 1-a), (F(1), a))
    lower = ((F(0), 1-r*r/t), (t/r, r*r/t))
    for dist in (lower, upper):
        check(all(0 <= x <= 1 and 0 <= w <= 1 for x, w in dist)
              and all(sum(w*x**j for x, w in dist) == target
                      for j, target in enumerate((1, r, t))), "attainment moments")
    check(z == F(1, 4) and a+(1-a)/2 == F(2, 3)
          and (r*r/t)**2*(t/r) == r**3/t == F(1, 3), "sharp endpoints")
    if emit:
        print("Filtered returns 1/2 and 3/8 | sharp mean interval [sqrt(1/3), 2/3]")


def main():
    print("PC-008934 | exact rational certificates | Partial Result")
    field_certificate(emit=True)
    spectral_certificate(emit=True)
    pulse_certificate(emit=True)
    readout_certificate(emit=True)
    controls = [
        (field_certificate, "cutoff", "contrast envelope"),
        (field_certificate, "weights", "slope cancellation"),
        (field_certificate, "tail", "ambiguity witness"),
        (field_certificate, "curvature", "difference curvature"),
        (spectral_certificate, "height", "scan eigenvalues"),
        (spectral_certificate, "determinant", "spectral determinant"),
        (pulse_certificate, "power", "power cap"),
        (pulse_certificate, "contrast", "dip threshold"),
        (pulse_certificate, "decay", "dissipative error budget"),
        (pulse_certificate, "geometry", "Doppler budget"),
        (pulse_certificate, "psd", "PSD floor"),
        (readout_certificate, "readout", "attainment moments"),
    ]
    for fn, mutation, expected in controls:
        try:
            fn(mutation)
        except Rejected as exc:
            check(str(exc) == expected, "wrong rejection for "+mutation)
            print("REJECT", mutation, "|", expected)
        else:
            raise Rejected("accepted invalid mutation "+mutation)
    print("PASS | all certificates and", len(controls), "negative controls")
    print("No experimental transfer or ground-trimer PSD is asserted.")


if __name__ == "__main__":
    main()

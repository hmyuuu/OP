#!/usr/bin/env python3
"""PC-2584. Deterministic certificates for a model, no experimental input files."""
from fractions import Fraction as Q
from math import ceil, comb, gcd, isqrt

if not __debug__:
    raise SystemExit("Run without -O")


def require(test, msg):
    if not test:
        raise ArithmeticError(msg)


def fmt(x, digits=9):
    """Round a rational to nearest for display only."""
    scale = 10**digits
    n = round(x * scale)
    return ("-" if n < 0 else "") + str(abs(n)//scale) + "." + str(abs(n)%scale).zfill(digits)


def atan_pair(d):
    # atan(1/d) between consecutive alternating partial sums
    terms = [Q((-1)**j, (2*j+1)*d**(2*j+1)) for j in range(32)]
    return sum(terms), sum(terms[:-1])

PI = Q("3.141592653589793238462643383279")
S = 10**32
EPS = Q(1, 10**16)  # padding for single probabilities
A, F, LAM = Q(".694"), Q(".684"), Q(".13")
D = 2*A
PROFILE = [1, 0, 0, 0, -70, 168, -140, 40]
ORDER = 27


def root(x):
    """Lower approximation to sqrt(x), error < 1/S."""
    return Q(isqrt((x.numerator*S*S)//x.denominator), S)


def field(x):
    return 2*F*x/(1+x*x), A-F*(1-x*x)/(1+x*x)


def coefficients(j, steps, T, b, c, kind):
    # In cell j use local coordinate s in [0,1], u=(j+s)/steps.
    # The reversed profile is -q(u) by q(1-u)=-q(u).
    if kind == 0:
        z = [c-A]
    else:
        z = [kind*A*sum(Q(PROFILE[m]*comb(m,k)*j**(m-k), steps**m)
                        for m in range(k,8)) for k in range(8)]
        z[0] += c
    h = 2*PI*T/steps
    rows = [(h*b if k == 0 else Q(0), h*v) for k,v in enumerate(z)]
    den = 1
    for pair in rows:
        for value in pair:
            den = den*value.denominator//gcd(den, value.denominator)
    return den, [(int(x*den), int(v*den)) for x,v in rows]


def cell(start, den, omega):
    # Y(s)=sum y_k s^k / S. Evaluate every coefficient of Y'-Omega x Y,
    # including the high-degree residual beyond the Taylor truncation.
    y = [start]
    residual = 0
    for m in range(ORDER+len(omega)):
        dx = dy = dz = 0
        for k in range(max(0,m-ORDER), min(m+1,len(omega))):
            x, z = omega[k]
            a, b, c = y[m-k]
            dx -= z*b
            dy += z*a - x*c
            dz += x*b
        w = den*(m+1)
        if m < ORDER:
            new = (dx//w, dy//w, dz//w)
            y.append(new)
        else:
            new = (0,0,0)
        residual += sum(abs(w*v-d) for v,d in zip(new,(dx,dy,dz)))
    # Each monomial integrates to at most one on the unit cell.
    return tuple(map(sum,zip(*y))), Q(residual,S*den)


def run(state, T, b, c, kind):
    steps = max(16, ceil(16*T))
    y, err = state
    for j in range(steps):
        y, defect = cell(y, *coefficients(j,steps,T,b,c,kind))
        err += defect
    require(err < Q(1,10**19), "ODE residual budget exceeded")
    return y, err


def initial(b,c):
    # Work with a vector of length G instead of 1.
    return ((int(S*b), 0, int(S*(c+A))), Q(2,S))


def probability(state, b, c, at_readout=False):
    # Denominator is G*F for a crossing, G^2 after the round trip.
    (i, _, k), _ = state
    g2 = b*b+(c+A)**2
    z = c+A if at_readout else c-A
    denom = g2 if at_readout else root(g2)*F
    return (1-(i*b+k*z)/(S*denom))/2


def forward(b,c,T):
    out = run(initial(b,c),T,b,c,1)
    return out, probability(out,b,c)


def returned(out,b,c,T,dt):
    held = run(out,dt,b,c,0)
    return probability(run(held,T,b,c,-1),b,c,True)


def above_threshold(p):
    require(p-EPS > Q(".999999999"), "flip probability below target")


def check_pulses():
    print("Finite ramps, model only. Units GHz, ns, MHz for readout.")
    print("T  x        b           c           G           p            dwell   P_flip         V_at_sudden separation")
    cs = A-F*F/D
    bs = root(A*A-cs*cs)
    require(0 <= A*A-cs*cs-bs*bs < Q(2,S), "bad square root")
    cases = [(1, ".4112", "1.25346", ".878439", 2),
             (2, ".27166", ".44228", ".425583", 3),
             (5, ".15561", "1.12969", ".011737", 15)]
    for T, x, dt, ref, n in cases:
        T, x, dt, ref = map(Q,(T,x,dt,ref))
        b,c = field(x)
        g = root(b*b+(A+c)**2)
        require(b*b+(c-A)**2 == F*F and b*b+c*c < A*A, "field geometry")
        out,p = forward(b,c,T)
        flip = returned(out,b,c,T,dt)
        above_threshold(flip)
        require(abs(p-Q(1,2))+EPS < Q(".000014"), "splitter")
        _,ps = forward(bs,cs,T)
        vs = 4*ps*(1-ps)
        require(abs(vs-ref)+5*EPS < Q(".0000005"), "sudden-field control")
        visit_test(vs-5*EPS,vs+5*EPS,n)
        sep = 1000*LAM**2*A*(c+A)/g
        require(sep-Q(1,10**15) > 10, "spin line spacing")
        print(T,fmt(x,5),fmt(b),fmt(c),fmt(g),fmt(p,10),fmt(dt,5),
              fmt(flip,12),fmt(vs),fmt(sep,6))
        if T == 1:
            # Deliberate fault: postpone the analyzer by half a period.
            bad = returned(out,b,c,T,dt+1/(2*F))
            require(bad+EPS < Q(1,10**9), "negative control was not dark")
            try:
                above_threshold(bad)
            except ArithmeticError:
                neg = bad
            else:
                raise ArithmeticError("negative control accepted")
    print("Minimum visits at sudden field for T=1,2,5 ns: 2, 3, 15.")
    print("NEGATIVE control rejected as required. Half-period delay gives P_flip",fmt(neg,12))
    print("Max accumulated polynomial defect plus initial rounding < 1e-19 per trajectory.")


def robustness():
    b,c = field(Q(".4112"))
    g = root(b*b+(c+A)**2)
    eps = Q(".030")
    require(g > 1 and F > eps, "endpoint gaps")
    print("Uniform vector perturbation up to 30 MHz, either direction")
    for T,sign in [(Q(1,2),1),(Q(2),-1)]:
        _,p = forward(b,c,T)
        bound = (PI+Q(1,10**30))*T*eps + eps/2*(1/(g-eps)+1/(F-eps))
        require(sign*(p-Q(1,2)) > bound+EPS, "no robust bracket")
        print("T",fmt(T,1),"p",fmt(p),"allowed probability error <=",fmt(bound+Q(1,10**8)))
    print("Independent balanced ramp durations exist between 0.5 and 2 ns.")


def partial_exp(x, order=32):
    require(x >= 0, "exp lower sum needs nonnegative argument")
    out = term = Q(1)
    for k in range(1,order+1):
        term = term*x/k
        out += term
    return out


def trig_bound(x, sine, last):
    # 0 <= x <= pi/2. End on a negative term for a lower bound.
    require(0 <= x < Q("1.58"), "trigonometric argument")
    n = int(sine)
    out = term = x**n
    for j in range(1,last+1):
        term *= -x*x/((2*j+n)*(2*j+n-1))
        out += term
    return out


def visit_test(low, high, n):
    # Check sin^2(pi/(2n)) < V < sin^2(pi/(2(n-1))).
    pi_hi = PI + Q(1,10**30)
    require(trig_bound(pi_hi/(2*n),True,12)**2 < low, "visit sufficiency")
    if n == 2:
        require(high < 1, "one visit possible")
    else:
        require(high < trig_bound(PI/(2*(n-1)),True,13)**2, "visit necessity")


def readout():
    # Treat 4.0--4.4 MHz as design inputs only.
    top = 1000*LAM**2*A
    floor = top*root(1-(F/D)**2)
    require(floor > Q("10.205") and top < Q("11.73"), "pull range")
    lo,hi = Q("2.31"),Q("2.94")
    require(floor > Q("4.4")*lo and top < 4*hi, "normalized detuning")
    require(2*PI > Q("6.28") and partial_exp(Q("6.28")) > 500, "ring up")
    r = Q(".32")
    require(2*Q("1.002")/Q("6.28") < r, "transient coefficient")
    spin = 4*hi/(1+hi**2)-2*r/(1+lo**2)
    parity = 2*lo/(root(1+lo**2)+Q(1,S))-r*(1+1/(1+lo**2))
    sep = Q("1.11")
    require(min(spin,parity) > sep, "transient distances")
    require(partial_exp(5*sep**2)*Q(".0022") > 1, "Gaussian error")
    b,c = field(Q(".4112"))
    g = root(b*b+(c+A)**2)
    # h/k_B in K per GHz, 10 mK scenario.
    ratio = Q(662607015,1380649)*Q(1,10000)
    require(partial_exp(ratio*g*100) > 124, "thermal initialization")
    print("Leading spin separation floor (MHz)",fmt(floor))
    print("Conditional models: ground fraction > 0.992 at 10 mK (T=1 ns row);")
    print("500 ns readout false assignment < 0.0022 for static states and N_eff=20.")


def noncoplanar_bracket():
    z2, d2 = A**2/4, A**2/16
    m2, big2 = z2+d2, z2+A**2
    require(big2 == 4*m2, "extrema")
    p0 = (1-(z2-A**2)/big2)/2
    pi_hi = PI+Q(1,10**30)
    max_gap = root(big2)+Q(1,S)
    short_p = p0-pi_hi*max_gap/10
    length = pi_hi*(root(A**2+d2)+Q(1,S))
    integral = 1/m2-1/big2
    k = ((2+pi_hi)*length/m2+3*length*integral)/(2*PI)
    require(short_p > Q(".556") and k < Q("17.57"), "noncoplanar bracket")
    print("Noncoplanar example: p(0.1 ns) > 0.556, K < 17.57 ns, p(18 ns) < 1/2.")


def noise():
    # Threshold in MHz for exponential rate 0.001/ns.
    print("Sharp RMS threshold (MHz), rate 0.001/ns")
    for t,lower in [(11,"17.213"),(18,"10.494"),(19,"9.938")]:
        a, b = Q(lower), Q(lower)+Q(".001")
        y = 1-Q(t,1000)
        # exp(y) tail after 32 is below 1e-34 for 0<y<1.
        e = partial_exp(y)
        lowcos = trig_bound(2*(PI+Q(1,10**30))*t*a/1000,False,13)
        highcos = trig_bound(2*PI*t*b/1000,False,12)
        require(lowcos*e > 1 and highcos*(e+Q(1,10**34)) < 1, "RMS bracket")
        print(t,"ns:",fmt(a,3),"< threshold <",fmt(b,3))
    for width, lower in [("19.0","16.75"), ("16.7","19.06")]:
        # Conditional homogeneous lower limit, ignoring fit uncertainty.
        a, b = Q(lower), Q(lower)+Q(".01")
        require(a*(PI+Q(1,10**30))*Q(width) < 1000 < b*PI*Q(width),
                "CW time scale")
        print("1/(pi*"+width+" MHz) between",fmt(a,2),"and",fmt(b,2),"ns")


def main():
    l,u = atan_pair(5)
    v,w = atan_pair(239)
    require(PI < 16*l-4*w < 16*u-4*v < PI+Q(1,10**30), "Machin enclosure")
    check_pulses()
    robustness()
    noncoplanar_bracket()
    upper = (D/Q("11.5"))**2
    require(upper < Q(".01457"), "contrast ceiling")
    visit_test(upper,upper,13)
    print("At F=11.5 GHz: one-visit V <",fmt(upper+Q(1,10**9)),
          "and optimal finite monotone visit count = 13 (unlimited slew).")
    constrained = upper*(1-(Q("10.2")/(1000*LAM**2*A))**2)
    require(constrained < Q(".00355"), "readout-constrained ceiling")
    visit_test(constrained,constrained,27)
    print("At F=11.5 GHz and separation >= 10.2 MHz: V < 0.00355, minimum 27 visits.")
    readout()
    noise()
    print("PASS. All numbers are conditional model checks, no Ge time traces.")

if __name__ == "__main__":
    main()

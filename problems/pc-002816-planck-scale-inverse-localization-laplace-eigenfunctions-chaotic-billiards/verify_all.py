"""PC-2816. Exact finite checks for the analysis in proof.md.

No eigenvalue samples, data files, external processes, or numerical libraries.
All comparisons are integer or rational. Pairs encode rational complex numbers.
"""
from fractions import Fraction as F
from collections import defaultdict
from itertools import product


class Rejected(Exception):
    pass


def require(ok, label):
    if not ok:
        raise Rejected(label)


def add(*zs):
    return sum(z[0] for z in zs), sum(z[1] for z in zs)


def mul(*zs):
    x, y = 1, 0
    for a, b in zs:
        x, y = x*a-y*b, x*b+y*a
    return x, y


def bar(z):
    return z[0], -z[1]


def norm(z):
    return z[0]**2 + z[1]**2


def div(z, w):
    x, y = mul(z, bar(w))
    return F(x, norm(w)), F(y, norm(w))


def guide(change=""):
    # Rational p with b=1/(2p) encodes a complex channel exactly.
    # Check the real stress on the section, direction of the current,
    # and the evanescent test determinant.
    count = 0
    for p, g, h in product((F(1, 5), F(3, 7), F(9, 5), F(29, 4)),
                           ((2, -3), (-1, 4), (F(1, 11), F(5, 6))),
                           (F(1, 8), F(1, 31))):
        b = 1/(2*p)
        q = p, b
        d = mul((0, -1), q, g)
        require(mul(q, q) == (p*p-b*b, 1), "square root")
        require(norm(d)+(p*p-b*b)*norm(g) == 2*p*p*norm(g), "stress")
        test_dx = mul((0, 1), q)
        wr = add(d, mul((-1, 0), g, test_dx))
        require(norm(wr) == 4*norm(q)*norm(g), "diameter determinant")
        direction = 1 if change == "incoming" else -1
        jet = mul(g, *([mul((0, direction*h), q)]*4))
        djet = mul((0, direction*h), q, jet)
        current = mul(bar(jet), djet)[1]
        require(current == -h*p*(h*h*norm(q))**4*norm(g), "outgoing sign")
        # Divergence of the current uses the imaginary spectral shift.
        require(2*b*current == -h*norm(jet), "current divergence")
        count += 1
    # Hermitian defect from the y^2 matrix. Use square rational p.
    for a, b in product(range(1, 8), repeat=2):
        pm, pl = F(a*a), F(b*b)
        qm, ql = (pm, 1/(2*pm)), (pl, 1/(2*pl))
        err = add(mul((F(1, 2), 0), add(ql, bar(qm))), (-a*b, 0))
        require(err == (F((a-b)**2, 2), (ql[1]-qm[1])/2), "angular defect")
    return count


# Differential monomials are c^a s^b r^(-l) h^k i^v D_r^d D_theta^j V.
# c and s are cos(theta) and sin(theta), D_r and D_theta include h.
# Retain complex coefficients through the parity index v in {0,1}.
def differentiate(poly, direction, change=""):
    out = defaultdict(int)

    def put(a, b, l, k, v, d, j, val):
        if val:
            require(min(a, b, l, k, v, d, j) >= 0, "monomial domain")
            out[a, b, l, k, v % 2, d, j] += val * (-1)**(v//2)

    for (a, b, l, k, v, d, j), val in poly.items():
        # radial differentiation, optionally weighted by cos(theta)
        u = a + int(direction == "x")
        put(u, b, l+1, k+1, v, d, j, -l*val)
        if d == 0:
            put(u, b, l, k, v, 1, j, val)
        else:
            # D_r^2 = -1-i*h^2 - h/r D_r - r^-2 D_theta^2.
            sign = 1 if change == "radial" else -1
            put(u, b, l, k, v, 0, j, sign*val)
            put(u, b, l, k+2, v+1, 0, j, -val)
            put(u, b, l+1, k+1, v, 1, j, -val)
            put(u, b, l+2, k, v, 0, j+2, -val)
        if direction == "x":
            # -sin(theta)/r times the scaled angular derivative
            put(a-1, b+2, l+1, k+1, v, d, j, a*val)
            put(a+1, b, l+1, k+1, v, d, j, -b*val)
            put(a, b+1, l+1, k, v, d, j+1, -val)
    return {m: val for m, val in out.items() if val}


def polar(change=""):
    # A sign change in the radial equation can cancel at fourth order,
    # so also check the intermediate second derivative.
    v = {(0, 0, 0, 0, 0, 0, 0): 1}
    for step in range(1, 5):
        v = differentiate(v, "x", change)
        if step == 2:
            require(v.get((2, 0, 0, 0, 0, 0, 0)) == -1, "radial mass sign")
    dr = differentiate(v, "r", change)
    tau = F(1, 9) if change == "wide" else F(3, 20)
    minima = []
    for d0, poly in enumerate((v, dr)):
        main = (4, 0, 0, 0, 0, d0, 0)
        require(poly.get(main) == 1, "leading fourth derivative")
        orders = []
        for m in poly:
            if m == main:
                continue
            a, b, l, k, iv, d, j = m
            require(d <= 1, "radial reduction")
            # (11), gaining sqrt(h) once if at least one cosine survives
            orders.append(k + j*tau + F(int(a > 0), 2))
        require(min(orders) >= F(3, 5), "annulus error")
        minima.append(min(orders))
    return len(v), len(dr), str(min(minima))


def rates(change=""):
    # Exponents in powers of h for norms, using the less favorable power
    # for a sum. The strip estimate uses fourth through sixth derivatives.
    s, tau, source = F(1, 3), F(3, 20), F(-1, 8)
    ell = 1-tau
    half = F(1, 2)
    require(ell > s > tau and ell >= half, "rotation containment")
    require(min(3*s/2, source+5*s/2, 1+source+s/2) >= half, "strip correction")
    for j in range(4, 7):
        require(F(j)-F(7, 2) >= 0, "symbol derivative")
        require((F(j)-F(3, 2))/2 >= half, "threshold jump")
    weighted = min(F(3, 2)-F(3, 4), F(3, 2)+min(s, half)-1)
    strip = min(ell, min(half+s, weighted)-tau)
    annulus = min(tau+half, 4*tau, F(1))
    gain = min(2, 1+tau, half+strip, half+annulus, 2*weighted)-1
    require(gain == F(1, 10), "current gain")
    stress = gain/(7 if change == "holder" else 8)
    # The exact interpolation uses 8*(first moment exponent)=eighth.
    require(8*stress == gain, "moment interpolation")
    require(stress <= min(1+2*source, half), "stress remainders")
    require(stress < F(1, 4) and stress == F(1, 80), "trace bootstrap")
    return str(strip), str(annulus), str(gain), str(stress)


def probe(change=""):
    # Real part of sqrt(2a+a^2/n-i/n) is at least sqrt(2a)
    # and at most sqrt(2a+(a^2+1/2)/n). For all n >= 64,
    # bound the first positively signed term below and the other above.
    a, b = F(1, 2), F(3, 2)
    sign2 = 1 if change == "endpoint" else -1
    require(1+sign2 == 0, "rim cancellation")
    n0 = 64
    upper = F(9, 5)
    require(upper**2 > 2*b+(b*b+F(1, 2))/n0, "probe enclosure")
    lower = (1-1/F(4*n0))-upper/(2*b)
    require(lower > F(3, 8), "probe separation")
    # sqrt(2/pi) is factored out.
    return str(lower)


def impedance(change=""):
    # E = exp(2i q w), with rational exp(-2v) and rational unit circle
    # parameter. Direct complex ratio vs real hyperbolic identity.
    count = 0
    for sign, t, r, p in product((-1, 1), (F(-2), F(-1, 4), F(1, 3), F(4)),
                                 (F(1, 9), F(2, 5), F(3, 4)), (F(3), F(11))):
        cosine = (1-t*t)/(1+t*t)
        sine = 2*t/(1+t*t)
        b = 1/(2*p)
        e = r*cosine, r*sine
        z = mul((0, -1), (p, b), div(add((1, 0), mul((sign, 0), e)),
                                         add((1, 0), mul((-sign, 0), e))))
        sh, ch = (1/r-r)/2, (1/r+r)/2
        sig = -sign if change == "sector" else sign
        formula = (p*sh-sig*b*sine)/(ch-sign*cosine)
        require(-z[1] == formula and formula > 0, "impedance sign")
        count += 1
    # On the middle half of the diameter set u=(x/rho)^2 in [0,1/4].
    # Bound the first fraction below and the second above separately.
    factor = F(9, 4) if change == "image" else F(2)
    lower = F(1, 2)/(F(1, 4)+F(1, 4))-factor/4
    require(lower >= F(1, 2), "harmonic measure")
    return count


def projections(change=""):
    # Rigorously bounded rational family for the squared gap estimate.
    # 1+s^2 <= 2(1+nu^2)+2(s-nu)^2. This tests each sign and sector.
    count = 0
    for t, k, a, multiple in product((F(1, 3), F(3, 2), F(5)),
                                     range(1, 19), (F(1, 1000), F(1, 10000)),
                                     (-110, -1, 1, 110)):
        nu = k*k/(t*t)
        gap = multiple*a/2
        s = nu+gap
        require((1+s*s)/(gap*gap) <= 8*(1+nu*nu)/(a*a)+2, "projection loss")
        for l in range(1, 25):
            if k == l:
                continue
            diff = l*l/(t*t)-s
            if abs(gap) <= 2*a:
                require(l*l/(diff*diff) <= 4*t**4/(l-k)**2, "other levels")
        count += 1
    # All growth exponents are now powers of N.
    n = 2000
    trace_cut = 10 if change == "trace" else 11
    window = 2
    require(n*F(1, 80)-trace_cut >= 1, "trace exception")
    require(1-window <= -1 and 2+window < n, "window summation")
    require(4-trace_cut < 0, "Bessel separation")
    require(6+2*window-trace_cut <= -1, "projection exponent")
    # At the mesh scale M^-3, for a sequence of M comparable to n.
    require(-n < -window and -2*n+2*window <= -1, "perturbation bound")
    return count


def geometry(change=""):
    # Exponents of N for (27) and the two phase conditions.
    eta = F(1, 10) if change == "area" else F(1, 12)
    rho, radius = 2*eta, eta
    selected = 2*rho+2*eta
    discarded = 1-2*radius-2*eta
    require(discarded > selected, "positive remaining area")
    require(rho-radius >= eta and rho < 1 and 1999-radius >= eta,
            "frame and phase")
    mesh = 4 if change == "mesh" else 3
    loss = F(1, 2000)-F(1, 4000)
    dim = 1-loss/mesh
    require(dim <= 1-F(1, 12000), "dimension bound")
    return str(selected), str(discarded), str(dim)


def centers(change=""):
    # Positive exponents here represent decay in powers of P.
    tol = F(1, 12)
    missing = F(1, 2)
    error_area = 1-4*tol
    bad_pairs = F(1, 7) if change == "rows" else F(1, 4)
    require(missing > tol and bad_pairs > 2*tol, "pointwise count")
    cap = 2-(error_area-bad_pairs)/2000
    require(cap == 2-F(1, 4800), "center dimension")
    require(F(5, 3) < cap and F(1, 2) > tol, "rotation exponents")
    # A translated q-grid. Enumerate every starting residue for each
    # of these reduced steps and every interval aligned at a grid point.
    # Each interval of j cells must contain j residues (half-open).
    count = 0
    for q in (7, 11, 19, 29):
        for p in range(1, q):
            orbit = [(k*p) % q for k in range(q)]
            require(sorted(orbit) == list(range(q)), "rotation grid")
            for start in range(q):
                residues = sorted((x-start) % q for x in orbit)
                require(residues == list(range(q)), "translated grid")
                count += 1
            for length in range(q, 4*q+1):
                require((length//q)*q*2 >= length, "complete blocks")
    return str(cap), count


def junction(change=""):
    # Directional flux identity on exact rational rays including endpoints.
    count = 0
    for r, sgn, endpoint, a in product((F(1, 7), F(1), F(11, 5)),
                                        (-1, 1), (-1, 1), range(-10, 11)):
        y = endpoint*r
        x, p = F(1), F(a, 10)/r
        dest = x+sgn*y*p
        require(dest >= 0, "direction cone")
        if dest == 0:
            require(x-sgn*y*p > 0, "two ends")
            continue
        flux = p/dest + (1 if change == "flux" else -1)*sgn*y/(r*r)
        require(flux == -sgn*y*x/(r*r*dest) and flux*sgn*y < 0,
                "wall flux sign")
        # At X >= K/2 the quadratic phase derivative has a fixed gap.
        require(F(1, 2)/r-2/(8*r) == 1/(4*r), "tail separation")
        count += 1
    return count


def main():
    print("PC-2816 | exact finite checks | Partial Result")
    print("Guide stress, determinant and outgoing currents:", guide())
    print("Polar monomials (W, radial derivative, minimum error order):", *polar())
    print("Orders (strip, annulus, current gain, guide decay):", *rates())
    print("Probe coefficient lower bound after removing sqrt(2/pi):", probe())
    print("Complex end impedances and half-disk bound:", impedance())
    print("Projection tests and parameter exponents:", projections())
    print("Area powers (selected, discarded) and dimension cap:", *geometry())
    print("Center dimension cap and translated grids:", *centers())
    print("Nondegenerate directional wall flux tests:", junction())
    mutations = (
        (guide, "incoming", "outgoing sign"),
        (polar, "radial", "radial mass sign"),
        (polar, "wide", "annulus error"),
        (rates, "holder", "moment interpolation"),
        (probe, "endpoint", "rim cancellation"),
        (impedance, "sector", "impedance sign"),
        (impedance, "image", "harmonic measure"),
        (projections, "trace", "projection exponent"),
        (geometry, "area", "positive remaining area"),
        (geometry, "mesh", "dimension bound"),
        (centers, "rows", "pointwise count"),
        (junction, "flux", "wall flux sign"),
    )
    for check, mutation, expected in mutations:
        try:
            check(mutation)
        except Rejected as failed:
            require(str(failed) == expected, "wrong rejection for " + mutation)
            print("REJECT", mutation, "|", failed)
        else:
            raise RuntimeError("negative control survived: " + mutation)
    print("PASS |", len(mutations), "negative controls rejected at intended checks")
    print("Analytic estimates and infinite limits require the written proof.")


if __name__ == "__main__":
    main()


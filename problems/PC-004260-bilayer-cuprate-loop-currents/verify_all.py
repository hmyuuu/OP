#!/usr/bin/env python3
"""Offline checks for PC-4260. Python >= 3.8, standard library only."""
import cmath
import math
import sys
from fractions import Fraction as F
from functools import lru_cache
from itertools import product

if not __debug__:
    raise SystemExit("Use normal Python without -O or -OO.")


def require(test, msg):
    if not test:
        raise ValueError(msg)


# Outward intervals whose endpoint integers count units of 10^(-35).
SCALE = 10**35


class I:
    def __init__(self, value, hi=None):
        if hi is not None:
            self.l, self.h = value, hi
        else:
            require(not isinstance(value, float), "floating input to interval check")
            a = F(value) * SCALE
            self.l, self.h = math.floor(a), math.ceil(a)
        require(self.l <= self.h, "interval order")

    def __neg__(self):
        return I(-self.h, -self.l)

    def __add__(self, other):
        y = box(other)
        return I(self.l + y.l, self.h + y.h)

    __radd__ = __add__

    def __sub__(self, other):
        return self + (-box(other))

    def __rsub__(self, other):
        return box(other) + (-self)

    def __mul__(self, other):
        y = box(other)
        p = [i*j for i in (self.l, self.h) for j in (y.l, y.h)]
        return I(min(p)//SCALE, -(-max(p)//SCALE))

    __rmul__ = __mul__

    def __truediv__(self, other):
        y = box(other)
        require(y.l*y.h > 0, "denominator straddles zero")
        return self * I(SCALE*SCALE//y.h, -((-SCALE*SCALE)//y.l))

    def __rtruediv__(self, other):
        return box(other) / self

    def __abs__(self):
        return (self if self.l >= 0 else -self if self.h <= 0
                else I(0, max(-self.l, self.h)))

    def sqrt(self):
        require(self.l >= 0, "negative radicand")
        return I(math.isqrt(SCALE*self.l), math.isqrt(SCALE*self.h)+1)

    def mid(self):
        return (self.l+self.h)/(2*SCALE)

    def inside(self, low, high):
        require(box(low).h < self.l <= self.h < box(high).l,
                f"not in ({low}, {high}) near {self.mid()}")


def box(x):
    return x if isinstance(x, I) else I(x)


def sq(x):
    return x*x


def tiny(x):
    box(x).inside("-1e-20", "1e-20")


def atan_inv(n):
    s = sum(F((-1)**j, (2*j+1)*n**(2*j+1)) for j in range(36))
    return I(s).l, I(s+F(1, 73*n**73)).h


# Machin identity and the alternating series for arctan.
PI = 16*I(*atan_inv(5))-4*I(*atan_inv(239))
PI.inside("3.14159265358979323846264", "3.14159265358979323846265")


@lru_cache(None)
def trig(r):
    """Return cos(pi*r), sin(pi*r). Taylor through degree 56, |x| < 4."""
    x = PI*((r+1) % 2-1)
    err = I(F(4**57, math.factorial(57))).h
    cs = [I(-err, err), I(-err, err)]
    term = I(1)
    for k in range(57):
        cs[k % 2] += term * (-1)**(k//2)
        term = term*x/(k+1)
    return cs


cell = (F("3.82"), F("3.87"), F("11.7"))
a, b, c = map(I, cell)
delta, height = F("0.28"), F("0.20")
signs = (-1, 1)
# Fig. 3 start ordinates minus zero ordinates, in hundredths of PDF
# drawing units before the common 0.1 scale. Order a0,b0,a1,b1.
Xs = [I(v)/49402 for v in (49402, 16846, 7179, 9099)]
Ys = [I(v)/49402 for v in (33848, 3716, 0, 8785)]


@lru_cache(None)
def coeff(L):
    # F(x,z), x=0,+/-pi, z=2*pi*h*L, rotated by exp(i*pi*delta*L).
    co, si = trig(delta*L)
    if L == 0:
        return co, si, I(0), 2/PI, I(0), I(0)
    z = PI*(2*height*L)
    cz, sz = trig(2*height*L)

    def rot(xsign):
        x = xsign*PI
        re = 2*((1+cz)/(x-z)-2/x)/z
        im = 2*sz/((x-z)*z)
        return co*re-si*im, co*im+si*re

    pr, pj = rot(1)
    nr, nj = rot(-1)
    g = 2*(si*(1-cz)+co*(z-sz))/(z*z)
    return co, si, (pj+nj)/2, (pj-nj)/2, (nr-pr)/2, g


@lru_cache(None)
def basis(j, L):
    x, y = ((a, b), (b, a))[j]
    t = L*x/c
    k = 1/(1+sq(t)).sqrt()
    r = L*y/c*k
    p = 1/(1+sq(r)).sqrt()
    return k, t*k, p, r*p


def imag_part(base, m, D, L):
    cd, sd, e, o, _, g = coeff(L)
    result = []
    for j in (0, 1):
        k, t, p, q = basis(j, L)
        C = k*(cd*base[j]+4*sd*m/(PI*PI))-t*g*D*(1-j)
        B = PI/2*o*base[j+2]+e*D*j
        result.extend([p*C-q*B, q*C+p*B])
    return result


def deconvolve(x, y, w):
    return [(z-w*(x+y))/(1-2*w) for z in (x, y)]


def design(twin, scale, zero_axis=False):
    w = I(twin)
    xx = deconvolve(*Xs[:2], w)
    yy = deconvolve(*Ys[:2], w)
    x1 = deconvolve(*Xs[2:], w)
    base = [z.sqrt() for z in yy+[x-y for x, y in zip(xx, yy)]]
    slope = ((x1[1]-Ys[3])/Ys[3]).sqrt()

    def residual(m, D):
        A, _, B, C = imag_part(base, m, D, 1)
        return A, C+slope*B

    v, z = residual(0, 0)
    A, C = residual(1, 0)
    B, E = residual(0, 1)
    A, B, C, E = A-v, B-v, C-z, E-z
    det = A*E-B*C
    det.inside(".12", ".16")
    m, D = ((-v/A, I(0)) if zero_axis else
            ((B*z-E*v)/det, (v*C-A*z)/det))
    im = imag_part(base, m, D, 1)
    tiny(im[0])
    if not zero_axis:
        tiny(im[3]+slope*im[2])
    _, sd, _, _, oi, _ = coeff(1)
    diff = []
    norms = []
    for j in (0, 1):
        k, _, p, q = basis(j, 1)
        y, z = im[2*j:2*j+2]
        n = sq(y)+sq(z)
        norms.append(n)
        n.inside(".02", ".15")
        (x1[j]-n).inside(".03", ".13")
        f = (scale*scale*x1[j]/n-1).sqrt()
        diff.extend([-f*(p*y+q*z)/(k*sd), -2*f*(-q*y+p*z)/(PI*oi)])
    return base+[m, D]+diff, [det]+norms


def channels(params, L, scale):
    im = imag_part(params[:4], *params[4:6], L)
    _, sd, _, _, oi, _ = coeff(L)
    out = []
    for j in (0, 1):
        k, _, p, q = basis(j, L)
        du, dr = params[6+2*j:8+2*j]
        C, B = -k*sd*du, -PI/2*oi*dr
        yr, zr = p*C-q*B, q*C+p*B
        yi, zi = im[2*j:2*j+2]
        if L in (0, 1):
            tiny(yr*zi-zr*yi)
        norm = scale**(2*L*L)
        y, z = (sq(yr)+sq(yi))/norm, (sq(zr)+sq(zi))/norm
        out.append([y+z, y, z])
    return out


def mixed(two, twin):
    w = I(twin)
    return [[(1-w)*x+w*y for x, y in zip(two[j], two[1-j])]
            for j in (0, 1)]


def show(row):
    for x in row:
        require(x.h-x.l < SCALE//10**19, "wide interval")
    return " ".join(f"{x.mid():.8f}" for x in row)


def bounds():
    ca, _, p, q = basis(0, 1)
    _, _, P, Q = basis(1, 1)
    k2 = basis(0, 2)[0]
    cd, _, e, o, _, g = coeff(1)
    g2 = coeff(2)[-1]
    U = (Ys[0]-Ys[1]).sqrt()
    W = p*Ys[2].sqrt()+q*(Xs[2]-Ys[2]).sqrt()
    H = Q*Ys[3].sqrt()+P*(Xs[3]-Ys[3]).sqrt()
    D = (H+PI/2*abs(o)*(Xs[1]-Ys[1]).sqrt())/abs(e)
    R = U-2*cd*W/ca-2*a/c*abs(cd*g-g2)*D
    T0 = 2*ca*cd*U-W
    T = T0-2*ca*a/c*abs(g)*D
    R.inside(".54", ".55")
    T0.inside(".83", ".84")
    T.inside(".30", ".32")
    lower = [U*U/4, T*T, sq(k2*R), T0*T0]
    for x, lo in zip(lower, (".152", ".094", ".207", ".692")):
        x.inside(lo, "1")
    print("Thin model lower bounds Y200 X10(-1) X102 X10(-1)[D=0]", show(lower))
    print("Auxiliary U W H Dmax", show([U, W, H, D]))


# Independent calculation with explicit straight edges. Take rational midpoint
# representatives AFTER multiplying by pi/2 where required. All graph arithmetic
# stays rational until the Fourier transform, which here uses ordinary complex.
def sub(v, w):
    return tuple(x-y for x, y in zip(v, w))


def dot(v, w):
    return sum(x*y for x, y in zip(v, w))


def cross(v, w):
    return tuple(v[i]*w[j]-v[j]*w[i] for i, j in ((1, 2), (2, 0), (0, 1)))


def xyz(point):
    return tuple(x*y for x, y in zip(point, cell))


def add_edge(graph, v, w, current):
    if v > w:
        v, w, current = w, v, -current
    graph[v, w] = graph.get((v, w), F(0)) + current


def triangle(graph, copper, v, w, axis, moment):
    area = cross(xyz(sub(v, copper)), xyz(sub(w, copper)))[axis]/2
    current = moment/area
    for start, end in ((copper, v), (v, w), (w, copper)):
        add_edge(graph, start, end, current)


def build(params, buckling=(F(0), F(0))):
    def rational(x):
        return F(x.l+x.h, 2*SCALE)
    u, v, r, s, m, D, du, dr, dv, ds = [
        rational(x if i in (4, 5) else x*PI/2) for i, x in enumerate(params)]
    graph = {}
    for k in signs:
        z = k*delta/2
        za, zb = (z+k*y for y in buckling)
        beta_a, beta_b = (2*cell[2]*buckling[j]/cell[j] for j in (0, 1))
        copper = (0, 0, z)
        apex = (0, 0, z+k*height)
        for i, j in product(signs, repeat=2):
            X, Y = (F(i, 2), 0, za), (0, F(j, 2), zb)
            val = (k*m+i*(u+k*du)+j*(v+k*dv))/8
            triangle(graph, copper, X, Y, 2, val)
        for i in signs:
            X, Y = (F(i, 2), 0, za), (0, F(i, 2), zb)
            triangle(graph, copper, X, apex, 1, (i*(r+k*dr)+beta_b*dv)/4)
            triangle(graph, copper, Y, apex, 0, (k*D+i*(s+k*ds)+beta_a*du)/4)
    return graph


def conserved(graph):
    div = {}
    transport = [F(0)]*3
    moment = [F(0)]*3
    for (v, w), current in graph.items():
        div[v] = div.get(v, 0)+current
        div[w] = div.get(w, 0)-current
        for j, (dx, area) in enumerate(zip(xyz(sub(w, v)), cross(xyz(v), xyz(w)))):
            transport[j] += dx*current
            moment[j] += area*current/2
    require(len(graph) == 26 and len(div) == 12, "wrong graph")
    require(not any(div.values()), "Kirchhoff violation")
    require(not any(transport), "transport current")
    require(not any(moment), "uncompensated magnetic moment")


def fourier(graph, hkl):
    Q = tuple(math.tau*n/float(d) for n, d in zip(hkl, cell))
    J = [0j]*3
    for (v, w), current in graph.items():
        dv = sub(w, v)
        t = math.pi*float(dot(hkl, dv))
        factor = cmath.exp(1j*(math.tau*float(dot(hkl, v))+t))
        factor *= float(current)*(math.sin(t)/t if t else 1)
        for j, x in enumerate(xyz(dv)):
            J[j] += factor*float(x)
    require(abs(dot(Q, J)) < 1e-11, "nontransverse current")
    return tuple(-1j*x/dot(Q, Q) for x in cross(Q, J))


def direct(graph, hkl, scale=1):
    H, K, L = hkl
    vec = fourier(graph, hkl)
    normal = (-L*float(cell[0]/cell[2]), -L*float(cell[1]/cell[2]), 1)
    full = sum(abs(x)**2 for x in vec)
    sfy = abs(dot(normal, vec))**2/dot(normal, normal)
    if L in (0, 1) and H+K == 1:
        chiral = cross(vec, [v.conjugate() for v in vec])
        require(max(map(abs, chiral)) < 1e-11, "chiral term at target")
    factor = scale**(-2*(H*H+K*K+L*L-1))
    return [x*factor for x in (full, sfy, full-sfy)]


def close(x, y):
    require(abs(x-y) < 2e-11, f"independent check failed: {x}, {y}")


def negative_controls(graph):
    broken = dict(graph)
    broken[next(iter(broken))] += F(1, 100)
    try:
        conserved(broken)
    except ValueError as err:
        require(str(err) == "Kirchhoff violation", "wrong negative control")
        print("PASS broken bond rejected by Kirchhoff test")
    else:
        raise ValueError("broken bond accepted")
    # A separate legal planar graph, built from just the four basal cycles per plane.
    base_only = build([I(1), I(1)]+[I(0)]*8)
    conserved(base_only)
    try:
        require(direct(base_only, (1, 0, 0))[2] > 0.1, "missing tilt")
    except ValueError as err:
        require(str(err) == "missing tilt", "wrong negative control")
        print("PASS conserved planar control rejected by tilt test")
    else:
        raise ValueError("planar pattern passed tilt test")


def test_basis():
    # The 16 independent triangles and 2 net-zero counterflows. Test the
    # linear identities used for the no-go bounds on this entire basis.
    graphs = []
    for k in signs:
        z = k*delta/2
        X = [(F(i, 2), 0, z) for i in signs]
        Y = [(0, F(i, 2), z) for i in signs]
        apex = (0, 0, z+k*height)
        for v, w in product(X, Y):
            g = {}
            triangle(g, (0, 0, z), v, w, 2, F(1))
            graphs.append((g, 0))
        for axis, sites in enumerate((Y, X)):
            for pt in sites:
                g = {}
                triangle(g, (0, 0, z), pt, apex, axis, F(1))
                graphs.append((g, k if axis == 0 else 0))
    for j in (0, 1):
        g = {}
        for k, i in product(signs, repeat=2):
            z = k*delta/2
            end = (F(i, 2), 0, z) if j == 0 else (0, F(i, 2), z)
            add_edge(g, (0, 0, z), end, F(i*k))
        graphs.append((g, 0))
    cd, _, e, o, _, g1 = [x.mid() for x in coeff(1)]
    g2 = coeff(2)[-1].mid()
    for graph, D in graphs:
        A, B = fourier(graph, (1, 0, 0)), fourier(graph, (0, 1, 0))
        close(A[2].real, B[2].real)
        for j, q2 in enumerate(((2, 0, 0), (0, 2, 0))):
            V = fourier(graph, q2)
            for val, orig in zip(V, (A, B)[j]):
                close(val, 0.5j*orig.imag)
        close(fourier(graph, (0, 1, 1))[0].imag, o*math.pi*B[0].imag/2+e*D)

        def component(L):
            M = fourier(graph, (1, 0, L))
            return (M[2]-float(cell[0]/cell[2])*L*M[0]).imag

        close(component(1)+component(-1), 2*cd*A[2].imag-2*float(cell[0]/cell[2])*g1*D)
        close(component(2), 2*cd*component(1)-A[2].imag+
              2*float(cell[0]/cell[2])*(cd*g1-g2)*D)
    require(len(graphs) == 18, "periodic basis size")
    print("PASS harmonic and L identities on all 18 periodic basis currents")


def check_case(twin, scale, zero_axis=False):
    params, stats = design(twin, scale, zero_axis)
    graph = build(params)
    conserved(graph)
    print(f"\ntwin={twin} lambda={scale} D_fixed_zero={zero_axis}")
    print("u v r s m D du dr dv ds", show(params))
    if not zero_axis:
        print("det n_a n_b", show(stats))
    print("L    mixed Xa Ya Za Xb Yb Zb")
    for L in (0, 1, -1, 2, -2, 3, -3):
        out = channels(params, L, scale)
        for j in (0, 1):
            via_edges = direct(graph, (1-j, j, L), scale)
            for got, expected in zip(via_edges, out[j]):
                close(got, expected.mid())
        obs = mixed(out, twin)
        if L in (0, 1):
            for j, (x, y, z) in enumerate(obs):
                index = 2*L+j
                tiny(x-Xs[index])
                tiny(x-y-z)
                if L == 0:
                    tiny(y-Ys[index])
                    z.inside(".25", ".32")
                elif zero_axis:
                    (y-Ys[index]).inside("-.0111", ".0111")
                else:
                    tiny(y-Ys[3]*(I(twin) if j == 0 else 1-I(twin)))
        if abs(L) <= 2:
            print(f"{L:2d}  ", show(obs[0]+obs[1]))
        if abs(L) >= 2 and scale == 2:
            for row in obs:
                row[0].inside("-1e-20", ".005")
    cd, sd = coeff(1)[:2]
    mz = [(sq(sd*params[6+2*j])+sq(cd*params[j]+4*sd*params[4]/sq(PI)))
          / (scale*scale) for j in (0, 1)]
    mz_obs = [row[0] for row in mixed([[x] for x in mz], twin)]
    mz_obs[0].inside(".01", ".03")
    mz_obs[1].inside(".14", ".17")
    print("Triangle |Mc|^2 a1 b1 (mixed)", show(mz_obs))
    if scale == 2:
        total = (abs(params[4])+abs(params[5])+
                 PI/2*sum(abs(x) for x in params[:4]+params[6:]))
        total.inside("0", "9")
        print("Bound on sum of absolute moments", show([total]))
    for j in (0, 1):
        vals = direct(graph, (2-2*j, 2*j, 0), scale)
        for x, v in zip(vals, channels(params, 0, scale)[j]):
            close(x, v.mid()/(4*scale**6))
    i001 = sq(params[5]*coeff(1)[-1])
    close(direct(graph, (0, 0, 1), scale)[0], i001.mid())
    if zero_axis:
        tiny(i001)
    print("X001 X200(mixed)", show([i001, I(1)/(4*scale**6)]))
    return graph


def stress(buckling, scale):
    # Independent numerical illustration. No interval claim for this part.
    twin = F(".06")
    base, _ = design(twin, scale)
    x1 = [x.mid() for x in deconvolve(*Xs[2:], I(twin))]
    ratio = math.sqrt(x1[1]/Ys[3].mid()-1)

    def response(params):
        graph = build(params, buckling)
        conserved(graph)
        ans = []
        for j in (0, 1):
            vec = fourier(graph, (1-j, j, 1))
            k, t, p, q = (v.mid() for v in basis(j, 1))
            C, B = k*vec[2]-t*vec[j], vec[1-j]
            ans.extend((p*C-q*B, q*C+p*B))
        return ans

    def solve(mat, rhs):
        a = [row+[v] for row, v in zip(mat, rhs)]
        n = len(a)
        for j in range(n):
            k = max(range(j, n), key=lambda i: abs(a[i][j]))
            a[j], a[k] = a[k], a[j]
            require(abs(a[j][j]) > 1e-6, "small pivot")
            a[j] = [x/a[j][j] for x in a[j]]
            for i in range(n):
                if i != j:
                    a[i] = [x-a[i][j]*y for x, y in zip(a[i], a[j])]
        return [row[-1] for row in a]

    def mapped(mat, v):
        return [dot(row, v) for row in mat]

    def as_interval(x):
        return I(F(str(x)))

    columns = [response([I(int(j == k)) for j in range(10)]) for k in range(10)]
    for col in columns[:6]:
        for v in col:
            close(v.real, 0)
    for col in columns[6:]:
        for v in col:
            close(v.imag, 0)
    imat = [[z.imag for z in row] for row in zip(*columns[:6])]
    rmat = [[z.real for z in row] for row in zip(*columns[6:])]
    eq = [imat[0], [x+ratio*y for x, y in zip(imat[3], imat[2])]]
    root = [v.mid() for v in base[:4]]
    md = solve([row[4:] for row in eq], [-dot(row, root) for row in eq])
    imag = mapped(imat, root+md)
    real = []
    for j in (0, 1):
        yz = imag[2*j:2*j+2]
        f = math.sqrt(scale**2*x1[j]/dot(yz, yz)-1)
        real.extend(f*x for x in yz)
    params = base[:4]+list(map(as_interval, md+solve(rmat, real)))
    graph = build(params, buckling)
    conserved(graph)
    print("Buckling fractions", *buckling, "lambda", scale, "parameters", show(params))
    for L in (0, 1):
        for j in (0, 1):
            vals = direct(graph, (1-j, j, L), scale)
            for actual, expected in zip(vals, channels(base, L, scale)[j]):
                close(actual, expected.mid())
    print("PASS numerical buckling test against all four intrinsic XYZ triples")


def main():
    print("All ratios normalized by observed X100. Decimal displays rounded.")
    print("target X", show(Xs))
    print("target Y", show(Ys))
    print("cos sin ImE ReO ImO ImG at L=1", show(coeff(1)))
    print("94:6 minimax error", show([I(".06")*Ys[3]]))
    bounds()
    test_basis()
    graph = check_case(F(0), 1)
    check_case(F(".06"), 1)
    check_case(F(".06"), 2)
    check_case(F(".06"), 2, True)
    print("\nPASS exact rational graph checks and outward interval checks")
    print("PASS direct segment Fourier and polarization checks")
    negative_controls(graph)
    for scale in (1, 2):
        stress((F("-.015"), F("-.012")), scale)
    print("PASS all checks")


if __name__ == "__main__":
    main()


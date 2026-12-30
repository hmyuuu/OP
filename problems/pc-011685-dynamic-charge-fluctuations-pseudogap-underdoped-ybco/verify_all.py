#!/usr/bin/env python3
"""Exact certificates for PC-11685. No file, network, subprocess or thread use."""
from dataclasses import dataclass, replace
from fractions import Fraction as Q

KB = Q(138064900, 1602176634)  # meV/K, exact SI ratio
ONE = Q(1)
ZERO = Q(0)


class Rejected(Exception):
    pass


def require(ok, label):
    if not ok:
        raise Rejected(label)


class Poly:
    """Sparse polynomials over Q. Monomials are sorted tuples of variable names."""
    def __init__(self, data):
        self.d = {m: Q(c) for m, c in data.items() if c}

    @staticmethod
    def coerce(x):
        return x if isinstance(x, Poly) else Poly({(): x})

    def __add__(self, y):
        d = self.d.copy()
        for m, c in self.coerce(y).d.items():
            d[m] = d.get(m, 0) + c
        return Poly(d)

    __radd__ = __add__

    def __neg__(self):
        return Poly({m: -c for m, c in self.d.items()})

    def __sub__(self, y):
        return self + (-y)

    def __rsub__(self, y):
        return (-self) + y

    def __mul__(self, y):
        d = {}
        for m, c in self.d.items():
            for n, b in self.coerce(y).d.items():
                z = tuple(sorted(m + n))
                d[z] = d.get(z, 0) + c*b
        return Poly(d)

    __rmul__ = __mul__

    def __pow__(self, n):
        require(isinstance(n, int) and n >= 0, 'polynomial power')
        value = self.coerce(1)
        for _ in range(n):
            value = value*self
        return value

    def nonnegative_coeffs(self):
        return all(v >= 0 for v in self.d.values())


def variables(names):
    return [Poly({(s,): 1}) for s in names.split()]


def identity(lhs, rhs, label):
    require(not (Poly.coerce(lhs) - rhs).d, label)


@dataclass(frozen=True)
class Claims:
    thermal: int = 1
    envelope: Q = Q(5, 2)
    variance_cost: Q = Q(1)
    hard: Q = Q(5, 12)
    soft_power: int = 4
    y140: int = 200
    scan_gain: Q = Q(1093, 1000)
    scale: Q = Q(25)
    finite_cap: Q = Q(102, 100)
    side_weight: Q = Q(1, 2)
    smear: Q = Q(9, 16)
    classical_h175_cap: Q = Q(1024, 1000)
    height_k175_floor: Q = Q(110, 100)


def algebra(c):
    x, y, a, b, r, s, u, v = variables('x y a b r s u v')
    plus, minus = 1+(x+y)**2, 1+(x-y)**2
    identity(plus*minus, (1+x*x+y*y)**2-4*x*x*y*y, 'kernel denominator')
    identity((1-a*b)*plus + (1+a*b)*minus,
             2*(1+x*x+y*y-2*c.thermal*x*y*a*b), 'thermal sign')
    # Multiply the detailed-balance identities by 2*b, with b=tanh(Omega/2kT).
    identity((1-b)+b*(1-a), 1-a*b, 'absorption')
    identity((1-b)+b*(1+a), 1+a*b, 'emission')
    d = (1+r+s)**2-4*r*s
    identity((1+r)*(1+s)*(1+r+s)-d, r*s*(5+r+s), 'hot slack')
    # Series ratio for sinh^2, n=1+u, and the two pieces of the F^2 bound.
    require(((2*u+3)*(2*u+4)-8).nonnegative_coeffs(), 'series ratio')
    identity((r+c.envelope)*(1+r*Q(1, 2))-(1+r)**2,
             (2-r)*(2*r+3)*Q(1, 4), 'hot small argument')
    identity(r*(r+c.envelope)-(1+r)**2, (r-2)*Q(1, 2), 'hot large argument')
    identity((1+r)*(1+r+s)-d, s*(3*r-1-s), 'cold slack')
    # v=sqrt((1+s)/(1+r)), tangent to z^(-1/2) at z=1
    identity(2-3*v+v**3, (v-1)**2*(v+2), 'cold tangent')
    identity(2*r*(1+r)-r*(s-r)-(3*r-1-s)*(1+r), 1+s, 'cold residual')
    # Convex tangent inequality at mean u, multiplied by (1+s)*(1+u)^2.
    identity((1+u)**2-(1+s)*(1+u)+(1+s)*(s-u), (s-u)**2, 'tangent')
    # Sharp test at hot Omega/eta = 1/2 and limiting cold Omega = 0.
    hot_kernel = 1/(1+Q(1, 2)**2)
    require(1+c.variance_cost*Q(1, 4) >= 1/hot_kernel, 'moment cost')
    # The common probability and the two residuals in the transfer bound.
    # h0-c0 and hr-ar are nonnegative slacks, p-cr is the remaining one.
    h0, hr, ar, p, c0, cr = variables('h0 hr ar p c0 cr')
    identity((p-ar)-((c0+cr)-(h0+hr)), (h0-c0)+(hr-ar)+(p-cr),
             'transfer difference')
    # Symmetric resolution convolution and exact sum of squares.
    identity(c.smear*d-(3*r-1-s),
             Q(1, 16)*(3*(r-s)-5)**2+Q(1, 4)*s, 'blur bound')
    m, n, t, z, ell, w, k = variables('m n t z ell w k')
    identity(m*m*((n+t)**2+w*w)-n*n*((m+t)**2+w*w),
             2*m*n*(m-n)*t+(m*m-n*n)*(t*t+w*w), 'mass shift')
    # z=(omega^2/L-u)/m, ell=L/m-2, k=u/m
    identity((1-z)**2+(ell+2)*(z+k)-(1+z*z),
             ell*(z+k)+2*k, 'hardening denominator')
    identity(12*(c.hard*(1+z*z)-2*(z-1)),
             Q(1, 5)*((5*z-12)**2+1), 'hardening coefficient')
    # For F>1, (F-1)*(F D_c-D_h) is a square plus a residual.
    f = variables('f')[0]
    identity((f-1)*(f*(t*t+w*w)-((t+m)**2+w*w)),
             ((f-1)*t-m)**2+(f-1)**2*w*w-f*m*m, 'high frequency square')
    # Sum partial fractions after multiplying by z*(z^2-o^2-2)*(o^2+2).
    o, lam = variables('o lam')
    identity(o**2*(z**2-o**2-2)+2*z**2, (z**2-o**2)*(o**2+2), 'pole residues')
    identity(lam*2*z+(1-lam)*2*z, 2*z, 'equilibrium invariance')
    # Exact inversion symmetry identity for Eq. (16) height monotonicity:
    # (b - s) + (b^2/s - b)*(b^2/s^2) after clearing s^3 -> -((s-b)^2)*(...)
    # Simpler cleared identity: 2*b*(b-s) + 2*(s-b)*s = -2*(s-b)^2, and
    # inversion of D(s) = (b-s)^2 + s: s^2 * ((b - b^2/s)^2 + b^2/s) == b^2 * ((b - s)^2 + s).
    sb, ss = variables('sb ss')
    identity((sb**2 - sb*ss) + (ss**2 - sb*ss), (ss - sb)**2, 'height monotonicity')
    identity(ss**2*((sb*ss - sb**2)**2 + sb**2*ss) - sb**2*ss**2*((sb - ss)**2 + ss),
             0, 'height inversion')


def exp_bounds(x):
    """Positive Taylor sum and a geometric tail. All comparisons are rational."""
    require(isinstance(x, Q) and 0 <= x <= 12, 'exponential range')
    term = acc = ONE
    for j in range(1, 61):
        term = term*x/j
        acc += term
    ratio = x/61
    return acc, acc+term*ratio/(1-ratio)


def tanh_bounds(twice_x):
    lo, hi = exp_bounds(twice_x)
    return (lo-1)/(lo+1), (hi-1)/(hi+1)


def thermal_upper(temp, omega):
    return tanh_bounds(Q(omega)/(KB*200))[1]/tanh_bounds(Q(omega)/(KB*temp))[0]


def ratio(zero, hot, cold, axis, pad):
    # Common zero in a panel, independent marker uncertainties.
    lo = min(Q(z-cold-pad, z-hot+pad) for z in (zero-axis, zero+axis))
    hi = max(Q(z-cold+pad, z-hot-pad) for z in (zero-axis, zero+axis))
    require(0 < lo <= hi, 'pixel interval')
    return lo, hi


def scans(c):
    # Rows are (axis zero, hot row, cold row, extreme hot row, extreme cold row).
    pairs = [((373, 277, 288), (373, 194, c.y140, 211, 170)),
             ((839, 726, 723), (839, 657, 655, 675, 625))]
    output = []
    for mode, cap in enumerate([Q(105, 100), c.scan_gain, Q(234, 100)]):
        axis = min(1, mode)
        gains = []
        for a, w in pairs:
            amp = ratio(*a, axis, 15 if mode == 2 else axis)[1]
            widths = (w[0], w[3], w[4]) if mode == 2 else w[:3]
            width = ratio(*widths, axis, axis)[1]
            gains.append(amp*max(ONE, width**2))
        require(cap-Q(2, 1000) < max(gains) < cap, 'scan gain')
        output.append(max(gains))
    require(2*KB*140 <= 31 <= 2*KB*200, 'comparison energy')
    for g, per_mille in zip((Q(105, 100), c.scan_gain, Q(234, 100)), (138, 172, 613)):
        R = g*(1+Q(100, 31**2))
        require(Q(per_mille-1, 1000) < 1-1/R < Q(per_mille, 1000), 'loss ceiling')
    for R, low in [(Q(5, 4), 1174), (Q(3, 2), 1891)]:
        square = 31**2*(R/c.scan_gain-1)
        require(Q(low, 100)**2 < square < Q(low+1, 100)**2, 'required rms')
    return output


def oscillator(c, temp):
    if temp == 140:
        h, k = c.y140, 655
        expect = (Q(171, 179), Q(46, 45))
        bare, shell, cap, shift = Q(1201, 1000), Q(841, 1000), c.finite_cap, Q(219, 100)
    else:
        h, k = 197, 640
        expect = (Q(174, 179), Q(199, 180))
        bare, shell, cap, shift = Q(112, 100), Q(980, 1000), Q(1092, 1000), Q(556, 100)
    a = ratio(373, 194, h, 1, 1)
    b = ratio(839, 657, k, 1, 1)
    lo, hi = min(a[0], b[0]), max(a[1], b[1])
    require((lo, hi) == expect, 'width endpoints')
    rho_min, rho_max = lo**2, hi**2
    soft = lo**(-c.soft_power)
    hard = 1/(1-c.hard*(rho_max-1))
    require(soft*rho_min**2 == 1, 'softening exponent')
    worst = max(soft, hard)
    require(1 < hard <= worst < bare, 'susceptibility bound')
    require(worst*temp/200 < shell and worst*(temp+1)/199 < 1, 'on-shell bound')
    require(c.scale*max(1-rho_min, rho_max-1) < shift, 'mass shift budget')
    # Moving within the plotted width bars permits a reversed on-shell sign.
    require(176 < 194 < 211 and (166 if temp == 175 else 170) < 213 < (229 if temp == 175 else 230),
            'counterexample rows')
    require(Q(temp, 200)*Q(179, 160)**4 > 1, 'counterexample sign')
    # On [j,j+10], thermal ratio <= r(j+10). For the last tail use 1.
    for j in range(0, 121, 10):
        r = ONE if j == 120 else thermal_upper(temp, j+10)
        f = cap/r
        require(f > 1 and (bare < f or (f-1)**2*j*j > f*shift**2),
                'finite-energy cell')
    require(1-1/cap < (Q(843, 10000) if temp == 175 else Q(197, 10000)),
            'finite-resolution loss')
    return worst, cap


def witness(c):
    # eta=1, hot/cold mode energy 1 and 1/3, coupling squared 2.
    # G=(z^2-o^2)/(z*(z^2-o^2-2)). Each side pole has weight 2/(2*(o^2+2)).
    vals = []
    for o in (ONE, Q(1, 3)):
        center = o*o/(o*o+2)
        side = 2*c.side_weight/(o*o+2)
        require(center+2*side == 1, 'residue sum')
        w = center+2*side/(1+o*o+2)
        require(w == 1/(1+2/(1+o*o)), 'spectral transform')
        vals.append(w)
    require(vals == [Q(1, 2), Q(5, 14)] and 1-vals[1]/vals[0] == Q(2, 7),
            'paired witness')
    for lam, target in [(ZERO, vals[1]), (ONE, vals[0])]:
        require(1/(1+lam+(1-lam)*Q(9, 5)) == target, 'intervention')
    # Fixed common spectrum plus a move to zero attains the TV bound.
    pm = {1: Q(1, 4), 2: Q(1, 2), 3: Q(1, 4)}
    pc = {0: Q(1, 2), 1: Q(1, 4), 2: Q(1, 4)}
    def U(p):
        return sum(w/(1+o*o) for o, w in p.items())
    moved = sum(max(ZERO, w-pc.get(o, ZERO))*o*o/(1+o*o) for o, w in pm.items())
    require(U(pc) == U(pm)+moved and U(pm) == Q(1, 4), 'sharp transfer')
    return vals


def height_reconciliation(c):
    """Exact classical KK bounds and outward-rounded graded-mesh enclosures for Fig. S6A,B heights."""
    SCALE = 10**12
    def floor_q(x):
        return (x.numerator * SCALE) // x.denominator
    def ceil_q(x):
        return -((-x.numerator * SCALE) // x.denominator)
    def exp_int(x):
        nl, nh = floor_q(x), ceil_q(x)
        tl = sl = SCALE
        for k in range(1, 45):
            tl = (tl * nl) // (k * SCALE)
            sl += tl
            if tl == 0:
                break
        th = sh = SCALE
        for k in range(1, 45):
            th = -((-th * nh) // (k * SCALE))
            sh += th
        sh += -((-th * nh) // (45 * SCALE - nh))
        return Q(sl, SCALE), Q(sh, SCALE)
    def coth_int(x):
        two_x = 2 * x
        if two_x > 12:
            return ONE, ONE + Q(1, 80000)
        lo, hi = exp_int(two_x)
        return ONE + 2 / (hi - 1), ONE + 2 / (lo - 1)
    # Graded grid on [0, 200] meV
    grid = [Q(i, 4) for i in range(81)] + [Q(i) for i in range(21, 61)] + [Q(i) for i in range(64, 201, 4)]
    def I_box(m, L, temp):
        require(L >= 2 * m, 'inertia monotonicity')
        th = KB * temp
        f_vals = []
        for w in grid:
            if w == 0:
                f_vals.append((2 * th, 2 * th))
            else:
                cl, ch = coth_int(w / (2 * th))
                f_vals.append((w * cl, w * ch))
        D_vals = [(m - w * w / L) ** 2 + w * w for w in grid]
        lo_s = hi_s = 0
        for i in range(len(grid) - 1):
            h = grid[i + 1] - grid[i]
            lo_s += floor_q(f_vals[i][0] / D_vals[i + 1] * h)
            hi_s += ceil_q(f_vals[i + 1][1] / D_vals[i] * h)
        return Q(lo_s, SCALE), Q(hi_s, SCALE)
    # 1. Exact classical Kramers-Kronig height-calibrated bounds:
    rho_H175, rho_K175 = Q(176, 179)**2, Q(199, 182)**2
    rho_H140, rho_K140 = Q(173, 179)**2, Q(184, 182)**2
    C_K175 = ONE / (ONE - c.hard * (rho_K175 - ONE))
    C_K140 = ONE / (ONE - c.hard * (rho_K140 - ONE))
    cl_H175 = Q(95, 96) / rho_H175
    cl_K175 = Q(112, 113) * rho_K175 * C_K175
    cl_H140 = Q(85, 96) / rho_H140
    cl_K140 = Q(116, 113) * rho_K140 * C_K140
    require(cl_H175 == Q(3043895, 2973696) and ONE < cl_H175 < c.classical_h175_cap, 'classical H175')
    require(cl_K175 > Q(129, 100), 'classical K175')
    require(cl_H140 == Q(2723485, 2873184) and Q(947, 1000) < cl_H140 < Q(948, 1000), 'classical H140')
    require(cl_K140 > Q(105, 100), 'classical K140')
    # 2. Certified finite-mass [0, 200] meV enclosures demonstrating fixed-Z breakdown:
    # K at 175 K (mh=15, L=10*mh): fixed-Z ratio < 0.85 << 112/113; Z-calibrated Gamma bound > 1.10 > 1
    cl, ch = I_box(rho_K175 * 15, Q(150), 175)
    hl, hh = I_box(Q(15), Q(150), 200)
    r_hi_K175 = ch / hl
    g_lo_K175 = Q(175, 200) * C_K175 * (Q(112, 113) / r_hi_K175)
    require(r_hi_K175 < Q(85, 100) and g_lo_K175 > c.height_k175_floor, 'height K175')
    # H at 175 K (mh=5, L=3*mh): Z-calibrated Gamma bound > 0.980
    cl, ch = I_box(rho_H175 * 5, Q(15), 175)
    hl, hh = I_box(Q(5), Q(15), 200)
    g_lo_H175 = Q(175, 200) * (rho_H175**(-2)) * (Q(95, 96) / (ch / hl))
    require(g_lo_H175 > Q(980, 1000), 'height H175')
    # K at 140 K (mh=5, L=3*mh): Z-calibrated Gamma bound > 1 > 0.841
    cl, ch = I_box(rho_K140 * 5, Q(15), 140)
    hl, hh = I_box(Q(5), Q(15), 200)
    g_lo_K140 = Q(140, 200) * C_K140 * (Q(116, 113) / (ch / hl))
    require(g_lo_K140 > ONE, 'height K140')
    # H at 140 K (mh=10, L=3*mh): Z-calibrated Gamma bound > 0.841
    cl, ch = I_box(rho_H140 * 10, Q(30), 140)
    hl, hh = I_box(Q(10), Q(30), 200)
    g_lo_H140 = Q(140, 200) * (rho_H140**(-2)) * (Q(85, 96) / (ch / hl))
    require(g_lo_H140 > Q(841, 1000), 'height H140')
    return (cl_H175, cl_H140)


def verify(c):
    algebra(c)
    laws = [oscillator(c, t) for t in (175, 140)]
    gains = scans(c)
    vals = witness(c)
    hrec = height_reconciliation(c)
    return laws, gains, vals, hrec


def main():
    c = Claims()
    laws, gains, vals, hrec = verify(c)
    print('PC-11685 | exact rational verification | Partial Result')
    print('PASS polynomial identities, thermal inequalities, resolution bound')
    print('PASS UD81 scan maxima (nominal, pixel, stress):', *gains)
    print('PASS conditional loss ceilings and required second moments')
    for t, (r, cap) in zip((175, 140), laws):
        print('PASS', t, 'K | fixed-Z B ratio <=', r, '| fixed-Z shell <=', r*t/200,
              '| fixed-Z symmetrized ratio <', cap, '(12 cells + tail)')
    print('PASS height-width reconciliation | classical H175, H140:', *hrec,
          '| K175/K140 break fixed-Z 0.980, 0.841 and exceed 1')
    print('PASS width-bar sign reversals, sharp transfer, spectral weights:', *vals)
    mutations = [
        ('thermal', -1, 'thermal sign'),
        ('envelope', Q(2), 'hot small argument'),
        ('variance_cost', Q(1, 2), 'moment cost'),
        ('smear', Q(1, 2), 'blur bound'),
        ('hard', Q(2, 5), 'hardening coefficient'),
        ('soft_power', 2, 'softening exponent'),
        ('y140', 210, 'width endpoints'),
        ('scan_gain', Q(109, 100), 'scan gain'),
        ('scale', Q(26), 'mass shift budget'),
        ('finite_cap', Q(101, 100), 'finite-energy cell'),
        ('side_weight', Q(1), 'residue sum'),
        ('classical_h175_cap', Q(102, 100), 'classical H175'),
        ('height_k175_floor', Q(120, 100), 'height K175'),
    ]
    for key, value, expected in mutations:
        try:
            verify(replace(c, **{key: value}))
        except Rejected as exc:
            require(str(exc) == expected, 'wrong rejection for '+key)
            print('REJECT', key, '=', value, '|', exc)
        else:
            raise Rejected('mutation survived: '+key)
    print('PASS all checks and', len(mutations), 'negative controls')
    print('Conditional on stated physical assumptions and transcribed figure inputs.')


if __name__ == '__main__':
    main()

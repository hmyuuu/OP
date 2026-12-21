#!/usr/bin/env python3
"""Offline referee checks for PC-90389 #3474 (Python >= 3.10, standard library).

Run with no arguments to reconstruct the node witness by a Newton iteration.
--pinned-dir DIR additionally compares a local checkout (or submission/).
No external code is imported from it. No network, node file or optimizer required.
Floating point locates witnesses only. All final scalar comparisons use rationals.
"""
import argparse
import cmath
import hashlib
import math
from fractions import Fraction as Q
from pathlib import Path

P = 48
T = 10**9
ALPHA = Q(31, 20)
BETA = ALPHA / (2 * P)
X = Q(10041, 10000)
HASH = 'a2b44d60ce8ea99860c4f56913731af5c0d836d1d3b5b15438467ee66381b2fd'


def require(ok, msg):
    if not ok:
        raise ValueError(msg)


def critical_points(u):
    """Float suggestions in the cells to the right of each positive pole."""
    a, b = float(ALPHA), float(BETA)
    sq = [v*v for v in u]
    for l, r in zip(u, u[1:] + [1.0]):
        for _ in range(64):
            z = (l+r)/2
            if z == l or z == r:
                break
            z2 = z*z
            slope = (1+a)/(1+z) + 1/(1-z) - 2*b*z*math.fsum(1/(z2-w) for w in sq)
            if slope > 0:
                r = z
            else:
                l = z
        yield (l+r)/2


def solve(matrix):
    """Solve a square system supplied as augmented rows, using pivoting."""
    n = len(matrix)
    for j in range(n):
        k = max(range(j, n), key=lambda i: abs(matrix[i][j]))
        matrix[j], matrix[k] = matrix[k], matrix[j]
        row = matrix[j]
        for i in range(j+1, n):
            d = matrix[i][j]/row[j]
            for k in range(j+1, n+1):
                matrix[i][k] -= d*row[k]
    x = [0.0]*n
    for i in reversed(range(n)):
        row = matrix[i]
        x[i] = (row[n] - math.fsum(row[j]*x[j] for j in range(i+1, n))) / row[i]
    return x


def reconstruct():
    # Equalize Phi(z_i)-Phi(0) at the interior minima. No signal endpoint
    # variable is needed. The dz_i/du terms vanish by stationarity.
    u = [0.61*((j+0.5)/P)**1.4 for j in range(P)]
    b = float(BETA)
    for _ in range(24):
        mat = []
        for z in critical_points(u):
            diff = (1+float(ALPHA))*math.log1p(z)-math.log1p(-z) - b*math.fsum(
                math.log(abs(1-(z/v)**2)) for v in u)
            mat.append([2*b*z*z/(v*(z*z-v*v)) for v in u] + [-diff])
        if max(abs(row[-1]) for row in mat) < 2e-14:
            return [round(T*v) for v in u]
        du = solve(mat)
        damping = 1
        while damping > 1e-8:
            trial = [v+damping*d for v,d in zip(u,du)]
            if all(l < r for l,r in zip([0]+trial,trial+[1])):
                u = trial
                break
            damping *= 0.5
        else:
            raise ValueError('Newton step failed')
    raise ValueError('node reconstruction did not converge')


def data_check(nums, directory):
    raw = ''.join(' '.join(map(str, nums[j:j+6]))+'\n' for j in range(0,P,6)).encode()
    digest = hashlib.sha256(raw).hexdigest()
    require(digest == HASH, 'reconstructed witness does not match pinned digest')
    print('Regenerated 48 integers, SHA256', digest)
    if directory:
        sub = directory/'submission' if (directory/'submission').is_dir() else directory
        require((sub/'nodes.txt').read_bytes() == raw, 'node file differs')
        require(raw in (sub/'proof.md').read_bytes(), 'manuscript node table differs')
        print('Local nodes.txt and proof.md agree with regenerated witness')


# Closed intervals. Round outward to a decimal lattice between operations to
# keep denominators small. Products of node factors use exact Fractions.
SCALE = 10**36


def down(x):
    return Q(math.floor(x*SCALE), SCALE)


class I:
    def __init__(self, a, b=None):
        b = a if b is None else b
        require(a <= b and isinstance(a, (int, Q)) and isinstance(b, (int, Q)), 'interval')
        self.lo, self.hi = down(a), -down(-b)

    def __neg__(self):
        return I(-self.hi, -self.lo)

    def __add__(self, b):
        b = box(b)
        return I(self.lo+b.lo, self.hi+b.hi)

    __radd__ = __add__

    def __sub__(self, b):
        return self + (-b)

    def __rsub__(self, b):
        return -self + b

    def __mul__(self, b):
        b = box(b)
        vs = [x*y for x in (self.lo, self.hi) for y in (b.lo, b.hi)]
        return I(min(vs), max(vs))

    __rmul__ = __mul__

    def __truediv__(self, b):
        b = box(b)
        require(b.lo > 0, 'divisor')
        return self * I(1/b.hi, 1/b.lo)

    def __str__(self):
        def fmt(i):
            a, b = divmod(abs(i), 10**19)
            return ('-' if i < 0 else '') + f'{a}.{b:019d}'
        return '[' + fmt(math.floor(self.lo*10**19)) + ', ' + fmt(math.ceil(self.hi*10**19)) + ']'


def box(x):
    return x if isinstance(x, I) else I(x)


def odd_series(x, alternating):
    # atan for x<=1/2 or atanh for x<=1/3. Bound the whole remaining
    # absolute series by x^(2n+1)/((2n+1)*(1-x^2)), including for atan.
    require(0 <= x <= Q(1, 2 if alternating else 3), 'series domain')
    t = I(x)
    step = t*t*(-1 if alternating else 1)
    total = I(0)
    n = 60 if alternating else 38
    for i in range(n):
        total += t/(2*i+1)
        t *= step
    tail = 2*max(abs(t.lo), abs(t.hi))/(2*n+1)
    return total + I(-tail, tail)


PI = 16*odd_series(Q(1,5), True) - 4*odd_series(Q(1,239), True)
LN2 = 2*odd_series(Q(1,3), False)


def logq(t):
    # Powers of two reduce even very small rational products to [1,2).
    t = Q(t)
    require(t > 0, 'log domain')
    k = t.numerator.bit_length() - t.denominator.bit_length()
    m = t / Q(2)**k
    if m < 1:
        m *= 2
        k -= 1
    require(1 <= m < 2, 'log reduction')
    return k*LN2 + 2*odd_series((m-1)/(m+1), False)


def y_endpoint():
    # exp(X), via the positive Taylor series. Ratios in the tail < 1/2.
    term = total = Q(1)
    for j in range(1, 43):
        term *= X/j
        total += term
    ex = I(total, total + term*X/43*2)
    return (ex-1)/(ex+1)


def cap():
    A, a, d = map(Q, ('0.78158', '0.49790', '0.10302'))
    k = A*A/4
    root = math.isqrt(math.floor((A-a)*SCALE**2/(A+a)))
    angle = 2*I(odd_series(Q(root,SCALE), True).lo, odd_series(Q(root+1,SCALE), True).hi)
    eta = 2*d*angle/(PI*a)
    dim = (1-eta)*a/2
    margin = dim*dim - (k*k/2 + 2*k*d + d*d/2)
    E = d*logq(A/a)
    print('eta',eta,'\ncap surplus',margin,'\nE',E)
    require(0 < eta.lo <= eta.hi < 1, 'mass')
    require(margin.lo > Q('.000005') and E.lo > Q('.04645'), 'cap inequalities')
    return margin-k*k/2, E


def signal(y, u):
    # Evaluate the exact expression at a single rational argument.
    prod = math.prod(1-y*y*v*v for v in u)
    return X + ALPHA*logq(1+y) - BETA*logq(prod)


def phi_bounds(nums, verbose=False):
    require(len(nums)==P, 'node count')
    require(all(l < r for l,r in zip([0]+nums, nums+[T])), 'strict node order')
    u = [Q(j,T) for j in nums]
    y = y_endpoint()
    D = I(signal(y.lo,u).lo, signal(y.hi,u).hi)
    F = PI*(1+ALPHA/2)*(D+PI/2)/X
    # One rational trial point per cell suffices. On all interior cells
    # Phi'' >= 4Y/(1-Y^2)^2 >= 4*u[0]. A supporting parabola gives a
    # certified global lower bound on the cell from the residual slope.
    guesses = [Q(0)] + [Q(z) for z in critical_points(list(map(float,u)))]
    cells = []
    for i,z in enumerate(guesses):
        require((i==0 or u[i-1]<z) and z < (u+[1])[i], 'trial location')
        product = math.prod(abs(z*z-v*v) for v in u)
        val = (1+ALPHA)*logq(1+z) - logq(1-z) - BETA*logq(product)
        if i:
            slope = (1+ALPHA)/(1+z) + 1/(1-z) - BETA*sum(2*z/(z*z-v*v) for v in u)
            val = I(val.lo-slope*slope/(8*u[0]), val.hi)
        cells.append(val)
        if verbose:
            print(f'cell {i:02d} minimum', val)
    C = I(min(v.lo for v in cells), min(v.hi for v in cells))
    return cells, D, F, C, C-D-PI/2


def exptest():
    # Independent log comparison to the threshold in the submitted integer test.
    cost = -logq(Q(416498986, 10**10))
    print('-log(0.0416498986)', cost)
    require(cost.lo > Q('3.17845634'), 'integer cutoff')
    return cost


def zero_control():
    y = y_endpoint()
    base = X + ALPHA*I(logq(1+y.lo).lo,logq(1+y.hi).hi)
    return logq(1+ALPHA)+ALPHA*logq(2+2/ALPHA)-base-PI/2


def cap_tests():
    # Test the Abel integral after integration by parts and the substitution
    # r^2 = s^2 + (A^2-s^2) sin(theta)^2, which removes both endpoint issues.
    A, a, d = .78158, .49790, .10302
    err = 0
    for i in range(21):
        s = a+(A-a)*i/20
        h = math.pi/4096
        c = math.sqrt(max(0,A*A-s*s))

        def integrand(j):
            r = math.hypot(s,c*math.sin(j*h))
            return math.asin(c*math.cos(j*h)/A)*c*math.cos(j*h)/r

        value = (2*d/math.pi)*(h/3)*math.fsum(
            (1 if j in (0,2048) else 2+2*(j%2))*integrand(j) for j in range(2049))
        err = max(err, abs(value-d*math.log(A/s)))
    require(err < 1e-12, 'Abel quadrature')
    print('Cap integral at 21 radii, max discrepancy %.3g' % err)
    # Compare coefficients of the two-variable polynomial, over the integers.
    for n in range(1,31):
        def tri(i,j):
            return int(i>=0 and j>=0 and i+j<n)

        split_fails = False
        for i in range(n+2):
            for j in range(n+2):
                coeff = int(i==j==0)-tri(i,j)+tri(i-1,j)+tri(i,j-1)-tri(i-1,j-1)
                expected = int(i+j==n) - int(i+j==n+1 and 1<=i<=n)
                require(coeff==expected, 'triangle identity')
                split = int((i,j) in ((n,0),(0,n)))
                if (i,j)==(1,n) and coeff != split:
                    split_fails = True
        require(split_fails, 'mixed-term control')
    print('30 exact triangular identities, pure-power mutation rejected at u*v^n')


def arbitrary_pairs():
    # Include a north pole, a close pair, a cap-edge point, far directions
    # arbitrarily close to the edge and a pulsar at coordinate infinity.
    def direction(c):
        if c is None:
            return 0., 0., -1.
        d = 1+abs(c)**2
        return 2*c.real/d, 2*c.imag/d, 2/d-1

    def dot(a,b):
        return sum(x*y for x,y in zip(a,b))

    def response(c,z):
        d = 1+abs(z)**2
        if c is None:
            return z*z/d
        return (c-z)*(1+c.conjugate()*z)**2/(d*(1+abs(c)**2)*(c-z).conjugate())

    pulsars = [0j,.08j,.080000002j,.2+0j,.200000001j,-.22+.04j,1-3j,None]
    peak = 0
    wrong = 0
    ntests = 0
    for z in [.012j+.046,.17-.09j,-.2j,.12+.16j]:
        n = direction(z)
        for j,c in enumerate(pulsars):
            for b in pulsars[:j]:
                p,r = direction(c), direction(b)
                u,v = dot(n,p), dot(n,r)
                K = (2*(dot(p,r)-u*v)**2-(1-u*u)*(1-v*v))/(4*(1-u)*(1-v))
                pair = response(c,z)*response(b,z).conjugate()
                peak = max(peak,abs(K-pair.real))
                wrong += abs(K-(response(c,z)*response(b,z)).real)>1e-6
                ntests += 1
                # Setting a ratio to zero leaves that factor exact.
                x = (z/c).conjugate() if c is not None and abs(c)>.2 else 0
                y = z/b if b is not None and abs(b)>.2 else 0
                for order in (1,3,12):
                    finite = sum(x**i*y**k for i in range(order) for k in range(order-i))
                    approx = (pair*(1-x)*(1-y)*finite).real
                    require(abs(approx-K)<=(2*order+1)*(abs(z)/.2)**order+1e-12,
                            'cap pointwise estimate')
    require(peak < 1e-12 and wrong > 0,'general pair factorization')
    print('General pairs:', ntests, 'max residual %.3g, three cap orders passed' % peak)
    print('REJECT missing complex conjugation in',wrong,'cases')


def ring_tests():
    # Start with the given dot products, never the single-pulsar factorization.
    worst, count, reflected, wrong_difference, half = 0, 0, 0, 0, 0

    def W(z,m):
        r = abs(z)
        return ((1-r**4)*(1-r*r)/(2*abs(1-z**m)))**2

    for m in (8,14,20):
        roots = [cmath.exp(2j*math.pi*i/m) for i in range(m)]
        for t,theta in ((-.36,.42),(.235,1.076),(.025,.23),(-.013,.33)):
            z = cmath.exp(complex(-t,theta))
            zs = 1/z.conjugate()
            xy = 2*z/(1+abs(z)**2)
            pairs = []
            for h,c in enumerate(roots):
                for b in roots[:h]:
                    u,v = (c.conjugate()*xy).real,(b.conjugate()*xy).real
                    dot = (c.conjugate()*b).real
                    K = (2*(dot-u*v)**2-(1-u*u)*(1-v*v))/(4*(1-u)*(1-v))
                    pairs.append((c,b,K/m**2))
            for i in range(m-5):
                for l in range(m-5):
                    left = right = first = 0j
                    for c,b,k in pairs:
                        ab = k*c**(-2-i)*b**(2+l)
                        ba = k*b**(-2-i)*c**(2+l)
                        left += ab*(1-b/c)**2
                        right += ba*(1-c/b)**2
                        first += ab*(1-b/c) + ba*(1-c/b)
                    direct = W(z,m)*z.conjugate()**i*z**l/2
                    target = direct + W(zs,m)*zs.conjugate()**i*zs**l/2
                    worst = max(worst, abs(left+right-target))
                    count += 1
                    reflected += abs(left+right-direct)>1e-11
                    wrong_difference += abs(first-target)>1e-11
                    half += abs(left-target)>1e-11
    print('Real off-diagonal DFT:',count,'tests, max residual %.3g' % worst)
    require(worst<2e-12, 'real DFT')
    for label,hits in [('omit reflection',reflected),('first difference',wrong_difference),
                       ('omit reverse order',half)]:
        require(hits>0, label+' undetected')
        print('REJECT', label, hits, 'discrepancies > 1e-11')
    z = .92*cmath.exp(.2j)
    require(abs(W(z,14)-W(-z,14))<1e-14 and abs(W(z,15)-W(-z,15))>1e-5,
            'half-turn parity control')
    # The modes 8 and -6 alias on a grid of 14. The continuous weighted
    # cross-moment at r=.92 is nonzero and is r^14 times the zero moment.
    roots = [cmath.exp(2j*math.pi*i/1024) for i in range(1024)]
    weights = [W(.92*c,14) for c in roots]
    ratio = sum(w*c**14 for c,w in zip(roots,weights))/sum(weights)
    require(abs(ratio-.92**14)<1e-12 and abs(ratio)>0.3, 'alias')
    print('REJECT odd-grid symmetry and dropping alias 8,-6 at M=14, moment ratio %.9g' % ratio.real)


def evaluate(co, y):
    return sum(a*y**i for i,a in enumerate(co))


def linear(co, a, b):
    return [a*x+b*y for x,y in zip(co+[0],[0]+co)]


def disk_tests(nums):
    # Exact H^2 projection of a polynomial, with the two square roots in
    # c_j k_v combined. A repeated pole is handled by synthetic division.
    poly = list(map(Q,[2,-3,1,0,4,-7]))
    stages = [poly]
    nodes = [Q(sign*nums[i],T) for i in (4,21,43) for sign in (1,-1)]*2
    values, terms = [], []
    for j,v in enumerate(nodes):
        cur = stages[-1]
        value = (1-v*v)*evaluate(cur,v)
        values.append(value)
        tmp = linear(cur,1,-v)
        tmp[0] -= value
        nxt = [Q(0)]*len(cur)
        for k in reversed(range(len(nxt))):
            nxt[k] = tmp[k+1]
            tmp[k] += v*nxt[k]
        require(tmp[0]==0 and sum(a*a for a in cur) ==
                value*value/(1-v*v)+sum(a*a for a in nxt), 'projection isometry')
        stages.append(nxt)
        term = [Q(1)]
        for i,w in enumerate(nodes):
            if j==i:
                term = linear(term,Q(1,2),Q(1,2))
            else:
                term = linear(term,(1-w)/2,(1+w)/2*(1 if i>j else -1))
        require(len(term)==len(nodes)+1 and sum(map(abs,term))<=1, 'cleared norm')
        terms.append(term)
    hits = 0
    for y in [Q(0),Q(1,3),-Q(3,7),1-Q(1,10**4),-1+Q(1,10**4)]+nodes[:6]:
        w = (1-y)/(1+y)
        B = math.prod((y-v)/(1-v*y) for v in nodes)
        scale = math.prod((1-v*y)/(1+y) for v in nodes)
        pieces = [c*evaluate(term,w) for c,term in zip(values,terms)]
        residual = scale*B*evaluate(stages[-1],y)
        lhs = scale*evaluate(poly,y)
        require(lhs==sum(pieces)+residual, 'polynomial remainder identity')
        hits += lhs!=sum(pieces[:-1])+residual
    require(hits==5,'last-term control')
    print('Exact polynomial projection, 12 stages, 11 points. REJECT last-term deletion at',hits,'off-node points')


def controls(nums, ordered, E, F):
    zero = zero_control()
    print('ordered surplus',ordered,'\nzero-node slack',zero)
    require(ordered.hi < 0 and zero.hi < Q('-.38'), 'cost controls')
    require(E.hi < Q('.04646') and F.lo > Q('17.6514'), 'overstated margins')
    print('REJECT ordered near cost, zero nodes, E > 0.04646 or F < 17.6514 for these witnesses')
    for name, bad, reason in [('repeat',nums[:1]*2+nums[2:],'strict node order'),
                              ('missing',nums[:-1],'node count')]:
        try:
            phi_bounds(bad)
        except ValueError as exc:
            require(str(exc)==reason, 'unexpected control error')
            print('REJECT',name,reason)
        else:
            raise ValueError('missed '+name)
    # Test numerical failure independently of identity or digest checks.
    for name, amount, boundary in [('displaced',2_000_000,Q(0)), ('small shift',1000,Q('.000054'))]:
        altered = nums[:-1] + [nums[-1]-amount]
        slack = phi_bounds(altered)[-1]
        require(slack.hi < boundary, 'slack control')
        print('REJECT',name,'last node minus',amount,'units, slack',slack)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--pinned-dir',type=Path)
    args = parser.parse_args()
    nums = reconstruct()
    data_check(nums, args.pinned_dir)
    ordered, E = cap()
    cells, D, F, C, slack = phi_bounds(nums, True)
    print('D*', D, '\nF', F, '\nC*', C, '\nslack',slack)
    print('minimizing cell (0 = endpoint)', min(range(len(cells)),key=lambda i: cells[i].lo))
    require(len(cells)==49 and all(Q('3.17845634')<v.lo<=v.hi<Q('3.17845636')
                                   for v in cells), 'cell bounds')
    require(slack.lo > Q('.000054') and F.hi < Q('17.652'), 'ring inequalities')
    require(C.lo > exptest().hi, 'exp(-C*) cutoff')
    controls(nums, ordered, E, F)
    cap_tests()
    arbitrary_pairs()
    ring_tests()
    disk_tests(nums)
    print('PASS independent scalar certificates, diagnostics and negative controls')


if __name__ == '__main__':
    main()

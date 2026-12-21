#!/usr/bin/env python3
"""Exact checks for the qubit distance bound in proof.md. Python 3.8+, stdlib."""
import sys
from fractions import Fraction as Q
from functools import lru_cache
from math import comb


def require(ok, message):
    if not ok:
        raise ArithmeticError(message)


# All interval endpoints are rationals. Round log bounds outwards on a
# fixed grid only to keep subsequent denominator sizes small.
SCALE = 10**22
TERMS = 20


def floor_grid(v):
    return Q((v * SCALE).__floor__(), SCALE)


def reduced_ln(v):
    require(1 <= v <= 2, "reduction to [1,2]")
    u = (v - 1) / (v + 1)
    s = 2 * sum(u ** (2*k+1) / (2*k+1) for k in range(TERMS))
    error = 2*u**(2*TERMS+1) / ((2*TERMS+1)*(1-u*u))
    return floor_grid(s), -floor_grid(-s-error)


LN2 = reduced_ln(Q(2))


@lru_cache(None)
def log_bounds(v):
    v = Q(v)
    require(v > 0, "positive log argument")
    e = 0
    while v < 1:
        v *= 2
        e -= 1
    while v >= 2:
        v /= 2
        e += 1
    l, u = reduced_ln(v)
    return e + l/LN2[1], e + u/LN2[0]


def log_sum(terms):
    """Enclose sum of c*log2(v) with left <= v <= right."""
    lo = hi = Q(0)
    for c, left, right in terms:
        require(0 < left <= right, "bad log interval")
        l, u = log_bounds(left)[0], log_bounds(right)[1]
        lo += c*(l if c >= 0 else u)
        hi += c*(u if c >= 0 else l)
    return lo, hi


def entropy_terms(a):
    return [(a, 3/a, 3/a), (a-1, 1-a, 1-a)]


def root(f):
    """Bracket the indicated increasing crossing in [0,1]."""
    l, u = Q(0), Q(1)
    require(f(l) < 0 < f(u), "root bracket")
    for _ in range(64):
        v = (l+u)/2
        if f(v) < 0:
            l = v
        else:
            u = v
    require(f(l) < 0 <= f(u), "root bisection")
    return l, u


def shadow_terms(r, x):
    l, u = root(lambda t: (1-x)*t*t+(3*r-1)*t+x-r)
    return [(3*r-1, 1+l, 1+u), (-r, 1-u*u, 1-l*l), (x-r, l, u)]


def y_bounds(a, x):
    return root(lambda y: (1-x)*3*y*y/(1+3*y*y) + x*(1+2*y)/(2+2*y) - a)


def gap(a, r, x):
    """k_r(x) - E_a(x), with log base 2."""
    l, u = y_bounds(a, x)
    terms = shadow_terms(r, x)
    terms += [(-c, v, w) for c, v, w in shadow_terms(r, Q(0))]
    terms += [(x-1, 1+3*l*l, 1+3*u*u), (-x, 2*l+2*l*l, 2*u+2*u*u),
              (2*a, l, u)] + entropy_terms(a)
    return log_sum(terms)


def inside(bounds, left, right, label):
    require(Q(left) < bounds[0] <= bounds[1] < Q(right), label)
    print(f"PASS  {label} in ({left}, {right})")


def constants():
    gl, gu = Q("0.1892896249152"), Q("0.1892896249153")
    require(Q(".18928") < gl < gu < Q(".18929"), "range of a")
    require(log_sum(entropy_terms(gl))[1] < 1 < log_sum(entropy_terms(gu))[0],
            "entropy crossing")
    print("PASS  H(alpha)=1 puts alpha in (0.1892896249152, 0.1892896249153)")
    # g(a) > c iff 3-2a-4c is positive and its square exceeds 12a(1-a).
    dl, du = Q(".316099683370"), Q(".316099683371")
    require(3-2*gu-4*du > 0, "squaring direction")
    require((3-2*gu-4*dl)**2 > 12*gu*(1-gu), "lower g")
    require((3-2*gl-4*du)**2 < 12*gl*(1-gl), "upper g")
    require(Q(".316") < dl < du < Q(".31698") and (3-4*Q(".31698"))**2 > 3,
            "strict improvement")
    print("PASS  0.316099683370 < g(alpha) < 0.316099683371 < 0.31698 < Rains")
    x = Q(".328")
    z = 1-4*x/3
    require(z*(1-z)/(3*z-1) > R and 2*gu < Q(".379") < Q(".5"), "tail range")
    print("PASS  rho(0.328) > 0.357 and 2 alpha < 0.379")


# Polynomials are in ascending order of powers.
def add(*ps):
    return [sum((p[j] for p in ps if j < len(p)), Q(0))
            for j in range(max(map(len, ps)))]


def mul(*ps):
    out = [Q(1)]
    for p in ps:
        if not isinstance(p, list):
            p = [p]
        tmp = [Q(0)]*(len(p)+len(out)-1)
        for i, x in enumerate(out):
            for j, y in enumerate(p):
                tmp[i+j] += x*y
        out = tmp
    return out


def tail_identities():
    # Polynomials in z, with x = 3(1-z)/4, rho = a/b, t = c/d.
    z, one = [0,1], [1]
    x = [Q(3,4), -Q(3,4)]
    a, b = [0,1,-1], [-1,3]
    c, d = [1,-1], [1,3]

    def sub(p, q):
        return add(p, mul(-1,q))

    def equal(p, q, label):
        require(all(v == 0 for v in sub(p,q)), label)

    def saddle(y, s, u):
        # Clear b*u^2 in (1-y)*(s/u)^2 + (3*a/b-1)*(s/u) + y-a/b.
        return add(mul(sub(one,y),b,s,s), mul(sub(mul(3,a),b),s,u),
                   mul(sub(mul(y,b),a),u,u))

    equal(saddle([0],z,one), [0], "X_rho(z)=0")
    equal(saddle(x,c,d), [0], "X_rho(t)=x")
    equal(mul(3,sub(one,x),c), mul(x,d), "t=x/[3(1-x)]")
    equal(mul(add(one,z),d), mul(2,sub(one,x),add(d,c)), "log prefactor")
    equal(mul(add(c,d),add(c,d),z,sub(one,z)),
          mul(add(one,z),add(one,z),c,sub(d,c)), "invariant fraction")
    equal(sub(mul([1,-2],b),mul(3,a)), [-1,2,-3], "rho derivative numerator")
    zmin = 1-4*Q(".379")/3
    require(3*zmin-1 > zmin*(1-zmin) > 0, "tail upper order")
    print("PASS  tail saddle, order and invariant identities as rational polynomials")


def sign_poly(a, r):
    n, d = [0, 2, 2], [1, 0, 3]
    u = add(mul(r,d,d), mul(1-3*r,n,d), mul(-1,n,n))
    v = add(mul(d,d), mul(-1,n,n))
    return add(mul(u, [1,2,-3]), mul(-2,[1,1],[a,0,-3*(1-a)],v))


def sign(v):
    return "+" if v > 0 else "-" if v < 0 else "0"


A0, A1, R = Q(".18928"), Q(".18929"), Q(".357")


def scalar_comparison():
    for a, name in [(A0,"0.18928"), (A1,"0.18929")]:
        p = sign_poly(a, R)
        coeff = "".join(sign(c) for c in p)
        vals = "".join(sign(sum(c*Q(y)**i for i,c in enumerate(p)))
                       for y in [".095", ".10", ".20", ".23", "1"])
        require(coeff == "-++----+" and vals == "-++-0", "Descartes certificate")
        print(f"PASS  a={name}   coefficients {coeff}   evaluations {vals}")
    inside(y_bounds(A0,Q(0)), ".27", ".28", "y(0.18928,0)")
    inside(y_bounds(A0,Q(".25")), ".15", ".16", "y(0.18928,0.25)")
    inside(y_bounds(A1,Q(".316")), ".094", ".095", "y(0.18929,0.316)")
    inside(gap(A0,R,Q(".25")), "-.001227", "-.001226", "low endpoint gap")
    inside(gap(A1,R,Q(".328")), ".000109", ".000110", "high endpoint gap")
    # Negative control. Changing the reference order should genuinely
    # violate the same low endpoint inequality.
    def check_low(r):
        require(gap(A0,r,Q(".25"))[1] < 0, "low endpoint is not negative")
    check_low(R)
    bad = Q(".34")
    require(gap(A0,bad,Q(".25"))[0] > 0, "negative control too weak")
    try:
        check_low(bad)
    except ArithmeticError as exc:
        require(str(exc) == "low endpoint is not negative", "unexpected failure")
        print("PASS  negative control rejected rho=0.34 (positive low endpoint gap)")
    else:
        raise ArithmeticError("negative control accepted")


def shadow_recurrence():
    # Compare against the binomial expansion, including orders above n/2.
    count = 0
    for n in range(5, 52):
        for i in range(n//3+1,n+1):
            b = 3*i-n
            p = [sum(comb(b,m-2*k)*comb(i+k,k) for k in range(m//2+1))
                 for m in range(i+1)]
            for m in range(1,i+1):
                require(m*p[m] == b*p[m-1]+(n-i+m)*(p[m-2] if m>=2 else 0),
                        "coefficient recurrence")
                count += 1
    print(f"PASS  {count} shadow recurrence checks against binomial sums")


def finite_test():
    # Five cyclic sites with a sixth site fixed by Z. Represent a Pauli
    # by two-bit blocks, with binary addition implemented by XOR.
    n, K = 6, 2

    def wt(w):
        return sum(bool((w >> (2*j)) & 3) for j in range(n))

    def commute(u,v):
        a, b = u & 0x555, (u >> 1) & 0x555
        c, d = v & 0x555, (v >> 1) & 0x555
        return bin((a & d) ^ (b & c)).count("1") % 2 == 0

    words = ["XZZXII", "IXZZXI", "XIXZZI", "ZXIXZI", "IIIIIZ"]
    gs = [sum("IXZY".index(s) << (2*j) for j,s in enumerate(w)) for w in words]
    require(all(commute(u,v) for u in gs for v in gs), "commuting generators")
    stabilizer = {0}
    for u in gs:
        stabilizer |= {v ^ u for v in stabilizer}
    require(len(stabilizer)*K == 2**n, "independent generators")
    A, B = [0]*(n+1), [0]*(n+1)
    for u in range(4**n):
        A[wt(u)] += int(u in stabilizer)
        B[wt(u)] += int(all(commute(u,v) for v in gs))
    require(A[1] == 1 and A[:3] == B[:3] and B[3] > A[3], "degenerate distance 3")
    C = [Q(K*a+b,K+1) for a,b in zip(A,B)]
    F = [b-a for a,b in zip(A,B)]
    I = range(n+1)

    def kw(j,k):
        return sum((-1)**s * 3**(j-s)*comb(k,s)*comb(n-k,j-s) for s in range(j+1))

    def transform(W):
        return [sum(kw(j,k)*W[k] for k in I)*Q(1,2**n) for j in I]

    require(transform(A) == [Q(b,K) for b in B] and transform(C) == C, "MacWilliams")
    require(add(F,transform(F)) == mul(K-Q(1,K),C), "difference identity")
    shadow = transform([(-1)**k*C[k] for k in I])
    require(min(shadow) >= 0, "shadow positivity")
    for i in range(n//3+1,n+1):
        p = [sum(comb(3*i-n,m-2*k)*comb(i+k,k) for k in range(m//2+1))
             for m in range(i+1)]
        ci = sum(C[j]*(p[i-j]-(3*p[i-j-1] if j<i else 0)) for j in range(i+1))
        rhs = sum(shadow[n-2*k]*comb(k,i) for k in range(n//2+1))
        require((-1)**i * ci * Q(2)**(n-3*i) == rhs >= 0, "odd order sign")

    # v is the indicator of layers 1 through 3. Compute 18 h directly
    # by convolution and compare its Fourier transform at every weight.
    v = [int(1 <= i <= 3) for i in I]
    mv = [i*v[i-1] + 2*i*v[i] + 3*(n-i)*v[(i+1)%(n+1)] for i in I]
    w = [mv[i]-6*v[i] for i in I]
    require(min(w) >= 0, "adjacency subeigenvector")
    h = [sum(w[wt(u)]*v[wt(u ^ (4**j-1))] for u in range(4**n)) for j in I]
    require(h[0] > 0 and min(h) >= 0, "test positivity")
    for k in I:
        lhs = sum(kw(j,k)*h[j] for j in I)
        rhs = (12-4*k)*sum(kw(j,k)*v[j] for j in I)**2
        require(lhs == rhs and (k < 3 or lhs <= 0), "Fourier sign or scale")
    require(sum(F[j]*h[j] for j in I) >= (K-Q(1,K))*sum(C[j]*h[j] for j in I),
            "weighted Fourier inequality")
    require(2*sum(C[j]*h[j] for j in range(3,n+1)) >= sum(C[j]*h[j] for j in I),
            "high-weight fraction")
    print("PASS  degenerate [[6,1,3]] example, shadow, Fourier and high-weight mass")


if __name__ == "__main__":
    if sys.flags.optimize:
        raise SystemExit("Run without -O or -OO")
    constants()
    tail_identities()
    scalar_comparison()
    shadow_recurrence()
    finite_test()
    print("All checks passed.")

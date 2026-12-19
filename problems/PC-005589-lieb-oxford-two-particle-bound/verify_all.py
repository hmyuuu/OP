"""Exact integer certificate for the radial two-electron Lieb-Oxford bound."""
from fractions import Fraction as F
from math import isqrt

if not __debug__:
    raise SystemExit("Please run without -O")

Z = 10**48                # one in fixed-point arithmetic
E = 10**33                # epsilon = 10^(-15)
PI = 3141592653589793238462643383279502884197169399375
CLIP = 12*Z//100

def need(ok, why):
    if not ok:
        raise ArithmeticError(why)

def up(a, b):
    return -((-a)//b)

def lo(a, b):
    return a*b//Z

def hi(a, b):
    return up(a*b, Z)

def root(a):
    return isqrt(isqrt(a*Z**3))

def product(a, b, c, d):
    vals = a*c, a*d, b*c, b*d
    return min(vals)//Z, up(max(vals), Z)

def grid(n):
    nodes = [Z]
    while nodes[-1] > E:
        x = nodes[-1]
        nodes.append(max(E, x-min(x//90, isqrt(x*Z)//n)))
    return list(zip(nodes[:0:-1], nodes[-2::-1]))

def constant(c):
    k = isqrt(isqrt(64*c**3*Z**2//(27*(PI+1))))
    need(27*PI*(k+1)**4 >= 64*c**3*Z**2, "K upper rounding")
    need(Z < k < k+1 < 2*Z, "initial barriers")
    return k

def deriv(k, r):
    # For r = floor(Z*y^(1/4)), enclose K/(4*y^(3/4)).
    return k*Z**3//(4*(r+1)**3), up((k+1)*Z**3, 4*r**3)

def scalar(y, h, k, f, inner, upper, precise):
    # y' = sign*K*y^(1/4) + f - (x-x_left), sign + for p, - for q.
    # f is rounded down by at most one fixed-point unit.
    if inner:
        yl = y + lo(h, min(0, f-h))
        yh = y + hi(h, max(0, 2*(k+1)+f+1))
    else:
        need(f >= h, "q forcing")
        yh = y + hi(h, f+1)
        yl = y - hi(h, hi(k+1, root(yh)+1))
    need(0 < yl <= y <= yh < 16*Z, "ODE tube")
    if inner:
        yh = y + hi(h, max(0, hi(k+1, root(yh)+1)+f+1))
        yh = y + hi(h, max(0, hi(k+1, root(yh)+1)+f+1))
    rl, rh, r = root(yl), root(yh), root(y)
    a = deriv(k, rh)[0]
    b = deriv(k, rl)[1]
    if inner:
        low, high = f-h+lo(k, rl), f+1+hi(k+1, rh+1)
        dl, dh = f+lo(k, r), f+1+hi(k+1, r+1)
        al, ah = a, b
    else:
        low, high = f-h-hi(k+1, rh+1), f+1-lo(k, rl)
        dl, dh = f-hi(k+1, r+1), f+1-lo(k, r)
        al, ah = -b, -a
    l, u = product(al, ah, low, high)
    l, u = l-Z, u-Z
    if precise:
        # y''' = signed_coefficient*(y'' - 3*(y')^2/(4 y)).
        min_abs = max(0, low, -high)
        tl = l - up(3*max(-low, high)**2, 4*yl)
        th = u - 3*min_abs**2//(4*yh)
        tl, th = product(al, ah, tl, th)
        ia, ib = deriv(k, r)
        if not inner:
            ia, ib = -ib, -ia
        l, u = product(ia, ib, dl, dh)
        l, u = l-Z+h*tl//(3*Z), u-Z+up(h*th, 3*Z)
    if upper:
        yn = y+hi(h, dh+up(h*u, 2*Z))
    else:
        yn = y+lo(h, dl+h*l//(2*Z))
    need(yn > 0, "ODE endpoint")
    return yn, a, b

def path(cells, k, ctrl, upperp, upperq, clip=False, trial=False):
    p, q = (2*E, E//10) if trial else (10**27, 2*E)
    rows = []
    need(len(cells) == len(ctrl), "control length")
    for (x,y), z in zip(cells, ctrl):
        need(0 <= z <= Z//2, "control range")
        h = y-x
        p, ap, bp = scalar(p, h, k, lo(z,z)-x, True, upperp, upperp != upperq)
        q, aq, bq = scalar(q, h, k, 2*Z-x-hi(Z-z,Z-z), False, upperq, upperp != upperq)
        if clip:
            q = max(q, CLIP-hi(Z-y, 5*Z//4-y//2))
        rows.append((ap,bp,aq,bq))
    return p, q, rows

def update(cells, k, ls, us, clip):
    p, _, low = path(cells, k, ls, False, False, clip)
    need(p >= CLIP, "p(1) lower bound for clipping")
    _, _, high = path(cells, k, us, True, True)
    ll, uu, costs = [], [], []
    ehi = elo = ep = Z
    for (x,y), L, H in zip(reversed(cells), reversed(low), reversed(high)):
        h = y-x
        uu.append(up(Z**2, Z+elo))
        v, w, j = lo(h, H[0]+H[2]), hi(h, L[1]+L[3]), hi(h, L[1])
        need(0 <= v <= w < Z, "exponent interval")
        # 1+t+t^2/2 <= exp(t) <= 1+t+t^2/(2-t)
        elo = lo(elo, Z+v+v*v//(2*Z))
        ehi = hi(ehi, Z+w+up(w*w, 2*Z-w))
        ep = hi(ep, Z+j+up(j*j, 2*Z-j))
        ll.append(Z**2//(Z+ehi))
        need(ll[-1] <= uu[-1], "control enclosure")
        costs.append(hi(h, ep+Z))
    return ll[::-1], uu[::-1], costs[::-1]

def check(n, loops, upper, lower):
    cells = grid(n)
    k = constant(upper)
    ls, us = [0]*len(cells), [Z//2]*len(cells)
    need(loops >= 5 and cells[0][0] == E and cells[-1][1] == Z, "grid")
    for i in range(loops):
        L, H, weights = update(cells, k, ls, us, i<4)
        if i < loops-1:
            ls, us = L, H
    mid = [(a+b)//2 for a,b in zip(ls,us)]
    loss = sum(hi(w, hi(d,d)) for w,d in
               ((w,max(m-a,b-m)) for m,a,b,w in zip(mid,L,H,weights)))
    p,q,_ = path(cells, k, mid, False, True)
    margin = p-q-loss
    print("grid intervals", len(cells), "enclosure passes", loops)
    print("upper endpoint", F(upper,Z))
    print("  reference gap lower bound in units of 10^-48", p-q)
    print("  loss upper bound in units of 10^-48", loss)
    need(margin > 0, "insufficient upper certificate")
    print("  certified positive margin in units of 10^-48", margin)
    print("lower endpoint", F(lower,Z))
    p,q,_ = path(cells, constant(lower), mid, True, False, trial=True)
    print("  trial gap upper bound in units of 10^-48", p-q)
    require_trial(p,q)
    # A genuine counter-test. Use the high constant in the trial calculation.
    p,q,_ = path(cells, constant(upper), mid, True, False, trial=True)
    try:
        require_trial(p,q)
    except ArithmeticError as exc:
        print("negative control rejected as expected,", str(exc))
    else:
        raise ArithmeticError("negative control passed")

def require_trial(p,q):
    need(p < q, "trial does not certify strict lower bound")

def atan_bounds(m):
    # Terms 0,...,39 end on a lower sum.
    s = sum(F((-1)**j, (2*j+1)*m**(2*j+1)) for j in range(40))
    return s, s+F(1,81*m**81)

def constants():
    l,h = atan_bounds(5)
    a,b = atan_bounds(239)
    need(F(PI,Z) < 16*l-4*b < 16*h-4*a < F(PI+1,Z), "Machin enclosure")
    print("pi enclosure checked by Machin's identity")
    for cap, mass, lam, beta in [(F(5,4), 1, F(3,2), F(211,1000)),
                                  (F(11,4), 2, F(5,2), F(106,625)),
                                  (F(8), F(2,5), F(3,2), F(23,200))]:
        need((1+F(4,3)*(cap-1)+beta*(cap-1)**2)**3 < cap**4, "power cost")
        need(8*mass**2 < 27*F(PI,Z)*lam**4*(F(3141,2500)*beta)**3,
             "angular constant")
        print("angular cap",cap,"mass",mass,"checked with power coefficient",beta)
    need((F(1701052,10**6)*F(3,4))**3*3 < F(PI,Z)*F(1256327,10**6)**3,
         "conversion of earlier trial")
    print("earlier 1.701052 in exchange units converts to less than 1.256327")

if __name__ == "__main__":
    constants()
    check(12500, 11, 1256557197*Z//10**9, 1256557188*Z//10**9)
    print("PASS  1.256557188 < C_rad <= 1.256557197")
    print("PASS  C(2) > 1.256557188. No unrestricted upper bound is certified.")

"""PC-14197. Offline finite certificates for proof.md. No floating point."""
from fractions import Fraction as F
from itertools import product
from math import comb


class Rejected(Exception):
    pass


def check(ok, label):
    if not ok:
        raise Rejected(label)


def ceilq(x):
    return -(-x.numerator // x.denominator)


def log_bounds(x, terms=128):
    """Integral of the geometric series with a positive upper remainder."""
    x = F(x)
    check(x > 1, "log domain")
    t = (x - 1) / (x + 1)
    y = t
    total = F(0)
    for j in range(terms):
        total += 2*y/(2*j+1)
        y *= t*t
    return total, total + 2*y/((2*terms+1)*(1-t*t))


def scale(mut=""):
    lo, hi = log_bounds(10)
    factor = F(4, 10**(10 if mut == "db" else 11))
    # Lower bound is x_low - x_high^2/2, allowing for interval uncertainty.
    dl, du = lo*factor - (hi*factor)**2/2, hi*factor
    check(F(92103, 10**15) < dl < du < F(92104, 10**15), "dB scale")
    for k, identifiable in [(F(99995, 100000), False),
                            (F(99996, 100000), True)]:
        barrier = (1-k*k)/10**6
        check((du < barrier if not identifiable else dl > barrier),
              "calibration example")
    loglow = log_bounds(F(100, 19))[0]  # alpha=1/20
    for u, exponent in [(F(1), 20), (F(1, 10), 22)]:
        x = (u*du)**2/(9 if mut == "sample" else 10)
        lower = loglow*(1-x)/(2*x)
        check(lower > F(978, 100)*10**exponent, "sample exponent")


# State (a,b,c,Y) has diagonal a,b,c and Y=sqrt(2)*rho[0,2].
def state(w):
    a, b, c, y = w
    check(a+b+c == 1 and min(a,b,c) >= 0, "populations")
    check(y*y <= 2*a*c, "density PSD")


def deficit(w):
    _, b, c, y = w
    return 2*abs(y)-2*(b+2*c)


def moment2(w):
    a, b, c, _ = w
    return a + 4*b + 9*c


def loss(w, t, mut=""):
    # Independent binomial summation over input number and surviving count.
    pop = [sum(w[j]*comb(j,i)*t**i*(1-t)**(j-i) for j in range(i,3))
           for i in range(3)]
    return tuple(pop) + (w[3]*(t*t if mut == "loss" else t),)


def optical(D, k, u, delta, mut=""):
    ell = k*u
    s = k if mut == "barrier" else k*k
    gap = delta-(1-s)*D
    h = u*gap
    # 8 f^2 = (1+D^2+4D)^2, increasing on [0,1/16].
    num = 1+D*D+4*D
    check(num**2 <= 2, "seed mixing")
    y = -D*num/(2*(1+D*D))
    seed = (1/(1+D*D), F(0), D*D/(1+D*D), y)
    if mut == "phase":
        seed = seed[:3] + (y/2,)
    if mut == "psd":
        seed = seed[:3] + (5*y,)
    state(seed)
    check(deficit(seed) == D and seed[3] < 0, "seed deficit")
    tie = loss(seed, k, mut)
    alt = loss(seed, s, mut)
    for w, t in [(seed, F(1)), (tie, k), (alt, s)]:
        state(w)
        check(moment2(w) <= 1+8*D**2, "number moment")
        check(deficit(w) == t*D, "power attenuation")
    null_R = loss(tie, u)
    null_T = loss(tie, ell)
    check(null_R == loss(seed, ell), "R matching")
    check(null_T == loss(alt, u), "T matching")
    check(deficit(seed)-deficit(alt) == delta-gap, "contrast")
    if gap <= 0:
        check(deficit(seed)-deficit(alt) >= delta, "alias")
        return False

    new = alt[:3] + (alt[3]+gap/(3 if mut == "dephase" else 2),)
    state(new)
    check(deficit(new) == D-delta and new[3] <= 0, "residual deficit")
    new_T = loss(new, u)
    a,b,c,y0 = null_T
    y1 = new_T[3]
    r = u*k*k
    check(null_T == ((1+(1-r)**2*D**2)/(1+D*D),
                     2*r*(1-r)*D**2/(1+D*D), r*r*D**2/(1+D*D), r*y),
          "output formula")
    check(null_T[:3] == new_T[:3] and y1-y0 == h/2, "coherence change")
    check(a >= F(256,257) and max(y0*y0,y1*y1) <= a*c/2, "slope region")
    # Direct comparison to exact overlap via one squaring, independent
    # of the derivative argument. Negative right sides are automatic.
    want = 1-h*h/(40 if mut == "overlap" else 10)
    rhs = want-a-b-y0*y1/(2*a)
    rad = (c-y0*y0/(2*a))*(c-y1*y1/(2*a))
    check(rad >= 0 and (rhs <= 0 or rad >= rhs*rhs), "purification overlap")
    check(1/(12*a) <= F(1,10), "overlap constant")
    for M in [F(4), F(9), F(256)]:
        # p=2 actual displaced number moment and p=3/2 envelope.
        eps = 4*gap**2/M
        A2 = gap/eps * (2 if mut == "shift" else 1)
        check(eps*A2 == gap and deficit(alt)-eps*A2 == D-delta,
              "displacement gap")
        n0 = alt[1]+2*alt[2]
        q2 = 1-deficit(alt)
        branch2 = moment2(alt)+A2*(1+n0)/2+A2**2/16+A2*q2/4
        check(branch2 <= (F(3,2)+A2/2)**2 <= 3+A2**2, "branch cap")
        check((1-eps)*moment2(alt)+eps*branch2 <= M, "mixture moment")
        check(n0+eps*A2/4 < F(1,16), "mean bound")
        eps3 = (F(4)/M)**2 * gap**3
        for e, twice_p in [(eps,4), (eps3,3)]:
            check(0 < e <= gap, "rare probability")
            check(e**2*(gap/e)**twice_p == (M/4)**2, "tail exponent")
            check(3+M/4 <= M, "tail budget")
    return True


def calibration(mut=""):
    # At fixed d_R, largest null score and smallest alternative score
    # occur at endpoint losses. Check extremal detuned deficits as well.
    for k, u in product([F(1,3), F(3,4), F(1)], [F(1,5), F(1)]):
        D = F(1,16)
        ell = k*u
        delta = D*(1-k*k/2)
        h = u*(delta-(1-k*k)*D)
        for tr,tt in product([ell,u], repeat=2):
            for d in [F(-5), F(0), D/2, D]:
                for t in [max(d,0), F(1,2)]:
                    w = 1 if mut == "ratio" else k
                    check(w*max(tr*d,0)-max(tt*t,0) <= 0, "null score")
            for d in [delta,(D+delta)/2,D]:
                for t in [-9, 0, d-delta]:
                    check(k*tr*d-max(tt*t,0) >= h, "alternative score")


def scan(mut=""):
    # Signal covariance [3/2 -1/2; -1/2 1] and all corners of its
    # three-angle uncertainty box, in several different raw units.
    for h,gain in product([F(1,16), F(1,10**11)], [F(1,7), F(11)]):
        for i,j,l in product([-1,1],repeat=3):
            A = gain*(F(3,2)+i*h/16)
            B = gain*(1+j*h/16)
            C = gain*(F(3,4)+l*h/16)
            off = C-(A+B)/(3 if mut == "angle" else 2)
            err = max(abs(A/gain-F(3,2)), abs(B/gain-1))+abs(off/gain+F(1,2))
            check(err <= 3*h/16, "angle reconstruction")
        for z,e,b in product([F(-1000),-h/8,F(0),h/2,F(1)],
                             [-h/32,h/32],[-3*h/16,3*h/16]):
            raw = gain*(1-z+b)
            ref = gain*(1+e)
            estimate = 1-raw/ref
            if mut != "clip":
                estimate = max(estimate,0)
            check(abs(estimate-max(z,0)) <= 7*h/31, "vacuum normalization")
    check(F(14,31) < F(1,2), "strict margin")


def blocks(mut=""):
    # Rational perfect powers make the ceilings exact for both p choices.
    for gap,u in product([F(1,16),F(1,2000)], [F(1),F(1,1000000)]):
        h = gap*u
        for p,M,root in [(F(2),F(16),F(4)),(F(3,2),F(8),F(4))]:
            check(root**p.numerator == M**p.denominator, "moment root")
            fac = 320 if mut == "tail" else 640
            a = (16*M)**p.denominator * (fac/gap)**p.numerator
            b = (8192 if mut == "noise" else 16384)*(2+20*u*root)/h**2
            m = ceilq(max(a,b))
            check((16*M)**p.denominator*(640/gap)**p.numerator <= m,
                  "block tail")
            check(1024*(2+20*u*root)/(m*h**2) <= F(1,16), "block noise")
            check(1024*2/(m*h**2) <= F(1,16), "vacuum block")
            check(2*u*root <= 1+u*u*root**2, "mixed term")
            check(root**2/gap**2 <= M**p.denominator/gap**p.numerator,
                  "rate reduction")
    for alpha in [F(1,4),F(1,20),F(1,1000)]:
        K = 1
        while 64 > alpha*alpha*2**K:
            K += 2
        if mut == "median":
            K -= 2
        check(64 <= alpha*alpha*2**K, "median confidence")
        bad = sum(comb(K,j)*7**(K-j) for j in range(K//2+1,K+1))
        check(8*F(bad,8**K) <= alpha, "binomial cross-check")
    check((F(5)-3)**2 >= 2 and F(33,32) <= F(5,4)**2, "operator constants")


def main():
    print("PC-14197 | exact rational finite certificates")
    scale()
    print("PASS dB gap in (9.2103e-11, 9.2104e-11); k=0.99995 alias, k=0.99996 separated")
    print("PASS alpha=1/20 lower bounds >9.78e20 pairs (u=l=1), >9.78e22 (u=l=1/10)")
    counts = [0,0]
    for D,k,u in product([F(1,16), F(1,1000), F(1,10**10)],
                         [F(1,9), F(1,2), F(9,10), F(99996,100000), F(1)],
                         [F(1,10), F(4,5), F(1)]):
        barrier = D*(1-k*k)
        for delta in sorted({D/2,barrier/2,barrier,(barrier+D)/2,D} - {0}):
            counts[optical(D,k,u,delta)] += 1
    print("PASS optical state pairs: %d aliases, %d separated cases" % tuple(counts))
    print("PASS purification overlaps, coherent displacements, p=3/2 and p=2 budgets")
    calibration()
    scan()
    blocks()
    print("PASS loss endpoints, angle/error corners, vacuum gains, blocks and medians")

    def example(mut):
        return optical(F(1,16),F(3,4),F(4,5),F(1,20),mut)

    controls = [
        (scale,"db","dB scale"), (scale,"sample","sample exponent"),
        (example,"barrier","T matching"), (example,"phase","seed deficit"),
        (example,"psd","density PSD"), (example,"loss","power attenuation"),
        (example,"dephase","residual deficit"), (example,"overlap","purification overlap"),
        (example,"shift","displacement gap"), (calibration,"ratio","null score"),
        (scan,"angle","angle reconstruction"), (scan,"clip","vacuum normalization"),
        (blocks,"tail","block tail"), (blocks,"noise","block noise"),
        (blocks,"median","median confidence")]
    example("")
    for fn,mutation,label in controls:
        try:
            fn(mutation)
        except Rejected as exc:
            check(str(exc) == label, "wrong rejection for "+mutation+": "+str(exc))
            print("REJECT %-8s | %s" % (mutation,label))
        else:
            raise Rejected("mutation survived: "+mutation)
    print("PASS %d/%d negative controls; all finite checks passed" %
          (len(controls),len(controls)))


if __name__ == "__main__":
    main()

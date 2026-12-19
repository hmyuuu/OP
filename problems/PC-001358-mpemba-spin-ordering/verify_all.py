#!/usr/bin/env python3
"""PC-1358. Rational certificates of the quantitative claims in proof.md.
No simulations or external data. The probabilistic limit proofs are analytic.
"""
import sys
from fractions import Fraction as F
from math import comb, factorial

if sys.flags.optimize:
    raise SystemExit("Refusing optimized Python (-O or -OO)")


def require(ok, what):
    if not ok:
        raise ValueError(what)


def inside(x, lo, hi, name):
    require(F(lo) < x[0] <= x[1] < F(hi), name + " outside stated interval")
    print("  " + name + " in (" + str(lo) + ", " + str(hi) + ")")


def ln_bounds(x):
    # ln x = 2 atanh((x-1)/(x+1)), with a geometric majorant.
    x = F(x)
    require(x >= 1, "log domain")
    k = 0
    while x >= 2:
        x /= 2
        k += 1

    def unit(u):
        z = (u - 1) / (u + 1)
        n = 24
        p = 2 * sum(z**(2*j+1) / (2*j+1) for j in range(n))
        return p, p + 2*z**(2*n+1) / ((2*n+1)*(1-z*z))

    return tuple(k*b + v for b, v in zip(unit(F(2)), unit(x)))


def exp_neg(x):
    # Alternating series with decreasing tail. For x=0 the result is exact.
    x = F(x)
    require(0 <= x <= 32, "exponential domain")
    term = total = F(1)
    for j in range(1, 121):
        term *= -x / j
        total += term
    lo = total - term*x/121
    require(0 < lo <= total, "positive exponential enclosure")
    return lo, total


def marked(w):
    return (1+w*w)/(1+w)**2


r = F(1, 4)
theta = F(3, 4)
q = marked(F(1, 16))
a = q - theta
pH, pW, pC, pF = map(marked, (F(4), F(1), F(4, 15), F(1, 2)))


def check_phase():
    require((pH, pW, pC, pF, q) ==
            (F(17, 25), F(1, 2), F(241, 361), F(5, 9), F(257, 289)), "marks")
    require(marked(F(16)) == q, "common bath")
    for k, j, beta, w in [(7, 3, F(1,7), 4), (7, 3, F(3,7), 1),
                          (7, 3, F(1), F(1,16)), (24, 28, F(1), 16),
                          (24, 28, F(7,6), 1), (24, 28, F(29,24), F(1,2))]:
        power = j - k*beta
        require(power.denominator == 1 and F(2)**int(power) == w, "Boltzmann weight")
    require(8/F(30) == F(4,15), "extra warm Boltzmann weight")
    require(F(1,3)-F(29,24)**2/8 > 0, "positive quartic margin")
    require(F(3,7)*F(5,4) < 1 and a > 0, "direct crossing")
    require(F(29,24)*(r+pF) < 1, "inverse cold interval")
    def slope(w):
        return F(2*w*(w-1), (1+w)**3)
    require(ln_bounds(2)[0] > F(2,3), "log lower bound")
    require(16*min(slope(2), slope(16)) > F(5,4), "inverse crossing")
    require(r < 2*a, "local flow comparison")
    print("Equilibrium, common bath and both transverse crossings: PASS")


def edge_checks():
    # Lump multiplicity times exp(beta*N*J*m^2/2).
    # Compare rational prefactors and exponential powers separately.
    edges = 0
    for n in (16, 17, 18, 19):
        for w in (F(1,16), F(16), F(4), F(1), F(4,15), F(1,2)):
            def weight(i, l):
                u = F(2*i-n, n)
                return (comb(n,i)*comb(n,l)*(1+w*w)**l*(2*w)**(n-l),
                        n*(r+F(l,n))*u*u/2)

            for i in range(n+1):
                m = F(2*i-n,n)
                for l in range(n+1):
                    b, e = weight(i,l)
                    if i < n:
                        bb, ee = weight(i+1,l)
                        require(bb/b == F(n-i,i+1) and
                                ee-e == 2*(r+F(l,n))*(m+F(1,n)), "spin edge")
                        edges += 1
                    if l < n:
                        bb, ee = weight(i,l+1)
                        require(bb/b == F(n-l,l+1)*(1+w*w)/(2*w) and
                                ee-e == m*m/2, "label edge")
                        edges += 1
    require(F(16,2)-F(3,2) > F(7,3)*(1+F(3,32))**3, "secant bound")
    print("Detailed balance ratios on", edges, "projected edges and secant margin: PASS")


def onset(p):
    require(p < theta < q, "no strictly positive transverse onset")
    return tuple(x/r for x in ln_bounds((q-p)/a))


def ranking(far, near):
    require(onset(far)[1] < onset(near)[0], "farther preparation is not first")


def timings():
    ranking(pH, pW)
    ranking(pH, pC)
    ranking(pF, pW)
    print("Instability times in spin-clock units")
    inside(onset(pH), "1.6288", "1.6289", "hot H")
    inside(onset(pW), "4.1113", "4.1114", "warm W and inverse near")
    inside(onset(pC), "1.8592", "1.8593", "alternative warm C")
    inside(onset(pF), "3.4954", "3.4955", "inverse far")
    v = theta*(1-theta)/(r*a)**2
    inside((v,v), "154.6625", "154.6626", "limit N Var(tau)")
    # Compare log gains to log(1.07) and log(.9) by rational inequalities.
    diff_lo = exp_neg(F(9,20))[0] - exp_neg(F(19,20))[1]
    diff_hi = exp_neg(F(9,20))[1] - exp_neg(F(19,20))[0]
    require(2*a-(q-pH)*diff_hi/r > ln_bounds(F(107,100))[1], "hot gain")
    require(2*a-(q-pW)*diff_lo/r < -ln_bounds(F(10,9))[1], "warm gain")
    print("Spin-only limiting gains over [1.8, 3.8]: H > 1.07, W < 0.90")

def finite():
    n, u, h, err, delta = 4096, F(9,50), F(1,50), F(1,200), F(13,28)
    ymin = q-(q-pH)*exp_neg(F(7,10))[1]
    qplus, pplus = q+u*u/8, pW+F(3,7)*u*u/8
    ymax = qplus-(qplus-pplus)*exp_neg(F(3,4))[0]
    require(qplus < 1 and pplus < theta-err, "comparison probabilities")
    gaps = [theta-err-(pH+F(1,56)), ymin-theta-err-F(3,2*n), theta-err-ymax]
    # Use rounded-down rational gaps to keep the exp arguments small in bits.
    lower = [F(4714,100000), F(2998,100000), F(3664,100000)]
    require(all(g > l > 0 for g,l in zip(gaps,lower)), "Hoeffding gaps")
    probs = [exp_neg(2*n*g*g)[1] for g in lower]
    # cosh(2h)-1 <= (2h)^2/2 + (2h)^4/(24*(1-(2h)^2/30)).
    z = 2*h
    c = z*z/2 + z**4/(24*(1-z*z/30))
    slope = h*u - h*h/(2*delta) - 3*c/2
    require(slope > 0 and 9*delta > 4, "cosh bound")
    probs.append(3*exp_neg(n*slope-3*c/2)[1])
    limits = ["0.00000002", "0.00064", "0.000017", "0.00095"]
    print("N >= 4096 failure probability upper bounds")
    for name, prob, cap in zip(("left censor H", "late H", "early W proxy",
                                "W spin excursion"), probs, limits):
        require(0 < prob < F(cap), name)
        print("  " + name + " < " + cap)
    require(sum(map(F, limits)) < F(1,500), "joint confidence")
    require(sum(comb(20,j) for j in range(16,21)) == 6196, "sign test")
    print("  total < 0.002. Null sign-test tail = 6196/1048576")
    # Upper bound e^x by 1/(1-x), for 0 <= x < 1.
    rho, eta = F(1,2000), F(1,1000)
    b0 = eta**2/(4*(1-2*eta))
    m = 2*n*(1+r)*3
    require(m == 30720, "pair clock mass")
    x = m*(rho**2+(1+rho)**2*b0)
    require(0 < x < 1 and x/(1-x) < F("0.016"), "likelihood variance")
    require(F("0.002")*F("0.016") < (F("0.01")-2*F("0.002"))**2,
            "perturbation budget")
    print("  perturbed pair at N = 4096: total < 0.01 under stated tolerances")


def curvature():
    n, u, h, lam, T = 16384, F(1,8), F(7,500), F(13,50), F(14,5)
    delta, z = F(23,28), 2*h
    m_obs = u + F("0.003")
    require(m_obs**2/(1-m_obs**2)+F("0.005") < F("0.022"), "curvature gap")
    require(z/(1-z*z/6) < 8*lam*h, "decreasing test parameter")
    require(F(9,4)**2*delta > 4, "hot tail prefactor")
    c = z*z/2 + z**4/(24*(1-z*z/30))
    require(exp_neg(lam*T)[0] > F("0.4828") and
            exp_neg(2*lam*T)[0] > F("0.2330"), "exponential rounding")
    slope = (u*h*F("0.4828") - h*h/(2*delta)
             - (1+F(5,4*n))*c*(1-F("0.2330"))/(4*lam))
    require(slope > 0 and F(9,4)*exp_neg(n*slope)[1] < F("0.0018"),
            "hot spin tail")
    gap = q-(q-pH)*exp_neg(r*T)[1] - theta - F("0.022")
    require(gap > F("0.01335") and
            exp_neg(2*n*F("0.01335")**2)[1] < F("0.003"), "hot mark tail")
    require(F("0.002")+F("0.0018")+F("0.003") < F("0.007"), "curvature total")
    print("N >= 16384 actual-state curvature test: failure < 0.007")


def amplitude(p, beta):
    b0,b1 = beta
    require(0 < b0 <= b1 and b1*(r+p) < 1, "initial susceptibility")
    x = 2*(q-p)/r
    # Integrated odd and even Taylor polynomials bound the noise variance.
    require(0 < x < 4, "variance series")
    terms = [2*(-x)**j/(factorial(j)*(2*a+j*r)) for j in range(41)]
    lo,hi = exp_neg(x)
    return (sum(terms[:-1])+lo/(1-b0*(r+p)), sum(terms)+hi/(1-b1*(r+p)))


def visible():
    log30, log128 = ln_bounds(30), ln_bounds(128)
    beta_c = (log30[0]/log128[1], log30[1]/log128[0])
    require(F(3,7) < beta_c[0] <= beta_c[1] < F(4,5), "temperature of C")
    H = amplitude(pH, (F(1,7),)*2)
    W = amplitude(pW, (F(3,7),)*2)
    C = amplitude(pC, beta_c)
    far = amplitude(pF, (F(29,24),)*2)
    near = amplitude(pW, (F(7,6),)*2)
    print("Variances of the Gaussian amplitudes")
    inside(H, "3.5376", "3.5377", "H")
    inside(W, "2.0820", "2.0821", "W")
    inside(C, "3.6703", "3.6704", "C")
    inside(far, "4.9210", "4.9211", "inverse far")
    inside(near, "2.3718", "2.3719", "inverse near")
    require(C[0] > H[1] and H[0] > W[1] and far[0] > near[1], "quantile comparison")
    # Simpler enclosing ratios sufficient for the stated time gaps.
    for v,w,l,u,name in [(H,W,"1.903","1.904","W minus H"),
                         (C,H,"0.132","0.133","H minus C"),
                         (far,near,"2.61","2.64","inverse near minus far")]:
        den = 10**7
        lo = F((v[0]*den)//w[1],den)
        hi = F((v[1]*den)//w[0]+1,den)
        inside((ln_bounds(lo)[0]/(2*a),ln_bounds(hi)[1]/(2*a)),l,u,name)


def negative_controls():
    for label, far, near in [("swapped starts", pW,pH), ("tie",pW,pW),
                             ("already unstable",q,pW)]:
        try:
            ranking(far,near)
        except ValueError as exc:
            print("Rejected negative control (" + label + "): " + str(exc))
        else:
            raise RuntimeError("negative control passed: " + label)


if __name__ == "__main__":
    check_phase()
    edge_checks()
    timings()
    finite()
    curvature()
    visible()
    negative_controls()
    print("PASS: all numerical certificates. No experimental data used.")

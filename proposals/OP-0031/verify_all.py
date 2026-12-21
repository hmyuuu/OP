#!/usr/bin/env python3
"""Offline checks for this draft. No packages, network, subprocesses or proof claims."""
from fractions import Fraction as Q
from math import comb
from pathlib import Path
import re
import sys
import math

EPS = 0.5
K0 = 2.0
POLE = complex(math.sqrt(K0**2 - 0.25), -0.5)


HERE = Path(__file__).resolve().parent
HEADINGS = (
    "Field", "Statement", "Best known result", "Why it matters",
    "How an answer can be checked", "Sources", "Materials", "Tools used",
    "AI trajectory", "Contributors", "Confirmation", "Credit consent",
)
DOI = "https://doi.org/10.1016/j.matpur.2023.12.001"
ARXIV = "https://arxiv.org/abs/2304.09461"


class Failure(ValueError):
    pass


def require(ok, reason):
    if not ok:
        raise Failure(reason)


def reject(label, cause, func, *args):
    try:
        func(*args)
    except Failure as e:
        require(str(e) == cause, label + " failed for an unrelated reason")
        print("REJECT", label, "-", cause)
        return
    raise Failure("false control passed: " + label)


def format_check(draft):
    require(draft.startswith("# [New problem] "), "title")
    require(tuple(re.findall(r"^### (.+)$", draft, re.M)) == HEADINGS, "headings")
    parts = re.split(r"^### .+$", draft, flags=re.M)[1:]
    require(all(p.strip() for p in parts), "empty field")
    sections = dict(zip(HEADINGS, parts))
    sources = sections["Sources"]
    require(DOI + ")" in sources and ARXIV + ")" in sources, "source mismatch")
    require("**182** (2024), 285–318" in sources, "journal record")
    require("Conjecture 3.2" in sections["Best known result"], "locator")
    compact = "".join(sections["Statement"].split())
    for fragment, label in [
        (r"d\in\{2,3\}", "dimensions"),
        (r"0<\varepsilon<1", "radius"),
        (r"k_\varepsilon>1/\sqrt{2}", "threshold"),
        (r"D(k)&=k_\varepsilon^2-k^2-ik", "damping sign"),
        (r"\kappa&=\sqrt{k_\varepsilon^2-\tfrac{1}{4}}-\tfrac{i}{2}", "wrong pole"),
        (r"J_d(r)&=\frac{(r+2-2\varepsilon)^{d-1}}{(2-\varepsilon)^dr^{d-1}}", "Jacobian"),
        (r"q(r,k)&=1+\frac{J_d(r)}{D(k)}", "contrast"),
        (r"D(k)\ne0", "pole exclusion"),
        (r"\Deltaw+k^2q(|x|,k)w&=0", "shell equation"),
        (r"\Deltav+k^2v&=0", "ball equation"),
        (r"w&=0&&\text{on}S_\varepsilon", "inner trace"),
        (r"w-v=\partial_\nu(w-v)&=0&&\text{on}S_2", "outer traces"),
        (r"every$\delta>0$", "quantifier"),
        (r"0<|k-\kappa|<\delta", "punctured disk"),
    ]:
        require(fragment in compact, label)
    require(draft.count("- [ ] ") == 4 and "- [x]" not in draft.lower(), "consent")


def jacobian(d, eps, r):
    return (r+2-2*eps)**(d-1) / ((2-eps)**d * r**(d-1))


def geometry(jac):
    # Exact samples from the independent radial and tangential stretches.
    for d in (2, 3):
        for eps in (Q(1, 10), Q(1, 2), Q(4, 5)):
            slope = 1/(2-eps)
            for r in (eps, 1, (eps+2)/2, 2):
                rho = 1 + (r-eps)*slope
                require(jac(d, eps, r) == slope*(rho/r)**(d-1), "radial stretches")
            # Integrate J_d(r) r^(d-1) by expanding the numerator.
            mass = sum(comb(d-1, m)*(2-2*eps)**(d-1-m)
                       * (2**(m+1)-eps**(m+1))/(m+1) for m in range(d))
            require(mass/(2-eps)**d == Q(2**d-1, d), "shell volume")
    require(jac(2, Q(1, 2), 1) == Q(8, 9), "2D value at unit radius")
    require(jac(3, Q(1, 2), 1) == Q(32, 27), "3D value at unit radius")


def poles(y):
    # Put k=x+iy, x=+/-sqrt(t) and t=K0^2-1/4.
    # Re D = K0^2 - t + y^2 + y.  Im D / x = -2y-1.
    for k0 in (Q(3, 4), Q(2), Q(9, 2)):
        t = k0*k0-Q(1, 4)
        require(t > 0 and k0*k0-t+y*y+y == 0 and -2*y-1 == 0, "pole equation")
        require(4*t > 0, "simple roots")  # |D'|^2 at the two roots
    require(POLE.real == math.sqrt(15)/2 and POLE.imag == float(y), "sample pole")


def free(n, k):
    # J_n(kr) scaled by n!/k^n, evaluated at r=2 along with d/dr
    term = 1.0
    v, dv = term, n * 0.5
    for j in range(1, 41):
        term *= -k*k / (j*(n+j))
        v += term
        dv += (0.5*n + j) * term
    return v, dv


def shell(n, k, steps=16, order=24):
    # Taylor propagation with the inner conditions y(e)=0, y'(e)=1
    h = (2-EPS)/steps
    z = k*k / ((2-EPS)**2 * (K0*K0 - k*k - 1j*k))
    A, B = k*k + z, (2-2*EPS)*z
    w, dw = 0.0, 1.0
    for i in range(steps):
        r = EPS + i*h
        c0 = A*r*r + B*r - n*n
        c1 = 2*A*r+B
        coeff = [0., 0., w, dw]
        for j in range(order - 1):
            rhs = (r*(j+1)*(2*j+1)*coeff[j+3] + (j*j + c0)*coeff[j+2]
                   + c1*coeff[j+1] + A*coeff[j])
            coeff.append(-rhs / (r*r*(j+2)*(j+1)))
        w, dw = coeff[-1], 0.
        for a in reversed(coeff[2:-1]):
            dw = h*dw+w
            w = h*w+a
    return w, dw


def shell_rk(n, k, steps=1024):
    """Independent RK4 from the unexpanded ODE in polar coordinates."""
    def rhs(r, w, dw):
        jac = (r + 2 - 2*EPS) / (r*(2-EPS)**2)
        q = 1 + jac / (K0**2 - k**2 - 1j*k)
        return dw, -dw/r - (k*k*q - n*n/(r*r))*w

    h = (2-EPS)/steps
    w, dw = 0., 1.
    for i in range(steps):
        r = EPS + i*h
        a, b = rhs(r, w, dw)
        c, d = rhs(r+h/2, w+h*a/2, dw+h*b/2)
        e, f = rhs(r+h/2, w+h*c/2, dw+h*d/2)
        g, last = rhs(r+h, w+h*e, dw+h*f)
        w += h*(a + 2*c + 2*e + g)/6
        dw += h*(b + 2*d + 2*f + last)/6
    return w, dw


# Independent finite test points from a numerical search, not quoted roots.
TESTS = (
    (1,  1.8362523829514334 - 0.4840062479541140j),
    (7,  1.9171271091532902 - 0.4881742890709847j),
    (12, 1.9279080060297111 - 0.4950042539676626j),
)


def residual(n, k, solve):
    require(abs(K0*K0 - k*k - 1j*k) > 1e-12, "singular material response")
    w, dw = solve(n, k)
    v, dv = free(n, k)
    scale = math.hypot(abs(v), abs(dv))*math.hypot(abs(w), abs(dw))
    require(scale > 0 and math.isfinite(scale), "degenerate boundary data")
    return abs(v*dw - dv*w)/scale


def point(n, k):
    require(residual(n, k, shell) < 1e-10, "boundary mismatch")
    require(residual(n, k, lambda m, z: shell(m, z, 32)) < 1e-10, "refinement")
    require(residual(n, k, shell_rk) < 1e-8, "independent RK4")
    require(residual(n, -k.conjugate(), shell) < 1e-10, "reflected mode")


def main():
    draft = (HERE / "proposal.md").read_text(encoding="utf-8")
    format_check(draft)
    print("PASS issue title, 12 ordered fields, source anchors and statement fragments")
    geometry(jacobian)
    poles(-Q(1, 2))
    print("PASS exact radial stretches, shell volumes and both simple poles")
    print("2D smoke test: epsilon=1/2, k_epsilon=2, pole=%.10f-0.5000000000i" % POLE.real)
    previous = math.inf
    for n, k in TESTS:
        point(n, k)
        gap = abs(k-POLE)
        require(0 < gap < previous, "sample distances")
        previous = gap
        print("PASS n=%2d  k=%.12f%+.12fi  gap=%.9f  Taylor<1e-10  RK4<1e-8"
              % (n, k.real, k.imag, gap))
    for old, new, label, reason in [
        ("### Sources", "### Notes", "renamed source field", "headings"),
        (DOI, DOI[:-1]+"9", "altered DOI", "source mismatch"),
        (ARXIV, ARXIV[:-1]+"0", "altered arXiv ID", "source mismatch"),
        ("-k^2-ik", "-k^2+ik", "reversed damping", "damping sign"),
        (r"0<|k-\kappa|", r"0\le|k-\kappa|", "closed center", "punctured disk"),
        (r"\partial_\nu(w-v)", r"\partial_\nu(w+v)", "wrong derivative", "outer traces"),
    ]:
        reject(label, reason, format_check, draft.replace(old, new))
    reject("reciprocal Jacobian", "radial stretches", geometry,
           lambda d, e, r: 1/jacobian(d, e, r))
    reject("upper half-plane pole", "pole equation", poles, Q(1, 2))
    reject("pole as test point", "singular material response", point, 1, POLE)
    for n, k in TESTS:
        reject("shifted n=%d" % n, "boundary mismatch", point, n, k+1e-4)
    print("PASS all baseline checks and 12 negative controls")
    print("Scope: finite consistency checks only. No certified roots or proof of accumulation.")


if __name__ == "__main__":
    try:
        main()
    except Failure as exc:
        sys.exit("FAIL " + str(exc))

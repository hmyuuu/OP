#!/usr/bin/env python3
"""Offline audit of the proposal and local BM obstruction, not a flat-band solver.

Huang & Stubbs, https://arxiv.org/pdf/2608.31147v1, pp. 4, 15–16.
Use X=Kz, Y=K*conj(z), u=U/K, v=V, q=Kp, b=beta/K**3.
All printed identities are checked as polynomial identities, without sampling.
"""
import argparse
from fractions import Fraction as F
from math import factorial
from pathlib import Path
import re
import sys

ORDER = 7


class Rejected(ValueError):
    """The given data did not satisfy a specified audit check."""


def require(condition, message):
    if not condition:
        raise Rejected(message)


# Keys represent X**m Y**n t**r b**s i**j. Keep j in {0,1} and m+n <= 7.
# Neither t nor b is truncated. Only rational scalars enter this ring.
class Poly(dict):
    def add_term(self, key, value):
        m, n, r, s, j = key
        if m + n > ORDER:
            return
        key = (m, n, r, s, j % 2)
        value = self.get(key, 0) + (-1)**(j // 2) * F(value)
        if value:
            self[key] = value
        else:
            self.pop(key, None)

    def __add__(self, other):
        ans = Poly(self)
        for key, v in poly(other).items():
            ans.add_term(key, v)
        return ans

    __radd__ = __add__

    def __neg__(self):
        return Poly((k, -v) for k, v in self.items())

    def __sub__(self, other):
        return self + (-other)

    def __rsub__(self, other):
        return other + (-self)

    def __mul__(self, other):
        ans = Poly()
        other = poly(other)
        for left, a in self.items():
            for right, c in other.items():
                ans.add_term(tuple(x + y for x, y in zip(left, right)), a * c)
        return ans

    __rmul__ = __mul__

    def __pow__(self, exponent):
        require(isinstance(exponent, int) and exponent >= 0, "invalid exponent")
        ans = poly(1)
        for _ in range(exponent):
            ans = ans * self
        return ans

    def __truediv__(self, divisor):
        return self * (F(1) / divisor)

    def cut(self, degree):
        return Poly((k, v) for k, v in self.items() if k[0] + k[1] <= degree)

    def reflected(self):
        return Poly((k, (-1)**(k[0]+k[1]) * v) for k, v in self.items())

    def conjugate(self):
        return Poly(((n, m, r, s, j), (-1)**j * v)
                    for (m, n, r, s, j), v in self.items())

    def integrate_y(self):
        ans = Poly()
        for (m, n, r, s, j), v in self.items():
            ans.add_term((m, n+1, r, s, j), v / (n+1))
        return ans

    def coeff(self, m, n):
        return Poly(((0, 0, r, s, j), v)
                    for (a, c, r, s, j), v in self.items() if (a, c) == (m, n))

    def replace_b(self, value):
        ans = Poly()
        for (m, n, r, s, j), v in self.items():
            ans += Poly({(m, n, r, 0, j): v}) * (value**s)
        return ans


def poly(a):
    if isinstance(a, Poly):
        return a
    require(type(a) in (int, F), "inexact polynomial input")
    return Poly({(0, 0, 0, 0, 0): F(a)}) if a else Poly()


X, Y, t, b, I = [Poly({tuple(int(k == j) for k in range(5)): F(1)})
                 for j in range(5)]


def harmonics(weight):
    """Expand the three waves using sum_l omega**(l*(weight-m+n))."""
    out = Poly()
    for m in range(ORDER+1):
        for n in range(ORDER+1-m):
            if (weight - m + n) % 3 == 0:
                denom = (2**(m+n)) * factorial(m) * factorial(n)
                out += 3 * I**(m+n) * X**m * Y**n / denom
    return out


def baseline(fault=None):
    u = -I * harmonics(0 if fault == "harmonic" else 1)
    v = harmonics(0)
    require(u.cut(4) == 3*X/2 + 3*I*Y**2/8 - 3*X**2*Y/16
            - I*X*Y**3/32 - I*X**4/128, "U harmonics")
    require(v.cut(5) == 3 - 3*X*Y/4 - I*(X**3+Y**3)/16
            + 3*X**2*Y**2/64 + I*(X**4*Y+X*Y**4)/256, "V harmonics")
    require(v.reflected() == v.conjugate(), "Hermiticity of W")

    # Eq. (4.11). The normalized holomorphic data through degree 6
    # are X+i*b*X**4 by C3 covariance and reflection. Each iteration
    # raises the lowest undetermined degree by at least two.
    seed = X + I*b*X**4
    q = seed
    for _ in range(3):
        partner = q if fault == "reflection" else q.reflected()
        q = (seed + (t*u*partner).integrate_y()).cut(6)
    expected_q = (seed - 3*t*X**2*Y/2 - I*t*X*Y**3/8
                  + 3*t*(12*t+1)*X**3*Y**2/32
                  + I*t*(1+192*b)*X**5*Y/128
                  + I*t*(12*t+1)*X**2*Y**4/128)
    require(q == expected_q, "zero-mode recurrence (4.12)")

    # Im(v*q(-z)*conj(q(z))) is K**2 times the integrand in Eq. (4.10).
    a = v * q.reflected() * (q if fault == "conjugation" else q.conjugate())
    imag = (-I/2) * (a - a.conjugate())
    c5 = -(6*t - 1 - 48*b)/16
    c7 = (216*t**2 - 12*t - 1 - (191 if fault == "coefficient" else 192)*b)/256
    require(imag == c5*(X**4*Y + X*Y**4) + c7*(X**5*Y**2 + X**2*Y**5),
            "obstruction coefficients (4.13)")

    # Use the computed coefficients, not the expected ones, for elimination.
    fifth = imag.coeff(4, 1)
    seventh = imag.coeff(5, 2)
    root = (6*t - 1)/48
    require(fifth == 3*(b-root), "unique cancellation of order five")
    leftover = seventh.replace_b(root)
    floor = F(1, 2) if fault != "minimum" else F(1, 3)
    require(leftover == 3*(72*(t-F(1, 12))**2 + floor)/256 and floor > 0,
            "positive completed square")


HEADINGS = (
    "Field", "Statement", "Best known result", "Why it matters",
    "How an answer can be checked", "Sources", "Materials", "Tools used",
    "AI trajectory", "Contributors", "Confirmation", "Credit consent",
)
HS = "https://arxiv.org/pdf/2608.31147v1"
BZ = "https://arxiv.org/pdf/2308.11555v1"


def check_draft(doc):
    """Structural checks and selected formula guards for this local draft."""
    require(re.fullmatch(r"\[New problem\] \S.+", doc.partition("\n")[0]), "issue title")
    parts = re.split(r"^### (.+)$", doc, flags=re.M)
    require(tuple(parts[1::2]) == HEADINGS, "issue headings")
    fields = {k: v.strip() for k, v in zip(parts[1::2], parts[2::2])}
    require(all(fields.values()), "empty field")
    require(all(fields[k].count("- [ ] ") == 2 for k in HEADINGS[-2:])
            and not re.search(r"\[[xX]\]", doc), "unconfirmed consent")
    require(fields["Contributors"].endswith("| proposer"), "proposer role")
    require(doc.count("$$") == 12 and doc.count("$") % 2 == 0, "math delimiters")
    statement = "".join(fields["Statement"].split())
    for fragment, name in (
        (r"\mathcalF(\alpha_\star)", "exceptional set"),
        (r"\dim_{\mathbbC}\kerH_k(\alpha_\star,\lambda)\ge1", "one-mode threshold"),
        (r"\text{forevery}k\in\mathbbC/\Lambda^\ast\}=\{0\}", "all momenta"),
        (r"\dim_{\mathbbC}\ker(D_{\alpha_\star}+kI_2)=1", "simple magic condition"),
        (r"K=4\pi/3", "wave number"),
        (r"U(z)=-iK\sum_{\ell=0}^{2}\omega^\ell", "chiral potential"),
        (r"V(z)=\sum_{\ell=0}^{2}e^{i\langlez,\omega^\ellK\rangle}", "nonchiral potential"),
        (r"e^{-i\langle\gamma,K\rangle},e^{i\langle\gamma,K\rangle}", "boundary phases"),
        (r"\lambdaW&D_\alpha^\ast+\overlinekI_2\\D_\alpha+kI_2&\lambdaW", "Bloch blocks"),
    ):
        require(fragment in statement, name)
    refs = set(re.findall(r"\]\(([^)]+)\)", fields["Sources"]))
    expected = {HS+"#page=17", HS+"#page=4", BZ+"#page=9",
                "https://arxiv.org/abs/2608.31147v1", "https://doi.org/10.1063/5.0174062"}
    require(expected <= refs, "source locators")
    require(set(re.findall(r"\]\(([^)]+)\)", doc)) == expected | {HS+"#page=6", HS+"#page=7"},
            "unexpected citation")
    require("Theorem 2.4" in fields["Best known result"] and
            r"\subseteq" in fields["Best known result"], "baseline inclusion")


MATH_FAULTS = {
    "harmonic": "U harmonics",
    "reflection": "zero-mode recurrence (4.12)",
    "conjugation": "obstruction coefficients (4.13)",
    "coefficient": "obstruction coefficients (4.13)",
    "minimum": "positive completed square",
}
DRAFT_FAULTS = {
    "title": ("[New problem]", "[Solution]", "issue title"),
    "heading": ("### Best known result", "### Results", "issue headings"),
    "threshold": (r"\ge 1", r"\ge 2", "one-mode threshold"),
    "momentum": (r"\text{ for every }", r"\text{ for some }", "all momenta"),
    "adjoint": (r"\overline k", "k", "Bloch blocks"),
    "citation": ("2608.31147v1#page=17", "2608.31147v1#page=7", "source locators"),
    "consent": ("- [ ]", "- [x]", "unconfirmed consent"),
}


def run_fault(name, doc):
    if name in MATH_FAULTS:
        baseline(name)
    else:
        require(doc is not None, "draft required for this control")
        old, new, _ = DRAFT_FAULTS[name]
        require(old in doc, "mutation target missing")
        check_draft(doc.replace(old, new, 1))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    group = parser.add_mutually_exclusive_group()
    group.add_argument("--proposal", type=Path, default=Path(__file__).with_name("proposal.md"))
    group.add_argument("--math-only", action="store_true", help="standalone without proposal.md")
    parser.add_argument("--inject", choices=list(MATH_FAULTS)+list(DRAFT_FAULTS),
                        help="run a single invalid input, expected exit status 1")
    args = parser.parse_args()
    doc = None if args.math_only else args.proposal.read_text(encoding="utf-8")
    if args.inject:
        run_fault(args.inject, doc)
        print("UNEXPECTED ACCEPTANCE", args.inject)
        return 2

    baseline()
    print("PASS  First harmonics and Hermiticity of W (exact Taylor coefficients)")
    print("PASS  Normalized zero-mode expansion through degree 6, Eq. (4.12)")
    print("PASS  Entire imaginary part through degree 7, Eq. (4.13)")
    print("PASS  Order 5 cancels iff b=(6*t-1)/48")
    print("PASS  Order 7 then has coefficient 3/256 * (72*(t-1/12)^2 + 1/2) >= 3/512")
    faults = dict(MATH_FAULTS)
    if doc is not None:
        check_draft(doc)
        print("PASS  Draft title, 12 headings, selected formulas, links and unchecked consent")
        faults.update({name: val[2] for name, val in DRAFT_FAULTS.items()})
    for name, expected in faults.items():
        try:
            run_fault(name, doc)
        except Rejected as exc:
            require(str(exc) == expected, "unintended rejection for " + name + ": " + str(exc))
            print("REJECT", name, "-", exc)
        else:
            raise Rejected("negative control accepted: " + name)
    print("PASS ", len(faults), "negative controls rejected for the expected reasons")
    print("Scope: local polynomial identities and requested checks only. Global flatness is unresolved.")
    return 0


if __name__ == "__main__":
    try:
        sys.exit(main())
    except (Rejected, OSError, UnicodeError) as error:
        print("FAIL", error, file=sys.stderr)
        sys.exit(1)

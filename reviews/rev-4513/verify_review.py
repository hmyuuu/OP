#!/usr/bin/env python3
"""Independent exact checks for PC-1678, issue 4513. Python 3.9+.

No downloads. The default audit uses only the standard library. Optional
--pinned-dir validates the author's five files and manifest. Add --replay
to execute only the digest-verified checker in a disposable directory
(requires SymPy in the Python environment). --controls requires each named
mutant to exit 1 for the intended reason. The finite checks complement the
analytic arguments in review.md and cannot establish PDE existence.
"""
import argparse
import hashlib
import itertools
import os
import subprocess
import sys
import tempfile
from fractions import Fraction as Q
from pathlib import Path
from random import Random

PIN = "dbfaaf83305a10a1682f66962b434b5a8ac9c390"
MANIFEST = "4ff8dd8eacb5173426fc96b117f694751dc9777e3b5ee064e02b42d91d4c0a5d"
FILES = ("README.md", "PC1678.pdf", "PC1678.tex", "check.py", "checks.txt")
MUTANTS = {
    "current": "projection of K",
    "orientation": "regular-level flux direction",
    "ricci": "cut Ricci tensor",
    "maxwell": "transverse Maxwell derivative",
    "time": "cylindrical pullback",
    "throat": "throat current derivative",
    "ordinary": "ordinary inward flux",
    "reflection": "regular null coordinates",
    "flat": "flat barrier sign",
    "scale": "vanishing scaled height",
    "tilt": "negative strip edges",
    "decay": "uniform flat error",
    "momentum": "Codazzi source",
    "half": "staticity coefficient",
    "magnetic": "RN magnetic boundary",
    "charges": "independent charge pairs",
}


class Failure(Exception):
    pass


def require(truth, label):
    if not truth:
        raise Failure(label)


def pinned(root, run):
    def read(name, digest):
        f = root / name
        require(f.is_file() and not f.is_symlink(), "missing or linked " + name)
        data = f.read_bytes()
        require(hashlib.sha256(data).hexdigest() == digest, "SHA256 " + name)
        return data

    entries = read("SHA256SUMS", MANIFEST).decode("ascii").splitlines()
    require(len(entries) == len(FILES), "manifest length")
    print("PIN", PIN)
    data = {}
    for name, line in zip(FILES, entries):
        digest, path = line.split()
        require(path == name, "manifest name")
        data[name] = read(name, digest)
        print("OK", digest, name)
    if not run:
        return
    log = data["checks.txt"].splitlines(keepends=True)
    require(len(log) == 11 and log[0].strip() == b"check.py", "log format")
    with tempfile.TemporaryDirectory(prefix="pc1678-") as tmp:
        # Use only verified bytes. No repository modules are put on sys.path.
        Path(tmp, "check.py").write_bytes(data["check.py"])
        cmd = [sys.executable, "-B", "-s"]
        if sys.version_info >= (3, 11):
            cmd.append("-P")
        version = subprocess.check_output(
            cmd + ["-c", "import sympy; print(sympy.__version__)"], cwd=tmp, text=True)
        print("REPLAY Python", sys.version.split()[0], "SymPy", version.strip())
        result = subprocess.run(cmd + ["check.py"], cwd=tmp, capture_output=True, timeout=150)
    print("--- submitted stdout ---", flush=True)
    sys.stdout.buffer.write(result.stdout)
    sys.stdout.flush()
    if result.stderr:
        sys.stderr.buffer.write(result.stderr)
    require(result.returncode == 0 and not result.stderr, "submitted process")
    require(result.stdout == b"".join(log[1:]), "submitted stdout")
    print("--- exit 0, empty stderr, 10/10 byte match after filename ---")


def dot(a, b):
    return sum(x*y for x, y in zip(a, b))


def mv(a, v):
    return [dot(row, v) for row in a]


def matrix(n, fn):
    return [[fn(i, j) for j in range(n)] for i in range(n)]


def form(a, u, v):
    return dot(u, mv(a, v))


def pull(a, cols):
    return matrix(len(cols), lambda i, j: form(a, cols[i], cols[j]))


def inverse_det(a):
    """Gauss-Jordan with exact rational pivots."""
    n = len(a)
    rows = [[Q(x) for x in row] + [Q(i == j) for j in range(n)] for i, row in enumerate(a)]
    det = 1
    for j in range(n):
        k = next(i for i in range(j, n) if rows[i][j])
        if k != j:
            rows[k], rows[j] = rows[j], rows[k]
            det = -det
        pivot = rows[j][j]
        det *= pivot
        rows[j] = [x/pivot for x in rows[j]]
        for i in range(n):
            if i != j:
                rows[i] = [x-rows[i][j]*y for x, y in zip(rows[i], rows[j])]
    return [r[n:] for r in rows], det


def graph(mut):
    # Deliberately use a non-orthonormal spatial basis, including null and
    # spacelike stationary fields. Recover the density by solving H v = g(K,E).
    h = [[2, 1, 0], [1, 3, 1], [0, 1, 2]]
    hi, dh = inverse_det(h)
    count = 0
    kinds = set()
    for beta in ([0, 0, 0], [1, 0, 1], [1, 1, -1], [4, -2, 1]):
        b = mv(h, beta)
        gtt = dot(b, beta)-4
        g = [[gtt]+b] + [[b[i]]+h[i] for i in range(3)]
        kinds.add((gtt > 0)-(gtt < 0))
        for raw in itertools.product((-1, 0, 1), repeat=3):
            p = [Q(x, 6) for x in raw]
            c = 1+dot(beta, p)
            w = c*c-4*form(hi, p, p)
            if w <= 0 or c <= 0:
                continue
            cols = [[p[i]]+[int(i == j) for j in range(3)] for i in range(3)]
            inv, volume2 = inverse_det(pull(g, cols))
            require(volume2 == dh*w, "graph determinant")
            v = mv(inv, mv(cols, g[0]))
            num = [c*x-4*y for x, y in zip(beta, mv(hi, p))]
            sign = -1 if mut == "current" else 1
            require([w*x for x in v] == [sign*x for x in num], "projection of K")
            # Sylvester test of the full Hessian multiplied by W^3.
            H = matrix(3, lambda i, j: w*(beta[i]*beta[j]-4*hi[i][j])-num[i]*num[j])
            for k in (1, 2, 3):
                require((-1)**k * inverse_det([row[:k] for row in H[:k]])[1] > 0,
                        "strict concavity")
            count += 1
    require(kinds == {-1, 0, 1}, "K causal types")
    # Minkowski p=3/5, q=5/13, respective W=4/5,12/13. The removed
    # end is opposite to d(f-b) on the boundary of the sublevel layer.
    dq = Q(3, 5)-Q(5, 13)
    delta_j = -Q(3, 4)+Q(5, 12)
    require((1 if mut == "orientation" else -1)*dq*delta_j > 0,
            "regular-level flux direction")
    print("PASS graph determinant, projection, Hessian and flux,", count, "spacelike slopes")


def ricci(g, first, second):
    """Contract the all-lowered Riemann tensor. No inverse derivatives."""
    n = len(g)
    gi, _ = inverse_det(g)
    I = range(n)
    def connection(i, j):
        return [(first[i][k][j]+first[j][k][i]-first[k][i][j])/2 for k in I]
    lowered = matrix(n, connection)
    def component(j, l):
        result = 0
        for i, k in itertools.product(I, repeat=2):
            if not gi[i][k]:
                continue
            linear = (second[j][k][i][l]+second[i][l][j][k]
                      -second[j][l][i][k]-second[i][k][j][l])/2
            result += gi[i][k]*(linear + form(gi, lowered[i][l], lowered[j][k])
                                 - form(gi, lowered[i][k], lowered[j][l]))
        return result
    return matrix(n, component), lowered


def stress(F, g):
    gi, _ = inverse_det(g)
    raw = pull(gi, F)
    trace = sum(dot(a, b) for a, b in zip(gi, raw))
    return matrix(4, lambda i, j: 2*raw[i][j]-g[i][j]*trace/2)


def horizon(mut):
    # General two-jets, including nonzero angular Christoffel symbols and
    # mixed derivatives. All samples are reproducible and rational.
    rng = Random(4513)
    def number():
        return Q(rng.randrange(-9, 10), 3)
    I, A = range(4), range(2)
    gamma = [[2, 1], [1, 5]]
    ci, det = inverse_det(gamma)
    g = [[0, 1, 0, 0], [1, 0, 0, 0], [0, 0, 2, 1], [0, 0, 1, 5]]
    gi, _ = inverse_det(g)
    for trial in range(16):
        H, psi, D = number(), number(), number()
        if trial == 0:
            psi = D = Q(0)
        X, p, a = [[number(), number()] for _ in range(3)]
        dx = matrix(2, lambda i, j: number())
        def zero():
            return matrix(4, lambda i, j: Q(0))
        dg = [zero() for _ in I]
        dd = matrix(4, lambda i, j: zero())
        dd[1][1][0][0] = 2*H
        for i in A:
            dg[1][0][i+2] = dg[1][i+2][0] = X[i]
            for t in (1, 2, 3):
                val = dx[t-2][i] if t > 1 else number()
                for M in (dd[1][t], dd[t][1]):
                    M[0][i+2] = M[i+2][0] = val
        for i, j in ((2, 2), (2, 3), (3, 3)):
            for k in (1, 2, 3):
                dg[k][i][j] = dg[k][j][i] = number()
                for l in range(k, 4):
                    v = number()
                    for M in (dd[k][l], dd[l][k]):
                        M[i][j] = M[j][i] = v
        def cut(M):
            return [r[2:] for r in M[2:]]
        R, _ = ricci(g, dg, dd)
        S, C = ricci(gamma, [cut(m) for m in dg[2:]], [[cut(m) for m in r[2:]] for r in dd[2:]])
        Xup = mv(ci, X)
        DX = matrix(2, lambda i, j: dx[i][j]-dot(C[i][j], Xup))
        divX = sum(dot(row, grad) for row, grad in zip(ci, DX))
        sign = 1 if mut == "ricci" else -1
        for i, j in itertools.product(A, repeat=2):
            require(2*(R[i+2][j+2]-S[i][j]) == DX[i][j]+DX[j][i]+sign*X[i]*X[j],
                    "cut Ricci tensor")
        require(2*(R[0][1]-H) == divX-dot(X, Xup), "mixed Ricci")
        F = [[0, psi, 0, 0], [-psi, 0, *p], [0, -p[0], 0, D], [0, -p[1], -D, 0]]
        dF = zero()
        for i in A:
            dF[0][i+2], dF[i+2][0] = a[i], -a[i]
        E = stress(F, g)
        rho = psi**2+D**2/det
        require(E[0][1] == -rho and E[0][0] == 0, "horizon energy")
        require(cut(E) == matrix(2, lambda i, j: rho*gamma[i][j]), "angular stress")
        mag = cut(F)
        operator = matrix(2, lambda i, j: psi*(i == j)+dot(mag[i], ci[j]))
        require(operator[0][0]*operator[1][1]-operator[0][1]*operator[1][0] == rho,
                "inheritance determinant")
        require(E[1][2:] == [2*x for x in mv(operator, p)], "transverse stress")
        # Differentiate g F^up g = F, solving for the unknown derivative.
        up = pull(F, gi)
        tmp = matrix(4, lambda i, j: form(up, dg[1][i], g[j]))
        rhs = matrix(4, lambda i, j: dF[i][j]-tmp[i][j]+tmp[j][i])
        actual = pull(rhs, gi)[1][2:]
        sign = 1 if mut == "maxwell" else -1
        expect = mv(ci, [a[i]+sign*psi*X[i]+dot(mag[i], Xup) for i in A])
        require(actual == expect, "transverse Maxwell derivative")
    print("PASS Gaussian-null curvature, stress, invertibility and Maxwell derivative, 16 rational jets")


def ends(mut):
    # Pull back the full throat metric, allowing an angular cross term.
    G, C = Q(3), Q(2)
    gamma = [[2, 1], [1, 5]]
    for k in ([0, 0], [2, -3]):
        r = Q(1, 100)
        ka = mv(gamma, k)
        g = [[r*r*(dot(ka, k)-G*C*C), G, r*ka[0], r*ka[1]], [G, 0, 0, 0],
             [r*ka[0], 0, *gamma[0]], [r*ka[1], 0, *gamma[1]]]
        slope = (-1 if mut == "time" else 1)/(C*C*r)
        cols = [[1, 0, 0, 0], [slope, r, 0, 0], [0, 0, 1, 0], [0, 0, 0, 1]]
        new = pull(g, cols)
        hi, det = inverse_det([row[1:] for row in new[1:]])
        beta = mv(hi, new[0][1:])
        require(beta == [0, r*k[0], r*k[1]] and hi[0][0] == C*C/G and det == G*9/(C*C),
                "cylindrical pullback")
        require(dot(beta, new[0][1:])-new[0][0] == G*C*C*r*r, "throat lapse")
    # For both ends use log-radius differentiation. P=N^2 h^rr in
    # the graph variable (s or x). q is the corresponding graph slope.
    for n in (2, 3, 4, 5):
        for m in range(1, n):
            d, y = Q(m, n), Q(1, 64)
            radius = y**n
            for polarity in (1, -1):
                for throat in (True, False):
                    P = (C**4 if throat else Q(9))*radius**2
                    q = polarity*d*(-y**(-m) if throat else y**(m-n))
                    dq = (-d if throat else d-1)*q
                    W2 = 1-P*q*q
                    dW2 = -2*P*q*(q+dq)
                    Jnum = -P*q
                    scaled = -P*(2*q+dq)*W2-Jnum*dW2/2
                    require(W2 > 0, "spacelike radial barriers")
                    if throat:
                        expected = 2+d if mut == "throat" else 2-d
                        require(scaled == Jnum*(expected-P*q*q) and polarity*scaled > 0,
                                "throat current derivative")
                    else:
                        require(scaled == Jnum*(1+d-P*q*q) and polarity*scaled < 0,
                                "ordinary current derivative")
                        require((1 if mut == "ordinary" else -1)*polarity*Jnum > 0,
                                "ordinary inward flux")
            require(min(2, 3-d, 3-2*d, 4-3*d) > 2-d, "throat remainders")
    # Set a=exp(kappa*t) and test a basis of velocities plus a mixed one.
    for a, x, kap in itertools.product((Q(2, 5), Q(1), Q(5)), (Q(1, 5), Q(2)), (Q(1), Q(3))):
        for dt, dx in ((1, 0), (0, 1), (1, 1)):
            dplus = a*(dx+kap*x*dt)
            dminus = (dx-kap*x*dt)/a
            u, dv = kap*x*x/2, dt+dx/(kap*x)
            require(dplus*dminus == 2*kap*x*dx*dv-2*kap*u*dv*dv, "Rindler metric")
            factor = 2 if mut == "reflection" else 1
            require(2*u*dv == factor*x/a*dplus, "regular null coordinates")
    # Use independent derivatives of each power R^p. Compare R^2 J
    # against the normalized area flux, retaining both decaying signs.
    for n in (2, 3, 4):
        dp, R = Q(1, n), Q(8**n)
        for sign in (-1, 1):
            powers = [(-1, 1/R), (-1-dp, sign/(R*8))]
            deriv = sum(p*y/R for p, y in powers)
            second = sum(p*(p-1)*y/R**2 for p, y in powers)
            div = -second-2*deriv/R
            require(-deriv*R**2 == 1+sign*(1+dp)/8, "Euclidean area flux")
            target = sign if mut == "flat" else -sign
            require(div == target*dp*(1+dp)/(8*R**3), "flat barrier sign")
    print("PASS throat, ordinary and flat models, both barrier polarities and null extension")


def bounds(mut):
    d, d1 = Q(1, 2), Q(3, 4)
    a = 1 if mut == "scale" else 3
    require(min(a-1, a*(1-d)) > 0, "vanishing scaled height")
    require(d < d1 < 1 and (1-d1) > 0, "confining height exponent")
    b = Q(1, 10)
    offset = b/2 if mut == "tilt" else b/8
    require(all(offset-b*(z-2)**2 < 0 for z in (Q(3, 2), Q(5, 2))), "negative strip edges")
    require(offset-b*Q(1, 4)**2 >= b/16, "positive central strip")
    alpha = Q(3, 4)
    dp = Q(4, 5) if mut == "decay" else Q(1, 3)
    # B=O(R1) makes the second exponent d'-1, uniformly for R>=R1.
    require(max(dp-alpha, dp-1) < 0, "uniform flat error")
    require(1-2*alpha < 0 and 2*alpha > 1, "ADM boundary and integrability")
    for kap in (Q(1, 5), Q(5)):
        b = min(Q(1, 2), 1/(4*kap))
        h, strip = 3, 9/b
        require(kap*b < Q(1, 2) and 2-b > 0 and 2*h+2-b*strip < 0,
                "ordinary tilt strip")
    # Even the strict rational lower bound pi > 3 suffices for these A.
    for flux in (-25, 0, 41):
        A = Q(abs(flux)+3, 12)
        require(flux+12*A > 1 and flux-12*A < -1, "two-sided flat flux")
    print("PASS scaling e=L^-3, d=1/2, d1=3/4, alpha=3/4, d'=1/3, strip and flux margins")


def cross(a, b):
    return [a[i-2]*b[i-1]-a[i-1]*b[i-2] for i in range(3)]


def matter(mut):
    # Start with arbitrary covariant two-forms, not with E and B.
    g = matrix(4, lambda i, j: (-1 if i == 0 else 1)*int(i == j))
    rng = Random(1678)
    for trial in range(20):
        F = matrix(4, lambda i, j: Q(0))
        star = matrix(4, lambda i, j: Q(0))
        for i, j in itertools.combinations(range(4), 2):
            F[i][j] = Q(rng.randint(-9, 9), 7)
            F[j][i] = -F[i][j]
        for perm in itertools.permutations(range(4)):
            i, j, k, l = perm
            parity = sum(x > y for x, y in itertools.combinations(perm, 2))
            star[i][j] += (-1)**parity*g[k][k]*g[l][l]*F[k][l]/2
        E, B = [r[0] for r in F[1:]], [r[0] for r in star[1:]]
        K = [Q(5, 2), -3, 2, Q(7, 5)]
        L, Z = K[0], K[1:]
        T = stress(F, g)
        sign = -1 if mut == "momentum" else 1
        require(T[0][1:] == [2*sign*v for v in cross(E, B)], "Codazzi source")
        require(T[0][0] == dot(E, E)+dot(B, B), "energy condition")
        grad = mv(star, K)[1:]
        require(grad == [L*b+c for b, c in zip(B, cross(Z, E))], "potential sign")
        norm_A2 = Q(6)
        div_AZ = dot(Z, T[0][1:])-L*norm_A2
        factor = 1 if mut == "half" else Q(1, 2)
        require(dot(grad, B)-div_AZ/2 == L*(dot(B, B)+factor*norm_A2), "staticity coefficient")
    # Magnetically charged Reissner-Nordstrom. Divide both integrals by
    # 4*pi. Test a finite shell and include the outer potential term.
    for rp, rm, P in ((Q(2), Q(2), Q(2)), (Q(4), Q(1), Q(-2))):
        require(P*P == rp*rm, "RN charge")
        R = 11*rp
        inner_flux = P if mut == "magnetic" else -P
        boundary = (-P/rp)*inner_flux + (-P/R)*P
        bulk = P*P*(1/rp-1/R)
        require(boundary == bulk > 0, "RN magnetic boundary")
    # The two nonparallel charge pairs cannot be rotated onto one line,
    # even if their original magnetic fluxes sum to zero.
    a, b = (1, 1), (1, -1)
    rotatable = a[1]+b[1] == 0 if mut == "charges" else a[0]*b[1] == a[1]*b[0]
    require(not rotatable, "independent charge pairs")
    print("PASS stress and potential, 20 two-forms, RN shells of both types and charge obstruction")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--pinned-dir", type=Path)
    parser.add_argument("--replay", action="store_true")
    group = parser.add_mutually_exclusive_group()
    group.add_argument("--controls", action="store_true")
    group.add_argument("--mutate", choices=sorted(MUTANTS))
    args = parser.parse_args()
    if args.replay and args.pinned_dir is None:
        parser.error("--replay requires --pinned-dir")
    if args.pinned_dir is not None:
        pinned(args.pinned_dir, args.replay)
    for check in (graph, horizon, ends, bounds, matter):
        check(args.mutate)
    if args.controls:
        for name, expected in MUTANTS.items():
            proc = subprocess.run([sys.executable, "-IB", os.path.abspath(__file__), "--mutate", name],
                                  text=True, capture_output=True, timeout=60)
            print("CONTROL", name, "exit", proc.returncode, "|", proc.stderr.strip())
            require(proc.returncode == 1 and proc.stderr == "FAIL " + expected + "\n",
                    "control did not fail as specified: " + name)
        print(f"PASS {len(MUTANTS)}/{len(MUTANTS)} intended mutations rejected")
    print("PASS independent finite checks")


if __name__ == "__main__":
    try:
        main()
    except Failure as exc:
        print("FAIL", exc, file=sys.stderr)
        sys.exit(1)

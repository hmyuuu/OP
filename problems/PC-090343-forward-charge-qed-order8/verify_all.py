#!/usr/bin/env python3
"""Exact finite checks for the forward-charge calculation. No packages required."""
import sys
import os
from fractions import Fraction as F
from itertools import product, permutations

for name in ('OMP_NUM_THREADS', 'OPENBLAS_NUM_THREADS', 'RAYON_NUM_THREADS'):
    os.environ[name] = '1'
if not __debug__:
    raise SystemExit("Please run without -O")


def check(cond, msg):
    if not cond:
        raise ArithmeticError(msg)


def scale(a, v):
    return tuple(a*x for x in v)


def add(*vectors):
    return tuple(map(sum, zip(*vectors)))


sg = (1, -1, -1, -1)
idx = range(4)


def dot(p, q):
    return sum(s*x*y for s, x, y in zip(sg, p, q))


def sq(p):
    return dot(p, p)


def kron(a, b):
    return tuple(tuple(x*y for x in u for y in v) for u in a for v in b)


def times(a, b):
    return tuple(tuple(sum(x*y for x, y in zip(r, c) if x and y)
                       for c in zip(*b)) for r in a)


def mul(*mats):
    a = mats[0]
    for b in mats[1:]:
        a = times(a, b)
    return a


def lin(*terms):
    return tuple(tuple(sum(a*m[i][j] for a, m in terms)
                       for j in range(8)) for i in range(8))


def tr(*mats):
    m = mul(*mats)
    return sum(m[i][i] for i in range(8))*F(1, 2)


def bar(m):
    return mul(g[0], tuple(zip(*m)), g[0])


def slash(v):
    return lin(*[(sg[i]*v[i], g[i]) for i in idx])


I = ((1, 0), (0, 1))
X = ((0, 1), (1, 0))
Z = ((1, 0), (0, -1))
J = ((0, 1), (-1, 0))
unit = kron(kron(I, I), I)
# Realification of complex Dirac matrices. Last tensor factor represents i.
g = (kron(kron(Z, I), I), kron(kron(J, X), I),
     kron(kron(J, J), J), kron(kron(J, Z), I))
for i, j in product(idx, repeat=2):
    check(lin((1, times(g[i], g[j])), (1, times(g[j], g[i]))) ==
          lin((2*sg[i]*(i == j), unit)), "Clifford algebra")
print("Exact Clifford algebra +--- verified (realified trace divided by 2).")

P = (1, 0, 0, 1)
L = (1, 0, 0, -1)
z, u, d = F(1, 2), F(1, 8), F(1, 4)
x, y = 1-z-u, 1-d
r = F(6, 5)
t0 = z*r*r/4
hard = (scale(F(3, 20), (2, 0, -2, 0)),
        scale(F(3, 40), (5, 4, 0, -3)),
        scale(F(3, 20), (3, -2, 2, -1)))
A, B = scale(x, P), scale(y, L)
check(add(*hard) == add(A, B), "hard recoil")
check(all(sq(p) == 0 and p[0] > F(1, 5) for p in hard), "hard energies")
check(all(dot(p, q) > 0 for p, q in permutations(hard+(P, L), 2)), "gaps")
check(F(1, 3)<z<F(2, 3) and 1<r<F(3, 2) and F(1, 20)<t0<F(3, 5), "tag")
print(f"Recoil x={x}, y={y}, t0={t0}, hard energies " + " ".join(str(p[0]) for p in hard))


def lepton(p, q, i, j):
    return 2*(p[i]*q[j]+p[j]*q[i]-dot(p, q)*sg[i]*(i == j))


def split(s):
    # h parallel to P. Exact on-shell stereographic tag, no expansion in s.
    T = scale(z, (1+s*s, 2*s, 0, 1-s*s))
    h = scale(u, P)
    q = add(P, scale(-1, T))
    K = add(q, scale(-1, h))
    check(sq(T) == 0 and sq(K) == (1-u)*sq(q), "jet virtualities")
    # Dirac row after axial projection on the exchanged photon.
    rows = [lin((1, mul(g[i], slash(K))), (-L[i]*sq(K)/dot(q, L), unit))
            for i in idx]
    result = sum(sg[i]*sg[j]*lepton(P, T, i, j)*
                 tr(slash(h), rows[i], slash(L), bar(rows[j]))
                 for i, j in product(idx, repeat=2))
    return result/(dot(P, T)**2*dot(P, L))


values = [split(F(1, k)) for k in (3, 4, 7, 12, 19, 29, 101)]
check(set(values) == {F(85, 4)}, "projected splitting")
print(f"Projected jet trace / ((P.T)^2 P.L) = {values[0]} at seven rational tilts")


def radiation(c, e, k, omit=False):
    # gamma*(A+B) -> c + e(antifermion) + k. Couplings stripped.
    def vertex(i, j):
        return lin((1/(2*dot(c, k)), mul(g[j], slash(add(c, k)), g[i])),
                   (0 if omit else -1/(2*dot(e, k)), mul(g[i], slash(add(e, k)), g[j])))
    M = [[vertex(i, j) for j in idx] for i in idx]
    C, E = slash(c), slash(e)
    zero = lin((0, unit))
    for i in idx:
        v = lin(*[(sg[j]*k[j], M[i][j]) for j in idx])
        check(mul(C, v, E) == zero, "radiated-photon Ward identity")
    total = add(A, B)
    for j in idx:
        v = lin(*[(sg[i]*total[i], M[i][j]) for i in idx])
        check(mul(C, v, E) == zero, "annihilation-photon Ward identity")
    return sum(-sg[j]*sg[i]*sg[l]*lepton(A, B, i, l)*F(1, 2)*
               tr(C, M[i][j], E, bar(M[l][j]))
               for i, l, j in product(idx, repeat=3))/sq(total)**2


hard_values = [radiation(*perm) for perm in permutations(hard)]
check(min(hard_values) > 0 and sum(hard_values) == F(992, 9), "annihilation sign")
print("Hard spin averages in six permutations: " + " ".join(map(str, hard_values)))
print(f"Both Ward tests passed for all permutations. Sum = {sum(hard_values)}")
try:
    radiation(*hard, omit=True)
except ArithmeticError as exc:
    check(str(exc) == "radiated-photon Ward identity", "wrong negative control")
    print("Negative control (drop antifermion emission) rejected by the real-photon Ward test.")
else:
    raise ArithmeticError("negative control passed unexpectedly")


def det_weight(a, b, g1, g2, h1, h2):
    return (a*g1+b*g2)*(a*g1*h1*h1+b*g2*h2*h2)-(a*g1*h1+b*g2*h2)**2


for a, b, g1, g2, h1, h2 in product((0, F(1, 4), F(1, 3)), repeat=6):
    check(det_weight(a, b, g1, g2, h1, h2) == a*b*g1*g2*(h1-h2)**2, "variance")
print("729 variance checks, including single-occupancy zeros, passed.")

# Hard possibilities for active +/-B against B. Exponents ordered as a,b,c.
jet = (3, 3, 0)
back = (0, 2, 0)
annihilation = [(0, j, 6-j) for j in (2, 3, 4)]
other = [(0, 6, 0)]
soft = [(0, 2-j, j) for j in (0, 1, 2)]
pairs = [(h[1:], s[1:]) for h, s in product(annihilation+other, soft)
         if add(jet, back, h, s) == (3, 9, 4)]
check(pairs == [((2, 4), (2, 0)), ((3, 3), (1, 1)), ((4, 2), (0, 2))], "charges")
print("Surviving (hard, soft) charge exponents (b,c):", pairs)

# Interference of the radiative jet rows, projected with slash(D).
# P is the positive-beam momentum and L is D in the note.
def jet_ratio(t, residue=False, transpose=False):
    tilt = F(3, 5)
    T = scale(z, (1+tilt**2, 2*tilt, 0, 1-tilt**2))
    q = add(P, scale(-1, T))
    v = t**2
    k = scale(v, (1+t*t, 0, 2*t, 1-t*t))
    h = scale(u-v, P)
    ell = add(q, scale(-1, k))
    K = add(ell, scale(-1, h))
    check(sq(k) == 0 and sq(T) == 0 and sq(h) == 0 and
          sq(q)<0 and sq(ell)<0 and sq(K)<0, "radiative kinematics")

    def axial(j, transfer):
        if transpose:
            return lin((1, g[j]), (-L[j]/dot(transfer, L), slash(transfer)))
        return lin((1, g[j]), (-transfer[j]/dot(transfer, L), slash(L)))

    def interfere(A1, B1, A2, B2):
        return sum(sg[i]*sg[j]*tr(slash(T), A1[i], slash(P), bar(A2[j]))*
                   tr(slash(h), B1[i], slash(L), bar(B2[j]))
                   for i, j in product(idx, repeat=2))/2

    J = [axial(i, q) for i in idx]
    Bplain = [mul(g[i], slash(K)) for i in idx]
    born = F(85, 4)*dot(P, T)**2*dot(P, L)/(sq(q)*sq(add(q, scale(-u, P))))**2
    total = 0
    for ep in [(0, 1, 0, 0), (t, 0, 1, -t)]:
        check(dot(ep, k) == dot(ep, L) == 0 and sq(ep) == -1, "polarization")
        # Emit from A on one side and from the other flavor on the other.
        Aemit, Bemit = [], []
        for i in idx:
            a = axial(i, ell)
            if residue:
                # Coefficient of t^-3: take one derivative of the numerator
                # against the exterior spin sum. The t^-4 term annihilates it.
                dep = slash(L) if ep[1] == 0 else lin((0, unit))
                Aemit.append(lin((-F(1, 4), mul(a, slash(P), dep))))
                Bemit.append(lin((1/(4*u), mul(dep, slash(h), g[i], slash(K)))))
            else:
                Aemit.append(lin(
                    (1/(2*dot(T, k)), mul(slash(ep), slash(add(T, k)), a)),
                    (-1/(2*dot(P, k)), mul(a, slash(add(P, scale(-1, k))), slash(ep)))))
                Bemit.append(lin(
                    (1/(2*dot(h, k)), mul(slash(ep), slash(add(h, k)), g[i], slash(K))),
                    (1/sq(add(h, scale(-1, q))),
                     mul(g[i], slash(add(h, scale(-1, q))), slash(ep), slash(K)))))
        total += 2*interfere(J, Bemit, Aemit, Bplain)/(sq(q)*sq(ell)*sq(K)**2)
    return 4*(1 if residue else t**6)*total/born


limit = jet_ratio(F(0), residue=True)
check(limit == -8, "radiation residue")
print("Radiative jet: exact scaled double-pole interference / Born =", limit)
for den in (8, 32):
    ratio = jet_ratio(F(1, den))
    check(-9 < ratio < -7, "radiative sign at finite tilt")
    print(f"Radiative jet: finite t=1/{den}, scaled interference / Born = {ratio}")
bad = jet_ratio(F(0), residue=True, transpose=True)
check(bad == -F(64, 85) and bad != limit, "transposed axial projection control")
print(f"Transposed one-sided subtraction fails the normalized residue check ({bad}).")
print("Finite checks passed. Limits, tree estimates and cut completeness are analytic claims.")

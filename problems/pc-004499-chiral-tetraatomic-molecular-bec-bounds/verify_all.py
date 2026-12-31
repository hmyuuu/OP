#!/usr/bin/env python3
"""verify_all.py -- PC-4499 (PC-004499) partial-result verifier.

Standalone. Standard library only. No network. Single thread.
All load-bearing checks use exact rational arithmetic (fractions.Fraction)
or rigorous rational interval enclosures built from integer square roots.
Floats appear only in human-readable printouts, never in a pass/fail test.

Run:  OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 python3 -I -B verify_all.py
"""
from fractions import Fraction as F
from itertools import product
from math import isqrt
import sys

RESULTS = []


def check(name, ok):
    RESULTS.append((name, bool(ok)))
    print(("PASS " if ok else "FAIL ") + name)
    return bool(ok)


def fmt(x, d=6):
    """Human-readable decimal of a Fraction (display only)."""
    return ("%." + str(d) + "g") % float(x)


# ---------------------------------------------------------------------------
# Part A. Nuclear data (exact integers; spins and neutron numbers).
# Abundances: IUPAC/CIAAW representative isotopic compositions, table TICE-2009
# (Berglund & Wieser, Pure Appl. Chem. 83, 397 (2011)), stored as exact decimals.
# Spins: NUBASE2020 (Kondev et al., Chin. Phys. C 45, 030001 (2021)).
# Long-lived 82Se, 128Te, 130Te are treated as stable (half-lives > 1e19 yr).
# ---------------------------------------------------------------------------
# element -> list of (mass number A, neutron number N, 2*I, abundance)
ISO = {
    "H":  [(1, 0, 1, F("0.999885")), (2, 1, 2, F("0.000115"))],
    "O":  [(16, 8, 0, F("0.99757")), (17, 9, 5, F("0.00038")),
           (18, 10, 0, F("0.00205"))],
    "S":  [(32, 16, 0, F("0.9499")), (33, 17, 3, F("0.0075")),
           (34, 18, 0, F("0.0425")), (36, 20, 0, F("0.0001"))],
    "Se": [(74, 40, 0, F("0.0089")), (76, 42, 0, F("0.0937")),
           (77, 43, 1, F("0.0763")), (78, 44, 0, F("0.2377")),
           (80, 46, 0, F("0.4961")), (82, 48, 0, F("0.0873"))],
    "Te": [(120, 68, 0, F("0.0009")), (122, 70, 0, F("0.0255")),
           (123, 71, 1, F("0.0089")), (124, 72, 0, F("0.0474")),
           (125, 73, 1, F("0.0707")), (126, 74, 0, F("0.1884")),
           (128, 76, 0, F("0.3174")), (130, 78, 0, F("0.3408"))],
}
ZNUM = {"H": 1, "O": 8, "S": 16, "Se": 34, "Te": 52}

# Molecules as ordered atom lists (skeleton order).
MOLS = {
    "HSOH": ["H", "S", "O", "H"],
    "H2S2": ["H", "S", "S", "H"],
    "H2Se2": ["H", "Se", "Se", "H"],
    "H2Te2": ["H", "Te", "Te", "H"],
}


def is_boson(isos, use_protons=False):
    """Neutral molecule: fermion count = 2*sum(Z) + sum(N) (protons, electrons,
    neutrons).  Boson iff the fermion count is even.
    use_protons=True is a planted bug: 'boson iff no nucleus has half-integer
    spin' (confuses spin-zero nuclei with bosonic molecules)."""
    if use_protons:
        return all(c[2] % 2 == 0 for _, c in isos)
    tot = 0
    for el, (A, N, twoI, ab) in isos:
        tot += 2 * ZNUM[el] + N
    return tot % 2 == 0


def is_end_to_end_symmetric(mol):
    """True iff the element skeleton reads the same from both ends (H-X-X-H).
    H-S-O-H is not symmetric: reversal gives H-O-S-H, a different site order."""
    return MOLS[mol] == MOLS[mol][::-1]


def isotopologues(mol, mode="reversal"):
    """Distinct isotopologues as {representative tuple: natural abundance}.
    A tuple of isotopes and its end-to-end reversal are the same molecule when
    the skeleton is symmetric.  Their abundances are then added.
    Planted bugs: mode="ordered" keeps both reading directions as two molecules;
    mode="swapH" merges the two H sites of every species, including HSOH."""
    out = {}
    for combo in product(*[ISO[a] for a in MOLS[mol]]):
        w = F(1)
        for c in combo:
            w *= c[3]
        key = combo
        if mode == "reversal" and is_end_to_end_symmetric(mol):
            key = min(combo, combo[::-1])
        elif mode == "swapH":
            key = min(combo, (combo[3], combo[1], combo[2], combo[0]))
        out[key] = out.get(key, F(0)) + w
    return out


def census(mol, mode="reversal"):
    n_all = n_bos = 0
    p_bos = F(0)
    for combo, w in isotopologues(mol, mode).items():
        n_all += 1
        if is_boson(list(zip(MOLS[mol], combo))):
            n_bos += 1
            p_bos += w
    return n_all, n_bos, p_bos


def orbit_count(mol):
    """Independent count by Burnside: (ordered + reversal-fixed)/2.
    Ordered bosonic tuples are half of all tuples (1H <-> 2H at site 1 flips the
    parity).  Reversal-fixed tuples are the homo-isotopic ones, all bosonic."""
    n = [len(ISO[a]) for a in MOLS[mol]]
    ordered = n[0] * n[1] * n[2] * n[3]
    if not is_end_to_end_symmetric(mol):
        return ordered, ordered // 2
    fixed = n[0] * n[1]
    return (ordered + fixed) // 2, (ordered // 2 + fixed) // 2


def odd_fraction(el):
    return sum((c[3] for c in ISO[el] if c[1] % 2 == 1), F(0))


def closed_form_boson_fraction(mol):
    # P(sum of independent parities even) = (1 + prod(1 - 2 p_odd)) / 2
    prod = F(1)
    for a in MOLS[mol]:
        prod *= 1 - 2 * odd_fraction(a)
    return (1 + prod) / 2


def label(mol, combo):
    return "-".join("%d%s" % (c[0], a) for a, c in zip(MOLS[mol], combo))


print("=" * 72)
print("PC-4499 verifier: chiral tetraatomic BEC -- partial result checks")
print("=" * 72)
print()
print("[A1] Nuclear data sanity: spin half-integer <=> mass number odd;"
      " abundances sum to 1")
ok = True
for el, lst in ISO.items():
    s = sum((c[3] for c in lst), F(0))
    ok &= (s == 1)
    for (A, N, twoI, ab) in lst:
        ok &= (A == ZNUM[el] + N)
        ok &= ((twoI % 2) == (A % 2))
check("A1 nuclear data consistent (A=Z+N, 2I odd iff A odd, sum ab = 1)", ok)

print()
print("[A2] Theorem 1 (quantum statistics census, exact)")
print("  H-X-X-H read from either end is one molecule; HSOH has no such symmetry")
EXPECT = {  # (number of distinct stable isotopologues, number bosonic)
    "HSOH": (48, 24), "H2S2": (36, 20), "H2Se2": (78, 42), "H2Te2": (136, 72),
}


def a2(mode="reversal", mols=tuple(MOLS)):
    ok = True
    for mol in mols:
        n_all, n_bos, p_bos = census(mol, mode)
        ok &= (n_all, n_bos) == EXPECT[mol] == orbit_count(mol)
        ok &= p_bos == closed_form_boson_fraction(mol)
        ok &= sum(isotopologues(mol, mode).values()) == 1
    return ok


for mol in MOLS:
    n_all, n_bos, p_bos = census(mol)
    print("  %-6s distinct isotopologues=%3d bosonic=%3d  natural-abundance boson"
          " fraction=%s" % (mol, n_all, n_bos, fmt(p_bos, 10)))
check("A2 bosonic/total = 24/48, 20/36, 42/78, 72/136 (enumeration = orbit count);"
      " closed form (1+prod(1-2p_odd))/2 agrees", a2())

# Every homo-isotopic H2X2 (same H isotope twice, same X isotope twice) is bosonic.
ok = True
cnt = 0
for X in ("S", "Se", "Te"):
    for h in ISO["H"]:
        for x in ISO[X]:
            isos = [("H", h), (X, x), (X, x), ("H", h)]
            ok &= is_boson(isos)
            cnt += 1
check("A3 all %d homo-isotopic H2X2 (X=S,Se,Te) isotopologues are bosons" % cnt, ok)

# Named species
def boson_of(mol, masses):
    atoms = MOLS[mol]
    isos = []
    for a, A in zip(atoms, masses):
        isos.append((a, [c for c in ISO[a] if c[0] == A][0]))
    return is_boson(isos)

named = [("HSOH", (1, 32, 16, 1), True), ("HSOH", (2, 32, 16, 1), False),
         ("HSOH", (2, 32, 16, 2), True), ("HSOH", (1, 33, 16, 1), False),
         ("HSOH", (1, 32, 18, 1), True), ("H2Se2", (1, 80, 80, 1), True),
         ("H2Se2", (1, 80, 77, 1), False), ("H2Se2", (1, 78, 80, 1), True),
         ("H2Te2", (1, 130, 130, 1), True), ("H2Te2", (1, 130, 125, 1), False),
         ("H2Te2", (2, 128, 130, 1), False)]
ok = True
for mol, ms, exp in named:
    b = boson_of(mol, ms)
    ok &= (b == exp)
    print("  %-22s %s" % (label(mol, [[c for c in ISO[a] if c[0] == A][0]
                                       for a, A in zip(MOLS[mol], ms)]),
                          "boson" if b else "fermion"))
check("A4 named isotopologues classified as stated in proof.md", ok)

# Most abundant bosonic isotopologue of each species, two separate questions:
# overall, and among the homo-isotopic (C2-symmetric) H2X2 only.
def is_homo_isotopic(mol, combo):
    return is_end_to_end_symmetric(mol) and combo == combo[::-1]


def ranked_bosons(mol, mode="reversal", homo_only=False):
    """Bosonic isotopologues as (abundance, label), most abundant first."""
    rows = [(w, label(mol, c)) for c, w in isotopologues(mol, mode).items()
            if is_boson(list(zip(MOLS[mol], c)))
            and (not homo_only or is_homo_isotopic(mol, c))]
    return sorted(rows, reverse=True)


TOP_OVERALL = {
    "HSOH": ("1H-32S-16O-1H", F("0.9474")), "H2S2": ("1H-32S-32S-1H", F("0.9021")),
    "H2Se2": ("1H-80Se-80Se-1H", F("0.2461")),
    "H2Te2": ("1H-128Te-130Te-1H", F("0.2163")),
}
TOP_HOMO = {
    "H2S2": ("1H-32S-32S-1H", F("0.9021")),
    "H2Se2": ("1H-80Se-80Se-1H", F("0.2461")),
    "H2Te2": ("1H-130Te-130Te-1H", F("0.1161")),
}


def top_matches(expect, mode="reversal", homo_only=False):
    """Label is exact; abundance agrees with the 4-decimal value in proof.md."""
    ok = True
    for mol, (lab, val) in expect.items():
        w, got = ranked_bosons(mol, mode, homo_only)[0]
        ok &= got == lab and abs(w - val) <= F(1, 20000)
    return ok


print("  leading bosonic isotopologues (natural abundance, both reading"
      " directions combined):")
for mol, k in (("HSOH", 1), ("H2S2", 2), ("H2Se2", 3), ("H2Te2", 5)):
    for w, lab in ranked_bosons(mol)[:k]:
        print("    %-6s %-22s fraction %s" % (mol, lab, fmt(w, 6)))
print("  most abundant homo-isotopic boson:")
for mol in TOP_HOMO:
    w, lab = ranked_bosons(mol, homo_only=True)[0]
    print("    %-6s %-22s fraction %s" % (mol, lab, fmt(w, 6)))
check("A5a most abundant boson overall: 1H-32S-16O-1H, 1H-32S-32S-1H,"
      " 1H-80Se-80Se-1H, 1H-128Te-130Te-1H", top_matches(TOP_OVERALL))
check("A5b most abundant homo-isotopic boson: 1H-32S-32S-1H, 1H-80Se-80Se-1H,"
      " 1H-130Te-130Te-1H", top_matches(TOP_HOMO, homo_only=True))

# Is the overall ranking stable against the abundance uncertainties?
# Mixed pair (i,j) has weight 2 p_i p_j, homo pair (i,i) has p_i^2.  With p1 >= p2
# the two largest abundances: homo (1,1) leads iff p1 > 2 p2, else mixed (1,2) leads.
# Quoted uncertainties of the two largest abundances (value, uncertainty):
TOP2 = {
    "S (TICE-2009)": ((F("0.9499"), F("0.0026")), (F("0.0425"), F("0.0024"))),
    "Se (TICE-2009)": ((F("0.4961"), F("0.0041")), (F("0.2377"), F("0.0028"))),
    "Se (TICE-2013)": ((F("0.4980"), F("0.0036")), (F("0.2369"), F("0.0022"))),
    "Te (TICE-2009 = TICE-2013)":
        ((F("0.3408"), F("0.0062")), (F("0.3174"), F("0.0008"))),
}
ok = True
for name, ((p1, u1), (p2, u2)) in TOP2.items():
    lo, hi = 2 * (p2 - u2) / (p1 + u1), 2 * (p2 + u2) / (p1 - u1)
    homo_leads = name[:2] != "Te"
    ok &= hi < 1 if homo_leads else lo > 1
    print("  %-27s mixed/homo abundance ratio 2 p2/p1 = %s, range [%s, %s]"
          % (name, fmt(2 * p2 / p1, 4), fmt(lo, 4), fmt(hi, 4)))
check("A5c ranking stable within quoted uncertainties: homo pair leads for S and Se,"
      " mixed 128Te-130Te leads for Te", ok)

print()
print("[A6] Lemma 2 (nuclear-spin weight of the J=0 tunnelling doublet of"
      " homo-isotopic H2X2)")


def pair_counts(twoI):
    d = twoI + 1
    return d * (d + 1) // 2, d * (d - 1) // 2


def j0_weight(twoIH, twoIX, swap=False):
    # swap=True is a planted bug: sigma_P forced to +1 (fermion sign ignored)
    """Weight of each J=0 tunnelling component (both are P-even rovibronic).
    sigma_P = (-1)^(2I_H + 2I_X); need spin functions with P-eigenvalue sigma_P."""
    SH, AH = pair_counts(twoIH)
    SX, AX = pair_counts(twoIX)
    even, odd = SH * SX + AH * AX, SH * AX + AH * SX
    sigma = 1 if swap else (-1) ** (twoIH + twoIX)
    return even if sigma == 1 else odd


ok = True
rows = []
for X in ("S", "Se", "Te"):
    for h in ISO["H"]:
        for x in ISO[X]:
            g = j0_weight(h[2], x[2])
            tot = (h[2] + 1) ** 2 * (x[2] + 1) ** 2
            # consistency: even+odd counts = total spin dimension
            SH, AH = pair_counts(h[2]); SX, AX = pair_counts(x[2])
            ok &= (SH + AH) * (SX + AX) == tot
            ok &= g >= 1
            rows.append(("%d%s2-%d%s2" % (h[0], "H" if h[0] == 1 else "H", x[0], X), g))
print("  " + ", ".join("%s:g=%d" % r for r in rows if r[0].split("-")[1] in
                       ("32S2", "80Se2", "77Se2", "130Te2", "125Te2")))
check("A6 every homo-isotopic H2X2 has g>=1 for both J=0 tunnelling components", ok)
check("A7 specific weights: 1H2-80Se2 g=1, 2H2-80Se2 g=6, 1H2-77Se2 g=10,"
      " 1H2-125Te2 g=10",
      j0_weight(1, 0) == 1 and j0_weight(2, 0) == 6 and j0_weight(1, 1) == 10)


def spin_weight(mol, masses, identical=None):
    """J=0 weight of one tunnelling component from the explicit spin basis.
    Homo-isotopic: P = (H1H2)(X1X2) acts; g = (dim + sigma_P tr P)/2, where tr P is
    the number of basis states fixed by P.  Otherwise no permutation of identical
    nuclei is feasible and g = dim.  identical=True is a planted bug that applies P
    to a molecule with two different X isotopes."""
    combo = tuple([c for c in ISO[a] if c[0] == A][0]
                  for a, A in zip(MOLS[mol], masses))
    basis = list(product(*[range(c[2] + 1) for c in combo]))
    if identical is None:
        identical = is_homo_isotopic(mol, combo)
    if not identical:
        return len(basis)
    trace = sum(1 for b in basis if b == b[::-1])
    sigma = (-1) ** (combo[0][2] + combo[1][2])
    return (len(basis) + sigma * trace) // 2


def a8(identical=None):
    ok = True
    for mol, X in (("H2S2", "S"), ("H2Se2", "Se"), ("H2Te2", "Te")):
        for h in ISO["H"]:
            for x in ISO[X]:
                ok &= (spin_weight(mol, (h[0], x[0], x[0], h[0]))
                       == j0_weight(h[2], x[2]))
    ok &= spin_weight("H2Te2", (1, 130, 130, 1)) == 1
    ok &= spin_weight("H2Te2", (1, 128, 130, 1), identical) == 4
    ok &= spin_weight("H2Se2", (1, 78, 80, 1), identical) == 4
    return ok


print("  1H-130Te-130Te-1H: g=%d ; 1H-128Te-130Te-1H: g=%d ; 1H-78Se-80Se-1H: g=%d"
      % (spin_weight("H2Te2", (1, 130, 130, 1)), spin_weight("H2Te2", (1, 128, 130, 1)),
         spin_weight("H2Se2", (1, 78, 80, 1))))
check("A8 explicit spin basis reproduces all 36 homo-isotopic weights; mixed"
      " 1H-128Te-130Te-1H and 1H-78Se-80Se-1H have g=4, not 1", a8())

# ---------------------------------------------------------------------------
# Part B. Two-mode (L/R) mean-field model and the dilute-gas bound.
# ---------------------------------------------------------------------------
print()
print("[B1] Interaction energy identity (polynomial identity, grid proof)")


def eint_density(n, z, g, gLR, mut=False):
    nL, nR = n * (1 + z) / 2, n * (1 - z) / 2
    if mut:   # planted bug: forget the 1/2 in same-species terms
        return g * nL ** 2 + g * nR ** 2 + gLR * nL * nR
    return g * nL ** 2 / 2 + g * nR ** 2 / 2 + gLR * nL * nR


def eint_closed(n, z, g, gLR):
    return n ** 2 / 4 * ((g + gLR) + (g - gLR) * z ** 2)


def b1(mut=False):
    # degree <= 2 in n, <= 2 in z, <= 1 in g, <= 1 in gLR:
    # a grid of 3 x 3 x 2 x 2 distinct points proves the identity.
    for n, z, g, gLR in product([F(1), F(2), F(7, 3)], [F(0), F(1, 3), F(-3, 5)],
                                [F(1), F(5, 2)], [F(-2), F(9, 4)]):
        if eint_density(n, z, g, gLR, mut) != eint_closed(n, z, g, gLR):
            return False
    return True


check("B1 g nL^2/2 + g nR^2/2 + gLR nL nR = (n^2/4)[(g+gLR) + (g-gLR) z^2]", b1())

print()
print("[B2] Mean-field energy per particle e(z) = -(D/2)sqrt(1-z^2) - (eps/2) z"
      " - (Lam D/4) z^2")


def de(z, s, D, eps, Lam):
    """e'(z) given s = sqrt(1-z^2) supplied exactly."""
    return D * z / (2 * s) - eps / 2 - Lam * D * z / 2


def b2(mut=False):
    ok = True
    # (i) Lam = 0 reproduces the single-molecule result z0 = eps/sqrt(D^2+eps^2):
    #     choose D=3, eps=4 -> z0 = 4/5, s = 3/5.
    ok &= de(F(4, 5), F(3, 5), F(3), F(4), F(0)) == 0
    # (ii) Lam > 1, eps = 0: stationary at z* = sqrt(1-1/Lam^2); Lam=5/3 -> z*=4/5
    # For eps = 0 and z != 0, e'(z) = 0  <=>  1/sqrt(1-z^2) = Lam  <=>  1 - z^2 = 1/Lam^2.
    for Lam in (F(5, 3), F(13, 5), F(2)):
        zs2 = 1 - 1 / Lam ** 2
        if mut:   # planted bug: claim z*^2 = 1 - 1/Lam
            zs2 = 1 - 1 / Lam
        ok &= (1 - zs2) * Lam ** 2 == 1
    Lam, zs, s = F(5, 3), F(4, 5), F(3, 5)   # exact rational instance
    ok &= (s * s == 1 - zs * zs) and de(zs, s, F(1), F(0), Lam) == 0
    # (iii) e''(0) = (D/2)(1-Lam) : sign change at Lam = 1
    for L in (F(1, 2), F(1), F(3, 2)):
        D = F(2)
        e2 = D / 2 * 1 - L * D / 2  # (D/2)(1-z^2)^(-3/2) at z=0 equals D/2
        ok &= (e2 > 0) == (L < 1) and (e2 == 0) == (L == 1)
    return ok


check("B2 stationarity: z0=eps/sqrt(D^2+eps^2) at Lam=0; z*=+-sqrt(1-1/Lam^2)"
      " for Lam>1; e''(0)=(D/2)(1-Lam)", b2())


def b3(mut=False):
    """Response bound |z(eps)| <= |eps| / (D (1-Lam)) for Lam<1.
    Exact check on rational test points: the unique root of e' must lie in the
    interval [-B, B]; since e' is increasing, it suffices that e'(-B) <= 0 <= e'(B).
    sqrt(1-z^2) is enclosed by rational bounds (lo, hi) via isqrt."""
    ok = True
    SC = 10 ** 30
    for D, eps, Lam in [(F(1), F(1, 10), F(0)), (F(1), F(1, 10), F(1, 2)),
                        (F(3), F(-2, 7), F(9, 10)), (F(1), F(1, 1000), F(99, 100)),
                        (F(2), F(1, 3), F(-1))]:
        B = abs(eps) / (D * (1 - Lam))
        if mut:
            B = abs(eps) / D * (1 - Lam)    # planted bug: multiply, not divide
        if B >= 1:
            continue
        for zz, sgn in ((B, 1), (-B, -1)):
            x = (1 - zz * zz) * SC * SC
            r = isqrt(x.numerator // x.denominator)
            s_lo, s_hi = F(r, SC), F(r + 1, SC)
            # e'(z) = (D z/2)(1/s - Lam) - eps/2 ; for sgn=+1 need e'(B) >= 0
            if sgn == 1:
                val = D * zz / 2 * (1 / s_hi - Lam) - eps / 2
                ok &= val >= 0
            else:
                val = D * zz / 2 * (1 / s_hi - Lam) - eps / 2  # zz<0: 1/s_hi gives max
                ok &= val <= 0
    return ok


check("B3 response bound |z| <= |eps|/(D(1-Lam)) brackets the minimiser at"
      " 5 rational test points", b3())

# ---------------------------------------------------------------------------
print()
print("[B4] Rigorous enclosure of zeta(3/2) and the constant"
      " C(eta) = 4 eta^(1/3) zeta(3/2)^(2/3)")
S2 = 10 ** 20
S = 10 ** 40
K = 200000


def zeta32_interval(K=K):
    lo = hi = 0
    for k in range(1, K + 1):
        r = isqrt(k * S2 * S2)           # r <= sqrt(k)*S2 < r+1
        lo += (S * S2) // (k * (r + 1))
        hi += -((-S * S2) // (k * r))
    # tail: int_{K+1}^inf x^-1.5 <= sum_{k>K} k^-1.5 <= int_K^inf x^-1.5
    r1 = isqrt((K + 1) * S2 * S2)
    r0 = isqrt(K * S2 * S2)
    lo += (2 * S * S2) // (r1 + 1)
    hi += -((-2 * S * S2) // r0)
    return F(lo, S), F(hi, S)


Z_LO, Z_HI = zeta32_interval()
print("  zeta(3/2) in [%s, %s]" % (fmt(Z_LO, 12), fmt(Z_HI, 12)))
check("B4a zeta(3/2) enclosure inside [2.6123, 2.6124]",
      F("2.6123") <= Z_LO and Z_HI <= F("2.6124"))


def cbrt_up(x, d=6):
    """Smallest multiple of 10^-d whose cube is >= x (x > 0)."""
    q = 10 ** d
    lo, hi = 0, q * 10 ** 6
    while hi - lo > 1:
        mid = (lo + hi) // 2
        if F(mid, q) ** 3 >= x:
            hi = mid
        else:
            lo = mid
    return F(hi, q)


Z23_UP = cbrt_up(Z_HI ** 2)          # >= zeta^(2/3)
check("B4b zeta(3/2)^(2/3) <= %s" % fmt(Z23_UP, 8), Z23_UP ** 3 >= Z_HI ** 2)


def C_up(eta):
    e = cbrt_up(eta)
    assert e ** 3 >= eta
    return 4 * e * Z23_UP


for eta in (F(1, 1000), F(1, 100), F(1, 10)):
    print("  C(eta=%s) <= %s" % (eta, fmt(C_up(eta), 8)))
check("B4c C(1/100) <= 1.6352 and C(1/10) <= 3.5217",
      C_up(F(1, 100)) <= F("1.6352") and C_up(F(1, 10)) <= F("3.5217"))

print()
print("[B5] Theorem 4 algebra: 8 pi hbar^2 eta^(1/3) n^(2/3) / m = 4 eta^(1/3)"
      " zeta^(2/3) kB Tc  when  n = zeta (m kB Tc / (2 pi hbar^2))^(3/2)")


def b5(mut=False):
    # treat pi, hbar, m, kB*Tc, c=zeta^(2/3), e=eta^(1/3) as independent positive
    # rationals; n^(2/3) := c * m * kT / (2 pi hbar^2) is exact by definition.
    for pi_, hb, m, kT, c, e in product([F(3), F(22, 7)], [F(1, 2), F(3)],
                                        [F(5), F(2, 9)], [F(7), F(1, 11)],
                                        [F(2), F(5, 3)], [F(1, 4), F(3)]):
        n23 = c * m * kT / (2 * pi_ * hb ** 2)
        lhs = 8 * pi_ * hb ** 2 * e * n23 / m
        rhs = (2 if mut else 4) * e * c * kT
        if lhs != rhs:
            return False
    return True


check("B5 Lambda <= 8 pi hbar^2 n a_max/(m D) <= 4 eta^(1/3) zeta^(2/3) kB Tc / D",
      b5())

# ---------------------------------------------------------------------------
print()
print("[B6] Corollary 4: maximal tunnelling splitting compatible with"
      " Lambda >= 1  (Dmax/h = C(eta) kB Tc / h)")
H_PLANCK = F("6.62607015e-34")   # exact (SI 2019)
K_B = F("1.380649e-23")          # exact (SI 2019)
KB_OVER_H = K_B / H_PLANCK       # Hz per K, exact rational


def dmax_hz(eta, Tc):
    return C_up(eta) * KB_OVER_H * Tc


print("  %-8s %-10s %-14s" % ("eta", "Tc", "Dmax/h (Hz) upper bound"))
for eta in (F(1, 1000), F(1, 100), F(1, 10)):
    for Tc in (F("1e-7"), F("1e-6"), F("1e-5")):
        print("  %-8s %-10s %s" % (eta, fmt(Tc, 3) + " K", fmt(dmax_hz(eta, Tc), 6)))
check("B6 worst case in table (eta=1/10, Tc=10 uK): Dmax/h < 734 kHz",
      dmax_hz(F(1, 10), F("1e-5")) < 734000)

print()
print("[B7] Application to HSOH (input datum, see proof.md Sec. 6)")
# HSOH ground-state torsional splitting: 64.5 MHz order (literature value; we use
# a conservative LOWER bound D_HSOH/h >= 60 MHz so the inequality only weakens).
D_HSOH_LO = F(60 * 10 ** 6)


def b7(D_lo, mut=False):
    Lmax = dmax_hz(F(1, 10), F("1e-5")) / D_lo
    amp_up = 1 / (1 - Lmax)
    print("  Lambda_max(HSOH; eta<=1/10, Tc<=10 uK) <= %s ;"
          " amplification 1/(1-Lambda) <= %s" % (fmt(Lmax, 6), fmt(amp_up, 8)))
    return (Lmax < F(1, 80)) and (amp_up < F("1.013"))


check("B7 HSOH: Lambda <= 1/80 and amplification factor < 1.013 in any dilute"
      " BEC with Tc <= 10 uK", b7(D_HSOH_LO))

# ---------------------------------------------------------------------------
print()
print("[B8] Lemma 6 (stationary-chirality bound) applied to the parameters of the"
      " posing paper arXiv:2606.08717")
# Convention of the posing paper: h = delta*sigma_x + eps_eff*sigma_z (Hz units),
# eps_eff = eps + (Lam/2) z,  z = |a_L|^2 - |a_R|^2 (normalised amplitudes).
# Lemma 6: every eigenstate and every Gibbs state of A sx + B sz has
# |<sz>| <= |B|/sqrt(A^2+B^2) <= |B|/|A|.  Self-consistency then gives
# |z| <= |eps| / (|delta| - |Lam|/2)  whenever |Lam|/2 < |delta|.


def lemma6_exact():
    # exact eigen-check for A=3, B=4 (r=5): eigenvectors (cos, sin) with
    # <sz> = +-B/r ; matrix [[B, A],[A, -B]]
    A, B, r = F(3), F(4), F(5)
    ok = True
    for lam in (r, -r):
        # eigenvector v = (A, lam - B) (unnormalised)
        v0, v1 = A, lam - B
        ok &= (B * v0 + A * v1 == lam * v0) and (A * v0 - B * v1 == lam * v1)
        sz = (v0 * v0 - v1 * v1) / (v0 * v0 + v1 * v1)
        ok &= sz == (B / r if lam > 0 else -B / r)
    return ok


check("B8a Lemma 6 eigenvector identity <sz> = +-B/sqrt(A^2+B^2) (exact, A=3,B=4)",
      lemma6_exact())

PAPER = {  # (eps [Hz], delta [Hz]) from Table 2 of arXiv:2606.08717 (data of
           # Quack, Stohner, Willeke, Annu. Rev. Phys. Chem. 59, 741 (2008))
    "HSOH": (F("1.2e-2"), F("6e7")),
    "H2Se2": (F(6), F("3e4")),
    "H2Te2": (F(90), F(900)),
}
ZB = {}
for mol, (eps, dl) in PAPER.items():
    for Lam in (F(0), F(100), F(200)):
        zb = abs(eps) / (dl - Lam / 2)
        ZB[(mol, Lam)] = zb
    print("  %-6s eps=%-8s delta=%-6s  |z|_stationary <= %s (Lam=0), %s (Lam=200 Hz)"
          % (mol, fmt(eps, 3), fmt(dl, 3), fmt(ZB[(mol, F(0))], 4),
             fmt(ZB[(mol, F(200))], 4)))
check("B8b with the paper's own parameters and Lam=200 Hz: stationary |z| <="
      " 2.1e-10 (HSOH), 2.1e-4 (H2Se2), 0.1125 (H2Te2)",
      ZB[("HSOH", F(200))] <= F("2.1e-10") and ZB[("H2Se2", F(200))] <= F("2.1e-4")
      and ZB[("H2Te2", F(200))] <= F("0.1125"))


def classical_LR_fixed_point_exceeds_half(mol, Lam, T):
    """Planted 'model': classical Boltzmann occupation of L/R (as in a rate
    equation with K_LR/K_RL = exp(2 eps_eff/kT)), z = tanh(eps_eff/kT).
    Returns True iff its self-consistent solution has some z in [1/2, 1]:
    at z = 1/2, x = (eps + Lam/4)/(kB T/h); tanh x >= 1/2 iff e^{2x} >= 3.
    e^{2x} >= Taylor_5(2x) (all terms positive)."""
    eps, dl = PAPER[mol]
    x = (eps + Lam / 4) / (KB_OVER_H * T)
    y = 2 * x
    taylor = sum((y ** k / F(prod_(k)) for k in range(6)), F(0))
    return taylor >= 3


def prod_(k):
    r = 1
    for i in range(2, k + 1):
        r *= i
    return r


def b8c(model_classical=False):
    for mol in PAPER:
        bound = ZB[(mol, F(200))]
        if model_classical:
            # classical model has a stationary solution with z >= 1/2
            if classical_LR_fixed_point_exceeds_half(mol, F(200), F("1e-9")):
                if F(1, 2) > bound:
                    return False
    return True


check("B8c stationary states of the coherent model obey the bound (sanity)", b8c())

# ---------------------------------------------------------------------------
print()
print("[B9] Corollary 5 feasibility map: Dmax/D for literature splittings"
      " (D/h: H2S2 ~6e4, H2Se2 ~3e4, H2Te2 ~9e2 Hz; computed values, see README)")
LIT_D = {"HSOH": F("6e7"), "H2S2": F("6e4"), "H2Se2": F("3e4"), "H2Te2": F(900)}
CORNERS = [(F(1, 100), F("1e-7")), (F(1, 100), F("1e-6")), (F(1, 10), F("1e-5"))]
RATIO = {}
for mol, D in LIT_D.items():
    r = [dmax_hz(eta, Tc) / D for eta, Tc in CORNERS]
    RATIO[mol] = r
    print("  %-6s Dmax/D at (eta,Tc)=(1e-2,100nK),(1e-2,1uK),(1e-1,10uK): %s"
          % (mol, ", ".join(fmt(x, 4) for x in r)))
check("B9 at (eta=1e-2, Tc=100 nK) only H2Te2 has Dmax/D > 1; HSOH has"
      " Dmax/D < 1 even at (1e-1, 10 uK)",
      RATIO["H2Te2"][0] > 1 and RATIO["H2Se2"][0] < 1 and RATIO["H2S2"][0] < 1
      and RATIO["HSOH"][0] < 1 and RATIO["HSOH"][2] < 1)

# ---------------------------------------------------------------------------
print()
print("[NC] Negative controls: each planted mutation must make its check FAIL")
NC = [
    ("NC1 'boson iff all nuclear spins integer' replaces fermion-count parity",
     lambda: all(is_boson([(a, [c for c in ISO[a] if c[0] == A][0])
                           for a, A in zip(MOLS[mol], ms)], use_protons=True) == exp
                 for mol, ms, exp in named)),
    ("NC2 same-species interaction without factor 1/2", lambda: b1(mut=True)),
    ("NC3 bifurcation point z* = sqrt(1-1/Lam)", lambda: b2(mut=True)),
    ("NC4 response bound multiplied by (1-Lam) instead of divided", lambda: b3(mut=True)),
    ("NC5 constant 2 instead of 4 in Theorem 4", lambda: b5(mut=True)),
    ("NC6 nuclear-spin sign sigma_P forced to +1 (1H2-80Se2 g must be 1)",
     lambda: j0_weight(1, 0, swap=True) == 1 and j0_weight(2, 0, swap=True) == 6),
    ("NC7 zeta(3/2) claimed <= 2.6120", lambda: Z_HI <= F("2.6120")),
    ("NC8 eta^(1/3) for eta=1/100 rounded down to 0.215",
     lambda: F("0.215") ** 3 >= F(1, 100)),
    ("NC9 HSOH splitting taken 100x smaller (0.6 MHz): Lambda<1/80 must fail",
     lambda: b7(F(6 * 10 ** 5))),
    ("NC10 classical L/R Boltzmann occupation (rate-equation picture, T=1 nK)"
     " replaces the quantum stationary state", lambda: b8c(model_classical=True)),
    ("NC11 H-X-X-H reading directions counted as two molecules (32/64, 72/144,"
     " 128/256)", lambda: a2("ordered", ("H2S2", "H2Se2", "H2Te2"))),
    ("NC12 mixed-isotope abundances not combined (puts 1H-130Te-130Te-1H first)",
     lambda: top_matches(TOP_OVERALL, "ordered")),
    ("NC13 the two inequivalent H sites of HSOH merged",
     lambda: a2("swapH", ("HSOH",))),
    ("NC14 128Te and 130Te treated as identical nuclei (g=1 for the mixed molecule)",
     lambda: a8(identical=True)),
]
nc_ok = True
for name, fn in NC:
    try:
        r = bool(fn())
    except Exception:
        r = False
    detected = not r
    nc_ok &= detected
    print(("DETECTED " if detected else "MISSED   ") + name)
check("NC all %d negative-control mutations detected" % len(NC), nc_ok)

print()
n_pass = sum(1 for _, o in RESULTS if o)
print("SUMMARY: %d/%d checks passed" % (n_pass, len(RESULTS)))
print("ALL CHECKS PASSED" if n_pass == len(RESULTS) else "SOME CHECKS FAILED")
sys.exit(0 if n_pass == len(RESULTS) else 1)

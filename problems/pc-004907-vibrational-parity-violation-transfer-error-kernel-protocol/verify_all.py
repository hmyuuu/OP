#!/usr/bin/env python3
"""PC-4907 verifier (stdlib only, zero network, single thread, exact rational / interval arithmetic).

Run:  OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 python3 -I -B verify_all.py

Sections
  A  Morse exact vibrational layer (Theorem 2): Laguerre-Gamma moments vs hypervirial recursion,
     closed forms <u> = <u^2> = (n+1/2)/lam, <u^3>, exactness of the perturbative formula.
  B  Harmonic + cubic first-order kernel (Theorem 3): exact Rayleigh-Schroedinger sums.
  C  Transfer identity, offset invariance, sharp Lipschitz/W1 bound (Theorem 1), discrete exact form.
  D  Conditioning (Theorem 4) and published-data demonstration (arXiv:2102.09897 Tables II, IV, S23).
  E  Negative controls (>= 8 mutations; every one must FAIL its check).
All numbers are Fractions; intervals are closed Fraction intervals. No floats are used in any check.
"""
from fractions import Fraction as Fr
from math import factorial
import sys

FAILS = []
NCHECK = [0]


def check(name, ok):
    NCHECK[0] += 1
    print("[%s] %s" % ("PASS" if ok else "FAIL", name))
    if not ok:
        FAILS.append(name)


def dec(x, nd=6):
    """Exact Fraction -> fixed-point decimal string, round half away from zero."""
    x = Fr(x)
    s = "-" if x < 0 else ""
    x = abs(x)
    q = x * 10 ** nd
    n = q.numerator // q.denominator
    if (q - n) * 2 >= 1:
        n += 1
    ip, fp = divmod(n, 10 ** nd)
    if n == 0:
        s = ""
    return "%s%d.%0*d" % (s, ip, nd, fp) if nd > 0 else "%s%d" % (s, ip)


# ----------------------------------------------------------------------------- intervals
class Iv:
    __slots__ = ("lo", "hi")

    def __init__(self, lo, hi=None):
        lo = Fr(lo)
        hi = lo if hi is None else Fr(hi)
        assert lo <= hi
        self.lo, self.hi = lo, hi

    @staticmethod
    def c(x):
        return x if isinstance(x, Iv) else Iv(x)

    def __add__(s, o):
        o = Iv.c(o)
        return Iv(s.lo + o.lo, s.hi + o.hi)

    __radd__ = __add__

    def __neg__(s):
        return Iv(-s.hi, -s.lo)

    def __sub__(s, o):
        return s + (-Iv.c(o))

    def __rsub__(s, o):
        return Iv.c(o) - s

    def __mul__(s, o):
        o = Iv.c(o)
        p = [s.lo * o.lo, s.lo * o.hi, s.hi * o.lo, s.hi * o.hi]
        return Iv(min(p), max(p))

    __rmul__ = __mul__

    def __truediv__(s, o):
        o = Iv.c(o)
        assert o.lo > 0 or o.hi < 0, "division by interval containing 0"
        return s * Iv(1 / o.hi, 1 / o.lo)

    def __rtruediv__(s, o):
        return Iv.c(o) / s

    def contains(s, x):
        return s.lo <= x <= s.hi

    def mag(s):
        return max(abs(s.lo), abs(s.hi))

    def mig(s):
        return Fr(0) if s.lo <= 0 <= s.hi else min(abs(s.lo), abs(s.hi))

    def __repr__(s):
        return "[%s, %s]" % (dec(s.lo, 5), dec(s.hi, 5))


def iabs(I):
    return Iv(I.mig(), I.mag())


# ============================================================================ A. Morse layer
def rising(x, m):
    r = Fr(1)
    for t in range(m):
        r *= x + t
    return r


def morse_moments_laguerre(lam, n, kmax, s_shift=Fr(0)):
    """<y^k>_n, k = 0..kmax, for Morse V = D(1 - y)^2, y = exp(-a x), lam = sqrt(2 mu D)/(a hbar).
    Eigenfunction: z^s e^{-z/2} L_n^{(2s)}(z), z = 2 lam y, s = lam - n - 1/2 (+ s_shift for a mutation).
    <z^k> = sum_ij c_i c_j Gamma(2s+k+i+j) / sum_ij c_i c_j Gamma(2s+i+j); Gamma ratios are rising factorials."""
    s = lam - n - Fr(1, 2) + s_shift
    al = 2 * s
    assert al > 0
    c = [(-1) ** j * rising(al + j + 1, n - j) / factorial(n - j) / factorial(j) for j in range(n + 1)]

    def I(k):
        return sum(c[i] * c[j] * rising(al, k + i + j) for i in range(n + 1) for j in range(n + 1))

    I0 = I(0)
    return [I(k) / I0 / (2 * lam) ** k for k in range(kmax + 1)]


def morse_moments_hypervirial(lam, n, kmax, sign_fppp=1):
    """Recursion (2k+2) m_{k+2} = (4k+2) m_{k+1} + [2k(eps-1) + sign*k^3/(2 lam^2)] m_k  (D = a = 1),
    m_0 = 1, m_1 = 1 - nu/lam (Hellmann-Feynman + Ehrenfest), eps = 1 - (1 - nu/lam)^2."""
    nu = n + Fr(1, 2)
    w = 1 - nu / lam
    eps = 1 - w * w
    m = [Fr(1), w]
    for k in range(0, kmax - 1):
        m.append(((4 * k + 2) * m[k + 1] + (2 * k * (eps - 1) + sign_fppp * Fr(k ** 3) / (2 * lam * lam)) * m[k])
                 / (2 * k + 2))
    return m[: kmax + 1]


def u_moments(ym, K):
    """<u^k> from <y^j>, u = 1 - y."""
    out = []
    for k in range(K + 1):
        out.append(sum(Fr(factorial(k), factorial(j) * factorial(k - j)) * (-1) ** j * ym[j] for j in range(k + 1)))
    return out


def u3_closed(lam, n):
    nu = n + Fr(1, 2)
    w = 1 - nu / lam
    return 1 - w * (6 - 2 * w * w + 1 / (2 * lam * lam)) / 4


LAMS = [Fr(41, 2), Fr(77, 4), Fr(25, 3), Fr(61, 2), Fr(13, 2)]


def section_A():
    print("== A. Morse exact vibrational layer")
    ok_rec = ok_u12 = ok_u3 = True
    count = 0
    for lam in LAMS:
        nmax = min(5, int(lam - Fr(1, 2)) - 1)
        for n in range(nmax + 1):
            L = morse_moments_laguerre(lam, n, 6)
            H = morse_moments_hypervirial(lam, n, 6)
            ok_rec &= (L == H)
            U = u_moments(L, 3)
            nu = n + Fr(1, 2)
            ok_u12 &= (U[1] == nu / lam and U[2] == nu / lam)
            ok_u3 &= (U[3] == u3_closed(lam, n))
            count += 1
    check("A1 Laguerre-Gamma moments <y^k>, k<=6, equal hypervirial recursion exactly (%d states)" % count, ok_rec)
    check("A2 <u>_n = <u^2>_n = (n+1/2)/lam exactly (all states)", ok_u12)
    check("A3 <u^3>_n = 1 - w(6 - 2w^2 + 1/(2 lam^2))/4, w = 1-(n+1/2)/lam (all states)", ok_u3)

    # A4: overtone structure: with E_PV = p0 + p1 u + p2 u^2 the levels are exactly linear in n
    lam = Fr(41, 2)
    p0, p1, p2 = Fr(-7, 3), Fr(5, 11), Fr(-2, 13)
    lev = []
    for n in range(6):
        U = u_moments(morse_moments_laguerre(lam, n, 2), 2)
        lev.append(p0 * U[0] + p1 * U[1] + p2 * U[2])
    diffs = [lev[i + 1] - lev[i] for i in range(5)]
    check("A4 quadratic-in-u PV curve: E_n linear in n, step (p1+p2)/lam = %s" % dec((p1 + p2) / lam, 9),
          all(d == (p1 + p2) / lam for d in diffs))

    # A5: the second-order perturbative formula (derivative convention) is EXACT on this class.
    ok = morse_pt_exact(convention="derivative")
    check("A5 dE(1<-0) = (hbar/2mu w)(P2 - P1 V3/(mu w^2)) is exact for Morse + quadratic-in-u E_PV", ok)

    # A6: u^3 term: exact transition increment vs leading 3/lam^2
    lam = Fr(61, 2)
    d3 = u3_closed(lam, 1) - u3_closed(lam, 0)
    lead = 3 / lam ** 2
    ok = True
    for lam_ in LAMS:
        ok &= (u3_closed(lam_, 1) - u3_closed(lam_, 0) == Fr(3) / lam_ ** 2 - Fr(3, 2) / lam_ ** 3)
    check("A6 <u^3>_1-<u^3>_0 = 3/lam^2 - 3/(2 lam^3) exactly (lam=61/2: %s; leading 3/lam^2 = %s)"
          % (dec(d3, 9), dec(lead, 9)), ok)


def morse_pt_exact(convention="derivative", k3_sign=1):
    # hbar = 1, mu = 2, D = 9, a = 1/3  ->  lam = sqrt(2 mu D)/a = 18, omega = a sqrt(2D/mu) = 1
    mu, D, a = Fr(2), Fr(9), Fr(1, 3)
    lam, om = Fr(18), Fr(1)
    assert lam * lam * a * a == 2 * mu * D and om * om == a * a * 2 * D / mu
    ok = True
    for (p1, p2) in [(Fr(3, 7), Fr(-5, 9)), (Fr(-2), Fr(1, 3)), (Fr(1), Fr(0))]:
        U0 = u_moments(morse_moments_laguerre(lam, 0, 2), 2)
        U1 = u_moments(morse_moments_laguerre(lam, 1, 2), 2)
        exact = p1 * (U1[1] - U0[1]) + p2 * (U1[2] - U0[2])
        P1 = p1 * a                      # dE/dx at 0
        P2 = -p1 * a * a + 2 * p2 * a * a  # d2E/dx2 at 0
        k = 2 * D * a * a                 # V''(0)
        V3 = -6 * D * a ** 3 * k3_sign    # V'''(0)
        assert k == mu * om * om
        if convention == "derivative":
            approx = (1 / (2 * mu * om)) * (P2 - P1 * V3 / (mu * om * om))
        else:  # literal Maclaurin coefficients P^[2] = P2/2, V^[3] = V3/6 plugged into the printed formula /2
            approx = (1 / (2 * mu * om)) * (P2 / 2 - P1 * (V3 / 6) / (mu * om * om))
        ok &= (approx == exact)
    return ok


# ============================================================================ B. HO + cubic kernel
def ho_tilde_q(N):
    """q~ = S^-1 (a + a^dag) S with S = diag(sqrt(n!)); true q = q~ / sqrt(2) up to similarity."""
    Q = [[Fr(0)] * N for _ in range(N)]
    for n in range(1, N):
        Q[n - 1][n] = Fr(n)   # lowering
        Q[n][n - 1] = Fr(1)   # raising
    return Q


def matmul(A, B):
    N = len(A)
    return [[sum(A[i][k] * B[k][j] for k in range(N) if A[i][k] and B[k][j]) for j in range(N)] for i in range(N)]


def ho_kernel(nmax, cubic_power=3):
    """Return zeroth- and first-order (per unit g/omega) moments <q^k>_n, k=1..4, H = (w/2)(p^2+q^2) + g q^3."""
    N = nmax + 12
    Q1 = ho_tilde_q(N)
    P = {1: Q1}
    for k in range(2, 8):
        P[k] = matmul(P[k - 1], Q1)
    Vp = P[cubic_power]
    res = {}
    for n in range(nmax + 1):
        zero = {}
        first = {}
        for k in range(1, 5):
            # <n|q^k|n> = (q~^k)_nn / 2^(k/2); zero for odd k by parity
            zero[k] = P[k][n][n] / Fr(2) ** (k // 2) if k % 2 == 0 else Fr(0)
            # first order: 2 * sum_{m != n} <n|q^k|m><m|q^3|n> / (n - m)   (times g/omega)
            tot = Fr(0)
            for m in range(N - 6):
                if m == n:
                    continue
                prod = P[k][n][m] * Vp[m][n]
                if prod:
                    tot += prod / (n - m)
            # prod carries factor 2^{-(k+3)/2}; it is rational only for k + 3 even
            if (k + cubic_power) % 2 == 0:
                first[k] = 2 * tot / Fr(2) ** ((k + cubic_power) // 2)
            else:
                first[k] = Fr(0) if tot == 0 else None
        res[n] = (zero, first)
    return res


def section_B():
    print("== B. Harmonic + cubic first-order vibrational kernel (dimensionless normal coordinate)")
    R = ho_kernel(4)
    ok0 = all(R[n][0][2] == n + Fr(1, 2) and R[n][0][4] == Fr(3, 2) * (n * n + n + Fr(1, 2)) for n in R)
    check("B1 zeroth order: <q^2>_n = n+1/2, <q^4>_n = (3/2)(n^2+n+1/2)", ok0)
    ok1 = all(R[n][1][1] == -3 * (n + Fr(1, 2)) for n in R)
    check("B2 first order: <q>_n = -(3g/w)(n+1/2)  [Ehrenfest <V'> = 0]", ok1)
    ok3 = all(R[n][1][3] == -(Fr(15, 2) * (n * n + n) + Fr(11, 4)) for n in R)
    check("B3 first order: <q^3>_n = -(g/w)[(15/2)(n^2+n) + 11/4]", ok3)
    ok24 = all(R[n][1][2] == 0 and R[n][1][4] == 0 for n in R)
    check("B4 first order: even moments unchanged by the cubic term", ok24)
    dM1 = R[1][1][1] - R[0][1][1]
    dM3 = R[1][1][3] - R[0][1][3]
    check("B5 kernel ratio for 1<-0: dM3 = 5 dM1 (dM1 = %s g/w, dM3 = %s g/w)" % (dec(dM1, 3), dec(dM3, 3)),
          dM3 == 5 * dM1)
    return dM1, dM3


# ============================================================================ C. transfer identity
def lcg(seed):
    x = seed
    while True:
        x = (1103515245 * x + 12345) % (2 ** 31)
        yield x


def transfer_checks(cum_offset=0):
    g = lcg(4907)
    ok_id = ok_off = ok_bd = ok_sharp = True
    for trial in range(6):
        N = 9 + trial
        r0 = [Fr(next(g) % 97 + 1) for _ in range(N)]
        r1 = [Fr(next(g) % 97 + 1) for _ in range(N)]
        s0, s1 = sum(r0), sum(r1)
        r0 = [x / s0 for x in r0]
        r1 = [x / s1 for x in r1]
        d = [Fr(next(g) % 201 - 100, 37) for _ in range(N)]
        T = sum(d[i] * (r1[i] - r0[i]) for i in range(N))
        G = []
        acc = Fr(0)
        for i in range(N):
            acc += r1[i] - r0[i]
            G.append(acc)
        # summation by parts: T = - sum_{i<N-1} (d_{i+1}-d_i) G_i
        T2 = -sum((d[i + 1] - d[i]) * G[i + cum_offset] for i in range(N - 1 - cum_offset))
        ok_id &= (T == T2)
        c = Fr(next(g) % 1000, 7)
        ok_off &= (sum((d[i] + c) * (r1[i] - r0[i]) for i in range(N)) == T)
        Lip = max(abs(d[i + 1] - d[i]) for i in range(N - 1))
        W1 = sum(abs(G[i]) for i in range(N - 1))
        ok_bd &= (abs(T) <= Lip * W1)
        # sharpness: d*_{i+1}-d*_i = -sign(G_i)  gives T = W1 with Lip = 1
        ds = [Fr(0)]
        for i in range(N - 1):
            sg = 1 if G[i] > 0 else (-1 if G[i] < 0 else 0)
            ds.append(ds[-1] - sg)
        Ts = sum(ds[i] * (r1[i] - r0[i]) for i in range(N))
        ok_sharp &= (Ts == W1)
    return ok_id, ok_off, ok_bd, ok_sharp


def section_C():
    print("== C. Transfer identity, offset invariance, sharp Lipschitz/W1 bound (exact discrete form)")
    a, b, c, d = transfer_checks()
    check("C1 summation-by-parts identity T = -sum (delta_{i+1}-delta_i) G_i (6 random rational cases)", a)
    check("C2 offset invariance: adding a constant to E_PV leaves T unchanged", b)
    check("C3 bound |T| <= Lip(delta) * W1(rho_n, rho_n')", c)
    check("C4 sharpness: equality attained by delta' = -sign(G)", d)


# ============================================================================ D. published data
# arXiv:2102.09897 (Brueck, Sahu, Gaul, Berger), C-F stretch nu4, (S)-enantiomer, units 1e-12 cm^-1.
# b_k: E_PV(q) ~ sum b_k q^k, q = dimensionless reduced normal coordinate.  Missing rows are 0 (not fitted).
# Table II (HF): b0..b4 with fit uncertainties in last digits; gradient fit a0, a1/2, a2/3, a3/4.
HF_B = {
    "CHBrClF": ["-1.4536(1)", "0.42148(5)", "-0.04242(9)", None, "0.00019(1)"],
    "CHClFI": ["-13.7228(9)", "4.1452(9)", "-0.3157(7)", "0.0022(1)", "0.00104(8)"],
    "CHBrFI": ["-38.4858(5)", "7.0842(5)", "-0.4819(4)", "0.00874(8)", "0.00060(5)"],
    "CHAtFI": ["-2314.06(5)", "59.91(5)", "-69.48(4)", "7.946(8)", "-0.350(4)"],
}
HF_A = {  # a0, a1/2, a2/3, a3/4 (compare with b1..b4)
    "CHBrClF": ["0.4210(2)", "-0.0424(1)", None, "0.00019(1)"],
    "CHClFI": ["4.145(2)", "-0.316(1)", "0.0017(2)", "0.0011(1)"],
    "CHBrFI": ["7.084(2)", "-0.4818(9)", "0.0085(1)", "0.00060(7)"],
    "CHAtFI": ["59.9(2)", "-69.46(9)", "7.97(1)", "-0.353(6)"],
}
# Table S23 (LDA)
LDA_B = {
    "CHBrClF": ["0.5343(2)", "0.4333(2)", "-0.03053(4)", "-0.00078(3)", None],
    "CHClFI": ["5.35672(5)", "2.92880(4)", "-0.17741(3)", "-0.000912(7)", "-0.000774(4)"],
    "CHBrFI": ["19.35769(5)", "7.65824(5)", "-0.28138(4)", "0.021587(7)", "-0.003719(4)"],
    "CHAtFI": ["965.44(7)", "-27.63(7)", "-49.84(5)", "9.253(9)", "-0.335(6)"],
}
LDA_A = {
    "CHBrClF": ["0.43314(5)", "-0.03004(3)", "-0.000792(4)", None],
    "CHClFI": ["2.9281(3)", "-0.17728(2)", "-0.00089(3)", "-0.00079(1)"],
    "CHBrFI": ["7.6584(1)", "-0.2813(1)", "0.0216(10)", "0.00372(5)"],
    "CHAtFI": ["-27.6(2)", "-49.8(1)", "9.22(2)", "-0.338(9)"],
}
# Table IV, "Full 1D" columns: levels n = 0..3 and the 1<-0 row (HF, LDA)
TAB4 = {
    "CHBrClF": (["-1.4328", "-1.3929", "-1.3554", "-1.3202", "0.0399"], ["0.5621", "0.6160", "0.6668", "0.7144", "0.0539"]),
    "CHClFI": (["-13.463", "-12.953", "-12.459", "-11.979", "0.510"], ["5.5610", "5.9640", "6.3500", "6.7170", "0.4030"]),
    "CHBrFI": (["-37.997", "-37.035", "-36.092", "-35.169", "0.962"], ["20.008", "21.311", "22.611", "23.904", "1.303"]),
    "CHAtFI": (["-2343.3", "-2401.2", "-2458.1", "-2513.8", "-57.9"], ["938.77", "887.70", "840.46", "797.14", "-51.07"]),
}
MOLS = ["CHBrClF", "CHClFI", "CHBrFI", "CHAtFI"]
# Found while transcribing: Table S23 prints b4 = -0.003719(4) (energy fit) but a3/4 = 0.00372(5) (gradient fit)
# for CHBrFI at the LDA level: equal magnitude, opposite sign.  We do not know which sign is right.
SOURCE_SIGN_DISCREPANCY = [("LDA", "CHBrFI", 4)]


def parse_unc(s):
    """'0.42148(5)' -> Iv(0.42143, 0.42153); None -> exact 0."""
    if s is None:
        return Iv(0)
    if "(" in s:
        v, u = s[:-1].split("(")
    else:
        v, u = s, None
    val = Fr(v)
    nd = len(v.split(".")[1]) if "." in v else 0
    if u is None:  # rounding interval: half unit of last digit
        h = Fr(1, 2 * 10 ** nd)
    else:
        h = Fr(int(u), 10 ** nd)
    return Iv(val - h, val + h)


def mid(I):
    return (I.lo + I.hi) / 2


def coeffs(tab, mol):
    return [parse_unc(x) for x in tab[mol]]


def transition(b, dM1, dM2, dM3=None, dM4=3):
    """T = sum_k b_k dM_k, kernel dM3 = 5 dM1 (Section B), dM4 = 3 (harmonic)."""
    if dM3 is None:
        dM3 = 5 * dM1
    return b[1] * dM1 + b[2] * dM2 + b[3] * dM3 + b[4] * dM4


def section_D(tab_hf=HF_B, tab_lda=LDA_B, tab4=TAB4, quiet=False, harmonic_ratio=5):
    out = {}
    if not quiet:
        print("== D. Published quasi-relativistic data (arXiv:2102.09897, C-F stretch), units 1e-12 cm^-1")
    # D1 internal consistency of transcription: energy-fit b_k vs gradient-fit a's (independent fits)
    ok = True
    flagged = []
    for mol in MOLS:
        for lab, tabB, tabA in (("HF", tab_hf, HF_A), ("LDA", tab_lda, LDA_A)):
            B = coeffs(tabB, mol)
            A = [parse_unc(x) for x in tabA[mol]]
            for k in range(1, 5):
                if tabA[mol][k - 1] is None or tabB[mol][k] is None:
                    continue
                if (lab, mol, k) in SOURCE_SIGN_DISCREPANCY:
                    # published columns differ in sign; checked separately (D1b) and handled by D5b/D7b
                    flagged.append((lab, mol, k, mid(B[k]), mid(A[k - 1])))
                    continue
                diff = B[k] - A[k - 1]
                tol = 3 * ((B[k].hi - B[k].lo) / 2 + (A[k - 1].hi - A[k - 1].lo) / 2) + abs(mid(B[k])) / 50
                ok &= (diff.mig() <= tol)
    out["D1"] = ok
    out["D1b"] = flagged
    # D2 Table IV rows: 1<-0 entry equals E1 - E0 within rounding
    ok = True
    for mol in MOLS:
        for col in tab4[mol]:
            E0, E1, T = parse_unc(col[0]), parse_unc(col[1]), parse_unc(col[4])
            dd = E1 - E0 - T
            ok &= dd.contains(0)
    out["D2"] = ok
    if quiet:
        return out
    check("D1 transcription: energy-fit b_k agree with gradient-fit a_k within 3x combined fit uncertainty + 2%",
          out["D1"])
    fl = out["D1b"]
    for (lab, mol, k, bv, av) in fl:
        print("   source discrepancy flagged: %s %s b%d = %s (energy fit) vs %s (gradient fit)"
              % (lab, mol, k, dec(bv, 6), dec(av, 6)))
    check("D1b exactly one published sign discrepancy (LDA CHBrFI b4), equal magnitude within 0.2%",
          len(fl) == 1 and abs(abs(fl[0][3]) - abs(fl[0][4])) <= abs(fl[0][3]) / 500)
    check("D2 transcription: Table IV '1<-0' row equals E(1)-E(0) within rounding (HF and LDA)", out["D2"])

    # D3 offset cancellation: method change in b0 vs method change in T
    print("   molecule   |b0(HF)-b0(LDA)|   |T(HF)-T(LDA)|   ratio")
    ok = True
    for mol in MOLS:
        b0h, b0l = mid(coeffs(tab_hf, mol)[0]), mid(coeffs(tab_lda, mol)[0])
        th, tl = Fr(tab4[mol][0][4]), Fr(tab4[mol][1][4])
        r = abs(th - tl) / abs(b0h - b0l)
        ok &= r < Fr(1, 50)
        print("   %-9s %14s %16s %10s" % (mol, dec(abs(b0h - b0l), 4), dec(abs(th - tl), 4), dec(r, 5)))
    check("D3 HF->LDA change of T is < 2% of the change of E_PV(q_e) for all four molecules", ok)

    # D4 conditioning kappa of the published HF and LDA transitions, with the HF-calibrated kernel
    print("   H = b2 + 3 b4 (harmonic kernel), A = T(pub) - H (anharmonic remainder)")
    print("   molecule  method  harmonic part H   anharmonic part A   T(pub)    kappa=(|H|+|A|)/|T|")
    kap = {}
    for mol in MOLS:
        for lab, tab, col in (("HF", tab_hf, 0), ("LDA", tab_lda, 1)):
            b = [mid(x) for x in coeffs(tab, mol)]
            T = Fr(tab4[mol][col][4])
            H = b[2] + 3 * b[4]
            A = T - H
            k = (abs(H) + abs(A)) / abs(T)
            kap[(mol, lab)] = k
            print("   %-9s %-5s %15s %19s %10s %10s" % (mol, lab, dec(H, 5), dec(A, 5), dec(T, 4), dec(k, 3)))
    check("D4 cancellation: kappa > 1.4 in 7 of 8 transitions (> 1.8 for CHBrClF, CHClFI); CHAtFI-LDA none (<1.01)",
          all(v > Fr(14, 10) for k, v in kap.items() if k != ("CHAtFI", "LDA"))
          and all(kap[(m, l)] > Fr(18, 10) for m in MOLS[:2] for l in ("HF", "LDA"))
          and kap[("CHAtFI", "LDA")] < Fr(101, 100))

    # D5 within-molecule method transfer HF -> LDA, kernel dM2 = 1 (harmonic), dM1 fitted on HF only
    print("   HF->LDA transfer (dM2=1, dM3=5dM1, dM4=3; dM1 from HF only), interval arithmetic")
    print("   molecule   dM1(HF)              T_LDA predicted          T_LDA published   rel.err enclosure")
    ok = True
    for mol in MOLS:
        bh, bl = coeffs(tab_hf, mol), coeffs(tab_lda, mol)
        th, tl = parse_unc(tab4[mol][0][4]), parse_unc(tab4[mol][1][4])
        dM1 = (th - bh[2] - 3 * bh[4]) / (bh[1] + harmonic_ratio * bh[3])
        pred = bl[1] * dM1 + bl[2] + harmonic_ratio * bl[3] * dM1 + 3 * bl[4]
        rel = (pred - tl) / tl
        ok &= rel.mag() <= Fr(6, 100)
        print("   %-9s %s %s %s %s" % (mol, dM1, pred, tl, rel))
    check("D5 transfer: LDA transition predicted from HF transition + coefficient changes within 6% (all four)", ok)

    # D6 joint kernel per molecule (dM1, dM2) from HF and LDA together
    print("   joint kernel per molecule from (HF, LDA):   dM1 = Delta<q>,  dM2 = Delta<q^2>")
    K = {}
    ok = True
    for mol in MOLS:
        bh, bl = coeffs(tab_hf, mol), coeffs(tab_lda, mol)
        th, tl = parse_unc(tab4[mol][0][4]), parse_unc(tab4[mol][1][4])
        a11, a12, r1 = bh[1] + 5 * bh[3], bh[2], th - 3 * bh[4]
        a21, a22, r2 = bl[1] + 5 * bl[3], bl[2], tl - 3 * bl[4]
        # midpoint solution (exact rationals) and interval enclosure via Cramer's rule
        m = [mid(v) for v in (a11, a12, r1, a21, a22, r2)]
        det = m[0] * m[4] - m[1] * m[3]
        x = (m[2] * m[4] - m[1] * m[5]) / det
        y = (m[0] * m[5] - m[3] * m[2]) / det
        detI = a11 * a22 - a12 * a21
        xI = (r1 * a22 - a12 * r2) / detI
        yI = (a11 * r2 - a21 * r1) / detI
        K[mol] = (x, y)
        ok &= (Fr(17, 100) <= x <= Fr(22, 100)) and (Fr(106, 100) <= y <= Fr(111, 100))
        print("   %-9s dM1 = %s  enclosure %s   dM2 = %s  enclosure %s" % (mol, dec(x, 4), xI, dec(y, 4), yI))
    check("D6 kernel near-universality: dM1 in [0.17,0.22], dM2 in [1.06,1.11] for all four molecules", ok)

    # D7 leave-one-molecule-out prediction of both published transitions
    print("   leave-one-molecule-out: kernel = mean of the other three joint kernels")
    print("   molecule  method  predicted   published   rel.err    harmonic-only (dM1=0,dM2=1)")
    ok = True
    wrong_sign = 0
    for mol in MOLS:
        o = [K[x] for x in MOLS if x != mol]
        x = sum(a for a, _ in o) / 3
        y = sum(b for _, b in o) / 3
        for lab, tab, col in (("HF", tab_hf, 0), ("LDA", tab_lda, 1)):
            b = [mid(v) for v in coeffs(tab, mol)]
            T = Fr(tab4[mol][col][4])
            p = transition(b, x, y)
            h = transition(b, 0, 1, 0)
            rel = (p - T) / T
            ok &= abs(rel) <= Fr(1, 10)
            if h * T < 0:
                wrong_sign += 1
            print("   %-9s %-5s %10s %11s %9s %12s" % (mol, lab, dec(p, 4), dec(T, 4), dec(rel, 3), dec(h, 4)))
    check("D7 leave-one-out: all 8 published transitions reproduced within 10%", ok)
    check("D8 harmonic-only kernel gives the wrong sign in %d of 8 cases (>= 6 required)" % wrong_sign, wrong_sign >= 6)
    # D9 robustness to the flagged published sign discrepancy (LDA CHBrFI b4)
    alt = {k: list(v) for k, v in tab_lda.items()}
    alt["CHBrFI"][4] = "0.003719(4)"
    w5a, w7a, Ka = robust_summary(tab_hf, tab_lda, tab4)
    w5b, w7b, Kb = robust_summary(tab_hf, alt, tab4)
    print("   worst rel. error  D5 transfer: %s (as printed) / %s (b4 sign flipped);  D7 LOO: %s / %s"
          % (dec(w5a, 4), dec(w5b, 4), dec(w7a, 4), dec(w7b, 4)))
    print("   CHBrFI joint kernel with flipped b4: dM1 = %s, dM2 = %s" % (dec(Kb["CHBrFI"][0], 4), dec(Kb["CHBrFI"][1], 4)))
    check("D9 conclusions D5 (<= 6%) and D7 (<= 10%) hold for either sign of LDA CHBrFI b4",
          w5a <= Fr(6, 100) and w5b <= Fr(6, 100) and w7a <= Fr(1, 10) and w7b <= Fr(1, 10))

    # D10 local 3-point data suffice for the curvature: Table S24 a1 (linear fit of analytic gradients at
    # q = -0.125, 0, +0.125) vs 2*b2 from the 17-point energy fit over q in [-3, 3]
    S24 = {"CHBrClF": ("-0.08480(5)", "-0.060(2)"), "CHClFI": ("-0.6307(9)", "-0.3551(2)"),
           "CHBrFI": ("-0.963(2)", "-0.563(5)"), "CHAtFI": ("-139.0(2)", "-100.0(2)")}
    worst = Fr(0)
    for mol in MOLS:
        for j, tab in enumerate((tab_hf, tab_lda)):
            a1 = mid(parse_unc(S24[mol][j]))
            b2 = mid(coeffs(tab, mol)[2])
            worst = max(worst, abs(a1 - 2 * b2) / abs(2 * b2))
    check("D10 3-point local gradient curvature (Table S24) matches 2*b2 of the global fit within 2%% (worst %s)"
          % dec(worst, 4), worst <= Fr(2, 100))
    out.update(K=K)
    return out


def robust_summary(tab_hf, tab_lda, tab4):
    """Recompute D5 (HF->LDA transfer) and D7 (leave-one-out) and return worst relative errors."""
    worst5 = Fr(0)
    K = {}
    for mol in MOLS:
        bh, bl = coeffs(tab_hf, mol), coeffs(tab_lda, mol)
        th, tl = parse_unc(tab4[mol][0][4]), parse_unc(tab4[mol][1][4])
        dM1 = (th - bh[2] - 3 * bh[4]) / (bh[1] + 5 * bh[3])
        pred = bl[1] * dM1 + bl[2] + 5 * bl[3] * dM1 + 3 * bl[4]
        worst5 = max(worst5, ((pred - tl) / tl).mag())
        m = [mid(v) for v in (bh[1] + 5 * bh[3], bh[2], th - 3 * bh[4], bl[1] + 5 * bl[3], bl[2], tl - 3 * bl[4])]
        det = m[0] * m[4] - m[1] * m[3]
        K[mol] = ((m[2] * m[4] - m[1] * m[5]) / det, (m[0] * m[5] - m[3] * m[2]) / det)
    worst7 = Fr(0)
    for mol in MOLS:
        o = [K[x] for x in MOLS if x != mol]
        x = sum(a for a, _ in o) / 3
        y = sum(b for _, b in o) / 3
        for tab, col in ((tab_hf, 0), (tab_lda, 1)):
            b = [mid(v) for v in coeffs(tab, mol)]
            T = Fr(tab4[mol][col][4])
            worst7 = max(worst7, abs((transition(b, x, y) - T) / T))
    return worst5, worst7, K


# ============================================================================ E. negative controls
def section_E():
    print("== E. Negative controls (each mutated check must FAIL)")
    res = []
    # E1 wrong Morse exponent s = lam - n
    lam, n = Fr(41, 2), 2
    L = morse_moments_laguerre(lam, n, 2, s_shift=Fr(1, 2))
    U = u_moments(L, 2)
    res.append(("E1 Morse exponent s = lam - n (instead of lam - n - 1/2) breaks <u> = (n+1/2)/lam",
                U[1] == (n + Fr(1, 2)) / lam))
    # E2 wrong sign of f''' in hypervirial recursion
    res.append(("E2 hypervirial with +hbar^2/(4mu)<f'''> sign flipped disagrees with Laguerre moments",
                morse_moments_hypervirial(lam, n, 6, sign_fppp=-1) == morse_moments_laguerre(lam, n, 6)))
    # E3 literal-Maclaurin reading of the printed formula
    res.append(("E3 printed PT formula read with literal Maclaurin coefficients is not exact",
                morse_pt_exact(convention="literal")))
    # E4 sign flip of the cubic force constant
    res.append(("E4 sign-flipped cubic constant (k3/k = +3a) is not exact", morse_pt_exact(k3_sign=-1)))
    # E5 wrong kernel ratio dM3 = 3 dM1
    R = ho_kernel(1)
    dM1 = R[1][1][1] - R[0][1][1]
    dM3 = R[1][1][3] - R[0][1][3]
    res.append(("E5 kernel ratio dM3 = 3 dM1 is false", dM3 == 3 * dM1))
    # E6 transcription mutation: flip the sign of b2(HF, CHBrClF)
    hf = {k: list(v) for k, v in HF_B.items()}
    hf["CHBrClF"][2] = "0.04242(9)"
    res.append(("E6 sign-flipped b2(HF, CHBrClF) is caught by the gradient-fit cross-check",
                section_D(tab_hf=hf, quiet=True)["D1"]))
    # E7 transcription mutation in Table IV: E1(LDA, CHBrFI) 21.311 -> 21.331
    t4 = {k: (list(v[0]), list(v[1])) for k, v in TAB4.items()}
    t4["CHBrFI"][1][1] = "21.331"
    res.append(("E7 mutated Table IV level E1(LDA, CHBrFI) is caught by the row check",
                section_D(tab4=t4, quiet=True)["D2"]))
    # E8 off-by-one in cumulative distribution breaks the summation-by-parts identity
    res.append(("E8 off-by-one cumulative G_{i+1} breaks the transfer identity", transfer_checks(cum_offset=1)[0]))
    # E9 including b0 with weight 1 violates offset invariance (T must not depend on b0)
    b = [Fr(-1), Fr(2), Fr(3), Fr(0), Fr(0)]
    T1 = transition(b, Fr(1, 5), Fr(1)) + b[0]
    b2 = [Fr(5)] + b[1:]
    T2 = transition(b2, Fr(1, 5), Fr(1)) + b2[0]
    res.append(("E9 a transition formula with weight on b0 is not offset invariant", T1 == T2))
    # E10 harmonic-only kernel fails the leave-one-out 10% test
    ok = True
    for mol in MOLS:
        for tab, col in ((HF_B, 0), (LDA_B, 1)):
            bb = [mid(v) for v in coeffs(tab, mol)]
            T = Fr(TAB4[mol][col][4])
            ok &= abs((transition(bb, 0, 1, 0) - T) / T) <= Fr(1, 10)
    res.append(("E10 harmonic-only kernel (dM1 = 0, dM2 = 1) fails the 10% reproduction test", ok))
    # E11 wrong anharmonic kernel ratio (3 instead of 5) in the HF->LDA transfer degrades CHAtFI beyond 6%? test
    bh, bl = coeffs(HF_B, "CHAtFI"), coeffs(LDA_B, "CHAtFI")
    th, tl = parse_unc(TAB4["CHAtFI"][0][4]), parse_unc(TAB4["CHAtFI"][1][4])
    dm = (th - bh[2] - 3 * bh[4]) / (bh[1] + 0 * bh[3])
    pred = bl[1] * dm + bl[2] + 0 * bl[3] * dm + 3 * bl[4]
    res.append(("E11 dropping the b3 kernel term (dM3 = 0) pushes the CHAtFI HF->LDA transfer error above 6%",
                ((pred - tl) / tl).mag() <= Fr(6, 100)))
    nfail = 0
    for name, passed in res:
        print("[%s] %s" % ("MUTANT-KILLED" if not passed else "MUTANT-SURVIVED", name))
        if not passed:
            nfail += 1
    check("E* %d of %d negative-control mutations fail as required (>= 8 needed, all must fail)" % (nfail, len(res)),
          nfail == len(res) and nfail >= 8)


def main():
    print("PC-4907 verify_all.py  (exact Fraction / interval arithmetic, stdlib only)")
    section_A()
    section_B()
    section_C()
    section_D()
    section_E()
    print("== SUMMARY: %d checks, %d failed" % (NCHECK[0], len(FAILS)))
    print("ALL CHECKS PASSED" if not FAILS else "FAILED: " + "; ".join(FAILS))
    return 0 if not FAILS else 1


if __name__ == "__main__":
    sys.exit(main())

#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
verify_all.py -- standalone verifier for the PC-4814 partial result
"A whole-circuit fault-tolerant one-T algorithm on the [[15,1,3]] quantum
Reed-Muller code: exact second-order coefficients with and without explicit
memory faults; certified break-even only in the memory-free gate-fault model,
and certified reversal at the Helios memory-error rate" (revision 1).

Contributor: Huai-Ming Yu (Independent researcher, https://github.com/hmyuuu).

Run:   OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 python3 -I -B verify_all.py

Properties of this script
  * Python standard library only (fractions, itertools, math, sys).
  * No network access, no files read or written, single thread.
  * All checks use exact arithmetic: fractions.Fraction, GF(2) bit masks,
    the cyclotomic field Q(zeta_8), and Q(sqrt 2) with rational interval
    bounds for sqrt 2.  No floating point is used in any decision.
    Floats appear only in printed decimal summaries.
  * The script exits with status 0 only if every positive check passes and
    every negative-control mutation is rejected.

Sections
  [1]-[6]  code, gadget, Theorem 1, Theorem 2 (gate faults), unencoded run
  [7]      Corollary C1 and P1 in the memory-free gate-fault model N0
  [8]      explicit layer schedule and memory (idle) faults: model N_I
  [9]      Theorem 2-M, memory threshold, certificates C2 (break-even) and
           R (reversal) with Helios memory errors (arXiv:2511.05465
           Table II and Table A5)
  [10]     fault-model comparison with arXiv:2603.04584 Sec. II
  [11]     negative controls
"""
import sys
import math
import itertools
from fractions import Fraction as Fr

FAILS = []


def check(cond, msg):
    if cond:
        print("  [PASS] " + msg)
    else:
        print("  [FAIL] " + msg)
        FAILS.append(msg)


def dec(x, n=6):
    """Decimal string of a Fraction (display only)."""
    return ("%." + str(n) + "e") % (x.numerator / x.denominator)


def popc(v):
    return bin(v).count("1")


# ---------------------------------------------------------------------------
# Q(sqrt 2) arithmetic: pair (a, b) means a + b*sqrt(2), a, b Fractions.
# ---------------------------------------------------------------------------
SQ2_LO = Fr(14142135623, 10 ** 10)   # 1.4142135623 < sqrt 2
SQ2_HI = Fr(14142135624, 10 ** 10)   # sqrt 2 < 1.4142135624
assert SQ2_LO * SQ2_LO < 2 < SQ2_HI * SQ2_HI


def qadd(u, v):
    return (u[0] + v[0], u[1] + v[1])


def qsub(u, v):
    return (u[0] - v[0], u[1] - v[1])


def qscale(u, c):
    return (u[0] * c, u[1] * c)


def qmul(u, v):
    return (u[0] * v[0] + 2 * u[1] * v[1], u[0] * v[1] + u[1] * v[0])


def qlo(u):
    """Rational lower bound of a + b sqrt2."""
    return u[0] + u[1] * (SQ2_LO if u[1] >= 0 else SQ2_HI)


def qhi(u):
    return u[0] + u[1] * (SQ2_HI if u[1] >= 0 else SQ2_LO)


def qpos(u):
    """Exact sign test: a + b sqrt2 > 0 ?"""
    a, b = u
    if a >= 0 and b >= 0:
        return a > 0 or b > 0
    if a <= 0 and b <= 0:
        return False
    if a > 0:            # b < 0 : a > -b sqrt2  <=>  a^2 > 2 b^2
        return a * a > 2 * b * b
    return 2 * b * b > a * a   # a < 0 < b


def qstr(u):
    return "%s + (%s)*sqrt2" % (u[0], u[1])


QZERO = (Fr(0), Fr(0))
C2 = (Fr(1, 2), Fr(1, 4))       # cos^2(pi/8) = 1/2 + sqrt2/4
S2 = (Fr(1, 2), Fr(-1, 4))      # sin^2(pi/8) = 1/2 - sqrt2/4

# ---------------------------------------------------------------------------
# Q(zeta_8) arithmetic for exact two-qubit state vectors (zeta^4 = -1).
# ---------------------------------------------------------------------------
ZZERO = (Fr(0),) * 4
ZONE = (Fr(1), Fr(0), Fr(0), Fr(0))
ZETA = (Fr(0), Fr(1), Fr(0), Fr(0))
ZI = (Fr(0), Fr(0), Fr(1), Fr(0))


def zmul(a, b):
    r = [Fr(0)] * 4
    for i in range(4):
        if a[i] == 0:
            continue
        for j in range(4):
            if b[j] == 0:
                continue
            k = i + j
            s = 1
            if k >= 4:
                k -= 4
                s = -1
            r[k] += s * a[i] * b[j]
    return tuple(r)


def zadd(a, b):
    return tuple(x + y for x, y in zip(a, b))


def zneg(a):
    return tuple(-x for x in a)


def zconj(a):
    return (a[0], -a[3], -a[2], -a[1])


def zreal(a):
    """Real element of Q(zeta8) -> Q(sqrt2) pair."""
    assert a[2] == 0 and a[3] == -a[1]
    return (a[0], a[1])


# ===========================================================================
# PART 1.  The [[15,1,3]] quantum Reed-Muller code
# ===========================================================================
N = 15
ALL15 = (1 << N) - 1
# qubit q <-> nonzero 4-bit label v = q+1
HX = [sum(1 << q for q in range(N) if (q + 1) >> i & 1) for i in range(4)]
HZ = HX + [HX[i] & HX[j] for i in range(4) for j in range(i + 1, 4)]


def span(gens):
    s = {0}
    for g in gens:
        s |= {x ^ g for x in s}
    return s


def gf2_rank(vs):
    basis = []
    for v in vs:
        for b in basis:
            v = min(v, v ^ b)
        if v:
            basis.append(v)
    return len(basis)


def in_span(v, gens):
    basis = []
    for g in gens:
        for b in basis:
            g = min(g, g ^ b)
        if g:
            basis.append(g)
    for b in basis:
        v = min(v, v ^ b)
    return v == 0


C4 = span(HX)                 # X-type code stabilizers (simplex [15,4,8])
C5 = span(HX + [ALL15])       # X-type stabilizers of |+_L> (adds X_L)
CZS = span(HZ)                # Z-type code stabilizers ([15,10,4])
C5L = sorted(C5)


def par(a, b):
    return popc(a & b) & 1


def hamming_syn(f):
    s = 0
    for j in range(N):
        if f >> j & 1:
            s ^= j + 1
    return s


def logical_flip(f):
    """Decoder for a transversal X-basis readout of one block.
    f = 15-bit mask of flipped single-qubit X outcomes (Z errors).
    Hamming syndrome -> flip that qubit -> logical X value = parity.
    Returns 1 if the decoded logical outcome is flipped."""
    s = hamming_syn(f)
    return (popc(f) + (1 if s else 0)) & 1


def logical_flip_nodecode(f):    # used only by a negative control
    return popc(f) & 1


print("=" * 78)
print("PC-4814 verifier: one-T algorithm on the [[15,1,3]] quantum Reed-Muller code")
print("=" * 78)
print("\n[1] Code checks ([[15,1,3]] quantum Reed-Muller code)")
check(all(par(x, z) == 0 for x in HX for z in HZ),
      "all X-type and Z-type generators commute")
check(gf2_rank(HX) == 4 and gf2_rank(HZ) == 10,
      "rank HX = 4, rank HZ = 10, so k = 15 - 14 = 1")
check(all(par(ALL15, z) == 0 for z in HZ) and all(par(ALL15, x) == 0 for x in HX)
      and popc(ALL15) % 2 == 1,
      "X_L = X^15 and Z_L = Z^15 commute with the stabilizers and anticommute")
# distances by exhaustive enumeration
dZ = min(popc(e) for e in range(1, 1 << N)
         if all(par(e, x) == 0 for x in HX) and e not in CZS)
dX = min(popc(e) for e in range(1, 1 << N)
         if all(par(e, z) == 0 for z in HZ) and e not in C4)
check(dZ == 3 and dX == 7, "exhaustive distances: d_Z = %d, d_X = %d" % (dZ, dX))
# transversal T^dagger acts as logical T
w0 = set(popc(c) % 8 for c in C4)
w1 = set(popc(c ^ ALL15) % 8 for c in C4)
check(w0 == {0} and w1 == {7},
      "codeword weights mod 8: |0_L> support {0}, |1_L> support {7}; so "
      "(T^dag)^{x15} = diag(1, e^{-7 i pi/4}) = diag(1, e^{i pi/4}) = logical T")
check(all(logical_flip(1 << j) == 0 for j in range(N)),
      "decoder corrects every single Z error (every single readout flip)")
check(all(logical_flip((1 << i) | (1 << j)) == 1
          for i in range(N) for j in range(i + 1, N)),
      "every weight-2 Z error causes a logical readout flip (so d_Z = 3 is tight)")
check(all(logical_flip(c) == 0 for c in C4) and logical_flip(ALL15) == 1,
      "X-stabilizer patterns are invisible; the all-ones pattern is a logical flip")

# ===========================================================================
# PART 2.  The fault-tolerant |+_L> preparation gadget (one block)
# ===========================================================================
# Ops: ('PZ',q) prepare |0>; ('PX',q) prepare |+>; ('CX',c,t);
#      ('MZ',q) / ('MX',q) verification measurements (accept iff all = +1/0).
PIV = (0, 3, 5, 7, 10)
ENC = [(10, 13), (3, 12), (10, 11), (0, 11), (5, 14), (0, 1), (10, 1), (5, 8),
       (10, 4), (10, 8), (3, 6), (7, 6), (10, 6), (3, 9), (3, 2), (7, 9),
       (7, 4), (0, 2), (5, 4), (5, 2), (0, 13), (3, 13), (3, 8), (7, 1),
       (7, 12), (7, 14), (0, 12), (5, 9), (5, 11), (0, 14)]
XCHK = [[6, 7, 11, 3, 14, 10, 2], [14, 13, 8, 0, 7, 5, 6]]
ZCHK = [6, 3, 11, 14]


def build_prep(piv=PIV, enc=ENC, xchk=XCHK, zchk=ZCHK, flags=True):
    ops = [('PX', q) if q in piv else ('PZ', q) for q in range(N)]
    ops += [('CX', c, t) for (c, t) in enc]
    anc = N
    if zchk is not None:                       # Z-type check, |0> ancilla
        a = anc
        anc += 1
        ops += [('PZ', a)] + [('CX', q, a) for q in zchk] + [('MZ', a)]
    for sup in xchk:                           # X-type checks with one flag
        a = anc
        anc += 1
        if flags:
            f = anc
            anc += 1
            ops += [('PX', a), ('PZ', f), ('CX', a, sup[0]), ('CX', a, f)]
            ops += [('CX', a, q) for q in sup[1:-1]]
            ops += [('CX', a, f), ('CX', a, sup[-1]), ('MX', a), ('MZ', f)]
        else:
            ops += [('PX', a)] + [('CX', a, q) for q in sup] + [('MX', a)]
    return ops, anc


def stabilizer_check(ops, nq):
    """Track X-type and Z-type stabilizer generators (CSS circuit, all signs +).
    Returns (ok_deterministic, xgens, zgens)."""
    xg, zg = [], []
    ok = True
    used = 0
    for op in ops:
        k = op[0]
        if k in ('PZ', 'PX'):
            q = op[1]
            if used >> q & 1:
                ok = False
            used |= 1 << q
            (zg if k == 'PZ' else xg).append(1 << q)
        elif k == 'CX':
            c, t = op[1], op[2]
            xg = [g ^ (1 << t) if g >> c & 1 else g for g in xg]
            zg = [g ^ (1 << c) if g >> t & 1 else g for g in zg]
        elif k == 'MZ':
            ok = ok and in_span(1 << op[1], zg)
        elif k == 'MX':
            ok = ok and in_span(1 << op[1], xg)
    return ok, xg, zg


print("\n[2] Preparation gadget for |+_L> (encoder + verification)")
PREP, NQB = build_prep()
ok, xg, zg = stabilizer_check(PREP, NQB)
n_cx_prep = sum(1 for o in PREP if o[0] == 'CX')
print("  gadget: %d qubits per block, %d CNOTs (encoder %d), %d verification "
      "measurements" % (NQB, n_cx_prep, len(ENC),
                        sum(1 for o in PREP if o[0] in ('MZ', 'MX'))))
check(ok, "every verification outcome is deterministic (+1) in the fault-free gadget")
check(all(x in C5 for x in [sum(1 << q for q in s) for s in XCHK])
      and sum(1 << q for q in ZCHK) in CZS,
      "X checks are elements of C5 (stabilizers of |+_L>), Z check is in the code's Z group")
enc_ok, exg, ezg = stabilizer_check([o for o in PREP[:N + len(ENC)]], N)
check(span(exg) == C5 and span(ezg) == CZS,
      "encoder output stabilizer group = <C5 (X-type), C_Z (Z-type)>: state is |+_L>")
check(all(in_span(g, xg) for g in HX + [ALL15]) and all(in_span(g, zg) for g in HZ)
      and len(xg) + len(zg) == NQB,
      "after verification the data block is still exactly |+_L> (ancillas disentangled)")

# ===========================================================================
# PART 3.  Encoded algorithm circuit and Pauli-frame fault propagation
# ===========================================================================
# Logical circuit L:  |+>_A |+>_B ; CNOT(A->B) ; T_B ; CNOT(A->B) ; measure X_A, X_B
# (= exp(+i pi/8 Z_A Z_B) on |++> up to a global phase, read out in the X basis)
# Encoded: prep gadget on A and on B (repeat until accepted), transversal CNOT,
# transversal T^dag on B (= logical T), transversal CNOT, transversal X readout.


def shift(ops, off):
    return [(o[0],) + tuple(q + off for q in o[1:]) for o in ops]


def full_circuit(prep, nqb):
    A, B = 0, nqb
    c = shift(prep, A) + shift(prep, B)
    c += [('CX', A + j, B + j) for j in range(N)]
    c += [('TL',)] + [('T', B + j) for j in range(N)]
    c += [('CX', A + j, B + j) for j in range(N)]
    c += [('MXD', A + j) for j in range(N)] + [('MXD', B + j) for j in range(N)]
    return c, A, B


# location types: 'P' preparation, 'M' measurement, '1' single-qubit (T) gate,
# '2' CNOT.  Fault events: (location index, type, 1/k, x mask, z mask, flip?)
KFR = {'P': Fr(1), 'M': Fr(1), '1': Fr(1, 3), '2': Fr(1, 15)}


def events(circ):
    ev = []
    for i, op in enumerate(circ):
        k = op[0]
        if k == 'PZ':
            ev.append((i, 'P', Fr(1), 1 << op[1], 0, False))
        elif k == 'PX':
            ev.append((i, 'P', Fr(1), 0, 1 << op[1], False))
        elif k == 'CX':
            c, t = op[1], op[2]
            for a in range(4):
                for b in range(4):
                    if a == 0 and b == 0:
                        continue
                    x = (1 << c if a & 1 else 0) | (1 << t if b & 1 else 0)
                    z = (1 << c if a & 2 else 0) | (1 << t if b & 2 else 0)
                    ev.append((i, '2', Fr(1, 15), x, z, False))
        elif k == 'T':
            q = op[1]
            for x, z in ((1 << q, 0), (1 << q, 1 << q), (0, 1 << q)):
                ev.append((i, '1', Fr(1, 3), x, z, False))
        elif k in ('MZ', 'MX', 'MXD'):
            ev.append((i, 'M', Fr(1), 0, 0, True))
    return ev


def propagate(circ, B, start, x, z, flip):
    """Insert Pauli X^x Z^z right after op `start` (or flip its outcome).
    Returns (vf, a, fin): vf = verification-outcome flips, a = X part on
    block-B data at the transversal-T layer, fin = 30-bit readout flips."""
    vf = vi = fi = fin = a = 0
    for i, op in enumerate(circ):
        k = op[0]
        if k in ('MZ', 'MX'):
            if i > start and ((k == 'MZ' and x >> op[1] & 1) or
                              (k == 'MX' and z >> op[1] & 1)):
                vf |= 1 << vi
            if flip and i == start:
                vf ^= 1 << vi
            vi += 1
            continue
        if k == 'MXD':
            if (i > start and z >> op[1] & 1) or (flip and i == start):
                fin |= 1 << fi
            fi += 1
            continue
        if i <= start:
            continue
        if k == 'CX':
            c, t = op[1], op[2]
            if x >> c & 1:
                x ^= 1 << t
            if z >> t & 1:
                z ^= 1 << c
        elif k == 'TL':
            a = (x >> B) & ALL15
    return vf, a, fin


def reduce_a(a):
    """Minimum-weight representative of X^a modulo C5.  Valid because the
    ideal state at the T layer is |+_L>_A |+_L>_B (checked in [3])."""
    return min((popc(a ^ c), a ^ c) for c in C5L)[1]


class Analysis:
    def __init__(self, prep, nqb, decoder=logical_flip, branch=True):
        self.circ, self.A, self.B = full_circuit(prep, nqb)
        self.decoder = decoder
        self.branch = branch
        circ, B = self.circ, self.B
        tl = [i for i, o in enumerate(circ) if o[0] == 'TL'][0]
        self.beta = [propagate(circ, B, tl, 0, 1 << (B + j), False)[2] for j in range(N)]
        self.prep_locs = set(i for i, o in enumerate(circ) if i < 2 * len(prep))
        self.sig = []
        for (loc, ty, w, x, z, fl) in events(circ):
            vf, a, fin = propagate(circ, B, loc, x, z, fl)
            self.sig.append((loc, ty, w, vf, a, fin))
        self.cache = {}
        self.lcache = {}

    def flips(self, f):
        return (self.decoder(f & ALL15), self.decoder(f >> N))

    def outcomes(self, a, fin):
        """Set of logical flip patterns over all T-branches."""
        key = (a, fin)
        r = self.cache.get(key)
        if r is not None:
            return r
        if a == 0 or not self.branch:
            r = frozenset([self.flips(fin)])
        else:
            ar = reduce_a(a)
            bits = [j for j in range(N) if ar >> j & 1]
            s = set()
            for m in range(1 << len(bits)):
                f = fin
                for k, j in enumerate(bits):
                    if m >> k & 1:
                        f ^= self.beta[j]
                s.add(self.flips(f))
            r = frozenset(s)
        self.cache[key] = r
        return r

    def single_faults(self):
        nrej = nben = nmal = 0
        for (loc, ty, w, vf, a, fin) in self.sig:
            if vf:
                nrej += 1
            elif self.outcomes(a, fin) == frozenset([(0, 0)]):
                nben += 1
            else:
                nmal += 1
        return nrej, nben, nmal


def dev_of(outs):
    """Loss of a configuration whose T-branches all give the same logical flip."""
    (fa, fb), = tuple(outs)
    if (fa, fb) == (0, 0):
        return QZERO
    if fa != fb:
        return C2                      # P_succ = P_ideal(+-) = 0
    return qsub(C2, S2)                # P_succ = P_ideal(--) = sin^2(pi/8)


# ---- exact success probability of a fault configuration (coherent T-branches)
# Logical X-basis amplitudes of the ideal output state e^{i pi/8 Z Z}|++> (up to a
# global phase):  psi(00) = (1+zeta)/2, psi(11) = (1-zeta)/2, psi(01) = psi(10) = 0.
PSI_L = {(0, 0): (Fr(1, 2), Fr(1, 2), Fr(0), Fr(0)),
         (1, 1): (Fr(1, 2), Fr(-1, 2), Fr(0), Fr(0)),
         (0, 1): ZZERO, (1, 0): ZZERO}
ETA = (Fr(0), Fr(0), Fr(-1), Fr(0))      # T^dag X T = X (I - i Z)/sqrt2  ->  eta = -i


def exact_probs(an, a, fin):
    """Exact decoded logical output distribution {(lA,lB): Q(sqrt2)} for a fault
    configuration with X part `a` on block B at the T layer and readout flips `fin`.
    Branch S of reduce_a(a) has amplitude eta^|S| / sqrt2^|a|; branches with equal
    syndromes interfere through the logical operator O_sigma = sum eta^|S| Z_L^f(S)."""
    ar = reduce_a(a) if an.branch else 0
    bits = [j for j in range(N) if ar >> j & 1]
    cls = {}
    for m in range(1 << len(bits)):
        v = fin
        coef = ZONE
        for k, j in enumerate(bits):
            if m >> k & 1:
                v ^= an.beta[j]
                coef = zmul(coef, ETA)
        sig = (hamming_syn(v & ALL15), hamming_syn(v >> N))
        f = an.flips(v)
        d = cls.setdefault(sig, {})
        d[f] = zadd(d.get(f, ZZERO), coef)
    norm = Fr(1, 2 ** len(bits))
    out = {}
    for sig, d in cls.items():
        for l in PSI_L:
            amp = ZZERO
            for f, coef in d.items():
                amp = zadd(amp, zmul(coef, PSI_L[(l[0] ^ f[0], l[1] ^ f[1])]))
            pr = qscale(zreal(zmul(amp, zconj(amp))), norm)
            out[l] = qadd(out.get(l, QZERO), pr)
    return out


def loss_of(an, a, fin):
    """Exact loss cos^2(pi/8) - P_succ for one fault configuration."""
    key = (a, fin)
    r = an.lcache.get(key)
    if r is None:
        pr = exact_probs(an, a, fin)
        tot = QZERO
        for v in pr.values():
            tot = qadd(tot, v)
        assert tot == (Fr(1), Fr(0)), "probabilities must sum to 1"
        r = qsub(C2, pr[(0, 0)])
        an.lcache[key] = r
    return r


print("\n[3] Logical-level checks of the encoded circuit")
# logical CNOT on |++>: X-stabilizers X_A, X_B -> X_A X_B, X_B ; contains X_B
lx = [0b01, 0b10]          # bit0 = A, bit1 = B
lx = [g ^ 0b10 if g & 1 else g for g in lx]
check(in_span(0b10, lx) and in_span(0b01, lx),
      "logical state before T is |+>_A|+>_B, so X_L^B stabilizes it (C5 reduction valid)")
# transversal CNOT maps the two-block stabilizer group into itself
def tcnot_x(xa, xb):
    return xa, xb ^ xa


def tcnot_z(za, zb):
    return za ^ zb, zb


okc = all(tcnot_x(g, 0)[1] in C4 for g in HX) and all(tcnot_z(0, g)[0] in CZS for g in HZ)
check(okc and tcnot_x(ALL15, 0) == (ALL15, ALL15) and tcnot_z(0, ALL15) == (ALL15, ALL15),
      "transversal CNOT preserves both codes and maps X_L^A -> X_L^A X_L^B, Z_L^B -> Z_L^A Z_L^B")
check(all(hamming_syn(c) == 0 and (popc(c) & 1) == 0 for c in C4),
      "fault-free X readout: zero syndrome, decoded value = parity = X_L eigenvalue")


# ---- exact two-qubit simulation over Q(zeta8) (logical circuit / unencoded run)
def apply_pauli(psi, q, p):
    out = [ZZERO] * 4
    for y in range(4):
        amp = psi[y]
        bit = y >> q & 1
        if p in ('Z', 'Y') and bit:
            amp = zneg(amp)
        if p == 'Y':
            amp = zmul(amp, ZI)
        yy = y ^ (1 << q) if p in ('X', 'Y') else y
        out[yy] = zadd(out[yy], amp)
    return out


def cx2(psi, c, t):
    out = [ZZERO] * 4
    for y in range(4):
        out[y ^ (1 << t) if y >> c & 1 else y] = psi[y]
    return out


def tgate(psi, q, phase):
    return [zmul(psi[y], phase) if y >> q & 1 else psi[y] for y in range(4)]


P2L = [(a, b) for a in 'IXYZ' for b in 'IXYZ' if (a, b) != ('I', 'I')]
UTYPES = ['P', 'P', '2', '1', '2', 'M', 'M']
UOPTS = [[None, 'Z'], [None, 'Z'], [None] + P2L, [None, 'X', 'Y', 'Z'],
         [None] + P2L, [None, 'f'], [None, 'f']]


def unenc_probs(cfg, phase=ZETA, with_t=True):
    psi = [ZONE] * 4                       # unnormalised |++>, norm^2 = 4
    for q in (0, 1):
        if cfg[q] == 'Z':
            psi = apply_pauli(psi, q, 'Z')
    psi = cx2(psi, 0, 1)
    if cfg[2]:
        for q, p in zip((0, 1), cfg[2]):
            if p != 'I':
                psi = apply_pauli(psi, q, p)
    if with_t:
        psi = tgate(psi, 1, phase)
    if cfg[3]:
        psi = apply_pauli(psi, 1, cfg[3])
    psi = cx2(psi, 0, 1)
    if cfg[4]:
        for q, p in zip((0, 1), cfg[4]):
            if p != 'I':
                psi = apply_pauli(psi, q, p)
    out = {}
    for m0 in (0, 1):
        for m1 in (0, 1):
            amp = ZZERO
            for y in range(4):
                sgn = (m0 * (y & 1) + m1 * (y >> 1 & 1)) & 1
                amp = zadd(amp, zneg(psi[y]) if sgn else psi[y])
            pr = qscale(zreal(zmul(amp, zconj(amp))), Fr(1, 16))
            k = (m0 ^ (cfg[5] == 'f'), m1 ^ (cfg[6] == 'f'))
            out[k] = qadd(out.get(k, QZERO), pr)
    return out


ideal = unenc_probs([None] * 7)
check(ideal[(0, 0)] == C2 and ideal[(1, 1)] == S2 and ideal[(0, 1)] == QZERO
      and ideal[(1, 0)] == QZERO,
      "ideal logical output: P(++) = cos^2(pi/8) = 1/2+sqrt2/4, P(--) = sin^2(pi/8), "
      "P(+-) = P(-+) = 0")
check(not (qpos(qsub(C2, (Fr(1), Fr(0))))) and qpos(qsub(C2, (Fr(1, 2), Fr(0))))
      and C2[1] != 0,
      "P(++) is irrational, so no Clifford circuit (dyadic probabilities) reproduces it")

# ===========================================================================
# PART 4.  Theorem 1: single-fault analysis (gadget level and whole circuit)
# ===========================================================================
print("\n[4] Theorem 1: exhaustive single-fault analysis")


def pauli_weight_le1_plus(x, z):
    """Is X^x Z^z acting on |+_L> equal (up to stabilizers) to a Pauli
    supported on at most one qubit?"""
    xs = set()
    for c in C5L:
        y = x ^ c
        if y == 0:
            xs.add(-1)
        elif y & (y - 1) == 0:
            xs.add(y.bit_length() - 1)
    zs = set()
    syn = tuple(par(z, g) for g in HX + [ALL15])
    if all(s == 0 for s in syn):
        zs.add(-1)
    for q in range(N):
        if tuple(par(1 << q, g) for g in HX + [ALL15]) == syn:
            zs.add(q)
    if not xs or not zs:
        return False
    return (-1 in xs) or (-1 in zs) or bool(xs & zs)


def prep_gadget_single(prep, nqb):
    """Card's gadget-level FT for the prep gadget: each single fault is
    either rejected or leaves a correctable (here: one-qubit) data error."""
    bad = 0
    nrej = 0
    tot = 0
    for (loc, ty, w, x, z, fl) in events(prep):
        vf, _, _ = propagate(prep + [('TL',)], 0, loc, x, z, fl)
        # data error at gadget output:
        xx, zz = x, z
        for i, op in enumerate(prep):
            if i <= loc:
                continue
            if op[0] == 'CX':
                c, t = op[1], op[2]
                if xx >> c & 1:
                    xx ^= 1 << t
                if zz >> t & 1:
                    zz ^= 1 << c
        tot += 1
        if vf:
            nrej += 1
        elif not pauli_weight_le1_plus(xx & ALL15, zz & ALL15):
            bad += 1
    return tot, nrej, bad


tot, nrej, bad = prep_gadget_single(PREP, NQB)
print("  prep gadget: %d single-fault events, %d rejected, %d accepted" % (tot, nrej, tot - nrej))
check(bad == 0, "prep gadget: every accepted single fault leaves an error on <= 1 data "
                "qubit (correctable; also safe under the later transversal T)")
AN = Analysis(PREP, NQB)
nev = len(AN.sig)
nloc = len(set(s[0] for s in AN.sig))
ncx = sum(1 for o in AN.circ if o[0] == 'CX')
nq_tot = 2 * NQB
print("  encoded circuit: %d qubits, %d CNOTs, %d T gates, %d fault locations, "
      "%d single-fault events" % (nq_tot, ncx, N, nloc, nev))
nrej, nben, nmal = AN.single_faults()
print("  single faults: %d rejected by verification, %d accepted and harmless, "
      "%d accepted and harmful" % (nrej, nben, nmal))
check(nmal == 0, "WHOLE-CIRCUIT FAULT TOLERANCE: no single fault anywhere (prep, "
                 "verification, transversal CNOT/T, readout) changes the decoded output")
IDEAL_L = {(0, 0): C2, (1, 1): S2, (0, 1): QZERO, (1, 0): QZERO}
check(all(exact_probs(AN, a, fin) == IDEAL_L for (loc, ty, w, vf, a, fin) in AN.sig if not vf),
      "exact coherent computation: every accepted single fault gives exactly the ideal "
      "logical output distribution")
# gadget-level check for transversal gadgets: single fault touches one position per block
okt = True
for (loc, ty, w, vf, a, fin) in AN.sig:
    op = AN.circ[loc]
    if op[0] in ('CX', 'T', 'MXD') and loc not in AN.prep_locs:
        fa = fin & ALL15
        fb = fin >> N
        okt = okt and popc(reduce_a(a)) <= 1 and popc(fa) <= 1 and popc(fb) <= 1
check(okt, "transversal CNOT / T / readout gadgets: a single internal fault leaves "
           "a one-qubit error per block")

# ===========================================================================
# PART 5.  Exact second-order coefficients (all pairs of fault events)
# ===========================================================================
print("\n[5] Exact enumeration of all pairs of fault events")
TYP = ['P', 'M', '1', '2']
SRN = 27            # S_RIG = SRN/20 (set from a grid scan; see proof.md)


def pair_coefficients(an):
    K = {}
    D = {}
    E = {}
    sig = an.sig
    n = len(sig)
    npairs = nmalp = 0
    consistent = True
    for i in range(n):
        li, ti, wi, vi, ai, fi = sig[i]
        for j in range(i + 1, n):
            lj, tj, wj, vj, aj, fj = sig[j]
            if li == lj:
                continue
            npairs += 1
            if vi != vj:
                continue                      # rejected by verification
            outs = an.outcomes(ai ^ aj, fi ^ fj)
            ls = loss_of(an, ai ^ aj, fi ^ fj)
            if len(outs) == 1 and ls != dev_of(outs):
                consistent = False
            if outs == frozenset([(0, 0)]):
                continue
            nmalp += 1
            key = tuple(sorted((ti, tj), key=TYP.index))
            w = wi * wj
            K[key] = K.get(key, Fr(0)) + w
            E[key] = qadd(E.get(key, QZERO), qscale(ls, w))
            D[key] = qadd(D.get(key, QZERO), qscale(ls if qpos(ls) else QZERO, w))
    return K, D, E, npairs, nmalp, consistent


K, D, E2C, npairs, nmalp, CONS = pair_coefficients(AN)
check(CONS, "exact coherent-branch formula: every accepted pair whose branches agree has "
            "exactly the loss of its logical flip (in particular benign pairs have loss 0)")
print("  E_tt' = exact second-order loss coefficients  [cos^2(pi/8) - P_succ ~ sum E p_t p_t']")
for key in sorted(E2C, key=lambda k: (TYP.index(k[0]), TYP.index(k[1]))):
    print("    E[%s,%s] = %s  (~%.4f)" % (key[0], key[1], qstr(E2C[key]),
                                         float(qlo(E2C[key]))))
EREF = {('P', 'P'): (Fr(2), Fr(49, 4)), ('P', 'M'): (Fr(98), Fr(49)),
        ('P', '1'): (Fr(0), Fr(98, 3)), ('P', '2'): (Fr(1711, 20), Fr(21649, 240)),
        ('M', 'M'): (Fr(105), Fr(105, 2)), ('M', '1'): (Fr(140), Fr(70)),
        ('M', '2'): (Fr(4927, 15), Fr(1991, 12)), ('1', '1'): (Fr(0), Fr(70, 3)),
        ('1', '2'): (Fr(1456, 15), Fr(1624, 15)),
        ('2', '2'): (Fr(373921, 1800), Fr(45739, 300))}
check(E2C == EREF, "exact loss coefficients equal the values recorded in proof.md")
check(all(D[k] == E2C[k] for k in D),
      "no accepted pair has negative loss, so the bound D equals the exact coefficient E")
print("  %d pairs of events at distinct locations, %d accepted-and-malignant" % (npairs, nmalp))
print("  K_tt' = sum over malignant pairs of (1/k_t)(1/k_t')  [P(malignant) ~ sum K p_t p_t']")
for key in sorted(K, key=lambda k: (TYP.index(k[0]), TYP.index(k[1]))):
    print("    K[%s,%s] = %s  (~%.4f)" % (key[0], key[1], K[key], K[key].numerator / K[key].denominator))
KREF = {('P', 'P'): Fr(94), ('P', 'M'): Fr(392), ('P', '1'): Fr(392, 3),
        ('P', '2'): Fr(9166, 15), ('M', 'M'): Fr(210), ('M', '1'): Fr(280),
        ('M', '2'): Fr(14254, 15), ('1', '1'): Fr(140, 3), ('1', '2'): Fr(16968, 45),
        ('2', '2'): Fr(194948, 225)}
check(K == KREF, "pair coefficients equal the values recorded in proof.md (exact Fractions)")

# discard (rejection) probability to first order
REJ = {}
for (loc, ty, w, vf, a, fin) in AN.sig:
    if vf:
        REJ[ty] = REJ.get(ty, Fr(0)) + w
print("  first-order rejection rate per attempt (both blocks): " +
      ", ".join("%s p_%s" % (REJ[t], t) for t in TYP if t in REJ))

# ===========================================================================
# PART 6.  Exact unencoded success probability (all 65536 fault configurations)
# ===========================================================================
print("\n[6] Exact unencoded run (same circuit on 2 physical qubits)")


def unencoded_buckets(phase=ZETA, with_t=True):
    buckets = {}
    for cfg in itertools.product(*UOPTS):
        mask = 0
        wt = Fr(1)
        for i, c in enumerate(cfg):
            if c is not None:
                mask |= 1 << i
                wt *= KFR[UTYPES[i]]
        pr = unenc_probs(cfg, phase, with_t).get((0, 0), QZERO)
        buckets[mask] = qadd(buckets.get(mask, QZERO), qscale(pr, wt))
    return buckets


UB = unencoded_buckets()
check(UB[0] == C2, "fault-free unencoded P(++) = cos^2(pi/8)")
u1 = {}
for i in range(7):
    d = qsub(C2, UB[1 << i])
    u1[UTYPES[i]] = qadd(u1.get(UTYPES[i], QZERO), d)
for t in TYP:
    print("    first-order loss coefficient u_%s = %s" % (t, qstr(u1[t])))
check(u1['P'] == (Fr(1), Fr(1, 2)) and u1['M'] == (Fr(1), Fr(1, 2))
      and u1['2'] == (Fr(8, 15), Fr(8, 15)) and u1['1'] == (Fr(0), Fr(1, 3)),
      "u_P = u_M = 2 cos^2(pi/8), u_2 = (8/15)(1+sqrt2), u_1 = sqrt2/3 (exact)")


def poly_mul(p, q):
    r = {}
    for i, a in p.items():
        for j, b in q.items():
            r[i + j] = qadd(r.get(i + j, QZERO), qmul(a, b))
    return r


def unenc_poly_s(rates):
    """delta_U(s) = cos^2 - P_succ^U at p_t = s * rates[t], as {power: Q(sqrt2)}."""
    tot = {}
    for mask, val in UB.items():
        poly = {0: val}
        for i in range(7):
            r = rates[UTYPES[i]]
            if mask >> i & 1:
                poly = poly_mul(poly, {1: (r, Fr(0))})
            else:
                poly = poly_mul(poly, {0: (Fr(1), Fr(0)), 1: (-r, Fr(0))})
        for k, v in poly.items():
            tot[k] = qadd(tot.get(k, QZERO), v)
    d = {k: (qneg_(v)) for k, v in tot.items()}
    d[0] = qadd(d.get(0, QZERO), C2)
    return {k: v for k, v in d.items() if v != QZERO}


def qneg_(u):
    return (-u[0], -u[1])


# ===========================================================================
# PART 7.  Rates from the primary source and the break-even analysis
# ===========================================================================
print("\n[7] Memory-free gate-fault model N0: break-even at Helios component-level rates")
# arXiv:2511.05465 abstract: average infidelities 2.5(1)e-5 (1Q), 7.9(2)e-4 (2Q),
# 4.8(6)e-4 (SPAM).  Depolarizing probability p = (d+1)/d * r  (d = 2, 4).
R_H = {'1': Fr(3, 2) * Fr(25, 10 ** 6), '2': Fr(5, 4) * Fr(79, 10 ** 5),
       'P': Fr(48, 10 ** 5) / 2, 'M': Fr(48, 10 ** 5) / 2}
print("  p_1 = %s, p_2 = %s, p_P = %s, p_M = %s" % tuple(dec(R_H[t], 4) for t in '12PM'))


def quad(Kd, r, qs=False):
    tot = QZERO if qs else Fr(0)
    for (a, b), v in Kd.items():
        if qs:
            tot = qadd(tot, qscale(v, r[a] * r[b]))
        else:
            tot += v * r[a] * r[b]
    return tot


def lin(u, r):
    tot = QZERO
    for t in TYP:
        tot = qadd(tot, qscale(u[t], r[t]))
    return tot


def location_sums(an, r):
    lam = Fr(0)
    lam_prep = Fr(0)
    seen = set()
    for (loc, ty, w, vf, a, fin) in an.sig:
        if loc in seen:
            continue
        seen.add(loc)
        lam += r[ty]
        if loc in an.prep_locs:
            lam_prep += r[ty]
    return lam, lam_prep


def qquad(Kd, r):
    """sum_{tt'} Kd[tt'] r_t r_t' for Kd with Fraction or Q(sqrt2) values."""
    tot = QZERO
    for (a, b), v in Kd.items():
        vv = v if isinstance(v, tuple) else (v, Fr(0))
        tot = qadd(tot, qscale(vv, r[a] * r[b]))
    return tot


def report(label, r):
    eK, eD, eE, uu = qquad(K, r), qquad(D, r), qquad(E2C, r), lin(u1, r)
    print("  %s" % label)
    print("    encoded loss, exact 2nd-order term   sum E p p = %s" % dec(qlo(eE), 4))
    print("    encoded loss, bound  sum D p p (dev>=0) = %s ; sum K p p = %s"
          % (dec(qhi(eD), 4), dec(qhi(eK), 4)))
    print("    unencoded loss, exact 1st-order term sum u p = %s" % dec(qlo(uu), 4))
    return eK, eD, eE, uu


eK, eD, eE, U1 = report("Helios component rates:", R_H)
check(qpos(qsub(U1, eE)) and qpos(qsub(U1, eD)),
      "N0 only (no memory faults), LEADING ORDER at Helios component rates: encoded loss < unencoded loss "
      "(exact ratio %.3f; bound ratio %.3f)" % (float(qhi(eE)) / float(qlo(U1)),
                                                float(qhi(eD)) / float(qlo(U1))))

# discard rate of the repeat-until-success preparation (first order) and shot budget
rej_H = sum(REJ[t] * R_H[t] for t in REJ)
print("  first-order discard probability per joint preparation attempt: %s" % dec(rej_H, 3))
check(Fr(9, 100) < rej_H < Fr(10, 100), "predicted discard rate per attempt is 9-10 %")
DELTA = qsub(U1, eE)                         # predicted P_succ advantage (leading order)
VAR = qmul(C2, S2)                           # Bernoulli variance cos^2 sin^2 = 1/8
check(VAR == (Fr(1, 8), Fr(0)), "per-shot variance of the success indicator ~ cos^2 sin^2 = 1/8")
for zz in (3, 5):
    nshots = Fr(zz * zz) * 2 * VAR[0] / (qlo(DELTA) ** 2)
    print("  N0 only: shots per arm for a %d-sigma separation of P_succ (leading order): %s"
          % (zz, dec(nshots, 2)))

# ---- rigorous bound for all s in (0, s_rig]
LAM, LAMP = location_sums(AN, R_H)
dU = unenc_poly_s(R_H)
print("  Lambda (sum of all location rates) = %s, Lambda_prep = %s"
      % (dec(LAM, 4), dec(LAMP, 4)))
lin_dU = dU.get(1, QZERO)
check(lin_dU == U1, "linear term of the exact unencoded loss polynomial equals sum u_t p_t")


def g_poly(D2v, lam, lamp, dU):
    """g(s) = [delta_U(s)(1 - lamp s) - D2 s^2 - c2 lam^3 s^3/6] / s  as {power: Q}."""
    num = poly_mul(dU, {0: (Fr(1), Fr(0)), 1: (-lamp, Fr(0))})
    num[2] = qsub(num.get(2, QZERO), D2v)
    num[3] = qsub(num.get(3, QZERO), qscale(C2, lam ** 3 / 6))
    assert num.get(0, QZERO) == QZERO
    return {k - 1: v for k, v in num.items() if k >= 1}


def lower_on(gp, a, b):
    """Rational lower bound of polynomial gp on [a, b] (0 <= a <= b)."""
    lo = Fr(0)
    for k, v in gp.items():
        if k == 0:
            lo += qlo(v)
            continue
        vlo = qlo(v)
        lo += vlo * (a ** k if vlo >= 0 else b ** k)
    return lo


def certify(gp, smax, pieces):
    for i in range(pieces):
        a = smax * i / pieces
        b = smax * (i + 1) / pieces
        if lower_on(gp, a, b) <= 0:
            return False
    return True


GP = g_poly(eD, LAM, LAMP, dU)
S_RIG = Fr(SRN, 20)
check(certify(GP, S_RIG, 400),
      "RIGOROUS (Corollary C1, memory-free model N0 only): for every s in (0, %s], "
      "P_succ(encoded) > P_succ(unencoded) with p_t = s * p_t(Helios)  [exact interval proof, 400 pieces]" % S_RIG)
check(not certify(GP, S_RIG + Fr(1, 20), 400),
      "the certificate method stops at s = %s (next grid point %s is not certified)"
      % (S_RIG, S_RIG + Fr(1, 20)))

# The former prediction P2 (system-level effective 2Q error with memory folded
# into p_2) is WITHDRAWN in this revision; see [8]-[9] and negative control N14.
R_S = dict(R_H)
R_S['2'] = Fr(5, 4) * Fr(20, 10 ** 4)      # arXiv:2511.05465: eps_eff,2Q = 2.0(3)e-3


# threshold in p_2 with the other rates fixed at the Helios values
def threshold(Kd):
    def F(p2):
        r = dict(R_H)
        r['2'] = p2
        return qsub(lin(u1, r), qquad(Kd, r))
    lo, hi = Fr(1, 10 ** 4), Fr(1, 100)
    assert qpos(F(lo)) and not qpos(F(hi))
    for _ in range(40):
        mid = (lo + hi) / 2
        if qpos(F(mid)):
            lo = mid
        else:
            hi = mid
    return lo


tK, tD, tE = threshold(K), threshold(D), threshold(E2C)
print("  P1 (N0 only): leading-order p_2 break-even threshold (other rates at Helios values, p_I = 0):")
print("    by K: %s ; by D: %s ; exact 2nd-order coefficient: %s"
      % (dec(tK, 4), dec(tD, 4), dec(tE, 4)))
print("    as average 2Q infidelity r_2 = (4/5) p_2: %s ; %s ; %s"
      % (dec(tK * Fr(4, 5), 3), dec(tD * Fr(4, 5), 3), dec(tE * Fr(4, 5), 3)))
check(R_H['2'] < tK <= tD == tE,
      "N0 only: Helios component p_2 < p_2*(K) <= p_2*(exact)")

# ===========================================================================
# PART 8.  Explicit layer schedule and memory (idle) faults: model N_I
# ===========================================================================
# Model N_I = N0 plus one memory location per live qubit per two-qubit-gate
# layer.  A memory location is a single-qubit Pauli channel: X, Y, Z each with
# probability p_I/3 (depolarizing).  Schedule convention (also used for the
# unencoded run):  layer l = [prepare the qubits whose first CNOT is in layer
# l] -> [memory location on every live qubit] -> [1Q gates of layer l] ->
# [CNOTs of layer l] -> [measure the verification qubits whose last CNOT is in
# layer l].  A qubit is live in layers first(q) .. end(q); end(q) = last
# CNOT layer for verification qubits, and the final layer for data qubits.
# Both blocks are prepared in parallel; a rejection in either block restarts
# the joint attempt (no extra waiting).  The transversal CNOT, T, CNOT start
# only after both verifications (a barrier): layers D+1 and D+2.
print("\n[8] Explicit layer schedule and memory faults (model N_I)")
MEMP = ((1, 0), (1, 1), (0, 1))        # (x, z) of X, Y, Z on one qubit


def asap_layers(prep):
    last, lay = {}, {}
    for i, o in enumerate(prep):
        if o[0] == 'CX':
            c, t = o[1], o[2]
            lay[i] = 1 + max(last.get(c, 0), last.get(t, 0))
            last[c] = last[t] = lay[i]
    return lay, max(lay.values())


def alap_layers(prep):
    _, D = asap_layers(prep)
    nxt, lay = {}, {}
    for i in reversed(range(len(prep))):
        o = prep[i]
        if o[0] == 'CX':
            c, t = o[1], o[2]
            lay[i] = min(nxt.get(c, D + 1), nxt.get(t, D + 1)) - 1
            nxt[c] = nxt[t] = lay[i]
    return lay, D


def windows(prep, nqb, lay, D):
    first, lastl = {}, {}
    for i, l in lay.items():
        for q in prep[i][1:]:
            first[q] = min(first.get(q, D + 9), l)
            lastl[q] = max(lastl.get(q, 0), l)
    end = {q: (D + 2 if q < N else lastl[q]) for q in range(nqb)}
    return first, lastl, end


def layered_circuit(prep, nqb, lay, D, mem=True, active_only=False):
    """Full encoded circuit in layer order, with 'MEM' locations.
    Returns (circ, layer_of_op)."""
    first, lastl, end = windows(prep, nqb, lay, D)
    prepop = {o[1]: o[0] for o in prep if o[0] in ('PZ', 'PX')}
    measop = {o[1]: o[0] for o in prep if o[0] in ('MZ', 'MX')}
    circ, lyr = [], []

    def put(op, l):
        circ.append(op)
        lyr.append(l)
    for l in range(1, D + 3):
        for off in (0, nqb):
            for q in range(nqb):
                if first[q] == l:
                    put((prepop[q], q + off), l)
        if mem:
            for off in (0, nqb):
                for q in range(nqb):
                    if first[q] <= l <= end[q]:
                        if active_only:
                            act = (l > D) or any(lay[i] == l and q in prep[i][1:] for i in lay)
                            if not act:
                                continue
                        put(('MEM', q + off), l)
        if l <= D:
            for off in (0, nqb):
                for i, o in enumerate(prep):
                    if o[0] == 'CX' and lay[i] == l:
                        put(('CX', o[1] + off, o[2] + off), l)
                for q in range(N, nqb):
                    if lastl[q] == l:
                        put((measop[q], q + off), l)
        else:
            if l == D + 2:
                put(('TL',), l)
                for j in range(N):
                    put(('T', nqb + j), l)
            for j in range(N):
                put(('CX', j, nqb + j), l)
    for j in range(2 * N):
        put(('MXD', j if j < N else nqb + j - N), D + 3)
    return circ, lyr


def events_m(circ, memp=MEMP):
    ev = events(circ)
    w = Fr(1, len(memp))
    for i, op in enumerate(circ):
        if op[0] == 'MEM':
            q = op[1]
            for (xx, zz) in memp:
                ev.append((i, 'I', w, (1 << q) if xx else 0, (1 << q) if zz else 0, False))
    return ev


class LayeredAnalysis(Analysis):
    """Same Pauli-frame / coherent-branch machinery as Analysis, on a given
    layered circuit that may contain memory locations."""
    def __init__(self, circ, B, memp=MEMP):
        self.circ, self.A, self.B = circ, 0, B
        self.decoder = logical_flip
        self.branch = True
        tl = [i for i, o in enumerate(circ) if o[0] == 'TL'][0]
        self.beta = [propagate(circ, B, tl, 0, 1 << (B + j), False)[2] for j in range(N)]
        self.sig = []
        for (loc, ty, w, x, z, fl) in events_m(circ, memp):
            vf, a, fin = propagate(circ, B, loc, x, z, fl)
            self.sig.append((loc, ty, w, vf, a, fin))
        self.cache = {}
        self.lcache = {}


def per_qubit_sequences(circ):
    seq = {}
    for o in circ:
        if o[0] in ('MEM', 'TL'):
            continue
        for q in o[1:]:
            seq.setdefault(q, []).append(o)
    return seq


def mem_count(prep, nqb, lay, D):
    first, lastl, end = windows(prep, nqb, lay, D)
    return sum(end[q] - first[q] + 1 for q in range(nqb))


LAY, DP = alap_layers(PREP)
LAY_S, _ = asap_layers(PREP)
CIRC_L, LYR = layered_circuit(PREP, NQB, LAY, DP)
CIRC_SEQ = full_circuit(PREP, NQB)[0]
n_mem = sum(1 for o in CIRC_L if o[0] == 'MEM')
print("  schedule: ALAP (as late as possible) with the minimum depth of the fixed gate order")
print("  preparation depth D = %d two-qubit-gate layers; total depth D + 2 = %d" % (DP, DP + 2))
print("  memory locations: %d per block in the preparation + final layers, %d in total"
      % (mem_count(PREP, NQB, LAY, DP), n_mem))
print("  (ASAP schedule of the same depth: %d per block, %d in total)"
      % (mem_count(PREP, NQB, LAY_S, DP), 2 * mem_count(PREP, NQB, LAY_S, DP)))
print("  layer table of one preparation block (CNOT control->target; data 0-14, verification 15-19):")
for l in range(1, DP + 1):
    print("    L%02d: %s" % (l, " ".join("%d>%d" % (PREP[i][1], PREP[i][2])
                                       for i in sorted(LAY) if LAY[i] == l)))
print("    L%02d: transversal CNOT A_j -> B_j (j = 0..14)" % (DP + 1))
print("    L%02d: transversal T^dag on B_j, then transversal CNOT A_j -> B_j; then X readout of 30 data qubits" % (DP + 2))
FIRST, LASTL, ENDW = windows(PREP, NQB, LAY, DP)
print("  live windows: data qubits first layer %s ; verification qubits (first,last) %s"
      % ([FIRST[q] for q in range(N)], [(FIRST[q], LASTL[q]) for q in range(N, NQB)]))
check(per_qubit_sequences(CIRC_L) == per_qubit_sequences(CIRC_SEQ),
      "the layered circuit keeps the operation order on every qubit (it is a linear extension "
      "of the original circuit, so the unitary and all gate-fault propagations are unchanged)")
ok_disj = True
for l in set(LYR):
    used = []
    for o, ll in zip(CIRC_L, LYR):
        if ll == l and o[0] == 'CX':
            used += list(o[1:])
    ok_disj = ok_disj and len(used) == len(set(used))
check(ok_disj, "inside every layer the CNOTs act on disjoint qubits (1Q gates of a layer act before its CNOTs)")


def schedule_is_locally_optimal(prep, nqb, lay, D):
    cx = [i for i, o in enumerate(prep) if o[0] == 'CX']
    seq = {}
    for i in cx:
        for q in prep[i][1:]:
            seq.setdefault(q, []).append(i)
    base = mem_count(prep, nqb, lay, D)
    for i in cx:
        lo, hi = 1, D
        for q in prep[i][1:]:
            s, k = seq[q], seq[q].index(i)
            if k > 0:
                lo = max(lo, lay[s[k - 1]] + 1)
            if k < len(s) - 1:
                hi = min(hi, lay[s[k + 1]] - 1)
        for l in range(lo, hi + 1):
            trial = dict(lay)
            trial[i] = l
            if mem_count(prep, nqb, trial, D) < base:
                return False
    return True


check(schedule_is_locally_optimal(PREP, NQB, LAY, DP)
      and mem_count(PREP, NQB, LAY, DP) < mem_count(PREP, NQB, LAY_S, DP),
      "no single-CNOT move in the ALAP schedule lowers the memory-location count; "
      "ALAP uses fewer memory locations than ASAP")

ANL = LayeredAnalysis(CIRC_L, NQB)
check(ANL.beta == AN.beta, "T-branch Z propagation is identical in the layered circuit")
nev_m = len(ANL.sig)
nmem_ev = sum(1 for s in ANL.sig if s[1] == 'I')
nr = nb = nm = 0
for s in ANL.sig:
    if s[3]:
        nr += 1
    elif ANL.outcomes(s[4], s[5]) == frozenset([(0, 0)]):
        nb += 1
    else:
        nm += 1
print("  model N_I: %d fault events (%d gate/SPAM + %d memory); %d rejected, %d accepted and harmless, "
      "%d accepted and harmful" % (nev_m, nev_m - nmem_ev, nmem_ev, nr, nb, nm))
check(nm == 0 and nev_m - nmem_ev == nev,
      "THEOREM 1 WITH MEMORY: no single fault of model N_I (including every memory fault "
      "of the schedule) changes the decoded output")
check(all(exact_probs(ANL, s[4], s[5]) == IDEAL_L for s in ANL.sig if not s[3]),
      "exact coherent computation: every accepted single fault of N_I gives exactly the ideal output")


def layered_prep_block(prep, nqb, lay, D):
    """One preparation block alone, layers 1..D, with its memory locations."""
    first, lastl, end = windows(prep, nqb, lay, D)
    prepop = {o[1]: o[0] for o in prep if o[0] in ('PZ', 'PX')}
    measop = {o[1]: o[0] for o in prep if o[0] in ('MZ', 'MX')}
    c = []
    for l in range(1, D + 1):
        c += [(prepop[q], q) for q in range(nqb) if first[q] == l]
        c += [('MEM', q) for q in range(nqb) if first[q] <= l <= min(end[q], D)]
        c += [('CX', o[1], o[2]) for i, o in enumerate(prep) if o[0] == 'CX' and lay[i] == l]
        c += [(measop[q], q) for q in range(N, nqb) if lastl[q] == l]
    return c


def prep_gadget_single_layered(prep, nqb, lay, D):
    """Gadget-level FT of one layered preparation block including its memory
    locations: each single fault is rejected or leaves a one-qubit data error
    up to stabilizers."""
    cut = layered_prep_block(prep, nqb, lay, D)
    bad = tot = rej = 0
    for (loc, ty, w, x, z, fl) in events_m(cut):
        vf, _, _ = propagate(cut + [('TL',)], 0, loc, x, z, fl)
        xx, zz = x, z
        for i, op in enumerate(cut):
            if i > loc and op[0] == 'CX':
                cc, t = op[1], op[2]
                if xx >> cc & 1:
                    xx ^= 1 << t
                if zz >> t & 1:
                    zz ^= 1 << cc
        tot += 1
        if vf:
            rej += 1
        elif not pauli_weight_le1_plus(xx & ALL15, zz & ALL15):
            bad += 1
    return tot, rej, bad, sum(1 for o in cut if o[0] == 'MEM')


tot_g, rej_g, bad_g, nmb = prep_gadget_single_layered(PREP, NQB, LAY, DP)
print("  layered prep gadget with %d memory locations: %d single-fault events, %d rejected"
      % (nmb, tot_g, rej_g))
check(bad_g == 0, "prep gadget with memory: every accepted single fault leaves an error on <= 1 data qubit")


def class_coeffs(an, keep=None):
    """Exact second-order coefficients by signature classes.
    Pairs with equal signatures cancel (loss 0).  Pairs of events at the same
    location are subtracted.  Returns (E, K, Dpos, Dneg, n_classes)."""
    cls, locev = {}, {}
    for (loc, ty, w, vf, a, fin) in an.sig:
        if keep is not None and ty not in keep:
            continue
        key = (ty, vf, a, fin)
        cls[key] = cls.get(key, Fr(0)) + w
        locev.setdefault(loc, []).append((key, w))
    groups = {}
    for key in cls:
        groups.setdefault(key[1], []).append(key)
    E, K, Dp, Dn = {}, {}, {}, {}

    def add(k1, k2, wt):
        a, fin = k1[2] ^ k2[2], k1[3] ^ k2[3]
        outs = an.outcomes(a, fin)
        if outs == frozenset([(0, 0)]):
            return
        ls = loss_of(an, a, fin)
        tk = tuple(sorted((k1[0], k2[0]), key='PM12I'.index))
        K[tk] = K.get(tk, Fr(0)) + wt
        E[tk] = qadd(E.get(tk, QZERO), qscale(ls, wt))
        if qpos(ls):
            Dp[tk] = qadd(Dp.get(tk, QZERO), qscale(ls, wt))
        elif ls != QZERO:
            Dn[tk] = qadd(Dn.get(tk, QZERO), qscale(ls, -wt))
    for vf, keys in groups.items():
        for i in range(len(keys)):
            ki = keys[i]
            for j in range(i + 1, len(keys)):
                kj = keys[j]
                if ki[2] != kj[2] or ki[3] != kj[3]:
                    add(ki, kj, cls[ki] * cls[kj])
    for loc, lst in locev.items():
        for i in range(len(lst)):
            for j in range(i + 1, len(lst)):
                (ki, wi), (kj, wj) = lst[i], lst[j]
                if ki != kj and ki[1] == kj[1] and (ki[2] != kj[2] or ki[3] != kj[3]):
                    add(ki, kj, -wi * wj)
    E = {k: v for k, v in E.items() if v != QZERO}
    K = {k: v for k, v in K.items() if v != 0}
    return E, K, Dp, Dn, len(cls)


Eg, Kg, _, Dng, ncg = class_coeffs(ANL, keep='PM12')
check(Eg == EREF and Kg == KREF and not Dng,
      "independent cross-check: signature-class method on the layered circuit reproduces the "
      "brute-force gate-fault coefficients E_tt' and K_tt' of [5] exactly")
EM, KM, DPM, DNM, ncm = class_coeffs(ANL)
print("  THEOREM 2-M: exact second-order coefficients of model N_I (%d signature classes)" % ncm)
print("  new memory coefficients E_tI (all gate/SPAM coefficients E_tt' are unchanged):")
for key in [('P', 'I'), ('M', 'I'), ('1', 'I'), ('2', 'I'), ('I', 'I')]:
    print("    E[%s,%s] = %s  (~%.4f) ; K[%s,%s] = %s  (~%.4f)"
          % (key[0], key[1], qstr(EM[key]), float(qlo(EM[key])), key[0], key[1], KM[key],
             KM[key].numerator / KM[key].denominator))
EMREF = dict(EREF)
EMREF.update({('P', 'I'): (Fr(4043, 6), Fr(16421, 24)), ('M', 'I'): (Fr(7951, 3), Fr(10641, 8)),
              ('1', 'I'): (Fr(812), Fr(7924, 9)), ('2', 'I'): (Fr(19501, 6), Fr(1657271, 720)),
              ('I', 'I'): (Fr(935401, 72), Fr(1298939, 144))})
KMREF = dict(KREF)
KMREF.update({('P', 'I'): Fr(5212), ('M', 'I'): Fr(27584, 3), ('1', 'I'): Fr(31276, 9),
              ('2', 'I'): Fr(74896, 5), ('I', 'I'): Fr(602303, 9)})
check(EM == EMREF and KM == KMREF, "memory-inclusive coefficients equal the values recorded in proof.md")
check(not DNM, "no accepted pair of N_I has negative loss (so D = E also with memory)")
REJM = {}
for s in ANL.sig:
    if s[3]:
        REJM[s[1]] = REJM.get(s[1], Fr(0)) + s[2]
NLOC = {}
for loc in sorted(set(s[0] for s in ANL.sig)):
    t = [s[1] for s in ANL.sig if s[0] == loc][0]
    NLOC[t] = NLOC.get(t, 0) + 1
print("  locations per type: " + ", ".join("%s: %d" % (t, NLOC[t]) for t in 'PM12I'))
print("  first-order rejection weight per attempt: " +
      ", ".join("%s p_%s" % (REJM[t], t) for t in 'PM12I' if t in REJM))
check(REJM['I'] == Fr(1204, 3) and NLOC['I'] == 792, "memory: 792 locations; 1204 of the 2376 memory events are rejected")

# ===========================================================================
# PART 9.  Break-even with memory faults (Helios memory error)
# ===========================================================================
print("\n[9] Break-even with memory faults at Helios rates (arXiv:2511.05465 Table II, Table A5)")
# Table II: transport idle, linear memory error rate 5(1)e-4 (average infidelity per qubit
# per depth-1 transport = per two-qubit-gate layer).  Table A5: depth-1 average infidelity
# 6.0(3)e-4.  Pauli probability p_I = (3/2) r.
P_I_T2 = Fr(3, 2) * Fr(5, 10 ** 4)
P_I_A5 = Fr(3, 2) * Fr(6, 10 ** 4)
print("  p_I(Table II) = 3/2 * 5.0e-4 = %s ; p_I(Table A5) = 3/2 * 6.0e-4 = %s"
      % (dec(P_I_T2, 2), dec(P_I_A5, 2)))


# ---- exact unencoded loss polynomial with memory: density-matrix channel composition
def zr(x):
    return (Fr(x), Fr(0), Fr(0), Fr(0))


def bp_add(p, q):
    r = dict(p)
    for k, v in q.items():
        r[k] = zadd(r.get(k, ZZERO), v)
    return {k: v for k, v in r.items() if v != ZZERO}


def bp_mul(p, q):
    r = {}
    for k1, v1 in p.items():
        for k2, v2 in q.items():
            k = (k1[0] + k2[0], k1[1] + k2[1])
            r[k] = zadd(r.get(k, ZZERO), zmul(v1, v2))
    return {k: v for k, v in r.items() if v != ZZERO}


def bp_scal(p, z):
    return {k: zmul(v, z) for k, v in p.items() if zmul(v, z) != ZZERO}


def monomial_cols(op):
    cols = []
    for y in range(4):
        e = [ZZERO] * 4
        e[y] = ZONE
        v = op(e)
        nz = [(k, v[k]) for k in range(4) if v[k] != ZZERO]
        assert len(nz) == 1
        cols.append(nz[0])
    return cols


def conj_rho(rho, cols):
    out = [[{} for _ in range(4)] for _ in range(4)]
    for y in range(4):
        ty, cy = cols[y]
        for y2 in range(4):
            ty2, cy2 = cols[y2]
            out[ty][ty2] = bp_scal(rho[y][y2], zmul(cy, zconj(cy2)))
    return out


def pauli_channel(rho, ops, prob):
    one_minus = bp_add({(0, 0): ZONE}, bp_scal(prob, zr(-1)))
    acc = [[bp_mul(rho[a][b], one_minus) for b in range(4)] for a in range(4)]
    for P in ops:
        c = conj_rho(rho, monomial_cols(P))
        for a in range(4):
            for b in range(4):
                acc[a][b] = bp_add(acc[a][b], bp_mul(c[a][b], bp_scal(prob, zr(Fr(1, len(ops))))))
    return acc


def pauli2(spec):
    def f(psi):
        for q, p in zip((0, 1), spec):
            if p != 'I':
                psi = apply_pauli(psi, q, p)
        return psi
    return f


def unenc_poly_sm(rates, mem_paulis='XYZ', mem=True):
    """L_U(s, m) = cos^2(pi/8) - P_succ(unencoded) at p_t = s*rates[t] (t = P, M, 1, 2) and
    p_I = m, as {(power of s, power of m): Q(sqrt2)}.  Schedule: layer 1 = memory on both
    qubits, CNOT; layer 2 = memory on both qubits, T, CNOT; X readout."""
    s1, m1 = {(1, 0): ZONE}, {(0, 1): ZONE}
    rho = [[{(0, 0): zr(Fr(1, 4))} for _ in range(4)] for _ in range(4)]
    ZA, ZB = pauli2(('Z', 'I')), pauli2(('I', 'Z'))
    for P in (ZA, ZB):
        rho = pauli_channel(rho, [P], bp_scal(s1, zr(rates['P'])))
    memA = [pauli2((p, 'I')) for p in mem_paulis]
    memB = [pauli2(('I', p)) for p in mem_paulis]
    for layer in (1, 2):
        if mem:
            rho = pauli_channel(rho, memA, m1)
            rho = pauli_channel(rho, memB, m1)
        if layer == 2:
            rho = conj_rho(rho, monomial_cols(lambda psi: tgate(psi, 1, ZETA)))
            rho = pauli_channel(rho, [pauli2(('I', p)) for p in 'XYZ'], bp_scal(s1, zr(rates['1'])))
        rho = conj_rho(rho, monomial_cols(lambda psi: cx2(psi, 0, 1)))
        rho = pauli_channel(rho, [pauli2(sp) for sp in P2L], bp_scal(s1, zr(rates['2'])))
    for P in (ZA, ZB):                     # X-readout flip = Z before the measurement
        rho = pauli_channel(rho, [P], bp_scal(s1, zr(rates['M'])))
    tot = {}
    for a in range(4):
        for b in range(4):
            tot = bp_add(tot, rho[a][b])
    tot = bp_scal(tot, zr(Fr(1, 4)))       # <++| rho |++>
    loss = bp_add({(0, 0): (C2[0], C2[1], Fr(0), -C2[1])}, bp_scal(tot, zr(-1)))
    return {k: zreal(v) for k, v in loss.items()}


LUSM = unenc_poly_sm(R_H)
check({k[0]: v for k, v in LUSM.items() if k[1] == 0} == dU,
      "unencoded run: density-matrix channel polynomial at p_I = 0 equals the 65536-configuration "
      "enumeration of [6] exactly")
U_I = LUSM[(0, 1)]
print("    first-order loss coefficient u_I = %s" % qstr(U_I))
check(U_I == (Fr(1), Fr(5, 6)), "u_I = 2 cos^2(pi/8) + sqrt2/3 = 1 + (5/6) sqrt2 (exact; 4 memory locations)")


def rates_with(m, base=R_H):
    r = dict(base)
    r['I'] = m
    return r


def lin_m(r):
    return qadd(lin(u1, r), qscale(U_I, r['I']))


def lu_exact(m, s=Fr(1)):
    tot = QZERO
    for (i, j), v in LUSM.items():
        tot = qadd(tot, qscale(v, s ** i * m ** j))
    return tot


def report_m(label, m):
    r = rates_with(m)
    le, lk, lu, lux = qquad(EM, r), qquad(KM, r), lin_m(r), lu_exact(m)
    print("  %s (p_I = %s):" % (label, dec(m, 3)))
    print("    encoded loss, exact 2nd-order term sum E p p = %s ; sum K p p = %s"
          % (dec(qlo(le), 4), dec(qlo(lk), 4)))
    print("    unencoded loss, 1st-order sum u p = %s ; exact polynomial L_U = %s"
          % (dec(qlo(lu), 4), dec(qlo(lux), 4)))
    print("    leading-order ratio encoded/unencoded = %.3f" % (float(qlo(le)) / float(qlo(lu))))
    return le, lu, lux


le75, lu75, lux75 = report_m("Helios Table II memory", P_I_T2)
check(qpos(qsub(le75, lu75)) and qpos(qsub(le75, lux75)),
      "REVERSAL at Table II memory rate: leading-order encoded loss > unencoded loss")
le90, lu90, lux90 = report_m("Helios Table A5 memory", P_I_A5)
check(qpos(qsub(le90, lu90)), "REVERSAL at Table A5 memory rate: leading-order encoded loss > unencoded loss")
mem_part = qsub(le75, qquad(EREF, R_H))
print("  at p_I = 7.5e-4: memory-memory term E_II p_I^2 = %s ; memory-gate cross terms = %s"
      % (dec(qlo(qscale(EM[('I', 'I')], P_I_T2 ** 2)), 3),
         dec(qlo(qsub(mem_part, qscale(EM[('I', 'I')], P_I_T2 ** 2))), 3)))
check(Fr(18, 1000) < qlo(le75) and qhi(le75) < Fr(22, 1000)
      and Fr(37, 10000) < qlo(lux75) and qhi(lux75) < Fr(38, 10000),
      "the reviewer's simple estimate (encoded ~1.9e-2, unencoded ~3.7e-3) has the right size: "
      "exact encoded leading order in (1.8e-2, 2.2e-2), exact L_U in (3.7e-3, 3.8e-3)")

# ---- leading-order memory threshold at Helios gate/SPAM rates: F(m) = a m^2 + b m + c
QA = EM[('I', 'I')]
QB = qsub(qadd(qadd(qscale(EM[('P', 'I')], R_H['P']), qscale(EM[('M', 'I')], R_H['M'])),
               qadd(qscale(EM[('1', 'I')], R_H['1']), qscale(EM[('2', 'I')], R_H['2']))), U_I)
QC = qsub(qquad(EREF, R_H), lin(u1, R_H))


def F_lead(m, Kd=EM):
    r = rates_with(m)
    return qsub(qquad(Kd, r), lin_m(r))       # > 0 <=> encoded loses at leading order


def bisect_root(F, lo, hi, it=60):
    assert not qpos(F(lo)) and qpos(F(hi))
    for _ in range(it):
        mid = (lo + hi) / 2
        if qpos(F(mid)):
            hi = mid
        else:
            lo = mid
    return lo, hi


check(all(F_lead(m) == qadd(qadd(qscale(QA, m * m), qscale(QB, m)), QC)
          for m in (Fr(1, 10 ** 4), Fr(2, 10 ** 4), Fr(3, 7))) and qpos(QA) and not qpos(QC),
      "F(p_I) = a p_I^2 + b p_I + c with a = E_II > 0 and c = sum E p p - sum u p < 0 (one positive root)")
print("  exact threshold p_I* = (-b + sqrt(b^2 - 4ac)) / (2a), with")
print("    a = %s" % qstr(QA))
print("    b = %s" % qstr(QB))
print("    c = %s" % qstr(QC))
TLO, THI = bisect_root(F_lead, Fr(0), Fr(1, 10 ** 3))
print("  p_I* in [%s, %s]  (bracket width %s; exact sign tests)" % (dec(TLO, 10), dec(THI, 10), dec(THI - TLO, 1)))
print("  as average memory infidelity r_I* = (2/3) p_I* = %s ; Helios Table II r = 5.0e-4 is %.2f times larger"
      % (dec(TLO * Fr(2, 3), 4), float(P_I_T2 / TLO)))
check(Fr(1521, 10 ** 7) < TLO and THI < Fr(1522, 10 ** 7),
      "leading-order memory threshold p_I* = 1.521e-4 (other rates at Helios component values)")
TKLO, TKHI = bisect_root(lambda m: qsub(qquad(KM, rates_with(m)), lin_m(rates_with(m))),
                         Fr(0), Fr(1, 10 ** 3))
print("  conservative variant (every malignant pair a full loss, K): p_I*(K) = %s" % dec(TKLO, 4))
num_, den_ = U_I, QA
pure = (qmul(num_, (den_[0], -den_[1])), den_[0] ** 2 - 2 * den_[1] ** 2)
pure_th = qscale(pure[0], 1 / pure[1])
print("  pure-memory threshold (all gate/SPAM rates 0): p_I = u_I / E_II = %s (~%s)"
      % (qstr(pure_th), dec(qlo(pure_th), 4)))
check(qmul(pure_th, QA) == U_I, "pure-memory threshold u_I / E_II is exact in Q(sqrt2)")


def F_p2(p2, m):
    r = rates_with(m)
    r['2'] = p2
    return qsub(lin_m(r), qquad(EM, r))       # > 0 <=> encoded wins at leading order


beta2 = qsub(u1['2'], qadd(qadd(qscale(EM[('P', '2')], R_H['P']), qscale(EM[('M', '2')], R_H['M'])),
                           qadd(qscale(EM[('1', '2')], R_H['1']), qscale(EM[('2', 'I')], P_I_T2))))
check(not qpos(F_p2(Fr(0), P_I_T2)) and not qpos(beta2),
      "at p_I = 7.5e-4 no two-qubit error rate p_2 >= 0 gives leading-order break-even "
      "(F(0) < 0 and F decreases in p_2)")

# ---- Corollary C2 (certified break-even with memory, at Helios gate/SPAM rates)
NL0 = sum(NLOC[t] * R_H[t] for t in 'PM12')
RJ0 = sum(REJM.get(t, Fr(0)) * R_H[t] for t in 'PM12')


def poly_in_m(d2):
    out = {}
    for (i, j), v in d2.items():
        out[j] = qadd(out.get(j, QZERO), v)
    return out


LU_M = poly_in_m(LUSM)


def quad_in_m(Kd):
    out = {}
    for (t1, t2), v in Kd.items():
        vv = v if isinstance(v, tuple) else (v, Fr(0))
        c, deg = Fr(1), 0
        for t in (t1, t2):
            if t == 'I':
                deg += 1
            else:
                c *= R_H[t]
        out[deg] = qadd(out.get(deg, QZERO), qscale(vv, c))
    return out


def g2_poly(Kd):
    """g(m) = L_U(1,m)(1 - R1(m)) - sum D p p - cos^2 Lambda(m)^3 / 6 (polynomial in m)."""
    g = poly_mul(LU_M, {0: (1 - RJ0, Fr(0)), 1: (-REJM['I'], Fr(0))})
    for k, v in quad_in_m(Kd).items():
        g[k] = qsub(g.get(k, QZERO), v)
    lamp = {0: (NL0, Fr(0)), 1: (Fr(NLOC['I']), Fr(0))}
    l3 = poly_mul(poly_mul(lamp, lamp), lamp)
    for k, v in l3.items():
        g[k] = qsub(g.get(k, QZERO), qscale(qmul(C2, v), Fr(1, 6)))
    return g


G2 = g2_poly(DPM)
M_C = Fr(43, 10 ** 6)


def certify_m(gp, mc, pieces):
    return all(lower_on(gp, mc * i / pieces, mc * (i + 1) / pieces) > 0 for i in range(pieces))


check(certify_m(G2, M_C, 200),
      "RIGOROUS (Corollary C2): with p_t = p_t(Helios) for t = P, M, 1, 2 and every p_I in [0, %s], "
      "P_succ(encoded) > P_succ(unencoded) in model N_I  [exact interval proof, 200 pieces]" % M_C)
check(not certify_m(G2, M_C + Fr(1, 10 ** 6), 200),
      "the C2 certificate method stops at p_I = %s (next grid point is not certified)" % M_C)

# ---- Theorem R (certified reversal): lower bound on L_E, upper bound on L_U
SC = 10 ** 40


def rdown(x):
    return Fr((x.numerator * SC) // x.denominator, SC)


def pow_down(x, n):
    r, b = Fr(1), x
    while n:
        if n & 1:
            r = rdown(r * b)
        b = rdown(b * b)
        n >>= 1
    return r


def p012_lower(r):
    """Rational lower bounds of P(0), P(1), P(2 faults) (exact binomial factors per type)."""
    poly = [Fr(1), Fr(0), Fr(0)]
    for t in 'PM12I':
        n, p = NLOC[t], r[t]
        f = [rdown(math.comb(n, k) * p ** k * pow_down(1 - p, n - k)) for k in range(3)]
        poly = [rdown(sum(poly[i] * f[k - i] for i in range(k + 1))) for k in range(3)]
    return poly


def upper_on(gp, a, b):
    hi = Fr(0)
    for k, v in gp.items():
        vhi = qhi(v)
        hi += vhi * (b ** k if vhi >= 0 else a ** k)
    return hi


def reversal_piece(a, b, Kd=EM):
    """True if L_E(m) > L_U(1, m) for all m in [a, b] (gate/SPAM rates at Helios).
    L_E >= [Pi_all * sum E p p - sin^2(pi/8) * P(>= 3 faults)] / [1 - Pi_all * R1]."""
    ra, rb = rates_with(a), rates_with(b)
    lo3 = p012_lower(rb)
    pi_b, p3_up = lo3[0], 1 - sum(lo3)
    num = pi_b * qlo(qquad(Kd, ra)) - qhi(S2) * p3_up
    den = 1 - pi_b * sum(REJM.get(t, Fr(0)) * ra[t] for t in 'PM12I')
    return num > 0 and den > 0 and num > upper_on(LU_M, a, b) * den, num, den


def certify_reversal(lo, hi, pieces):
    return all(reversal_piece(lo + (hi - lo) * i / pieces, lo + (hi - lo) * (i + 1) / pieces)[0]
               for i in range(pieces))


check(all(v >= 0 for v in [qlo(EM[k]) for k in EM]),
      "every E_tt' is positive, so sum E p p increases with p_I (monotone interval bounds valid)")
M_R_LO, M_R_HI = Fr(3, 10 ** 4), Fr(9, 10 ** 4)
check(certify_reversal(M_R_LO, M_R_HI, 60),
      "RIGOROUS (Theorem R): with p_t = p_t(Helios) for t = P, M, 1, 2 and every p_I in [%s, %s], "
      "P_succ(encoded) < P_succ(unencoded) in model N_I  [exact interval proof, 60 pieces]"
      % (dec(M_R_LO, 1), dec(M_R_HI, 1)))
ok945, n945, d945 = reversal_piece(Fr(945, 10 ** 6), Fr(945, 10 ** 6))
check(ok945, "Theorem R also holds at p_I = 9.45e-4 (Table A5 central value + 1 sigma)")
okT2, nT2, dT2 = reversal_piece(P_I_T2, P_I_T2)
rT2 = REJM['I'] * P_I_T2 + RJ0
print("  at p_I = 7.5e-4: certified L_E >= %s > L_U = %s ; certified gap >= %s"
      % (dec(nT2 / dT2, 3), dec(qhi(lux75), 3), dec(nT2 / dT2 - qhi(lux75), 2)))
print("  at p_I = 7.5e-4: Lambda = %s ; P(accept) in [%s, %s] ; first-order discard rate %s"
      % (dec(NL0 + NLOC['I'] * P_I_T2, 3), dec(1 - rT2, 3), dec(dT2, 3), dec(rT2, 3)))
check(okT2 and 1 - rT2 > Fr(6, 10) and dT2 < Fr(82, 100),
      "at the Table II memory rate the joint preparation is accepted with probability 0.61-0.81")

# ---- shot budget (meaningful only where the leading-order gap is positive)
print("  shot budget per arm for a 3-sigma (5-sigma) separation (leading order, Bernoulli variance 1/8):")
for m in (Fr(0), Fr(25, 10 ** 6), Fr(5, 10 ** 5), Fr(1, 10 ** 4), P_I_T2):
    gap = qneg_(F_lead(m))
    if qpos(gap):
        n3 = Fr(9) * 2 * VAR[0] / qlo(gap) ** 2
        n5 = Fr(25) * 2 * VAR[0] / qlo(gap) ** 2
        print("    p_I = %s : gap %s ; shots %s (%s)" % (dec(m, 2), dec(qlo(gap), 3), dec(n3, 2), dec(n5, 2)))
    else:
        print("    p_I = %s : gap %s < 0 ; break-even cannot be shown with any number of shots"
              % (dec(m, 2), dec(qhi(gap), 3)))
check(qpos(qneg_(F_lead(Fr(1, 10 ** 4)))) and qpos(F_lead(P_I_T2)),
      "positive gap at p_I = 1e-4, negative gap at the Helios memory rate 7.5e-4")

# ---- sensitivity: ASAP schedule, and Z-only (dephasing) memory with the same infidelity
CIRC_S, _ = layered_circuit(PREP, NQB, LAY_S, DP)
ANS = LayeredAnalysis(CIRC_S, NQB)
EMS = class_coeffs(ANS)[0]
ts_lo, ts_hi = bisect_root(lambda m: qsub(qquad(EMS, rates_with(m)), lin_m(rates_with(m))),
                           Fr(0), Fr(1, 10 ** 3), 30)
print("  sensitivity, ASAP schedule (%d memory locations): p_I* = %s ; ratio at 7.5e-4 = %.3f"
      % (sum(1 for o in CIRC_S if o[0] == 'MEM'), dec(ts_lo, 4),
         float(qlo(qquad(EMS, rates_with(P_I_T2)))) / float(qlo(lin_m(rates_with(P_I_T2))))))
ANZ = LayeredAnalysis(CIRC_L, NQB, memp=((0, 1),))
EMZ = class_coeffs(ANZ)[0]
LUZ = unenc_poly_sm(R_H, mem_paulis='Z')
UIZ = LUZ[(0, 1)]


def F_z(m):
    r = rates_with(m)
    return qsub(qquad(EMZ, r), qadd(lin(u1, r), qscale(UIZ, m)))


tz_lo, tz_hi = bisect_root(F_z, Fr(0), Fr(1, 10 ** 3), 30)
print("  sensitivity, Z-only memory (p_I = (3/2) r as pure dephasing): u_I = %s ; E_II = %s ;"
      % (qstr(UIZ), qstr(EMZ[('I', 'I')])))
print("    p_I* = %s ; leading-order ratio at 7.5e-4 = %.3f"
      % (dec(tz_lo, 4), float(qlo(qquad(EMZ, rates_with(P_I_T2)))) /
         float(qlo(qadd(lin(u1, R_H), qscale(UIZ, P_I_T2))))))
check(ts_hi < P_I_T2 / 4 and tz_hi < P_I_T2 / 2 and qpos(F_z(P_I_T2)),
      "the reversal at the Helios memory rate does not depend on the schedule choice "
      "(ALAP/ASAP) or on the memory Pauli mix (depolarizing/dephasing)")

# ===========================================================================
# PART 10.  Fault model versus arXiv:2603.04584 Sec. II
# ===========================================================================
print("\n[10] Fault model versus arXiv:2603.04584 Sec. II")
# Sec. II (v1 and v2): "mid-circuit errors include single-qubit errors after single-qubit
# gates, two-qubit errors after two-qubit gates, and single-qubit memory errors."
TYPES_N0 = ('P', 'M', '1', '2')
TYPES_PERLIN = ('1', '2', 'I')
TYPES_NI = ('P', 'M', '1', '2', 'I')
print("  N0 (original model) location types: %s" % (", ".join(TYPES_N0)))
print("  arXiv:2603.04584 Sec. II mid-circuit errors: 1Q after 1Q gates, 2Q after 2Q gates, "
      "1Q memory errors -> types %s" % (", ".join(TYPES_PERLIN)))
print("  N_I (this revision) location types: %s" % (", ".join(TYPES_NI)))
check('I' in TYPES_PERLIN and 'I' not in TYPES_N0,
      "N0 is NOT the Sec. II definition: N0 has no memory locations (the 792 memory locations / "
      "2376 memory events of the schedule are absent)")
check(all(t in TYPES_NI for t in TYPES_PERLIN) and nm == 0,
      "N_I contains every Sec. II fault type; Theorem 1 holds in N_I, so the circuit is single-fault "
      "tolerant under the Sec. II definition (with the explicit schedule)")
check(any(k not in EREF for k in EM),
      "second-order coefficients differ between N0 and N_I (five new E_tI), so Theorem 2 and C1 of N0 "
      "do not transfer to the Sec. II fault set")

# ===========================================================================
# PART 11.  Negative controls: each mutation must be rejected
# ===========================================================================
print("\n[11] Negative controls (each mutated construction must FAIL a check)")
NEG = []


def neg(name, failed):
    NEG.append((name, failed))
    print("  [%s] %s" % ("REJECTED as expected" if failed else "NOT REJECTED (bad)", name))


def mutant_single_fault_failures(prep, nqb, **kw):
    an = Analysis(prep, nqb, **kw)
    return an.single_faults()[2]


# N1: remove the flag qubits of the X checks
p, nq = build_prep(flags=False)
neg("N1 drop the flag qubits of both X checks -> single faults break FT",
    mutant_single_fault_failures(p, nq) > 0)
# N2: drop the second X check
p, nq = build_prep(xchk=XCHK[:1])
neg("N2 drop the second X check -> single faults break FT",
    mutant_single_fault_failures(p, nq) > 0)
# N3: drop the Z check
p, nq = build_prep(zchk=None)
neg("N3 drop the Z check -> single faults break FT",
    mutant_single_fault_failures(p, nq) > 0)
# N4: reorder the encoder (move the last CNOT to the front)
p, nq = build_prep(enc=ENC[-1:] + ENC[:-1])
neg("N4 reorder the encoder (last CNOT first) -> single faults break FT",
    mutant_single_fault_failures(p, nq) > 0)
# N5: delete one encoder CNOT -> wrong state
p, nq = build_prep(enc=ENC[1:])
okm, xgm, zgm = stabilizer_check(p, nq)
neg("N5 delete one encoder CNOT -> verification no longer deterministic / state not |+_L>",
    not (okm and all(in_span(g, xgm) for g in HX + [ALL15])))
# N6: replace the Z check by a non-stabilizer weight-4 Z operator
p, nq = build_prep(zchk=[0, 1, 2, 3])
okm, _, _ = stabilizer_check(p, nq)
neg("N6 Z check on a non-stabilizer support -> ideal run rejected at random", not okm)
# N7: decoder without correction
neg("N7 readout without Hamming correction -> single readout flips break FT",
    mutant_single_fault_failures(PREP, NQB, decoder=logical_flip_nodecode) > 0)
# N8: ignore the T-conversion X -> {X, XZ} (CSS-only bookkeeping): pair count changes
an8 = Analysis(PREP, NQB, branch=False)
K8 = pair_coefficients(an8)[0]
neg("N8 omit the X->XZ branching of the transversal T -> pair coefficients differ",
    K8 != KREF)
# N9: weaker gadget criterion (CSS-separate weights) found in an earlier design:
P9 = (4, 6, 7, 11, 12)
E9 = [(11, 0), (11, 10), (7, 8), (11, 8), (6, 9), (7, 2), (12, 14), (7, 1), (4, 0),
      (11, 13), (12, 8), (12, 5), (6, 14), (4, 13), (7, 9), (11, 3), (7, 10), (4, 10),
      (12, 10), (6, 5), (6, 1), (4, 3), (4, 9), (6, 10), (12, 1), (7, 0), (4, 14),
      (12, 3), (11, 5), (11, 2), (6, 13), (6, 2)]
p, nq = build_prep(piv=P9, enc=E9, xchk=[[13, 12, 4, 2, 7, 10, 5]], zchk=[2, 14, 12, 0])
neg("N9 gadget that only bounds X and Z weights separately -> whole circuit not FT "
    "(X_i Z_j output + transversal T)", mutant_single_fault_failures(p, nq) > 0)
# N10: physical T instead of T^dag implements logical T^dag, not T
w1T = set(popc(c ^ ALL15) % 8 for c in C4)      # physical T: phase e^{i pi w/4}
neg("N10 physical T (not T^dag) -> logical phase e^{-i pi/4} != e^{i pi/4}", w1T != {1})
# N11: drop the logical T from the unencoded circuit -> ideal value changes
neg("N11 remove the T gate -> ideal P(++) = 1 != cos^2(pi/8)",
    unenc_probs([None] * 7, with_t=False)[(0, 0)] != C2)
# N12: inflate the two-qubit rate 3x -> rigorous certificate must fail
R_bad = dict(R_H)
R_bad['2'] = 3 * R_H['2']
LAMb, LAMPb = location_sums(AN, R_bad)
GPb = g_poly(qquad(D, R_bad), LAMb, LAMPb, unenc_poly_s(R_bad))
neg("N12 three-fold two-qubit error rate -> C1 certificate at s = S_RIG fails",
    not certify(GPb, S_RIG, 400))

# ---- new negative controls for the reviewer-flagged fixes (revision 1)
# N13: gate-only model N0 used for the Helios claim -> the memory reversal is missed
r13 = rates_with(P_I_T2)
le13 = qquad(EREF, r13)                       # N0 coefficients ignore every memory location
lu13 = lin(u1, r13)                           # unencoded run also without memory
neg("N13 drop all memory locations (model N0) at the Helios memory rate -> predicts break-even, "
    "contradicting Theorem R", not qpos(qsub(le13, lu13)))
# N14: the withdrawn P2 method: fold memory into an effective p_2 = 5/4 eps_eff,2Q
le14, lu14 = qquad(EREF, R_S), lin(u1, R_S)
neg("N14 withdrawn P2: memory folded into an effective p_2 (2.5e-3) -> predicts break-even "
    "(ratio %.2f), contradicting the explicit schedule" % (float(qlo(le14)) / float(qlo(lu14))),
    not qpos(qsub(le14, lu14)))
# N15: a schedule that breaks the per-qubit order (swap the layers of the first two
# encoder CNOTs on qubit 10) is detected
lay15 = dict(LAY)
cx10 = [i for i, o in enumerate(PREP) if o[0] == 'CX' and 10 in o[1:]][:2]
lay15[cx10[0]], lay15[cx10[1]] = LAY[cx10[1]], LAY[cx10[0]]
c15, _ = layered_circuit(PREP, NQB, lay15, DP)
neg("N15 layer schedule that reverses two CNOTs on qubit 10 -> per-qubit order check fails",
    per_qubit_sequences(c15) != per_qubit_sequences(CIRC_SEQ))
# N16/N17: move the claimed threshold by +-1 %
neg("N16 claim break-even up to 1.01 p_I* -> exact sign test shows the encoded loss is larger there",
    qpos(F_lead(THI * Fr(101, 100))))
neg("N17 claim reversal already at 0.99 p_I* -> exact sign test shows break-even there",
    not qpos(F_lead(TLO * Fr(99, 100))))
# N18: C2 certificate at twice the certified memory rate
neg("N18 Corollary C2 at p_I = 2 * %s -> certificate fails" % M_C, not certify_m(G2, 2 * M_C, 200))
# N19: Theorem R where leading order predicts break-even (p_I = p_I*/2)
neg("N19 Theorem R at p_I = p_I*/2 -> reversal certificate fails",
    not reversal_piece(TLO / 2, TLO / 2)[0])
# N20: unfair comparison: memory in the encoded arm only
LU20 = unenc_poly_sm(R_H, mem=False)
neg("N20 remove memory from the unencoded arm only -> u_I = 0 != 1 + (5/6) sqrt2 (unfair comparison detected)",
    LU20.get((0, 1), QZERO) != (Fr(1), Fr(5, 6)))
# N21: memory only on qubits that act in a gate in that layer (idle qubits noiseless)
c21, _ = layered_circuit(PREP, NQB, LAY, DP, active_only=True)
an21 = LayeredAnalysis(c21, NQB)
E21 = class_coeffs(an21)[0]
neg("N21 memory only on gate-active qubits (%d instead of %d locations) -> E_II differs from proof.md"
    % (sum(1 for o in c21 if o[0] == 'MEM'), n_mem), E21.get(('I', 'I')) != EMREF[('I', 'I')])
# N22: the gate-only fault set claimed equal to the arXiv:2603.04584 Sec. II fault set
neg("N22 claim N0 = Sec. II fault set of arXiv:2603.04584 -> event sets differ (%d vs %d events)"
    % (nev, nev_m), nev != nev_m or 'I' not in TYPES_N0)

n_rej = sum(1 for _, f in NEG if f)
check(n_rej == len(NEG) and len(NEG) >= 8,
      "%d of %d negative-control mutations rejected" % (n_rej, len(NEG)))

print("\n" + "=" * 78)
if FAILS:
    print("RESULT: %d CHECK(S) FAILED" % len(FAILS))
    for m in FAILS:
        print("  - " + m)
    sys.exit(1)
print("RESULT: ALL CHECKS PASSED")
print("=" * 78)
sys.exit(0)

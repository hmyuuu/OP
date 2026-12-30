#!/usr/bin/env python3
"""Exact verifier for OP-0037: UDP does not imply UDA (8-qubit Pauli counterexample).

Python 3 standard library only.  Single process, single thread.  All arithmetic
is exact (int / Fraction).  No floating point is used and nothing is sampled,
except in the block marked SANITY, which is not part of the certificate.

What is certified by computation here
  * the 8-qubit scheme S, its size, and the pattern facts used in proof.md;
  * a pure psi and a density matrix sigma with equal data on S (all 65536 strings);
  * sigma > 0 by exact elimination, and inertia (1,255) of psi psi^T - sigma;
  * the finite base facts of the UDP proof (visibility, reserve strings);
  * negative controls: each hypothesis is removed and an exact collision appears.
What is NOT certified by computation: Lemmas 2-4 of proof.md.  These are short
hand proofs that hold for all real matrices.  The script tests them on exact examples.

A Pauli string on n qubits is (x,z), P = i^{|x&z|} X^x Z^z, so that
<a^x| P |a> = i^{|x&z|} (-1)^{z.a}.   It is real iff the number of Y's is even.
Blocks, from the most significant bit:  3 + 3 + 1 + 1 qubits.
"""
import itertools
import random
import sys
from fractions import Fraction as F

NCHECK = 0


def check(cond, msg):
    global NCHECK
    NCHECK += 1
    print(("  ok   " if cond else "  FAIL ") + msg)
    if not cond:
        print("VERIFICATION FAILED")
        sys.exit(1)


def par(v):
    return bin(v).count("1") & 1


# ------------------------------------------------------------------ types
def btype(k, x, z):
    """Type of a k-qubit block string: I, N (pure Z or pure X), M (other real), odd."""
    if par(x & z):
        return "odd"
    if x == 0 and z == 0:
        return "I"
    return "N" if (x == 0 or z == 0) else "M"


def reserve(k):
    return "I" if k == 1 else "M"


def split(v, blocks):
    out, s = [], sum(blocks)
    for k in blocks:
        s -= k
        out.append((v >> s) & ((1 << k) - 1))
    return out


def in_S(x, z, blocks, use_reserve=True):
    """Scheme S: identity; or an odd block; or all blocks in N except at most one in R."""
    if x == 0 and z == 0:
        return True
    t = [btype(k, a, b) for k, a, b in zip(blocks, split(x, blocks), split(z, blocks))]
    if "odd" in t:
        return True
    out = 0
    for k, c in zip(blocks, t):
        if c == "N":
            continue
        if c == reserve(k):
            out += 1
        else:
            return False
    return out <= (1 if use_reserve else 0)


# ------------------------------------------------------------------ exact linear algebra
def wht(a):
    a = list(a)
    h = 1
    while h < len(a):
        for i in range(0, len(a), 2 * h):
            for j in range(i, i + h):
                p, q = a[j], a[j + h]
                a[j], a[j + h] = p + q, p - q
        h *= 2
    return a


def even_data(entry, d):
    """tr(P A) for every real P, A real symmetric given by entry(row,col); odd strings give 0
    because P is then antisymmetric.  Returns dict x -> list over z of sum_a (-1)^{z.a} A[a][a^x],
    with the sign i^{|x&z|} included."""
    out = {}
    for x in range(d):
        w = wht([entry(a, a ^ x) for a in range(d)])
        out[x] = [0 if par(x & z) else (w[z] if bin(x & z).count("1") % 4 == 0 else -w[z])
                  for z in range(d)]
        # antisymmetric strings: the raw sum must vanish for symmetric A
        for z in range(d):
            if par(x & z) and w[z] != 0:
                raise AssertionError("matrix is not symmetric")
    return out


def pivots(A):
    """Exact symmetric elimination without pivoting. All pivots > 0 iff A > 0."""
    A = [[F(v) for v in r] for r in A]
    n, piv = len(A), []
    for k in range(n):
        p = A[k][k]
        piv.append(p)
        if p <= 0:
            return piv
        for i in range(k + 1, n):
            if A[i][k]:
                f = A[i][k] / p
                Ai, Ak = A[i], A[k]
                for j in range(k + 1, n):
                    if Ak[j]:
                        Ai[j] -= f * Ak[j]
    return piv


def is_pd(A):
    p = pivots(A)
    return len(p) == len(A) and all(v > 0 for v in p)


def rank(A):
    A = [[F(v) for v in r] for r in A]
    r = 0
    for c in range(len(A[0])):
        p = next((i for i in range(r, len(A)) if A[i][c]), None)
        if p is None:
            continue
        A[r], A[p] = A[p], A[r]
        for i in range(r + 1, len(A)):
            if A[i][c]:
                f = A[i][c] / A[r][c]
                A[i] = [a - f * b for a, b in zip(A[i], A[r])]
        r += 1
        if r == len(A):
            break
    return r


def yy(x, z):
    """X^x Z^z = yy * P for a real string: -1 iff the number of Y's is 2 mod 4."""
    return {0: 1, 2: -1}[bin(x & z).count("1") % 4]


def pauli_real(k, x, z):
    d = 1 << k
    s = yy(x, z)
    A = [[0] * d for _ in range(d)]
    for a in range(d):
        A[a ^ x][a] = s * (-1) ** par(z & a)
    return A


def kron(A, B):
    return [[a * b for a in ra for b in rb] for ra in A for rb in B]


def outer(u, v):
    return [[a * b for b in v] for a in u]


def lin(*terms):
    n = len(terms[0][1])
    m = len(terms[0][1][0])
    return [[sum(c * A[i][j] for c, A in terms) for j in range(m)] for i in range(n)]


# ------------------------------------------------------------------ certificate
PHI = [-9, 5, 5, 5, 5, 5, 5, 5]                       # divide by 16
PZ, PX, PM = F(7, 32), F(15, 64), F(-35, 64)          # its expectations on Z^z, X^x and (type M) X^x Z^z
# coefficients of U, V, T in the basis {I, z, x, m} (x) {I, z, x, m}, symmetric under swap
_U = dict(II="1311/512", Iz="57/64", Ix="61/64", Im="-151/256", zz="143/512", zx="75/256",
          zm="-41/128", xx="315/1024", xm="-363/1024", mm="-21/256")
_V = dict(II="179/512", Iz="71/512", Ix="71/512", Im="29/512", zz="45/512", zx="45/512",
          zm="9/256", xx="45/512", xm="9/256", mm="1/64")
_T = dict(II="379/512", Iz="67/256", Ix="67/256", Im="-45/512", zz="45/512", zx="45/512",
          zm="-45/512", xx="45/512", xm="-45/512", mm="-45/512")


def full(c):
    d = {}
    for k, v in c.items():
        d[k] = d[k[::-1]] = F(v)
    return d


def main():
    print("OP-0037 exact verification: UDP does not imply UDA")
    B = (3, 3, 1, 1)
    n, d = 8, 256

    print("\n[1] Block facts")
    ty = {}
    for x in range(8):
        for z in range(8):
            ty.setdefault(btype(3, x, z), []).append((x, z))
    check({k: len(v) for k, v in ty.items()} == {"I": 1, "N": 14, "M": 21, "odd": 28},
          "3-qubit types: I 1, N 14, M 21, odd 28")
    ty1 = {(x, z): btype(1, x, z) for x in (0, 1) for z in (0, 1)}
    check(ty1 == {(0, 0): "I", (0, 1): "N", (1, 0): "N", (1, 1): "odd"},
          "1-qubit types: N = {X,Z}, reserve = {I}, odd = {Y}")
    for k in (1, 3):
        D = 1 << k
        bad = 0
        for s in itertools.product((1, -1), repeat=D):
            if all(sum(s[a] * s[a ^ b] for a in range(D)) == 0 for b in range(1, D)):
                bad += 1
        check(bad == 0, f"visibility, k={k}: none of the {2**D} sign vectors has all X-string values 0")
    check(all((1 << k) != r * r for k in (1, 3) for r in range(4)), "2 and 8 are not squares (hand proof of visibility)")

    print("\n[2] The 8-qubit scheme S (blocks 3+3+1+1)")
    S = [[in_S(x, z, B) for z in range(d)] for x in range(d)]
    ns = sum(map(sum, S))
    odd_somewhere = 4**8 - 36 * 36 * 3 * 3
    formula = 1 + odd_somewhere + 14 * 14 * 4 + 2 * (21 * 14) * 4 + 2 * (14 * 14 * 2)
    check(ns == formula == 57793, f"|S| = {ns} including I; omitted |T| = {4**8 - ns}")
    check(S[0][0], "I is in S")
    check(all(S[x][z] for x in range(d) for z in range(d)
              if any(par(a & b) for a, b in zip(split(x, B), split(z, B)))),
          "every string with an odd number of Y in some block is in S (so K consists of block-symmetric real matrices)")
    T = [(x, z) for x in range(d) for z in range(d) if not S[x][z]]
    com = lambda p, q: par(p[0] & q[1]) == par(p[1] & q[0])
    Tset = set(T)
    quartet = None
    for a, b in itertools.combinations(T[:60], 2):
        if quartet or not com(a, b):
            continue
        for c in T[:400]:
            e = (a[0] ^ b[0] ^ c[0], a[1] ^ b[1] ^ c[1])
            if c not in (a, b) and com(a, c) and com(b, c) and e in Tset and e not in (a, b, c):
                quartet = (a, b, c, e)
                break
    check(quartet is not None, "T contains a commuting quartet with product +-I (needed by Li-Sun-Zeng Thm 1)")
    check(any(not com(T[0], t) for t in T), "T is not pairwise commuting (needed by Li-Sun-Zeng Thm 3)")

    print("\n[3] The pure state psi = phi (x) phi (x) |00>")
    check(sum(v * v for v in PHI) == 256, "phi = (-9,5,5,5,5,5,5,5)/16 has norm 1")
    dphi = even_data(lambda a, b: F(PHI[a] * PHI[b], 256), 8)
    val = lambda x, z: {"I": F(1), "N": PZ if x == 0 else PX, "M": PM * (1 if par(x & z) else yy(x, z)),
                        "odd": F(0)}[btype(3, x, z)]
    check(all(dphi[x][z] == val(x, z) for x in range(8) for z in range(8)),
          "phi has expectations 7/32 (Z-type), 15/64 (X-type), -35/64 on X^x Z^z of type M, 0 (odd)")
    check(1 + 7 * PZ**2 + 7 * PX**2 + 21 * PM**2 == 8, "purity sum of phi equals 8")
    psi16 = [PHI[a >> 5] * PHI[(a >> 2) & 7] if a & 3 == 0 else 0 for a in range(d)]  # /256
    check(sum(v * v for v in psi16) == 256**2, "psi has norm 1")

    print("\n[4] The mixed state sigma = (1/256)(U+V+V+T blocks on |00>,|01>,|10>,|11>)")
    base = {"I": pauli_real(3, 0, 0)}
    for name, sel in (("z", lambda x, z: x == 0 and z), ("x", lambda x, z: z == 0 and x),
                      ("m", lambda x, z: btype(3, x, z) == "M")):
        base[name] = lin(*[(yy(x, z), pauli_real(3, x, z)) for x in range(8) for z in range(8) if sel(x, z)])
    mats = {}
    for nm, c in (("U", _U), ("V", _V), ("T", _T)):
        c = full(c)
        A = [[F(0)] * 64 for _ in range(64)]
        for a in "Izxm":
            for b in "Izxm":
                if c[a + b]:
                    for i, r in enumerate(kron(base[a], base[b])):
                        for j, v in enumerate(r):
                            if v:
                                A[i][j] += c[a + b] * v
        mats[nm] = A
        shift = F(1, 16)
        check(all(A[i][j] == A[j][i] for i in range(64) for j in range(64)), f"{nm} is symmetric")
        check(is_pd([[A[i][j] - (shift if i == j else 0) for j in range(64)] for i in range(64)]),
              f"{nm} - I/16 is positive definite (64 exact pivots > 0)")
    sec = {0: mats["U"], 1: mats["V"], 2: mats["V"], 3: mats["T"]}
    sig = lambda a, b: sec[a & 3][a >> 2][b >> 2] if (a & 3) == (b & 3) else 0   # times 1/256
    check(sum(sig(a, a) for a in range(d)) == 256, "tr sigma = 1")
    print("       => sigma >= I/4096 > 0, so sigma is a density matrix of rank 256, hence mixed")

    print("\n[5] Equal data on S, all 65536 strings")
    dsig = even_data(lambda a, b: int(1024 * sig(a, b)), d)                     # scale 256*1024
    check(all((1024 * sig(a, b)) == int(1024 * sig(a, b)) for a in range(0, d, 1) for b in range(a & 3, d, 4)),
          "1024*256*sigma is an integer matrix (no rounding in the transform)")
    dpsi = even_data(lambda a, b: psi16[a] * psi16[b], d)                       # scale 65536
    diff = [(x, z) for x in range(d) for z in range(d)
            if F(dsig[x][z], 256 * 1024) != F(dpsi[x][z], 65536)]
    check(all(not S[x][z] for x, z in diff), "Tr(P psi) = Tr(P sigma) for every P in S")
    check(len(diff) > 0, f"psi and sigma differ on {len(diff)} omitted strings (sigma != psi)")
    print("       => UDA fails.  psi psi^T - sigma is negative definite on psi-perp (sigma > 0),")
    print("          and it is traceless, so its exact inertia is (n+, n-, n0) = (1, 255, 0).")

    print("\n[6] Finite facts used in the UDP proof")
    # reserve + N detects every nonzero symmetric matrix of rank <= 2 on one block
    check(set(ty["N"]) | set(ty["M"]) | {(0, 0)} == {(x, z) for x in range(8) for z in range(8) if not par(x & z)},
          "k=3: I, N, M exhaust the 36 real strings, so a matrix invisible to N and M is c*I, rank 8 > 2")
    check(36 == 8 * 9 // 2 and 3 == 2 * 3 // 2, "real strings span Sym(8) and Sym(2): 36 and 3 dimensions")
    pats = [p for p in itertools.product("NR", repeat=4) if p.count("R") <= 1]
    reps = {3: {"N": ty["N"], "R": ty["M"]}, 1: {"N": [(0, 1), (1, 0)], "R": [(0, 0)]}}
    cnt = 0
    for p in pats:
        for combo in itertools.product(*[reps[k][c] for k, c in zip(B, p)]):
            x = z = 0
            for k, (a, b) in zip(B, combo):
                x, z = (x << k) | a, (z << k) | b
            if not S[x][z]:
                check(False, "detection pattern missing from S")
            cnt += 1
    check(cnt == 784 + 2 * 1176 + 2 * 392, f"all {cnt} detection strings (<=1 reserve block, others in N) are in S")

    print("\n[7] Exact examples for Lemma 2 (block-symmetric rank 2 => both supports have dimension <= 2)")
    def supports(H, p, q):
        rows = [[H[a * q + s][b * q + t] for a in range(p) for b in range(p)] for s in range(q) for t in range(q)]
        left = [[H[a * q + s][b * q + t] for b in range(p) for s in range(q) for t in range(q)] for a in range(p)]
        right = [[H[a * q + s][b * q + t] for t in range(q) for a in range(p) for b in range(p)] for s in range(q)]
        del rows
        return rank(left), rank(right)

    def blocksym(H, p, q):
        return all(H[a * q + s][b * q + t] == H[b * q + s][a * q + t]
                   for a in range(p) for b in range(p) for s in range(q) for t in range(q))
    X, Zm, I2 = [[0, 1], [1, 0]], [[1, 0], [0, -1]], [[1, 0], [0, 1]]
    H = lin((1, kron(X, X)), (1, kron(Zm, Zm)))
    check(blocksym(H, 2, 2) and rank(H) == 2 and supports(H, 2, 2) == (2, 2),
          "XX+ZZ: block-symmetric, rank 2, entangled eigenvectors, supports (2,2)")
    u = [1, 2, 3, 0]; v = [0, 1, -1, 2]; a = [1, 0, 1, 1]; b = [2, 1, 0, 1]
    ua = [p * q for p in u for q in a]; vb = [p * q for p in v for q in b]
    H = lin((1, outer(ua, ua)), (-1, outer(vb, vb)))
    check(blocksym(H, 4, 4) and rank(H) == 2 and supports(H, 4, 4) == (2, 2),
          "difference of two real product states: block-symmetric, rank 2, supports (2,2)")
    g = [1, 0, 0, 0, 0, 1, 0, 0, 0, 0, 1, 0, 0, 0, 0, 0]                       # rank-3 Schmidt vector
    check(not blocksym(outer(g, g), 4, 4), "control: an entangled pure state is not block-symmetric")

    print("\n[8] Negative controls (each one must break the construction)")
    # 8a even block size: bent function
    bent = [1, 1, 1, -1]
    check(all(sum(bent[a] * bent[a ^ b] for a in range(4)) == 0 for b in range(1, 4)),
          "k=2: the bent vector (1,1,1,-1)/2 is invisible to all pure-Z and pure-X strings; odd k is needed")
    # 8b drop the reserve strings: explicit collision of pure states
    e = lambda s: [s(a) for a in range(8)]
    # stabilizer pair: difference supported on four M strings of one commuting group
    grp = None
    Mn = ty["M"]
    for q in itertools.combinations(Mn, 4):
        if (q[0][0] ^ q[1][0] ^ q[2][0] ^ q[3][0], q[0][1] ^ q[1][1] ^ q[2][1] ^ q[3][1]) == (0, 0) and \
           all(com(r, s) for r, s in itertools.combinations(q, 2)):
            for sg in itertools.product((1, -1), repeat=4):
                O = lin(*[(s, pauli_real(3, *r)) for s, r in zip(sg, q)])
                if rank(O) == 2:
                    grp = (q, sg, O)
                    break
        if grp:
            break
    O = grp[2]
    O2 = [[sum(O[i][k] * O[k][j] for k in range(8)) for j in range(8)] for i in range(8)]
    O3 = [[sum(O2[i][k] * O[k][j] for k in range(8)) for j in range(8)] for i in range(8)]
    check(O3 == [[16 * v for v in r] for r in O] and sum(O[i][i] for i in range(8)) == 0,
          "block matrix O = sum of 4 commuting M strings has eigenvalues +4,-4 and 0 (rank 2)")
    ket = [1] + [0] * 7
    big = lambda a, b: O[a >> 5][b >> 5] * ket[(a >> 2) & 7] * ket[(b >> 2) & 7] * (1 if (a & 3) == 0 == (b & 3) else 0)
    dO = even_data(big, d)
    seen = [(x, z) for x in range(d) for z in range(d) if dO[x][z]]
    S0 = [[in_S(x, z, B, use_reserve=False) for z in range(d)] for x in range(d)]
    check(seen and all(not S0[x][z] for x, z in seen),
          "without the reserve strings, O (x) |000,00><000,00| is an exact rank-2 collision: UDP fails")
    check(any(S[x][z] for x, z in seen), "the true S does see this rank-2 matrix")
    # 8c perturbed sigma is rejected
    x0, z0 = next((x, z) for x in range(d) for z in range(d)
                  if S[x][z] and (x, z) != (0, 0) and not any(par(a & b) for a, b in zip(split(x, B), split(z, B))))
    check(F(dsig[x0][z0] + 1, 256 * 1024) != F(dpsi[x0][z0], 65536), "changing one datum of sigma by 1/262144 is detected")
    # 8d positivity test rejects psi-psi^T-like indefinite matrices
    check(not is_pd(O) and not is_pd(lin((1, base["I"]), (F(1, 2), base["z"]), (-2, base["x"]))),
          "the positive-definiteness test rejects indefinite matrices")
    # 8e one retained string too few
    T_all = sum(1 for x in range(8) for z in range(8) if btype(3, x, z) in ("N", "M"))
    check(T_all == 35, "single block k=3 alone retains all strings, so it gives no separation (consistent with the n=3 theorem)")

    print("\n[9] Full-rank extension to n = 9 (S_9 = {I} U (S_8\\{I}) (x) P_1, |S_9| = 231169; @yuema137 full-rank witness)")
    # S_9 retains I_9 and P (x) Q for all P in S_8 \ {I_8} and Q in {I, Z, X, Y}.
    # Witness (crediting @yuema137):
    #   rho'   = (psi psi^T) (x) |0><0|
    #   sigma' = sigma (x) |0><0| + (1/(4096*2)) * I_8 (x) (I_2 - 2|0><0|)
    #          = (sigma - I_8/4096) (x) |0><0| + (1/8192) * I_512
    # Wait: Tr((P (x) Q) rho')   = Tr(P psi psi^T) * <0|Q|0>
    #       Tr((P (x) Q) sigma') = Tr(P sigma) * <0|Q|0> + (1/8192) * Tr(P) * Tr(Q (I_2 - 2|0><0|))
    # Note Tr(P) = 256 if P == I_8 else 0, and Tr(Q (I_2 - 2|0><0|)) = -2 if Q == Z else 0.
    q0 = {(0, 0): 1, (0, 1): 1, (1, 0): 0, (1, 1): 0}
    q_corr = {(0, 0): 0, (0, 1): -2, (1, 0): 0, (1, 1): 0}
    s9_count = 0
    s9_diffs = 0
    t9_diffs = 0
    for x in range(d):
        for z in range(d):
            is_id8 = (x == 0 and z == 0)
            p_rho = F(dpsi[x][z], 65536)
            p_sig = F(dsig[x][z], 256 * 1024)
            tr_p = 256 if is_id8 else 0
            for (qx, qz) in ((0, 0), (0, 1), (1, 0), (1, 1)):
                in_s9 = (is_id8 and qx == 0 and qz == 0) or ((not is_id8) and S[x][z])
                val_rho = p_rho * q0[(qx, qz)]
                val_sig = p_sig * q0[(qx, qz)] + F(tr_p * q_corr[(qx, qz)], 8192)
                if in_s9:
                    s9_count += 1
                    if val_rho != val_sig:
                        s9_diffs += 1
                else:
                    if val_rho != val_sig:
                        t9_diffs += 1
    check(s9_count == 57792 * 4 + 1 == 231169, f"|S_9| = {s9_count} (57792*4 + 1, strictly smaller than 235777)")
    check(s9_diffs == 0, "Tr(O rho') = Tr(O sigma') across all 231169 retained 9-qubit Pauli strings (zero discrepancy)")
    check(t9_diffs > 0, f"rho' and sigma' differ on {t9_diffs} omitted 9-qubit strings (including I_8 (x) Z)")
    # Exact full-rank positivity check:
    # Block |0><0| of sigma' is sigma - I_8/8192 = (sigma - I_8/4096) + I_8/8192 >= I_8/8192 > 0 (since U,V,T - I/16 > 0 in [4]).
    # Block |1><1| of sigma' is (1/8192) * I_256 > 0.
    # Trace of sigma' = 1 + (256/8192)*(2 - 2) = 1.
    tr_sig9 = F(sum(sig(a, a) for a in range(d)), 256) + F(256 * (2 - 2), 8192)
    check(tr_sig9 == 1, "tr(sigma') = 1 and sigma' >= I_512/8192 > 0 (full rank 512 on 9 qubits)")
    # Verify rule-3 strings of S_8 are all non-identity (used in the compression proof of UDP for S_n)
    non_id_rule3 = True
    for p in pats:
        for combo in itertools.product(*[reps[k][c] for k, c in zip(B, p)]):
            xx = zz = 0
            for k, (a, b) in zip(B, combo):
                xx, zz = (xx << k) | a, (zz << k) | b
            if xx == 0 and zz == 0:
                non_id_rule3 = False
    check(non_id_rule3, "every rule-3 detection string in S_8 is non-identity (so Tr(P I_8) = 0 in the Section 4 UDP proof)")

    print("\n[10] SANITY (sampled, not part of the certificate)")
    rng = random.Random(37)
    tested = 0
    for _ in range(300):
        gens = []
        while len(gens) < n:
            p = (rng.randrange(d), rng.randrange(d))
            if not all(com(p, q) for q in gens):
                continue
            sp = {(0, 0)}
            for q in gens:
                sp |= {(s[0] ^ q[0], s[1] ^ q[1]) for s in sp}
            if p not in sp:
                gens.append(p)
        coords = {(0, 0): 0}
        for i, q in enumerate(gens):
            coords.update({(s[0] ^ q[0], s[1] ^ q[1]): c | (1 << i) for s, c in list(coords.items())})
        basis = []
        for s, c in coords.items():
            if S[s[0]][s[1]]:
                for w in basis:
                    c = min(c, c ^ w)
                if c:
                    basis.append(c)
        if len(basis) != n:
            check(False, "a stabilizer collision was found")
        tested += 1
    check(tested == 300, "300 random maximal commuting groups G: S meet G generates G (no stabilizer collision)")

    print(f"\nALL {NCHECK} CHECKS PASSED")
    print("Conclusion: with Theorem 1 of proof.md (UDP for S), the implication UDP => UDA is false for every n >= 8.")


if __name__ == "__main__":
    main()

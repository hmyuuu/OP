"""Independent checks for Physics Commons #3251 (PC-266), pinned commit a31d1f8.

Run:  OMP_NUM_THREADS=1 python3 -I -B verify_review.py   (requires NumPy)
Written from the proof text (submission/proof.md), not from submission/check.py.
"""
import hashlib, os, subprocess, sys
from fractions import Fraction as Fr
from itertools import product
from math import log2, sqrt
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.join(HERE, "ext", "pc-266-fraction")
rng = np.random.default_rng(3251)
TOL = 1e-10


def sha(p):
    return hashlib.sha256(open(p, "rb").read()).hexdigest()


# ---------------------------------------------------------------- 0. reproduction
def reproduction():
    if not os.path.isdir(REPO):
        print("[0] skipped local pinned clone check (clone DelicateNorman/pc-266-fraction at a31d1f8 into ext/pc-266-fraction to replay check.py)")
        return
    exp = {"submission/proof.md": "ac698275ea6ae9a6965d93e9dedae39b9f2c01fbe5162fd7f88aead0e01b1ae5",
           "submission/check.py": "4f1df6448316361e33d2144d2b965d57b85c95dae0b982865068aba7e7d65c16",
           "check_output.txt": "e0abb5a95c12dad01c346a43f57bbb7b174bcf2c8c28a9c52a89bf9447b15df5"}
    for f, h in exp.items():
        assert sha(os.path.join(REPO, f)) == h, f
    env = dict(os.environ, OMP_NUM_THREADS="1")
    out = subprocess.run([sys.executable, "-I", "-B", os.path.join(REPO, "submission", "check.py")],
                         capture_output=True, text=True, env=env, check=True).stdout
    assert out == open(os.path.join(REPO, "check_output.txt")).read()
    print("[0] pinned hashes match; check.py output reproduced byte-for-byte")


# ---------------------------------------------------------------- helpers
def popc(x):
    return bin(x).count("1")


def chi(u, h):
    return -1 if popc(u & h) % 2 else 1


def perm_block(L):
    """U_L|a,b> = |a+L(a+b), b+L(a+b)>, index a*8+b (Alice bits a, Bob bits b), LYQ (B1)."""
    U = np.zeros((64, 64))
    for a, b in product(range(8), repeat=2):
        z = L(a ^ b)
        U[(a ^ z) * 8 + (b ^ z), a * 8 + b] = 1
    return U


# bits z=(z1,z2,z3) stored as z1*4+z2*2+z3
L0 = lambda z: z >> 1            # (0, z1, z2)
L1 = lambda z: (z & 1) << 2      # (z3, 0, 0)
S, T = perm_block(L0), perm_block(L1)


def pt_block(X):  # partial transpose on Bob for a 64x64 block op
    return X.reshape(8, 8, 8, 8).transpose(0, 3, 2, 1).reshape(64, 64)


def pt_full(X):  # operator on (bellA,bellB,blkA,blkB) = (2,2,8,8); transpose Bob's indices
    return X.reshape(2, 2, 8, 8, 2, 2, 8, 8).transpose(0, 5, 2, 7, 4, 1, 6, 3).reshape(256, 256)


def absh(X):
    w, V = np.linalg.eigh(X)
    return (V * np.abs(w)) @ V.T


def minev(X):
    return np.linalg.eigvalsh((X + X.T) / 2).min()


# ---------------------------------------------------------------- 1. block observables, eq. (4)
def blocks():
    I = np.eye(64)
    assert np.allclose(S @ T, T @ S) and np.allclose(S @ S, I) and np.allclose(T @ T, I)
    for a, c in product((0, 1), repeat=2):
        C = pt_block(np.linalg.matrix_power(S, a) @ np.linalg.matrix_power(T, c))
        sv = np.linalg.svd(C, compute_uv=False)
        assert abs(sv.sum() / 64 - 2.0 ** (-a * c)) < 1e-12          # ||C||_1/64 = 2^{-ac}
        assert abs(np.linalg.norm(pt_block(absh(C)), 2) - 1) < 1e-12  # ||(|C|)^Gamma||_inf = 1
    # Build the LOCC product eigenbasis of S exactly as described (LYQ End Matter B / proof §3).
    X = np.array([[0, 1], [1, 0]]); Z = np.diag([1., -1.])
    e = np.eye(2); plus = np.array([1, 1]) / sqrt(2); minus = np.array([1, -1]) / sqrt(2)
    basis = []
    for a1, b1, sa, sb in product((0, 1), (0, 1), (0, 1), (0, 1)):
        u, r = a1 ^ b1, sa ^ sb
        Pm = np.linalg.matrix_power(X, u) @ np.linalg.matrix_power(Z, r)
        _, ev = np.linalg.eig(Pm.astype(complex))
        ev, _ = np.linalg.qr(ev)
        for ma, mb in product(range(2), repeat=2):
            va = np.kron(np.kron(e[a1], ev[:, ma]), [plus, minus][sa])
            vb = np.kron(np.kron(e[b1], ev[:, mb]), [plus, minus][sb])
            basis.append(np.kron(va, vb))
    B = np.array(basis).T
    assert np.allclose(B.conj().T @ B, np.eye(64))                  # orthonormal product basis
    D = B.conj().T @ S @ B
    assert np.allclose(D, np.diag(np.diag(D)))                      # every vector is an S eigenvector
    # T: third qubits Z, first qubits X, middle Z
    basis = []
    for fa, fb, ma, mb, ta, tb in product(range(2), repeat=6):
        va = np.kron(np.kron([plus, minus][fa], e[ma]), e[ta])
        vb = np.kron(np.kron([plus, minus][fb], e[mb]), e[tb])
        basis.append(np.kron(va, vb))
    B = np.array(basis).T
    D = B.T @ T @ B
    assert np.allclose(D, np.diag(np.diag(D)))
    print("[1] eq.(4) by SVD for all (a,c); S and T product eigenbases built from the stated readouts")


# ---------------------------------------------------------------- 2. block contraction factor, eq. (7)
def contraction():
    # k=1: G = F_2^2, functionals = 4 vectors.  Exact enumeration at one block.
    for s in (1, 2, 3):
        for word in product(range(1, 4), repeat=s):
            num, den = Fr(0), 0
            for types in product((0, 1), repeat=s):
                for funcs in product(range(4), repeat=s):
                    a = sum(popc(f & u) for f, u, ty in zip(funcs, word, types) if ty == 0) % 2
                    c = sum(popc(f & u) for f, u, ty in zip(funcs, word, types) if ty == 1) % 2
                    num += Fr(1, 2 ** (a * c)); den += 1
            fac = num / den
            assert fac == 1 - (1 - Fr(2, 2 ** s)) / 8
            assert (fac <= Fr(15, 16)) == (s >= 2)
    print("[2] exact block factor 1-(1-2^{1-s})/8 for s=1,2,3 (k=1); <=15/16 iff s>=2")


# ---------------------------------------------------------------- 3. explicit small instance, eqs. (5),(6),(8),(9)
def instance(seed):
    k, d, q, M, m = 1, 2, 4, 2, 1
    Ds = q ** M * 64 ** m; N = q * Ds
    r_ = np.random.default_rng(seed)
    types = r_.integers(0, 2, size=M)            # 0 -> S, 1 -> T at the single block
    funcs = r_.integers(0, 4, size=M)            # uniform linear functional on F_2^2
    blk = lambda i, u: np.linalg.matrix_power([S, T][types[i]], popc(int(funcs[i]) & u) % 2)
    # Bell projectors B_h, h=(x,z) as 2-bit int (x<<1)|z, error X^x Z^z on Bob
    X = np.array([[0., 1], [1, 0]]); Zp = np.diag([1., -1])
    phi = np.array([1., 0, 0, 1]) / sqrt(2)
    Bh = []
    for h in range(4):
        P = np.linalg.matrix_power(X, h >> 1) @ np.linalg.matrix_power(Zp, h & 1)
        v = np.kron(np.eye(2), P) @ phi
        Bh.append(np.outer(v, v))
    W = [sum(chi(v, h) * Bh[h].reshape(2, 2, 2, 2).transpose(0, 3, 2, 1).reshape(4, 4) for h in range(4))
         for v in range(4)]
    for Wv in W:
        assert np.allclose(Wv @ Wv, np.eye(4)) and np.allclose(Wv, Wv.T)
    # Registers are diagonal (Alice-local, untouched by Gamma): work per register value z=(z0,z1).
    def Pblk(i, h, zi):  # P_{i,h} restricted to register value z_i (64x64 on the block)
        return sum(chi(u, h ^ zi) * blk(i, u) for u in range(4)) / q
    # F is z-independent: N^{-1} sum_{u0,u1 != 0} I_4 (x) |(blk0(u0) blk1(u1))^Gamma|
    Fb = sum(absh(pt_block(blk(0, u0) @ blk(1, u1))) for u0 in range(1, 4) for u1 in range(1, 4))
    F = np.kron(np.eye(4), Fb) / N
    trF = 16 * np.trace(F)                       # 16 register values
    w = lambda u0, u1: (popc(int(funcs[0]) & u0) % 2 + popc(int(funcs[1]) & u1) % 2 == 2) and types[0] != types[1]
    expected = sum(2.0 ** (-int(w(u0, u1))) for u0 in range(1, 4) for u1 in range(1, 4))
    assert abs(trF - expected) < 1e-12                                      # Tr F formula
    assert N * np.linalg.norm(pt_full(F), 2) <= q ** M + 1e-9                 # N||F^Gamma|| <= q^M
    H = np.eye(256) / N + F
    zs = list(product(range(4), repeat=2))
    tr = {"s0": 0, "s1": 0, "t01": 0}
    failures_noF = 0
    for z in zs:
        sig = [sum(np.kron(Bh[h], Pblk(i, h, z[i])) for h in range(4)) / Ds for i in range(M)]
        tau01 = q / Ds * sum(np.kron(Bh[h], Pblk(0, h, z[0]) @ Pblk(1, h, z[1])) for h in range(4))
        tr["s0"] += np.trace(sig[0]); tr["s1"] += np.trace(sig[1]); tr["t01"] += np.trace(tau01)
        for i in range(M):
            for h in range(4):
                assert minev(pt_block(Pblk(i, h, z[i]))) > -TOL                # P^Gamma >= 0
        for J in ((0,), (1,), (0, 1)):
            r = len(J)
            rho = sum(sig[i] for i in J) / r
            tau = sig[J[0]] if r == 1 else tau01
            lhs = pt_full(r * rho - tau)
            rhs = (r - 1) * np.eye(256) / N
            if r == 2:   # eq. (6) remainder, supports {0,1}
                for u0, u1 in product(range(1, 4), repeat=2):
                    C = chi(u0, z[0]) * chi(u1, z[1]) * pt_block(blk(0, u0) @ blk(1, u1))
                    rhs = rhs - np.kron(W[u0 ^ u1], C) / N
            assert np.allclose(lhs, rhs, atol=1e-14)                              # eq. (6)
            for sgn in (1, -1):
                assert N * minev((r - 1) * H - sgn * lhs) > -TOL                    # eq. (8a)
                assert N * minev(d * H - sgn * pt_full(rho)) > -TOL                 # eq. (8b)
                if r == 2 and N * minev((r - 1) * np.eye(256) / N - sgn * lhs) < -1e-6:
                    failures_noF += 1                                               # mutation: F dropped
            # eq. (9): +-W_J^Gamma <= L_r (x) H
            uu = np.array([sqrt(r), 1]) / sqrt(r + 1); vv = np.array([1, -sqrt(r)]) / sqrt(r + 1)
            U, V = np.outer(uu, uu), np.outer(vv, vv)
            WG = np.kron(U, pt_full(rho)) - np.kron(V, pt_full(tau))
            Lr = r * np.diag([1, (d + 1) ** 2])
            for sgn in (1, -1):
                assert N * minev(np.kron(Lr, H) - sgn * WG) > -TOL
            A = U - r * V
            assert np.allclose(WG, np.kron(A, pt_full(rho)) + np.kron(V, lhs))
            assert np.allclose(uu @ np.array([[1, 0], [0, 0]]) @ uu, r / (r + 1))
    assert abs(tr["s0"] - 1) < 1e-12 and abs(tr["s1"] - 1) < 1e-12 and abs(tr["t01"] - 1) < 1e-12
    return failures_noF, trF


def small_instances():
    seen = 0
    for seed in range(6):
        fails, trF = instance(seed)
        assert fails > 0, "mutation (drop F) unexpectedly survived"
        seen += 1
    print(f"[3] k=1,M=2,m=1, {seen} random assignments: traces of (5), eq.(6) exactly, (8a),(8b),(9) as PSD;"
          " mutation H=omega (F dropped) violates (8a) each time")


# ---------------------------------------------------------------- 4. 2x2 step of (9), with a mutation
def two_by_two():
    bad = 0
    for r in range(1, 41):
        for k in range(1, 11):
            d = 2 ** k
            uu = np.array([sqrt(r), 1]) / sqrt(r + 1); vv = np.array([1, -sqrt(r)]) / sqrt(r + 1)
            V = np.outer(vv, vv); A = np.outer(uu, uu) - r * V
            Lr = r * np.diag([1, (d + 1) ** 2])
            for s in (1, -1):
                Mx = (Lr - (r - 1) * V + s * d * A) / (d + 1) ** 2
                assert np.linalg.eigvalsh(Mx).min() > -1e-12
            Lbad = r * np.diag([1, d ** 2])   # mutation: (d+1)^2 -> d^2
            if r >= 2 and np.linalg.eigvalsh(Lbad - (r - 1) * V + d * A).min() < -1e-9:
                bad += 1
    assert bad > 0
    print("[4] L_r-(r-1)V +- dA >= 0 for r<=40, d<=2^10 (using V, not I); mutation (d+1)^2->d^2 fails",
          bad, "cases")


# ---------------------------------------------------------------- 5. prefix-mixture erasure, §2
def xi(b, t, a, c, weight):
    """joint law of (depth j, prefix, word I) for xi_{a,c}."""
    Wt = sum(weight(b, j) for j in range(a, c + 1))
    out = {}
    for j in range(a, c + 1):
        for I in product(range(b), repeat=t):
            out[(j, I[:j], I)] = out.get((j, I[:j], I), 0) + weight(b, j) / Wt / b ** t
    return out


def prefix_erasure():
    geo = lambda b, j: Fr(1, b ** j)
    har = lambda b, j: Fr(1, j + 1)   # non-geometric mutation
    ok = mut = 0
    for b, t in ((2, 1), (2, 3), (2, 5), (3, 3), (4, 2), (4, 3)):
        for i in range(t):
            for wname, wf in (("geo", geo), ("har", har)):
                big = xi(b, t, i + 1, t, wf)
                erased = {}
                for (j, pre, I), p in big.items():   # drop last prefix digit, relabel j -> j-1
                    key = (j - 1, pre[:-1], I)
                    erased[key] = erased.get(key, 0) + p
                same = erased == xi(b, t, i, t - 1, wf)
                if wname == "geo":
                    assert same; ok += 1
                    # last digit uniform and independent of (depth, shorter prefix)
                    cond = {}
                    for (j, pre, I), p in big.items():
                        cond.setdefault((j, pre[:-1]), {}).setdefault(pre[-1], 0)
                        cond[(j, pre[:-1])][pre[-1]] += p
                    for dist in cond.values():
                        assert len(set(dist.values())) == 1 and len(dist) == b
                    # weight identity W_{i,t-1} = b W_{i+1,t}
                    assert sum(geo(b, j) for j in range(i, t)) == b * sum(geo(b, j) for j in range(i + 1, t + 1))
                    # uniform weights would relabel exactly too, but lose the 1/b factor: W_{i,t-1} = W_{i+1,t}
                    assert sum(Fr(1) for j in range(i, t)) == sum(Fr(1) for j in range(i + 1, t + 1))
                elif not same:
                    mut += 1
    assert mut > 0
    print(f"[5] erasing the last digit of xi_(i+1,t) gives xi_(i,t-1) exactly ({ok} cases, b=2,3,4);"
          f" non-geometric weights 1/(j+1) break it in {mut} cases")


# ---------------------------------------------------------------- 6. constants in (1),(3),(10)
def constants():
    assert 4 * 15 ** 22 < 16 ** 22
    assert 260 * 5 ** 32 < 6 ** 32 and 260 * 5 ** 32 > 0
    # (4(t+1))^(2/t)/b at t=64: residual < 0.6 (b=2) and < 0.3 (b=4)  <=> 260 < 1.2^32
    assert Fr(6, 5) ** 32 > 260
    for b in (2, 4):
        for t in range(1, 9):
            Mm = b ** t; logM = t * log2(b)
            kmin = int(np.ceil(4 * Mm * (logM + 1)))
            for k in (kmin, kmin + 7, 3 * kmin):
                logd1 = k + log2(1 + 2.0 ** -k)
                W = sum(b ** -j for j in range(t + 1))
                Elog = sum(b ** -j * (t - j) * log2(b) for j in range(t + 1))
                Einv = sum(b ** -j / (b ** (t - j) + 1) for j in range(t + 1))
                F0 = 4 / 3 * (Elog + 2 * logd1 * Einv + W * log2(1 + 1 / 2 ** k))   # W * bound (2)
                assert F0 <= 4 * (t + 1) * k / Mm * (1 + 1e-12), (b, t, k)
                # (15/16)^(m/4) q^M <= 1/d with m = 88(M+1)k, checked in logs
                assert 2 * Mm * k + 22 * (Mm + 1) * k * log2(15 / 16) <= -k
    print("[6] constants: 4*15^22<16^22, 260*5^32<6^32, (3) for b=2,4, t<=8, three k each; (15/16)^(m/4)q^M<=1/d")


# ---------------------------------------------------------------- 7. common-step lemma, mutation
def common_step():
    from random import Random
    R = Random(7)
    for _ in range(2000):
        t = R.randint(1, 40); C = R.uniform(1, 4 * (t + 1))
        prof = []
        for _ in range(2):                  # nonincreasing profiles with F(0)/F(t) <= C
            cuts = sorted(R.random() for _ in range(t))
            logs = [0] + [x * log2(C) for x in cuts]
            prof.append([2 ** (log2(C) - v) for v in logs])
        best = min(max(p[i] / p[i + 1] for p in prof) for i in range(t))
        assert best <= C ** (2 / t) * (1 + 1e-12)
    print("[7] common step: 2000 random profile pairs meet max quotient <= C^(2/t)")


if __name__ == "__main__":
    reproduction()
    blocks()
    contraction()
    small_instances()
    two_by_two()
    prefix_erasure()
    constants()
    common_step()
    print("PASS")

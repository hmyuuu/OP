"""Verify a weighted projective 2-design built from a d1u map f: A -> B (Roy-Scott).

Input JSON: {"A": [n1, ...], "B": [m1, ...], "f": [[b-coords of f(x)] for x in A order]}
A = Z_{n1} x ..., elements of A listed in lexicographic order (numpy meshgrid "ij").

Checks:
 1. EXACT (integer arithmetic): for every a != 0 in A, x -> f(x+a) - f(x) is injective.
 2. NUMERICAL: builds the |B|+1 bases
      basis 0: standard basis, probability 1/(d+1)
      basis beta (beta in the dual of B): v_{beta,alpha}(x) = alpha(x) beta(f(x)) / sqrt(d),
      probability d/((d+1)|B|) each,
    and evaluates || sum_a (p_a/d) sum_j P_aj (x) P_aj - 2 Pi_sym/(d(d+1)) || (max entry),
    plus unitarity of every basis.
Prints one JSON line with the verdict.
"""
import sys, json, itertools
import numpy as np


def elements(ns):
    return [tuple(t) for t in itertools.product(*[range(n) for n in ns])]


def d1u_exact(A, B, f):
    EA, nA, nB = elements(A), np.array(A), np.array(B)
    idx = {e: i for i, e in enumerate(EA)}
    F = [tuple(v) for v in f]
    worst = 0
    for a in EA[1:]:
        seen = {}
        for x in EA:
            xa = tuple((np.array(x) + np.array(a)) % nA)
            c = tuple((np.array(F[idx[xa]]) - np.array(F[idx[x]])) % nB)
            seen[c] = seen.get(c, 0) + 1
        worst = max(worst, max(seen.values()))
    return worst == 1, worst


def build_design(A, B, f):
    EA, EB = elements(A), elements(B)
    d, m = len(EA), len(EB)
    XA = np.array(EA, float)
    nA, nB = np.array(A, float), np.array(B, float)
    Fx = np.array(f, float)
    # characters: alpha_k(x) = exp(2 pi i sum_j k_j x_j / n_j)
    chiA = np.exp(2j * np.pi * (XA / nA) @ XA.T)       # [x, k]
    chiB = np.exp(2j * np.pi * (Fx / nB) @ np.array(EB, float).T)  # [x, beta]: beta(f(x))
    bases = [np.eye(d, dtype=complex)]
    probs = [1.0 / (d + 1)]
    for b in range(m):
        U = (chiB[:, b][:, None] * chiA) / np.sqrt(d)
        bases.append(U)
        probs.append(d / ((d + 1) * m))
    return bases, np.array(probs)


def residual(bases, probs):
    d = bases[0].shape[0]
    M = np.zeros((d * d, d * d), dtype=complex)
    for U, p in zip(bases, probs):
        V = np.einsum("xj,yj->xyj", U, U).reshape(d * d, d)  # columns v (x) v
        M += (p / d) * (V @ V.conj().T)
    S = np.zeros((d * d, d * d))
    for x in range(d):
        for y in range(d):
            S[x * d + y, x * d + y] += 0.5
            S[x * d + y, y * d + x] += 0.5
    R = M - 2.0 * S / (d * (d + 1))
    unit = max(float(np.max(np.abs(U.conj().T @ U - np.eye(d)))) for U in bases)
    return float(np.max(np.abs(R))), float(np.linalg.norm(R)), unit


if __name__ == "__main__":
    data = json.load(open(sys.argv[1]))
    A, B, f = data["A"], data["B"], data["f"]
    ok, worst = d1u_exact(A, B, f)
    bases, probs = build_design(A, B, f)
    rmax, rfro, unit = residual(bases, probs)
    d = int(np.prod(A))
    verdict = {
        "d": d, "A": A, "B": B, "num_bases": len(bases),
        "d1u_exact": ok, "max_solutions_per_(a,b)": worst,
        "design_residual_max_entry": rmax, "design_residual_frobenius": rfro,
        "unitarity_error": unit, "probabilities_sum": float(probs.sum()),
        "valid": bool(ok and rmax < 1e-12 and unit < 1e-12),
    }
    print(json.dumps(verdict))

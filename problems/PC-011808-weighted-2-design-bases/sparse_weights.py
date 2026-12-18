"""Given a d1u map f: A -> B, find the sparsest nonnegative weights p on the characters of B with
    g(t) = sum_beta p_beta beta(t) = 0 for all t in T,  sum p = 1,
T = { D_a f(u) - D_a f(x) : a != 0, u != x }. Then {standard basis} + {D_beta F_A : p_beta > 0}
is a weighted 2-design (Fourier-family lemma in log.md), with (support + 1) bases.

Usage: python sparse_weights.py A B f_index_json   (f as element indices of B, lexicographic)
Solves a MILP (scipy/HiGHS) minimizing the support size.
"""
import sys, json, itertools
import numpy as np
from scipy.optimize import milp, LinearConstraint, Bounds


def elements(ns):
    return [tuple(t) for t in itertools.product(*[range(n) for n in ns])]


def T_set(A, B, fidx):
    EA, EB = elements(A), elements(B)
    iA = {e: i for i, e in enumerate(EA)}
    iB = {e: i for i, e in enumerate(EB)}
    nA, nB = np.array(A), np.array(B)
    F = [np.array(EB[v]) for v in fidx]
    T = set()
    for a in EA[1:]:
        D = []
        for x in EA:
            xa = iA[tuple((np.array(x) + np.array(a)) % nA)]
            D.append((F[xa] - F[iA[x]]) % nB)
        for i in range(len(D)):
            for j in range(len(D)):
                if i != j:
                    T.add(tuple((D[i] - D[j]) % nB))
    return T, EB


def solve(A, B, fidx, time_limit=120):
    T, EB = T_set(A, B, fidx)
    if tuple([0] * len(B)) in T:
        return {"error": "f is not d1u"}
    nB = np.array(B, float)
    Tl = sorted(T)
    # character beta_k(t) = exp(2 pi i sum k_j t_j / m_j)
    K = np.array(EB, float)
    ph = 2 * np.pi * (np.array(Tl, float) / nB) @ K.T   # [t, k]
    rows = np.vstack([np.cos(ph), np.sin(ph), np.ones((1, len(EB)))])
    rhs = np.concatenate([np.zeros(2 * len(Tl)), [1.0]])
    m = len(EB)
    # variables: p (m), z (m binary); p_k <= z_k ; minimize sum z
    Aeq = np.hstack([rows, np.zeros((rows.shape[0], m))])
    Alink = np.hstack([np.eye(m), -np.eye(m)])
    cons = [LinearConstraint(Aeq, rhs - 1e-9, rhs + 1e-9), LinearConstraint(Alink, -np.inf, 0)]
    c = np.concatenate([np.zeros(m), np.ones(m)])
    integrality = np.concatenate([np.zeros(m), np.ones(m)])
    res = milp(c, constraints=cons, integrality=integrality, bounds=Bounds(0, 1),
               options={"time_limit": time_limit})
    out = {"A": A, "B": B, "|B|": m, "|T|": len(Tl), "status": res.message}
    if res.x is not None:
        p = res.x[:m]
        supp = [EB[k] for k in range(m) if p[k] > 1e-9]
        out.update(support=len(supp), bases=len(supp) + 1, weights={str(EB[k]): float(p[k]) for k in range(m) if p[k] > 1e-9})
    return out


if __name__ == "__main__":
    A = [int(t) for t in sys.argv[1].split(",")]
    B = [int(t) for t in sys.argv[2].split(",")]
    fidx = json.loads(sys.argv[3])
    print(json.dumps(solve(A, B, fidx)))

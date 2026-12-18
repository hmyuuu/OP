"""Independent check of the 2p+1 construction in Physics Commons issue #2999 (Q. Qian, proof.md Sec. 3):
standard basis with probability 1/(d+1), plus 2p bases U_t(j,l) = exp(2 pi i (j l/d + t j^2/p + t j/(2d)))/sqrt(d),
t = 0..2p-1, each with probability d/((d+1) 2p). Evaluates the full 2-design equation.
Usage: python check_qian.py d p"""
import sys, json
import numpy as np
d, p = int(sys.argv[1]), int(sys.argv[2])
j = np.arange(d)[:, None]; l = np.arange(d)[None, :]
bases = [np.eye(d, dtype=complex)]; probs = [1.0 / (d + 1)]
for t in range(2 * p):
    bases.append(np.exp(2j * np.pi * (j * l / d + t * j**2 / p + t * j / (2 * d))) / np.sqrt(d))
    probs.append(d / ((d + 1) * 2 * p))
M = np.zeros((d * d, d * d), dtype=complex)
for U, w in zip(bases, probs):
    V = np.einsum("xj,yj->xyj", U, U).reshape(d * d, d)
    M += (w / d) * (V @ V.conj().T)
S = np.zeros((d * d, d * d))
for x in range(d):
    for y in range(d):
        S[x * d + y, x * d + y] += 0.5; S[x * d + y, y * d + x] += 0.5
R = M - 2 * S / (d * (d + 1))
unit = max(float(np.max(np.abs(U.conj().T @ U - np.eye(d)))) for U in bases)
print(json.dumps({"d": d, "p": p, "bases": len(bases), "residual_max": float(np.max(np.abs(R))),
                  "unitarity": unit, "prob_sum": float(sum(probs)), "valid": bool(np.max(np.abs(R)) < 1e-12)}))

"""Tools for weighted projective 2-designs made of orthonormal bases.

A design is a list of (U_a, p_a): U_a is a d x d unitary whose columns are the
basis vectors, p_a is the probability of basis a. Every vector of basis a has
weight p_a / d.
"""
import numpy as np


def sym_projector(d):
    """Projector onto the symmetric subspace of C^d (x) C^d."""
    swap = np.zeros((d * d, d * d))
    for i in range(d):
        for j in range(d):
            swap[i * d + j, j * d + i] = 1.0
    return 0.5 * (np.eye(d * d) + swap)


def second_moment(bases, probs):
    d = bases[0].shape[0]
    M = np.zeros((d * d, d * d), dtype=complex)
    for U, p in zip(bases, probs):
        for j in range(d):
            v = U[:, j]
            vv = np.kron(v, v)
            M += (p / d) * np.outer(vv, vv.conj())
    return M


def design_residual(bases, probs):
    """Max-entry and Frobenius residual of the exact 2-design equation."""
    d = bases[0].shape[0]
    target = 2.0 * sym_projector(d) / (d * (d + 1))
    R = second_moment(bases, probs) - target
    unit = max(np.max(np.abs(U.conj().T @ U - np.eye(d))) for U in bases)
    return {
        "max_abs": float(np.max(np.abs(R))),
        "frobenius": float(np.linalg.norm(R)),
        "unitarity": float(unit),
        "prob_sum": float(np.sum(probs)),
        "min_prob": float(np.min(probs)),
    }


def frame_potential(bases, probs):
    """sum_{x,y} w_x w_y |<x|y>|^4 ; equals 2/(d(d+1)) iff weighted 2-design."""
    d = bases[0].shape[0]
    tot = 0.0
    for U, p in zip(bases, probs):
        for V, q in zip(bases, probs):
            G = np.abs(U.conj().T @ V) ** 4
            tot += (p / d) * (q / d) * G.sum()
    return tot, 2.0 / (d * (d + 1))


def fourier_type_design(phases, weights):
    """Standard basis (prob 1/(d+1)) plus the bases D_i F, F = Fourier matrix of Z_d.

    phases: s x d real array, phi_i(x) = exp(2 pi i phases[i, x]).
    weights: s nonnegative numbers; rescaled to sum d/(d+1).
    """
    s, d = phases.shape
    x = np.arange(d)
    F = np.exp(2j * np.pi * np.outer(x, x) / d) / np.sqrt(d)
    w = np.asarray(weights, float)
    w = w / w.sum() * d / (d + 1)
    bases = [np.eye(d, dtype=complex)]
    probs = [1.0 / (d + 1)]
    for i in range(s):
        D = np.diag(np.exp(2j * np.pi * phases[i]))
        bases.append(D @ F)
        probs.append(w[i])
    return bases, np.array(probs)

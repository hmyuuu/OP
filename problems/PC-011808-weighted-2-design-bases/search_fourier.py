"""Numerical search for weighted 2-designs of the form {I} + {D_i F_A : i = 1..s}.

A = Z_{n1} x ... x Z_{nk} (order d). F_A is its Fourier matrix. D_i = diag(phi_i).
Condition (derived in log.md): for every a != 0 in A, the d vectors
    psi_a(x) = ( sqrt(p_i) * phi_i(x+a) * conj(phi_i(x)) )_{i=1..s}
are pairwise orthogonal. Then p_0 = 1/(d+1) and the s bases share d/(d+1).

Usage: python search_fourier.py n1[,n2,...] s restarts seed
"""
import sys, time, json
import numpy as np
import jax, jax.numpy as jnp
from scipy.optimize import minimize

jax.config.update("jax_enable_x64", True)


def group_elements(ns):
    grids = np.meshgrid(*[np.arange(n) for n in ns], indexing="ij")
    return np.stack([g.ravel() for g in grids], axis=1)  # d x k


def shift_tables(ns):
    E = group_elements(ns)
    d = len(E)
    index = {tuple(e): i for i, e in enumerate(E)}
    tabs = []
    for a in range(1, d):
        tabs.append([index[tuple((E[x] + E[a]) % np.array(ns))] for x in range(d)])
    return np.array(tabs)  # (d-1) x d : tabs[a-1, x] = index of x + a


def make_loss(ns, s):
    T = jnp.array(shift_tables(ns))
    d = T.shape[1]

    def loss(v):
        th = v[: s * d].reshape(s, d)
        eta = v[s * d:]
        p = jax.nn.softmax(eta)
        # psi[a, i, x] = exp(i (th[i, x+a] - th[i, x]))
        diff = th[:, T] - th[:, None, :]  # s x (d-1) x d
        psi = jnp.exp(1j * diff) * jnp.sqrt(p)[:, None, None]
        G = jnp.einsum("iax,iay->axy", psi.conj(), psi)
        R = G - jnp.eye(d)[None]
        return jnp.sum(jnp.abs(R) ** 2)

    return jax.jit(loss), jax.jit(jax.grad(loss)), d


def run(ns, s, restarts, seed):
    loss, grad, d = make_loss(ns, s)
    rng = np.random.default_rng(seed)
    best = (np.inf, None)
    results = []
    for r in range(restarts):
        v0 = np.concatenate([rng.uniform(0, 2 * np.pi, s * d), 0.1 * rng.standard_normal(s)])
        res = minimize(lambda v: float(loss(v)), v0, jac=lambda v: np.asarray(grad(v)),
                       method="L-BFGS-B", options={"maxiter": 20000, "ftol": 1e-30, "gtol": 1e-14})
        results.append(res.fun)
        if res.fun < best[0]:
            best = (res.fun, res.x)
    return best, sorted(results)


if __name__ == "__main__":
    ns = [int(t) for t in sys.argv[1].split(",")]
    s = int(sys.argv[2])
    restarts = int(sys.argv[3])
    seed = int(sys.argv[4]) if len(sys.argv) > 4 else 0
    t0 = time.time()
    (bl, bx), allr = run(ns, s, restarts, seed)
    print(json.dumps({"group": ns, "s": s, "bases": s + 1, "best_loss": bl,
                      "losses": [float("%.3e" % x) for x in allr[:10]],
                      "seconds": round(time.time() - t0, 1)}))
    np.save("best_%s_s%d_seed%d.npy" % ("x".join(map(str, ns)), s, seed), bx)

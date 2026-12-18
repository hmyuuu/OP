"""Sparsest nonnegative weights on additive characters of F_q (q prime) for f = inclusion H -> F_q,
H the order-d subgroup of F_q^*. Usage: python structured_milp.py d q time_limit"""
import sys, json
import numpy as np
from scipy.optimize import milp, LinearConstraint, Bounds
from structured_T import fac
d, q, tl = int(sys.argv[1]), int(sys.argv[2]), float(sys.argv[3])
g = next(g for g in range(2, q) if all(pow(g, (q - 1) // r, q) != 1 for r in set(fac(q - 1))))
h = pow(g, (q - 1) // d, q); H = [pow(h, k, q) for k in range(d)]
T = sorted({((a - 1) * (u - x)) % q for a in H if a != 1 for u in H for x in H if u != x})
ph = 2 * np.pi * np.outer(T, np.arange(q)) / q
rows = np.vstack([np.cos(ph), np.sin(ph), np.ones((1, q))]); rhs = np.r_[np.zeros(2 * len(T)), 1.0]
Aeq = np.hstack([rows, np.zeros_like(rows)]); Al = np.hstack([np.eye(q), -np.eye(q)])
res = milp(np.r_[np.zeros(q), np.ones(q)], constraints=[LinearConstraint(Aeq, rhs - 1e-9, rhs + 1e-9), LinearConstraint(Al, -np.inf, 0)],
           integrality=np.r_[np.zeros(q), np.ones(q)], bounds=Bounds(0, 1), options={"time_limit": tl})
out = {"d": d, "q": q, "|T|": len(T), "status": res.message, "mip_gap": getattr(res, "mip_gap", None)}
if res.x is not None:
    p = res.x[:q]; S = [c for c in range(q) if p[c] > 1e-9]
    out.update(support=len(S), bases=len(S) + 1, lower_bound=getattr(res, "mip_dual_bound", None), S=S)
print(json.dumps(out))

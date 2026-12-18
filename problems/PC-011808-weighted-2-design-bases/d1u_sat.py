"""SAT search for differentially 1-uniform (d1u) maps f: A -> B of finite abelian groups.

f is d1u if for every a != 0 the map x -> f(x+a) - f(x) is injective on A.
(Equivalently, the graph {(x, f(x))} is a Sidon set in A x B.)
Roy-Scott: a d1u map gives a weighted projective 2-design of |B|+1 orthonormal bases in C^|A|.

Usage: python d1u_sat.py A B timeout_seconds
  A, B: comma-separated cyclic orders, e.g. 2,10 and 3,9  (A = Z2 x Z10, B = Z3 x Z9)
Prints a JSON line: status SAT / UNSAT / UNKNOWN (timeout), and f if found.
"""
import sys, json, time, threading
import numpy as np
from pysat.formula import CNF, IDPool
from pysat.card import CardEnc, EncType
from pysat.solvers import Cadical153


class Group:
    def __init__(self, ns):
        self.ns = list(ns)
        grids = np.meshgrid(*[np.arange(n) for n in ns], indexing="ij")
        self.el = [tuple(int(v) for v in t) for t in np.stack([g.ravel() for g in grids], 1)]
        self.idx = {e: i for i, e in enumerate(self.el)}
        self.n = len(self.el)
        m = np.array(ns)
        E = np.array(self.el)
        self.add = np.array([[self.idx[tuple((E[i] + E[j]) % m)] for j in range(self.n)] for i in range(self.n)])
        self.neg = np.array([self.idx[tuple((-E[i]) % m)] for i in range(self.n)])

    def sub(self, i, j):
        return self.add[i, self.neg[j]]


def is_d1u(A, B, f):
    for a in range(1, A.n):
        seen = set()
        for x in range(A.n):
            c = B.sub(f[A.add[x, a]], f[x])
            if c in seen:
                return False
            seen.add(c)
    return True


def build(A, B):
    pool = IDPool()
    X = lambda x, b: pool.id(("X", x, b))
    Y = lambda a, x, c: pool.id(("Y", a, x, c))
    cnf = CNF()
    for x in range(A.n):
        lits = [X(x, b) for b in range(B.n)]
        cnf.extend(CardEnc.equals(lits, 1, vpool=pool, encoding=EncType.seqcounter).clauses)
    cnf.append([X(0, 0)])  # translation: f(0) = 0
    # one representative per pair {a, -a}
    reps = sorted({min(a, A.neg[a]) for a in range(1, A.n)})
    for a in reps:
        for x in range(A.n):
            xa = A.add[x, a]
            for b in range(B.n):
                for c in range(B.n):
                    cnf.append([-X(x, b), -X(xa, B.add[b, c]), Y(a, x, c)])
        for c in range(B.n):
            lits = [Y(a, x, c) for x in range(A.n)]
            cnf.extend(CardEnc.atmost(lits, 1, vpool=pool, encoding=EncType.seqcounter).clauses)
    return cnf, X


def solve(A, B, timeout):
    cnf, X = build(A, B)
    s = Cadical153(bootstrap_with=cnf.clauses)
    timer = threading.Timer(timeout, s.interrupt)
    timer.start()
    t0 = time.time()
    res = s.solve_limited(expect_interrupt=True)
    timer.cancel()
    dt = time.time() - t0
    out = {"A": A.ns, "B": B.ns, "nvars": cnf.nv, "nclauses": len(cnf.clauses), "seconds": round(dt, 2)}
    if res is True:
        model = set(l for l in s.get_model() if l > 0)
        f = [next(b for b in range(B.n) if X(x, b) in model) for x in range(A.n)]
        assert is_d1u(A, B, f)
        out.update(status="SAT", f=[B.el[v] for v in f])
    elif res is False:
        out.update(status="UNSAT")
    else:
        out.update(status="UNKNOWN")
    s.delete()
    return out


if __name__ == "__main__":
    A = Group([int(t) for t in sys.argv[1].split(",")])
    B = Group([int(t) for t in sys.argv[2].split(",")])
    print(json.dumps(solve(A, B, float(sys.argv[3]))), flush=True)

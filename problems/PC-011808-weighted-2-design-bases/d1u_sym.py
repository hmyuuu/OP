"""SAT search for d1u maps f: Z_d -> Z_n with an affine symmetry f(u x + v) = m f(x) + w (mod n).
Requires ord(u) mod d to be a multiple of ord(m) mod n... we simply add the clauses; inconsistency -> UNSAT.
Usage: python d1u_sym.py d n u m timeout [v w]
"""
import sys, json, time, threading
from pysat.formula import CNF, IDPool
from pysat.card import CardEnc, EncType
from pysat.solvers import Cadical153

d, n, u, m, tmo = map(int, sys.argv[1:6])
v, w = (int(sys.argv[6]), int(sys.argv[7])) if len(sys.argv) > 7 else (0, 0)
pool = IDPool(); X = lambda x, b: pool.id(("X", x, b)); Y = lambda a, x, c: pool.id(("Y", a, x, c))
cnf = CNF()
for x in range(d):
    cnf.extend(CardEnc.equals([X(x, b) for b in range(n)], 1, vpool=pool, encoding=EncType.seqcounter).clauses)
if v == 0 and w == 0:
    cnf.append([X(0, 0)])
for x in range(d):
    for b in range(n):
        cnf.append([-X(x, b), X((u * x + v) % d, (m * b + w) % n)])
# orbit representatives of a under a -> u a and a -> -a
reps, seen = [], set()
for a in range(1, d):
    if a in seen: continue
    reps.append(a); t = a
    for _ in range(2 * d):
        seen.add(t); seen.add((-t) % d); t = u * t % d
for a in reps:
    for x in range(d):
        for b in range(n):
            for c in range(n):
                cnf.append([-X(x, b), -X((x + a) % d, (b + c) % n), Y(a, x, c)])
    for c in range(n):
        cnf.extend(CardEnc.atmost([Y(a, x, c) for x in range(d)], 1, vpool=pool, encoding=EncType.seqcounter).clauses)
s = Cadical153(bootstrap_with=cnf.clauses)
t0 = time.time(); res = s.solve()
out = {"d": d, "n": n, "u": u, "m": m, "v": v, "w": w, "seconds": round(time.time() - t0, 2)}
if res:
    mod = set(l for l in s.get_model() if l > 0)
    f = [next(b for b in range(n) if X(x, b) in mod) for x in range(d)]
    ok = all(len({(f[(x + a) % d] - f[x]) % n for x in range(d)}) == d for a in range(1, d))
    out.update(status="SAT", f=f, d1u_check=ok)
else:
    out.update(status="UNSAT")
print(json.dumps(out), flush=True)

"""For A fixed, generate d1u maps into many groups B (local search, several seeds),
then compute |T| and the sparsest weights (MILP). Usage: python sparse_scan.py A lo hi seeds secs out.jsonl"""
import sys, json, subprocess
from run_sat import abelian_groups, two_torsion
from sparse_weights import solve
from math import prod
A, lo, hi, seeds, secs, outp = sys.argv[1], int(sys.argv[2]), int(sys.argv[3]), int(sys.argv[4]), sys.argv[5], sys.argv[6]
Al = [int(t) for t in A.split(",")]; d = prod(Al)
for n in range(lo, hi + 1):
    for B in abelian_groups(n):
        if d % 2 == 0 and n - two_torsion(B) < d:
            continue
        for s in range(1, seeds + 1):
            r = json.loads(subprocess.run(["./d1u_ls", A, ",".join(map(str, B)), str(s), secs], capture_output=True, text=True).stdout)
            if r["cost"] != 0:
                continue
            out = solve(Al, B, r["f_index"], time_limit=60)
            out["seed"] = s; out["f_index"] = r["f_index"]
            line = json.dumps(out); open(outp, "a").write(line + "\n")
            print(n, B, s, "|T|", out.get("|T|"), "support", out.get("support"), flush=True)

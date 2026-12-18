"""Second, independent integer check of each map: the graph {(x, f(x))} must be a Sidon set in A x B
(all ordered differences of distinct points distinct). This is equivalent to f being d1u.
Usage: python sidon_check.py file.json [...]"""
import sys, json, itertools
for fn in sys.argv[1:]:
    D = json.load(open(fn)); A, B = D["A"], D["B"]
    EA = list(itertools.product(*[range(n) for n in A]))
    pts = [(x, tuple(D["f"][i])) for i, x in enumerate(EA)]
    diffs = [tuple((a - b) % n for a, b, n in zip(x1 + y1, x2 + y2, A + B))
             for (x1, y1) in pts for (x2, y2) in pts if x1 != x2]
    print(json.dumps({"file": fn.split("/")[-1], "points": len(pts), "ordered_differences": len(diffs),
                      "distinct": len(set(diffs)), "sidon": len(diffs) == len(set(diffs))}))

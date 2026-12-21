# Boundary events in finite bond percolation

[Read the proposed issue](proposal.md) · [Review the literature and duplicate search](sources.md) · [Inspect the work log](log.md)

The proposal asks whether a cluster that touches the boundary is overwhelmingly likely to reach at least one vertex whose event occurs, uniformly in the graph and edge probability. The hard part is that the events can depend on the same edges used to find the boundary. This is [Conjecture 2.2 of Flammant](https://arxiv.org/pdf/2609.03492v2#page=3).

**Review status, 21 December 2026.** No matching problem, issue or later solution surfaced in the documented search. Nothing has been posted. The human proposer still needs to supply contributor details and make the confirmation, licensing and credit decisions. The local work log is an audit summary. No public materials or session link has been created.

## Reproduce the checks

The [checker](verify_all.py) uses Python 3.8 or later and only the standard library. It runs offline in one process. From this directory run

```sh
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 RAYON_NUM_THREADS=1
python3 -I -B -S verify_all.py
python3 -I -B -S verify_all.py | cmp - verification_output.txt
```

The [recorded stdout](verification_output.txt) is verbatim. Each EXPECTED FAIL means the indicated invalid claim or input was rejected with the expected diagnostic. If a control passes unexpectedly or fails for a different reason, the suite exits unsuccessfully. A successful comparison by cmp produces no output.

| Test | What it checks |
|---|---|
| Stars with 2–10 leaves | The published outer-face bound and exact probabilities from counting edge subsets |
| Parallel edges, shared uniform variable and a one-vertex graph | Distinct edge bits, unequal conditional probabilities, dependence between events and an origin in the boundary |
| Complete bipartite graph $K_{3,3}$ | For $p=1/2$ and a fixed origin, check [Eq. (1)](https://arxiv.org/pdf/2612.12949v1#page=1) for all 63 nonempty boundaries and six targets. Compute connectivity by transitive closure and compare the origin component with a graph traversal. |
| [Proposition 2.5](https://arxiv.org/pdf/2609.03492v2#page=5) | Check its relaxed construction by enumeration at $n=1,2$ and exact binomial tails at $n=5$. The latter fails the planar inequality when arbitrary increasing events are substituted for paths. |
| 15 negative controls | Reject wrong probabilities, malformed data, invalid hypotheses and misapplied bounds. Test equality and a value just above the planar cutoff. |

The planar tests use fixtures with known outer-face embeddings. The checker does not infer planarity or verify a proof of the uniform limit.

## Check a finite example

Pass one JSON object on standard input. This example has two leaves whose events depend on one shared uniform variable.

```sh
python3 -I -B -S verify_all.py --case <<'JSON'
{"n":3,"edges":[[0,1],[0,2]],"o":0,"B":[1,2],"p":"1/2","eps":"1/8","f":[["15/16","15/16","15/16","15/16"],["7/8","7/8","7/8","7/8"]],"failure":"1/12"}
JSON
```

The result is a hit probability of $3/4$, unconditional success probability $11/16$, and worst conditional failure $1/12$. Replacing the claimed value with $25/384$ gives the answer for independent auxiliary variables and is rejected.

- Vertices are numbered from zero to $n-1$. The origin is o. B lists distinct boundary vertices in the order of the rows of f. Each edge is an unordered pair, with one bit per position in the edge list. No loops are allowed.
- The common edge probability p and error budget eps are strictly between zero and one. Use JSON integers or unsigned rational strings such as "7/8" for all probabilities. Floats and duplicate keys are invalid.
- For $m$ edges each row has $2^m$ entries, indexed by the integer mask from zero through $2^m-1$. Edge $i$ is open if bit $i$ is set, starting at the least significant bit. Each row gives $f_b$ on **all** configurations, including those where $b$ is unreachable.
- The failure field is the claimed **maximum conditional failure for those tables** over the possible joint laws of the events. The code checks it exactly and rejects zero hit probability. The input size is exponential in the number of edges. Use small examples.

For reached set $`R(x)=\{b\in B:o\leftrightarrow b\}`$ and configuration mass $w_x=p^{|x|}(1-p)^{m-|x|}$, the computed value is

```math
1-\frac{\sum_x w_x\max_{b\in R(x)} f_b(x)}
{\sum_{x:R(x)\ne\varnothing}w_x},
\qquad \max\varnothing=0.
```

For any joint law the chance of a union is at least its largest individual probability. One common independent uniform variable realizes nested conditional events and attains equality at every mask. Thus rational finite cases are checkable even with extra randomness.

## What the tests establish

On a fair star with $m$ leaves, a leaf's event requires an open edge other than its own. Its failure probability is $2^{1-m}$. Conditional on a hit, the cluster misses every successful leaf precisely for a singleton set of open edges, giving $m/(2^m-1)$. Dividing by $2^{1-m}$ gives a ratio greater than $m/2$. Thus even a universal constant times $\varepsilon$ cannot bound failure for all small $\varepsilon$. The star's failure still tends to zero, which is why the main question remains.

The six review files are linked above. The local catalog snapshots in the audit_inputs directory, if present, are only for reproducing the duplicate search. They are unnecessary for the offline checker and excluded from the proposed materials.

# OP-0017 · Mean search time at fixed cycle rank

**The question** asks which network makes a walker that cannot immediately reverse direction take the longest, on average, to reach a uniformly chosen directed edge. The number of vertices and the number of independent cycles are prescribed. [Li, Sun and Yang, §6, p. 22](https://arxiv.org/pdf/2612.12817v1#page=22) explicitly ask for the maximizing graphs beyond cycle rank two.

The [issue draft](proposal.md) follows the [Physics Commons form](https://github.com/OpenRSI-Foundation/physics-commons/blob/main/.github/ISSUE_TEMPLATE/submit-problem.yml). [Sources](sources.md) maps the statements to the two primary PDFs. The [activity log](log.md) documents uniqueness and literature checks. This is a local proposal. Contributor identity, publication authorization and credit consent remain with the proposer. The relative materials links refer to this package.

## What the computation establishes

For the first open rank, $r=3$, the census gives one maximizing isomorphism class in each row. These are finite results of the [included program](verify_all.py), independent of the literature search.

| Vertices | Edges | Labeled graphs | Isomorphism classes | Maximum mean steps |
|---:|---:|---:|---:|---:|
| 4 | 6 | 1 | 1 | $133/12$ |
| 5 | 7 | 100 | 3 | $2741/210$ |
| 6 | 8 | 2,805 | 11 | $769/48$ |
| 7 | 9 | 59,955 | 31 | $302/15$ |

At six vertices, the winner joins a triangle and a copy of $K_4$ with one edge deleted by identifying a triangle vertex with a degree-two vertex of the latter. The maximum is smaller than the rank-two maximum $241/14$ even though the walk has two more directed edges to search. The [verbatim output](verification_output.txt) contains concrete witnesses.

## Reproduce offline

Use Python 3.8 or newer with only its standard library. Run from this directory. The script is single-process and deterministic. A successful run ends with a finite-check disclaimer and exits zero.

```sh
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 RAYON_NUM_THREADS=1
python3 -ISB verify_all.py > replay.txt
cmp verification_output.txt replay.txt
```

The suite covers all feasible ranks from two upward for $4\le n\le6$, plus $(n,r)=(7,3)$. For every edge subset of the correct size it enforces connectedness, simplicity and minimum degree. It groups labelings by vertex degree and the sorted degrees of each vertex's neighbors, then minimizes the edge list over permutations within equal groups. Isomorphic graphs share this representative and equal representatives give an isomorphism. For every class, an independent scan of all permutations checks that the number of labelings equals $n!$ divided by the number of automorphisms.

Each of the 103 classes across 72,201 valid labelings receives two exact evaluations.

1. **Spectral evaluation.** With $s$ the least common multiple of all $d(v)-1$, the matrix $Q=sP$ is integral. Newton identities applied to $\mathrm{tr}(Q^j)$ give $\chi(t)=\det(tI-Q)$. If $\chi(s+x)=b x+c x^2+\cdots$, the desired sum is $s c/b$. The evaluator checks the simple root at $s$ and uses integer or rational arithmetic throughout.
2. **First visits.** Rebuild the state order and equations from the undirected neighbors. For each target $f$ put $h_f=0$. At any other arc $(u,v)$ solve

```math
(d(v)-1)h_{uv}=d(v)-1+\sum_{w\sim v,\ w\ne u}h_{vw}.
```

   Integer elimination and rational back substitution give every starting value. The mean over targets must agree for all starts and match the spectral result.

For $r=2$ the census checks both the published value and equality graph at $n=4,5,6$. Additional tests recompute the balanced barbell scores at $n=7,8,9,10,15,16$. Only the enumerated orders test global optimality. The 16 rejection tests also check the reason for each failure. The rank-three regression values were recorded from an initial enumeration, then checked again with the independent orbit counts.

## Check one finite witness

Pass a single JSON object with exactly the four keys below. Use integers, vertex labels $0,\ldots,n-1$, each undirected edge once in either order, and a reduced numerator and positive denominator for `K`. The demonstration accepts ranks $r\ge2$ so the published baseline can be tested. Its input limit of 100 edges keeps the dense exact computation small. The mathematical problem has no such cap.

```sh
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 RAYON_NUM_THREADS=1
echo '{"n":6,"r":3,"edges":[[0,1],[0,5],[1,5],[2,3],[2,4],[3,4],[3,5],[4,5]],"K":[769,48]}' | python3 -ISB verify_all.py --check
```

This mode validates the graph and the spectral value only. An incorrect score or malformed example exits 1. For instance, the following altered numerator must fail.

```sh
echo '{"n":6,"r":3,"edges":[[0,1],[0,5],[1,5],[2,3],[2,4],[3,4],[3,5],[4,5]],"K":[817,48]}' | python3 -ISB verify_all.py --check
```

An exact score certifies a lower bound for the maximum at one order and rank. The general sharp inequality and equality cases remain open in the search recorded here.

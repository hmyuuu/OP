# OP-0017 · Nonbacktracking search at fixed cycle rank

[Physics Commons #3851](https://github.com/OpenRSI-Foundation/physics-commons/issues/3851) asks which connected simple graphs of minimum degree two or more make the mean search for a uniformly chosen directed edge as long as possible. The [revised question](proposal.md) asks for the sharp bound and **all equality graphs for each fixed $r\ge 4$**. The order $n\ge 5$ must satisfy $r\le (n-1)(n-2)/2$. The graph has $m=n+r-1$ edges and the walk has $2m$ states.

The [source notes](sources.md) distinguish the original question, the complete rank-three result and the local checks. [Revision notes](revision_notes.md) contain the proposed issue body and a draft reply. The [verifier](verify_all.py) runs offline and emits [exact scores and JSON witnesses](verification_output.txt).

## Rank three is settled

The Omega Institute’s [classification and attainment](https://the-omega-institute.github.io/trureturing-mdbook/Problems/li-sun-yang-2026-nonbacktracking-kemeny.html#evidence) cover every $n\ge 4$ at $m=n+2$. Smaller orders are infeasible. The maximizing graph is unique up to isomorphism at every order. The table combines the reported equality graphs with the number of isomorphism classes checked locally.

| $n$ | Classes checked | $B_3(n)$ | Maximizer |
|---:|---:|---:|---|
| 4 | 1 | $133/12$ | Complete graph on four vertices |
| 5 | 3 | $2741/210$ | Two triangles meeting at one vertex, plus a cross edge avoiding that vertex |
| 6 | 11 | $769/48$ | Two disjoint triangles with two edges from one vertex of the first to different vertices of the second |
| 7 | 31 | $302/15$ | Triangle bridged to a degree-three vertex of a diamond |
| 8 | 71 | $1151/50$ | Four-cycle bridged to a degree-three vertex of a diamond |
| 9 | 144 | $611/22$ | Three disjoint triangles joined by two bridges with a common endpoint on one triangle |
| 10 | 274 | $745/24$ | New hub, cycle lengths $3,3,3$ |
| 11 | 474 | $2657/78$ | New hub, cycle lengths $3,3,4$ |
| 12 | 787 | $3119/84$ | New hub, cycle lengths $3,4,4$ |

A diamond is $K_4$ minus an edge. The degree in the table is measured before adding the bridge. For every $n\ge 10$, a new hub has one bridge to each of three vertex-disjoint cycles. Their lengths are at least three, sum to $n-1$ and differ pairwise by at most one. With $\varepsilon=0$ if $3\mid(n-1)$ and $\varepsilon=1$ otherwise,

```math
B_3(n)=\frac{55m^2-99m-27-10\varepsilon}{18m},\qquad m=n+2.
```

The census compares both the maximum and the full set of equality classes for $4\le n\le 12$. The last three rows cover every residue of $n-1$ modulo three. For $n=13,14,15,19$ the program checks the score of the stated winner. The all-order theorem is the cited result.

## Baselines for the open question

The labeled census exhausts all feasible ranks from two upward at orders four through six, plus ranks three and four at order seven. At rank four it gives one maximizing class in each of the following cases.

| $n$ | Labeled graphs | Classes | $B_4(n)$ | Maximizer |
|---:|---:|---:|---:|---|
| 5 | 45 | 2 | $14089/960$ | Delete two edges sharing a vertex from $K_5$. |
| 6 | 3,595 | 15 | $1337/78$ | Identify one vertex of a triangle with one vertex of $K_4$. |
| 7 | 147,441 | 63 | $835/38$ | Join disjoint copies of a triangle and $K_4$ by one edge. |

For $n\ge 3r+1$, one can connect a new hub to $r$ disjoint cycles by one bridge per cycle. The [first-step calculation](sources.md#a-lower-bound-from-disjoint-cycles-and-a-hub) gives a lower bound for $B_r(n)$. These larger examples check that calculation. Their global optimality is untested.

| $r$ | $n$ | Cycle lengths | Exact witness score |
|---:|---:|---|---:|
| 4 | 13 | $3,3,3,3$ | $355/8$ |
| 4 | 14 | $3,3,3,4$ | $809/17$ |
| 5 | 16 | $3,3,3,3,3$ | $2319/40$ |

## Reproduce offline

Use Python 3.8 or newer with the standard library. Run from this directory. Both commands should exit zero.

```sh
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 RAYON_NUM_THREADS=1 python3 -B -IS -W error verify_all.py > replay.txt
cmp verification_output.txt replay.txt
```

The program runs in one process and uses exact integer and rational arithmetic. It rejects `-O` and `-OO` with exit code 2. The 22 expected `REJECT` lines test both rejection and the reason given. They include a wrong bridge endpoint, two different attachment points on the middle triangle at order nine, a missing residue correction, unbalanced lengths, a false rank-four equality claim and a shifted hub score.

## How the checks work

1. **Labeled census.** Enumerate edge subsets of the required size. Enforce simplicity, connectivity and minimum degree. Canonicalize by minimizing the edge list over permutations within groups of vertices with equal degree and equal multisets of neighbor degrees. These groups are isomorphism invariants. Independently count all automorphisms and check each orbit size against the number of accepted labelings.
2. **Rank-three census.** Suppress the degree-two paths. The degree excess is four, so there are at most four branch vertices. For each possible number $b$ of branch vertices, enumerate connected multigraphs of minimum degree three with $b+2$ edges. Loops count twice toward degree. The 15 resulting cores receive every positive assignment of lengths totaling $n+2$ up to symmetry. Loop lengths must be at least three and each parallel class can contain at most one edge of length one. A multiset of endpoint pairs and lengths, minimized over branch permutations, determines the expanded graph up to isomorphism. Every expansion is validated and suppressed again. The two censuses must agree on every class and score for $4\le n\le 7$.
3. **Spectral score.** Put $Q=sP$ where $s$ is the least common multiple of all $d(v)-1$. Newton identities on the traces of powers of this integer matrix give $\chi(t)=\det(tI-Q)$. Check that $s$ is a simple root. If $\chi(s+x)=b x+c x^2+\cdots$, the mean equals $s c/b$.
4. **First visits.** Independently form equations from the undirected neighbors. For target $f$ set $h_f=0$. At every other arc solve

```math
(d(v)-1)h_{uv}=d(v)-1+\sum_{w\sim v,\ w\ne u}h_{vw}.
```

Integer elimination and rational back substitution give the mean for every start. These means must agree with each other and with the spectral score for every class in the labeled census, every tested rank-three winner and the larger hub witnesses. The rank-two regression also checks balanced barbells at $n=7,8,9,10,15,16$.

## Check one witness

Pass one JSON object with exactly the four keys below. Use integer labels from 0 to $n-1$, each undirected edge once in either order and a reduced fraction with positive denominator for `K`. The example verifies the rank-four score on five vertices.

```sh
echo '{"n":5,"r":4,"edges":[[0,3],[0,4],[1,2],[1,3],[1,4],[2,3],[2,4],[3,4]],"K":[14089,960]}' | python3 -B -IS -W error verify_all.py --check
```

Changing the numerator to 14087 must give `REJECT incorrect K` and exit 1. This mode checks graph validity and the spectral score only. It accepts $r\ge 2$ for regression tests and limits input to 100 edges to keep the exact computation small. The mathematical question has no edge cap.

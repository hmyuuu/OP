# One step farther in square-lattice percolation

Does moving a target from $(0,n)$ to $(0,n+1)$ ever make an open connection from the origin **more** likely? The [proposal](proposal.md) asks for a proof covering every distance and bond density, or a single rigorous counterexample. [Campos and de Lima](https://arxiv.org/pdf/2601.00291#page=1) explicitly describe this question as open.

**Review status.** No resolution or duplicate surfaced in the 19 December 2026 searches. [Sources](sources.md) records the primary evidence and [the log](log.md) gives the search scope and near matches. The proposer identity and four consent boxes are left for the actual contributor. No submission or public upload was made.

## Reproduce the check

From this directory, use Python 3.9 or later with the standard library. All calculations are single-threaded. The exact output of the second command is saved in [verification_output.txt](verification_output.txt).

~~~sh
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 RAYON_NUM_THREADS=1
python3 -B -S verify_all.py --proposal
~~~

The [checker](verify_all.py) also runs by itself without arguments. The extra flag checks the adjacent proposal's title, heading order, displayed inequality, PDF links and unchecked consent boxes. Literature and uniqueness checks are documented separately. No network access is needed for the computation.

## What the computation certifies

For **distance 1 versus 2 only**, the full infinite-lattice probability satisfies

```math
\tau_p(1)>\tau_p(2)
\qquad\text{for }p\in(0,9/20]\cup[4/5,1).
```

This reproducible baseline makes no priority claim. It leaves the universal question open. In particular, a negative lower bound at $p=1/2$ gives no sign information.

### Bounding paths outside the box

Use the rectangle $`\{0,\ldots,6\}\times\{0,\ldots,10\}`$, with source $(3,4)$ and targets $(3,5)$ and $(3,6)$. It has $6\cdot11+7\cdot10=136$ undirected bonds. The distribution is invariant under translation. Restrict paths to this rectangle for a lower bound $L_1$. For an upper bound $U_2$, identify all perimeter vertices as a single vertex. A path that goes outside hits the perimeter both before leaving and after returning. The identification joins those visits for free. This proves

```math
\tau_p(1)-\tau_p(2)\ \ge\ L_1(p)-U_2(p).
```

Keep even the loops and parallel edges created by wiring. They represent distinct original bond trials. If $d_k$ is the number of $k$-open configurations connecting the nearer target in the free graph minus the count for the farther target in the wired graph, the lower bound is

```math
D(p)=\sum_{k=0}^{136}d_k p^k(1-p)^{136-k}.
```

The counts already include multiplicities.

### Exact enumeration and interval proof

Process bonds one by one, grouping partial configurations by the connectivity partition of vertices still needed. Keep both terminals once introduced. Each closed branch leaves connectivity unchanged, and each open branch merges the incident components and increments the open count. Vertices with no pending bond can be forgotten after recording their connections among retained vertices. Thus the final joined state counts exactly the successful configurations.

The checker packs the counts into digits in base $2^{137}$. Even all histories together number at most $2^{136}$, so the digits cannot carry. The sum over final states must encode $(1+z)^{136}$. A separate flood fill exhausts all $2^{17}$ configurations on a $3\times4$ grid to check both boundary conventions.

For $p=(a+bt)/(c(1+t))$, multiply $D(p)$ by the positive factor $`[c(1+t)]^{136}`$. Integer binomial expansion gives the polynomial

```math
\sum_{k=0}^{136}d_k(a+bt)^k\big((c-a)+(c-b)t\big)^{136-k}.
```

| $(a,b,c)$ | Range for $`0<t<\infty`$ | Strictly positive powers' indices | Other coefficients |
|---|---|---|---|
| $(0,9,20)$ | $(0,9/20)$ | $1$ through $136$ | All zero |
| $(4,5,5)$ | $(4/5,1)$ | $0$ through $130$ | All zero |

Both polynomials are strictly positive for $`t>0`$. The first leading coefficient covers $p=9/20$ by taking the limit after dividing by the positive factor. The second constant covers $p=4/5$ directly. The checker also evaluates those two rational inputs separately.

## Test one rational certificate

~~~sh
printf '%s\n' '{"n":1,"p":[9,20],"box":[7,11],"claim":"decrease"}' | python3 -B -S verify_all.py --point
~~~

Only the four displayed keys are allowed, once each. Use integers, with a reduced positive fraction below 1 and denominator at most one million. For the small demonstration checker, the width is 3, 5 or 7 and $1\le n\le h-4$ for height $h\le11$. For each distance $j$, the source is in the middle column at row $\lfloor(h-1-j)/2\rfloor$, and the target is $j$ rows above it. Translation permits the two enclosures to be centered independently.

A decrease requires $`L_n>U_{n+1}`$. An increase requires $`L_{n+1}>U_n`$ and would disprove the conjecture. A failed separation is inconclusive. Malformed or inconclusive inputs exit nonzero. These resource limits apply only to this checker. The problem allows any rigorous proof or counterexample.

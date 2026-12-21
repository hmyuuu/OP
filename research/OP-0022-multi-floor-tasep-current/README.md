# The limiting current of multi-floor TASEP

[Read the proposed issue](proposal.md) · [Source and duplicate checks](sources.md) · [Work log](log.md) · [Exact checks](verify_all.py) · [Captured output](verification_output.txt)

**Recommendation — ready to propose for human review.** The question asks whether two families of currents with a unit exit rate determine the current with both boundaries driven. It is precisely the flux clause of [Baryshnikov and Stolyar, Conjecture 10(i)](https://arxiv.org/pdf/2603.13610#page=21) for the model domain of §1.1, restricted to the unresolved multi-floor setting. The [published paper](https://link.springer.com/content/pdf/10.1007/s10955-026-03671-6.pdf#page=24) identifies a proof as future work.

On 21 December 2026, searches of the live Physics Commons data and open and closed GitHub issues found no duplicate. No publication or external submission was made. The draft leaves the human proposer's identity and consent open. There is no public materials or trajectory link.

## Reproduce offline

Use Python 3.9 or later in this directory. The script uses only the standard library, exact fractions and a single process. The largest linear system has 81 states.

~~~sh
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 RAYON_NUM_THREADS=1
python3 -I -B -S verify_all.py --proposal proposal.md
python3 -I -B -S verify_all.py --proposal proposal.md | cmp - verification_output.txt
~~~

The first command running Python prints the complete transcript. The comparison is silent on a byte-for-byte match. With no arguments the script checks a local proposal.md if present. A standalone copy also runs the mathematical checks without the Markdown file. Specifying the path makes the document check mandatory.

The checker solves the finite generator equations, independently sums flow from predecessor states for every configuration and verifies each bond current. It also checks the draft's field order and selected mathematical expressions. Each of the 14 lines marked EXPECTED FAIL records rejection of a deliberately defective input. An accepted defect, wrong rejection reason, failed positive case or invalid supplied draft gives a nonzero exit. The checker cannot determine the general large-system limit, check arbitrary proof submissions or establish novelty. Those require mathematical review and dated literature searches.

## A small exact benchmark

Set $N=c=2$ and $\alpha=\beta=1/3$. In row and column order $0,1,2$ the stationary masses for $`(q_1,q_2)`$ are

```math
\frac{1}{67}
\begin{pmatrix}
9&9&0\\
6&15&9\\
4&6&9
\end{pmatrix}.
```

To verify by hand, multiply all rates by three. In the same order the incoming and outgoing flows, each multiplied by 67, both equal

```math
\begin{pmatrix}
9&18&0\\
24&30&18\\
12&24&9
\end{pmatrix}.
```

For example, state $(1,1)$ receives weights $9$ from entry at $(0,1)$, $9$ from exit at $(1,2)$ and $3\cdot4$ from the bond at $(2,0)$. It loses $2\cdot15$ through its two boundary clocks. The zero at $(0,2)$ illustrates why the checker permits transient states.

In original time units the bond carries $(6+4+6)/67=16/67$. Entry and exit each carry $48/(3\cdot67)$. In the conjecture both floor choices pair $\phi(1/3,1)=2/9$ with the weakly larger $\phi(1/3,2)$, so both minima give $2/9$. The difference $10/603$ at two sites illustrates why a finite computation cannot by itself refute the limit.

## Other checks and their justification

- **Stationarity and current.** Every state can drain. With no arrivals, moving the rightmost particle to the right or removing it strictly decreases $`\sum_i (N+1-i)q_i`$. Each required transition has positive rate. There is a unique closed class containing the empty state. At stationarity the expected change of the number of particles in any prefix vanishes, equating entry and the current leaving that prefix.
- **Reference limit.** Compare chains of lengths $M$ and $M+1$, both empty, with unit exit and the same capacity. Share the entry and common bond clocks. Use the shorter chain's exit clock for the extra bond of the longer chain. The shorter configuration stays coordinatewise below the longer chain's first $M$ occupancies. At a common bond a jump by just one chain can break the order only at a tied site, where the strict jump rule forces the other chain to jump too if needed. At the last common site the shorter chain can always discharge when occupied. This order persists in stationarity. Thus $`J_M(r,1;k)=r\Pr(q_1<k)`$ is nonincreasing in $M$ and bounded below by zero. This proves existence of the reference limit. The argument uses the unit exit rate.
- **Particle–hole symmetry.** Under $`q'_i=c-q_{N+1-i}`$ a rightward move stays rightward and the two boundary rates exchange roles. The program checks the entire reflected stationary law at asymmetric rates.
- **Single floor.** For $c=1$, $\alpha=r$ and $\beta=1-r$, independent Bernoulli occupancies of density $r$ are stationary. Dividing the net inflow at a configuration by its mass gives $q_1-r$ at entry, $r-q_N$ at exit and $`\sum_i(q_{i+1}-q_i)`$ on the bonds. These sum to zero. The resulting $r(1-r)$ is an exact finite-chain test. Separately, the [single-floor reference formula](https://arxiv.org/pdf/2603.13610#page=5) reduces the proposed maximum for $c=1$ to $v(1-v)$ with $`v=\min\{\alpha,\beta,1/2\}`$.
- **Indexing.** Synthetic increasing tables check that the two capacities sum to $c+1$ and that an interior maximizing floor and either endpoint can be selected. These tables are algebra tests only.

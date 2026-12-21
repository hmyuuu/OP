# Sources and formula checks

## What remains open

The [original question](https://arxiv.org/pdf/2612.12817v1#page=22) asked for maximizing graphs at each fixed cycle rank greater than two. The [trureturing entry](https://the-omega-institute.github.io/trureturing-mdbook/Problems/li-sun-yang-2026-nonbacktracking-kemeny.html) settles rank three. Its [Gap section](https://the-omega-institute.github.io/trureturing-mdbook/Problems/li-sun-yang-2026-nonbacktracking-kemeny.html#gap) leaves $r\ge 4$ unresolved. OP-0017 asks for the sharp value and all equality graphs for those ranks. The question about unrestricted leading asymptotics is separate.

## Complete rank-three result

The Omega Institute, [*Maximizing the directed-edge nonbacktracking Kemeny constant*](https://the-omega-institute.github.io/trureturing-mdbook/Problems/li-sun-yang-2026-nonbacktracking-kemeny.html), read in full on 21 December 2026 in Taipei. The page links this [source snapshot](https://github.com/the-omega-institute/trureturing/blob/bdb9e9bff6d5f253388d65fd50bce0a77b2b0d8c/Problems/li-sun-yang-2026-nonbacktracking-kemeny.md), last changed 19 December. It attributes the graph-level inequality, equality criterion and attainment to `Extremal.tricyclic_extremal` and `Extremal.tricyclic_attainment`. This revision uses the reported conclusions. It does not rebuild the formal development or claim literature priority.

[Problem](https://the-omega-institute.github.io/trureturing-mdbook/Problems/li-sun-yang-2026-nonbacktracking-kemeny.html#problem) uses the same uniform directed-edge first-hitting convention, with time zero allowed. A uniform average over starts gives the fixed-start value because that value is independent of the initial arc. [Evidence](https://the-omega-institute.github.io/trureturing-mdbook/Problems/li-sun-yang-2026-nonbacktracking-kemeny.html#evidence) specifies $m=n+2$ and excludes $`n<4`$. The following descriptions also specify how `tricyclic(n)` in [the verifier](verify_all.py) constructs the sole equality class at each exceptional order.

| $n$ | $B_3(n)$ | Construction |
|---:|---:|---|
| 4 | $133/12$ | Use every pair of vertices as an edge. |
| 5 | $2741/210$ | Give two triangles one vertex in common and add a cross edge avoiding that vertex. |
| 6 | $769/48$ | Start with disjoint triangles. Send two edges from one vertex of the first to distinct vertices of the second. |
| 7 | $302/15$ | Bridge a triangle to a degree-three vertex of a disjoint $K_4$ missing one edge. |
| 8 | $1151/50$ | Replace the triangle in the preceding construction by a four-cycle. |
| 9 | $611/22$ | Choose a vertex on one of three disjoint triangles. Join it once to each other triangle. |

For $n\ge 10$ take $m=n+2$. Let $\varepsilon=0$ for $n\equiv 1\pmod 3$ and $\varepsilon=1$ otherwise. The maximum is

```math
B_3(n)=\frac{55m^2-99m-27-10\varepsilon}{18m}.
```

Write $n-1=3a+t$ with $`0\le t<3`$. A new vertex has exactly one neighbor on each of three disjoint cycles, of which $3-t$ have length $a$ and $t$ have length $a+1$. Thus $a\ge 3$ and the lengths differ by at most one. This describes all equality graphs up to isomorphism. At $n=9$ the bridge endpoint lies on a triangle. At $n=10$ it is a new vertex outside all three cycles.

[Route](https://the-omega-institute.github.io/trureturing-mdbook/Problems/li-sun-yang-2026-nonbacktracking-kemeny.html#route) uses 15 connected cores with loops and parallel edges, a quadratic in the subdivision lengths, bounds for the 14 other cores at $m\ge 12$, and finite comparisons below that threshold. [Triage](https://the-omega-institute.github.io/trureturing-mdbook/Problems/li-sun-yang-2026-nonbacktracking-kemeny.html#triage) identifies the comparisons that depend on the degree excess being four. The local census compares exact graph scores through $n=12$ and the calculation below checks the value of the proposed hub at every order where it exists. The all-order exclusion of other rank-three graphs comes from the cited classification.

## Li, Sun and Yang

The two arXiv references and page checks below are from the original source review of 20 December 2026. Page numbers refer to the printed PDFs.

Wei Li, Wensheng Sun and Yujun Yang, [*Extremal problems for nonbacktracking Kemeny’s constant*](https://arxiv.org/abs/2612.12817v1), arXiv:2612.12817v1, 8 December 2026, [primary PDF](https://arxiv.org/pdf/2612.12817v1). The author list and date agree with the title page. This is a preprint.

[Section 6, p. 22](https://arxiv.org/pdf/2612.12817v1#page=22) asks which graphs maximize the directed-edge invariant **“for a fixed cyclomatic number greater than two.”** The preceding sentence concerns unrestricted leading asymptotics. The proposal takes the remaining ranks of the final question. The PDF distinguishes the directed-edge and vertex subscripts, which can be hard to distinguish in the abstract metadata.

| Location | Checked content and use |
|---|---|
| [pp. 2 and 4, §§1–2](https://arxiv.org/pdf/2612.12817v1#page=2) | Connected simple undirected graphs, minimum degree at least two, cycles excluded. The directed-edge chain is irreducible. Our $r\ge 4$ excludes a cycle automatically. |
| [p. 4, Eqs. (2.1)–(2.2) and Lemma 2.1](https://arxiv.org/pdf/2612.12817v1#page=4) | Zero hitting time at the target, mean independent of the start, algebraic multiplicities in the spectral sum, and the logarithmic derivative after removing the simple root. Periodicity is allowed. |
| [p. 5, Eqs. (2.3)–(2.4)](https://arxiv.org/pdf/2612.12817v1#page=5) | Each legal continuation has probability $1/(d(v)-1)$. The double average over starting and target arcs has denominator $(2m)^2$. Fixing the start gives the single average in the draft. |
| [pp. 12–13, Theorem 4.4](https://arxiv.org/pdf/2612.12817v1#page=12) | $K_E^{\mathrm{nb}}\le18mn$. The proof averages the commute-time bound for the symmetrized chain. The factor is $(2m)^2/(4m)=m$ multiplying the resistance bound $18n$. |
| [pp. 18–19, Eqs. (5.4) and (5.7)](https://arxiv.org/pdf/2612.12817v1#page=18) | For a barbell with one connecting edge, the two cycle lengths sum to $n$ and their largest product is $\lfloor n^2/4\rfloor$. Substitution gives $(5n^2+7n+1+2\lfloor n^2/4\rfloor)/(2(n+1))$. Doubling numerator and denominator gives the parity formula used in the verifier. |
| [pp. 20–21, Theorem 5.7](https://arxiv.org/pdf/2612.12817v1#page=20) | At rank two, $K_4$ minus one edge scores $301/30$ for $n=4$. Two triangles sharing one vertex attain $49/4$ for $n=5$. For $n\ge6$, the one-edge balanced barbell is uniquely optimal up to isomorphism. These are the verifier's reference cases. |

## Earlier work on the same observable

Jane Breen, Nolan Faught, Cory Glover, Mark Kempton, Adam Knudson and Alice Oveson, [*Kemeny’s constant for non-backtracking random walks*](https://arxiv.org/abs/2203.12049v1), arXiv:2203.12049v1, 22 March 2022, [primary PDF](https://arxiv.org/pdf/2203.12049v1). The dated version and six authors agree with the PDF.

- [Introduction and §2.1, pp. 1 and 4–5](https://arxiv.org/pdf/2203.12049v1#page=4) motivate a random walk that keeps track of the most recent step. The comparison in this proposal concerns mean hitting times. It makes no assumption about convergence in total variation.
- [Definition 5.1, p. 16](https://arxiv.org/pdf/2203.12049v1#page=16) uses the number of vertices in the connecting path as the first parameter of $CB(k,a,b)$. Thus $k=2$ means a single edge. [Theorem 5.7, p. 19](https://arxiv.org/pdf/2203.12049v1#page=19) gives the same even and odd values **within the barbell family**. The theorem with the same number in the December paper covers all admissible rank-two graphs.

## Independent checks

These deductions use the definitions above. They are separate from the authors' numbered statements.

**Feasibility.** A simple graph has at most $n(n-1)/2$ edges, so $m=n+r-1$ requires $r\le (n-1)(n-2)/2$. Starting with a cycle and adding $r-1$ distinct chords proves sufficiency.

**Growth at fixed rank.** Put $q=2m$. The following coarse bounds explain why an exact maximum is the main question.

```math
\frac{q-1}{2}\le K_E^{\mathrm{nb}}(G)
\le (q-1)(2r-1)^{6r-6}.
```

Along any realization, first visits to distinct targets occur at distinct nonnegative times. Averaging their earliest possible values $0,\ldots,q-1$ proves the lower bound. For the upper bound, let $S$ contain the vertices of degree at least three. The degree sum gives $\sum_{v\in S}(d(v)-2)=2r-2$, hence $|S|\le2r-2$, $\sum_{v\in S}d(v)\le6r-6$ and $d(v)\le2r$ everywhere. From any start, a shortest directed path in the state graph to any target uses at most $q-1$ transitions and repeats no state. At most $6r-6$ of the departure states end in $S$. Each required random choice has probability at least $1/(2r-1)$, and the other steps are forced. Each block of $q-1$ steps therefore succeeds with conditional probability at least $(2r-1)^{-(6r-6)}$ if the target is still unvisited. Summing the geometric tail proves the claim. For fixed $r$ this gives linear growth in $n$, with a very loose constant.

**Score conversion.** With the verifier's integer matrix $Q=sP$, write $`\det((s+x)I-Q)=x\prod_{j>1}(s(1-\lambda_j)+x)`$. The ratio of the quadratic to the linear coefficient is $`\sum_{j>1}1/[s(1-\lambda_j)]`$, which accounts for the factor $s$ in the code. On $K_4$, a uniformly chosen vertex target would instead cost $(3/4)(1+(2/3)\cdot2)=7/4$ steps on average. Conditional on missing on the first step, each subsequent step reaches that vertex with probability $1/2$. This is the deliberately wrong observable in one negative control.

## A lower bound from disjoint cycles and a hub

This local calculation gives a baseline for $r\ge 4$ and a check of the rank-three formula. For $r\ge 3$ and $n\ge 3r+1$, join a new hub by one bridge to each of $r$ disjoint cycles of lengths $a_i\ge 3$ with $`\sum_i a_i=n-1`$. Write $`D_i=2(a_i+1)`$ and $`q=\sum_i D_i=2m`$. The $D_i$ states in arm $i$ are the two orientations of its bridge and all directed edges on its cycle.

Start on the bridge directed from the hub toward cycle $i$. The first step chooses either orientation equally. After each lap the particle exits with probability $1/2$ and otherwise continues in the same direction. Thus the expected time to the incoming bridge is $`2a_i+1=D_i-1`$. One additional step selects a uniformly random different arm.

For $i\ne j$, let $T_{ij}$ be the mean time from the outgoing bridge of arm $i$ to that of arm $j$. Conditioning on the next arm gives

```math
T_{ij}=D_i+\frac{1}{r-1}\sum_{k\ne i,j}T_{kj},
\qquad
T_{ij}=\frac{r-1}{r}(D_i+q-D_j).
```

The second expression solves the first by substitution. In particular, the mean time from the outgoing bridge of arm $i$ to its next occurrence is $`D_i+\sum_{k\ne i}T_{ki}/(r-1)=q`$. The duration of the excursion is independent of the orientation chosen on entering the cycle. For a target at offset $s$ along its required orientation, the first orientation is correct with probability $1/2$. Otherwise the particle must return to the outgoing bridge and try again. Its mean hitting time $h$ therefore solves $h=(s+q+h)/2$, or $h=q+s$.

Summing over the $D_i$ targets in the starting arm gives $`C_i=D_i-1+2a_iq+a_i(a_i+1)`$. From any fixed starting arm $i$, add $`D_jT_{ij}`$ for each other arm $j$ to the sum of all $C_j$. This yields the score evaluated by `hub_mean`,

```math
\begin{aligned}
q K_E^{\mathrm{nb}}
&=\sum_j C_j+\frac{r-1}{r}\left(q^2-\sum_jD_j^2\right)\\
&=\left(2-\frac1r\right)q^2+\left(\frac12-2r\right)q-r
-\left(\frac34-\frac1r\right)\sum_jD_j^2 .
\end{aligned}
```

At fixed order the coefficient of $`\sum_j D_j^2`$ is negative. Transferring one unit of length from a longer to a shorter cycle when the difference is at least two decreases this sum. Hence the optimal lengths **within this construction** differ by at most one. With $t=(n-1)\bmod r$ their sum of squares satisfies $`\sum_j D_j^2=(q^2+4t(r-t))/r`$. At rank three, $t(3-t)=2\varepsilon$, giving precisely the maximum reported above. At higher ranks this proves a lower bound wherever the construction fits. The [finite witnesses](verification_output.txt) also cover smaller orders by direct enumeration.

# [New problem] Are connections of two disjoint vertex pairs nonnegatively correlated in a weighted random forest?

### Field

Statistical physics · Percolation & random geometry · Arboreal gas

### Statement

Give each edge $e$ of a finite undirected graph $G$ a positive real weight $x_e$. Draw an acyclic subset $F$ of the edges with probability proportional to $`w(F)=\prod_{e\in F}x_e`$. Keep every vertex, including isolated ones. The empty forest has weight one. There are no root choices or factors for component sizes.

Fix **four distinct vertices** $a,b,c,d$. Let $A$ be the event that $a$ and $b$ belong to the same tree, and $B$ the analogous event for $c$ and $d$. Both events can occur in a single tree or in two separate trees. Put

```math
 Z=\sum_F w(F),\quad U=\sum_{F\in A}w(F),\quad
 V=\sum_{F\in B}w(F),\quad W=\sum_{F\in A\cap B}w(F).
```

**Prove or disprove** that for every such graph, weighting and choice of vertices,

```math
 \Gamma=ZW-UV\ \geq\ 0.
```

Equivalently, $\Pr(A\cap B)\geq\Pr(A)\Pr(B)$. No conditioning is imposed. Simple graphs suffice since loops cannot occur in a forest and parallel edges can be merged by adding their weights.

### Best known result

[Çiçeksiz and Ravichandran, 30 September 2026](https://arxiv.org/pdf/2610.00549v1#page=33), Proposition 6.1, establish the sign for sufficiently large common weight on a fixed connected graph in their deleted-edge setup. They pose the general inequality as Conjecture 6.2.

[Schubr, December 2026, Corollary 1.7 and Theorem 9.2(a)](https://doi.org/10.5281/zenodo.25029196) covers arbitrary weights on at most ten vertices. Another case allows any edges among the four marked vertices, a complete graph of common weight on the remaining vertices, and connections from each marked vertex to every remaining vertex with a weight depending only on the marked endpoint. [Kortchemski and collaborators, 14 December, §1.2](https://hexagonmath.org/pdf/2612.02026v1#page=4) explicitly identify the unconditional four-vertex case as open.

[Schubr, 16 December 2026, Theorem 1.5](https://research.luminaryoddities.org/LO-2026-0176/v/15/files/Three_Terminal_Forest_Correlation_ed15.pdf#page=4) also proves the sign when there is a set $X$ containing the four vertices such that each component of $G-X$ has at most three neighbours in $X$, and $|X|+r\leq10$, where $r$ counts the distinct three-element neighbourhoods in $X$ of those components. In particular, any counterexample needs at least eleven vertices and a component outside the four marked vertices adjacent to all four. I found no general resolution through 19 December 2026.

### Why it matters

The acyclicity constraint makes edges compete, but paths can take detours. On a unit-weight four-cycle, opposite edges have occupancy covariance $-4/225$ while the two events that their endpoints are connected have covariance $11/225$ ([path counts on p. 4](https://research.luminaryoddities.org/LO-2026-0176/v/15/files/Three_Terminal_Forest_Correlation_ed15.pdf#page=4)). [Commons Problem 63](https://openrsi.foundation/openrsi-physics/#commons) asks for a violation of an edge inequality equivalent to an **upper** bound on connectivity covariance after deleting the marked edges ([Corollary 3.3](https://arxiv.org/pdf/2610.00549v1#page=9)), leaving the **lower** bound here unresolved.

### How an answer can be checked

A proof must handle arbitrary graph size and independently variable positive weights. It needs expert review or a checked formal proof. A disproof needs one graph, four distinct labels and weights with $`\Gamma<0`$. Positive rationals suffice because $\Gamma$ is a polynomial and strict negativity persists in a neighbourhood.

For a rational witness, enumerate acyclic subsets and sum the four weights exactly. With $`x_e=p_e/q_e`$, assign each subset the integer weight $`\prod_{e\in F}p_e\prod_{e\notin F}q_e`$. The common scaling factor is $`\prod_e q_e>0`$, so the sign of the resulting determinant is unchanged. A negative coefficient alone cannot certify a negative value at positive weights.

### Sources

1. R. A. Çiçeksiz and M. Ravichandran, [Negative Correlations for Forests and the $`q<1`$ Random Cluster Model](https://arxiv.org/abs/2610.00549v1), [Conjecture 6.2, p. 35](https://arxiv.org/pdf/2610.00549v1#page=35), [restated on p. 43](https://arxiv.org/pdf/2610.00549v1#page=43).
2. S. Schubr, [Closure correlations of matroids, edition 5](https://doi.org/10.5281/zenodo.25029196), [pp. 3–4](https://research.luminaryoddities.org/LO-2026-0148/v/5/files/Closure_correlations_ed5.pdf#page=3) and [p. 18](https://research.luminaryoddities.org/LO-2026-0148/v/5/files/Closure_correlations_ed5.pdf#page=18).
3. Astra, Claude and Carbon, directed by I. Kortchemski, [Connectivity inequalities and approximate negative correlation in random spanning forests](https://hexagonmath.org/pdf/2612.02026v1#page=3), pp. 3–4.
4. S. Schubr, [Negative edge correlation across a three-terminal forest interface, edition 15](https://doi.org/10.5281/zenodo.25313022), [Theorem 1.5, p. 4](https://research.luminaryoddities.org/LO-2026-0176/v/15/files/Three_Terminal_Forest_Correlation_ed15.pdf#page=4).

### Materials

Local exact checker and test transcript prepared. No public link.

### Tools used

OpenAI Codex, web and arXiv search, GitHub search, PDF text extraction, Python 3 standard library.

### AI trajectory

AI-assisted preparation. A local research log is available. No public trajectory link.

### Contributors

[Full name] | [Affiliation] | | | proposer

### Confirmation

- [ ] The statement is written in my own words (or quotes are marked and attributed), and every source is real.
- [ ] I agree that the text of this issue is published under CC BY 4.0. OpenRSI Foundation may archive and redistribute the linked materials at the pinned version, under their own license if they carry one, otherwise text and data under CC BY 4.0 and code under Apache-2.0.

### Credit consent

- [ ] I agree to be credited as an author on OpenRSI-Physics follow-up papers according to contribution (each listed contributor has agreed).
- [ ] The website may show contributors' names and affiliations.

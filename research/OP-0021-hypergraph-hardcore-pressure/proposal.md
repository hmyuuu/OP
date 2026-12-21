[New problem] Does the same regular hypergraph maximize hard-core pressure at every fugacity?

### Field

Statistical mechanics — lattice gases, spin models and exact bounds

### Statement

Fix integers $r\ge 2$ and $d\ge 1$. Let $G=(V,E)$ be any finite simple hypergraph on $`n>0`$ sites. Each edge is a distinct set of $r$ sites and every site belongs to exactly $d$ edges. A site can hold at most one particle. A set $I\subseteq V$ of occupied sites is allowed if no edge is fully occupied. In particular, two particles may share an edge when $`r>2`$.

At real fugacity $\lambda\ge 0$ define the partition function and dimensionless pressure per site by

```math
Z_G(\lambda)=\sum_{I\ \mathrm{allowed}}\lambda^{|I|},
\qquad p_G(\lambda)=\frac{1}{n}\log Z_G(\lambda).
```

The empty configuration contributes one. Construct $H_{r,d}$ from $d$ marked sites and $d$ disjoint blocks of $r-1$ other sites each. Pair each marked site with every block to make the $d^2$ edges. If all marked sites are empty, every block is unrestricted. Otherwise each block must have at least one empty site. Thus

```math
Z_{H_{r,d}}(\lambda)=(1+\lambda)^{(r-1)d}
+\big((1+\lambda)^d-1\big)\big((1+\lambda)^{r-1}-\lambda^{r-1}\big)^d.
```

**Prove or disprove** the following sharp bound for every such $G$ and every $\lambda\ge 0$.

```math
p_G(\lambda)\le \frac{1}{rd}\log Z_{H_{r,d}}(\lambda).
```

There is no divisibility assumption on $n$. Disjoint copies of $H_{r,d}$ attain equality whenever $rd$ divides $n$. This is Conjecture 1.2(ii) of [1].

### Best known result

At $\lambda=1$, Chang, Fang, Gao and Yang [2, Theorem 1.2, 11 November 2026] prove the exact bound for all $r,d$ and characterize equality. This counts configurations with equal weight. At $\lambda=0$ both pressures vanish, and for $d=1$ the edges are disjoint.

For ordinary graphs ($r=2$), Davies, Jenssen, Perkins and Roberts [3, Theorem 1, 2017] prove a stronger occupancy inequality that implies the pressure bound at every positive fugacity. For $r\ge3$, Sarantis, Tetali and Zheng [1, 15 September 2026] give two relevant results.

- When $d=2$ and either $r$ is odd or $r=4$, they state after Theorem 1.9 that their proofs extend to all fugacities. They present the proofs at unit fugacity.
- For fixed $r\ge3$, merge sites incident to exactly the same edges. If the maximum number of edges containing any pair of distinct sites after merging is $o(d)$ as $d\to\infty$, Theorem 1.5 gives the proposed upper bound with an additive $o(1)$ error, uniformly on every fixed bounded fugacity interval.

### Why it matters

The bound would identify an interaction pattern that maximizes pressure at every chemical potential. The analogous claim for mean particle density fails for every $r\ge3$ [1, Proposition 1.3], so the successful graph argument of [3] cannot carry over directly.

### How an answer can be checked

A proof must cover arbitrary overlaps of edges and the full fugacity range. Expert review is needed for the universal argument.

For a disproof, submit $n,r,d$, the complete edge list and a positive rational $\lambda=a/b$. A strict violation at any real fugacity persists on an interval by continuity, so a rational witness suffices. Verify edge sizes, distinctness and degrees. For each hypergraph $F$ on $N$ sites, compute the integer $`W_F=b^N Z_F(a/b)`$ by summing $a^{|I|}b^{N-|I|}$ over allowed configurations or by a certified exact recurrence. Accept precisely when

```math
W_G^{rd}>W_{H_{r,d}}^{n}.
```

The powers cancel the denominators. A larger mean occupancy alone cannot certify a violation.

### Sources

1. M. Sarantis, P. Tetali and Z. Zheng, [On Counting Independent Sets in Regular Hypergraphs](https://arxiv.org/abs/2609.17468), 15 September 2026. [PDF, pp. 2–5](https://arxiv.org/pdf/2609.17468#page=2). Conjecture 1.2(ii) and the discussion following Proposition 1.3 explicitly leave the weighted question open.
2. A. Chang, L. Fang, G. Gao and C. Yang, [Independent sets in regular uniform hypergraphs](https://arxiv.org/abs/2611.15486), 11 November 2026. [PDF, pp. 1–2](https://arxiv.org/pdf/2611.15486#page=1). Equation (1) and Theorem 1.2 settle the unit-fugacity case.
3. E. Davies, M. Jenssen, W. Perkins and B. Roberts, [Independent sets, matchings, and occupancy fractions](https://doi.org/10.1112/jlms.12056), Journal of the London Mathematical Society (2017). [PDF, p. 2](https://arxiv.org/pdf/1508.04675#page=2). Theorem 1 and the integration argument immediately below it.

### Materials

Local review package only. No public materials link.

### Tools used

OpenAI Codex, web and literature search, GitHub read tools, curl and Python 3 standard library.

### AI trajectory

The local package includes a [redacted search and verification record](log.md).

### Contributors

`<Full name> | <Affiliation> | <Optional profile> | <Optional GitHub handle> | proposer`

### Confirmation

- [ ] The statement is written in my own words (or quotes are marked and attributed), and every source is real.
- [ ] I agree that the text of this issue is published under CC BY 4.0. OpenRSI Foundation may archive and redistribute the linked materials at the pinned version, under their own license if they carry one, otherwise text and data under CC BY 4.0 and code under Apache-2.0.

### Credit consent

- [ ] I agree to be credited as an author on OpenRSI-Physics follow-up papers according to contribution (each listed contributor has agreed).
- [ ] The website may show contributors' names and affiliations.

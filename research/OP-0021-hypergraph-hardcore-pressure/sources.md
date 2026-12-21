# Evidence for the weighted pressure question

Checked 21 December 2026. I opened the primary PDFs and matched their title pages to the arXiv records. Page references below use the PDF page numbers. The first three entries correspond to the numbered sources in the draft. The fourth supplies historical context and a check on a restricted class.

## 1. Source of the open problem

Michail Sarantis, Prasad Tetali and Zeyu Zheng, [On Counting Independent Sets in Regular Hypergraphs](https://arxiv.org/abs/2609.17468), arXiv:2609.17468v1, 15 September 2026. [Primary PDF](https://arxiv.org/pdf/2609.17468).

| Location | What was checked |
|---|---|
| [pp. 1–2](https://arxiv.org/pdf/2609.17468#page=1) | Finite simple hypergraphs, regularity, uniformity and weak independence. The reference construction has $rd$ sites. The sum defining $Z_G$ weights configurations by particle count. |
| [pp. 2–3](https://arxiv.org/pdf/2609.17468#page=2) | Conjecture 1.2(ii) compares normalized log partition functions for every $\lambda\ge0$. There is no requirement that $rd$ divide $n$. Part (i) compares occupancies. Part (iii) only counts independent sets. |
| [p. 3](https://arxiv.org/pdf/2609.17468#page=3) | Proposition 1.3 refutes (i). In the paragraph discussing (ii), the authors write “We still believe it to be true.” The next unnumbered display gives the full reference polynomial. Equation (3) specializes it to unit fugacity and discusses asymptotics. |
| [p. 4](https://arxiv.org/pdf/2609.17468#page=4) | Theorem 1.5 fixes $r\ge3$ and $`L>0`$. After contracting each class of sites with identical incident edges, the maximum pair codegree must be $o(d)$. The additive error is $o(1)$ uniformly on $[0,L]$ as $d\to\infty$. |
| [p. 5](https://arxiv.org/pdf/2609.17468#page=5) | Theorems 1.8 and 1.9 treat degree two for odd $r\ge3$ and $r=4$, respectively. The following paragraph states that the proofs extend to arbitrary fugacity and records the choice to present $\lambda=1$. Conjecture 1.7, concerning individual coefficients at divisible sizes, is a separate statement. |
| [p. 23](https://arxiv.org/pdf/2609.17468#page=23) | Appendix A, equation (16), gives the partition function with a perfect matching deleted. The numerical example below is an independent finite check of that construction. |

The pressure in the draft uses a natural logarithm. Changing to another fixed base greater than one rescales both sides by the same positive constant.

## 2. What was resolved in November

An Chang, Lusheng Fang, Guorong Gao and Caihong Yang, [Independent sets in regular uniform hypergraphs](https://arxiv.org/abs/2611.15486), arXiv:2611.15486v1, 11 November 2026. [Primary PDF](https://arxiv.org/pdf/2611.15486).

[Equation (1), p. 1](https://arxiv.org/pdf/2611.15486#page=1), defines the unweighted reference count

```math
B_{r,d}=2^{(r-1)d}+(2^d-1)(2^{r-1}-1)^d.
```

[Theorem 1.2, p. 2](https://arxiv.org/pdf/2611.15486#page=2), bounds the number of independent sets by $B_{r,d}^{n/(rd)}$ for $r\ge2,d\ge1$, with equality precisely for disjoint copies of the reference. This is exactly the specialization $Z_G(1)$. The occupancy integral on [pp. 3–4](https://arxiv.org/pdf/2611.15486#page=3) ends at one. The appearance of variable activity in that argument does not give the claimed comparison at every endpoint. Both 2026 results are cited as preprints.

## 3. Published graph result

Ewan Davies, Matthew Jenssen, Will Perkins and Barnaby Roberts, [Independent sets, matchings, and occupancy fractions](https://doi.org/10.1112/jlms.12056), Journal of the London Mathematical Society 96 (2017), 47–66. The [publisher record](https://londmathsoc.onlinelibrary.wiley.com/doi/10.1112/jlms.12056) gives 26 June 2017 as first publication. The [arXiv record](https://arxiv.org/abs/1508.04675) identifies the [PDF](https://arxiv.org/pdf/1508.04675) as v4, 31 October 2019.

For $r=2$, each block is a singleton and the reference is $K_{d,d}$. [Theorem 1 and the following paragraph, p. 2](https://arxiv.org/pdf/1508.04675#page=2), compare mean occupation per site at all positive activities. Direct differentiation gives $`\lambda p'_G(\lambda)=\sum_I |I|\lambda^{|I|}/(nZ_G(\lambda))`$. Dividing the occupancy inequality by $\lambda$ and integrating from zero, where both pressures vanish, gives the pressure inequality. This implication only goes one way.

## 4. Historical comparison and a restricted check

Jozsef Balogh, Béla Bollobás and Bhargav Narayanan, [Counting independent sets in regular hypergraphs](https://arxiv.org/abs/2002.09995), arXiv:2002.09995v1, 23 February 2020. The [primary PDF, pp. 1–2](https://arxiv.org/pdf/2002.09995#page=1), gives the underlying construction, the unweighted Conjecture 1.1 and the quasi-bipartite class in Theorem 2.1.

Here is a direct check of the weighted inequality on that restricted class. It explains why an unrestricted proof still has work to do. Split the sites into $A,B$ so each edge meets $A$ once and the $d$ edges through any $u\in A$ are disjoint off $u$. Counting incidences gives $|A|=n/r$. Give sites in $B$ independent occupation probability $q=\lambda/(1+\lambda)$. Let $F_u$ equal $1+\lambda$ if occupying $u$ is legal and 1 otherwise. Summing first over $A$ gives

```math
Z_G=(1+\lambda)^{|B|}\mathbb E\prod_{u\in A}F_u.
```

Each $B$ variable appears in at most $d$ factors. Integrate one such variable at a time, applying Hölder with exponent $d$ to those factors and padding with ones. Every affected factor becomes its conditional $L^d$ norm. Repeating leaves $`\mathbb E\prod_u F_u\le\prod_u(\mathbb E F_u^d)^{1/d}`$. The disjointness through each $u$ gives

```math
\mathbb E F_u^d=1+\big((1+\lambda)^d-1\big)(1-q^{r-1})^d.
```

Substitution yields $`Z_G\le Z_{H_{r,d}}^{n/(rd)}`$. General regular hypergraphs need not have such a split. This derivation is a check in this package, separate from the unit-weight theorem in the paper.

## Independent normalization and diagnostic checks

Let $s=r-1$. If all marked sites are empty the blocks contribute $(1+\lambda)^{sd}$. Otherwise the marked sites contribute $(1+\lambda)^d-1$ and each block contributes $(1+\lambda)^s-\lambda^s$. For $\lambda=a/b$, multiplying by $b^{rd}$ gives the integer

```math
W_H=b^d(a+b)^{sd}+\big((a+b)^d-b^d\big)\big((a+b)^s-a^s\big)^d.
```

For $G$ on $n$ sites, $`W_G=b^n Z_G(a/b)`$. Exponentiating the pressure comparison and clearing $b^{nrd}$ gives $`W_G^{rd}\le W_H^n`$. This remains valid when $rd$ does not divide $n$.

In the matching-deletion construction start at $H_{3,10}$ and remove edge $i$ joining marked site $i$ to block $i$ for each $i$. The degree falls to nine. Relative to the original system, the extra configurations have exactly one occupied marked site and its own block full. Their weight is $10\lambda^3(1+2\lambda)^9$, in agreement with [equation (16)](https://arxiv.org/pdf/2609.17468#page=23). At unit fugacity the count becomes $`61\,652\,533`$. The correct reference $H_{3,9}$ has $`10\,320\,157`$ configurations. The [exact run](verification_output.txt) verifies

```math
\frac{71\,730\,229}{184\,957\,599}>\frac{12\,006\,334}{30\,960\,471},
\qquad
61\,652\,533^{27}<10\,320\,157^{30}.
```

The first comparison concerns mean particle density. The second shows the pressure is strictly lower in the modified system.

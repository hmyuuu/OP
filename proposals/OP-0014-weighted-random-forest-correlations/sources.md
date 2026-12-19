# Sources and mathematical checks

The question is [Conjecture 6.2, page 35](https://arxiv.org/pdf/2610.00549v1#page=35). Every paper below was opened as a PDF. Page numbers refer to the numbered pages of the specified editions. The audit checks the statements, assumptions and their use in the draft. The finite checks are independent of the authors’ programs.

## 1. The question and the observable

Recep Altar Çiçeksiz and Mohan Ravichandran, [Negative Correlations for Forests and the $`q<1`$ Random Cluster Model](https://arxiv.org/abs/2610.00549v1), [arXiv:2610.00549v1, PDF](https://arxiv.org/pdf/2610.00549v1), 30 September 2026, 45 pages. The arXiv record uses the plural “Correlations”. The title page uses the singular “Correlation”. The identifier, authors, date and contents match.

- **Pages 2–3 and 8.** Every acyclic subset contributes the product of its edge weights once. There is no factor for choosing roots. With connectivity events $A,B$ and weighted sums $Z,U,V,W$ as defined in the draft, the covariance is $W/Z-(U/Z)(V/Z)=(ZW-UV)/Z^2$. The empty forest gives $Z\geq1$.
- **[Pages 35](https://arxiv.org/pdf/2610.00549v1#page=35) and [43](https://arxiv.org/pdf/2610.00549v1#page=43).** Conjecture 6.2 asks for a weak inequality for four distinct vertices with positive fugacity at each edge. The probabilities are unconditional. The next conjecture concerns a different measure. Coefficientwise positivity is listed separately as a strengthening. The draft makes neither addition.
- **[Pages 33–34, Proposition 6.1](https://arxiv.org/pdf/2610.00549v1#page=33).** In the authors’ notation $H=G-e-f$ must be connected and the fugacity is common. With $e=ab$ and $f=cd$, the coefficient of $1/\lambda$ in the covariance on $H$ is the number of spanning two-component forests of $H$ separating both pairs divided by its spanning-tree count. To see the leading term, complement both events. A spanning tree contributes to neither disconnection. Each separate disconnection has probability $O(1/\lambda)$, so the product contributes only at order $1/\lambda^2$. If the two-forest count vanishes, the paper gives an independence argument using separate cycle components. This bound allows the large-weight threshold to depend on the graph.
- **[Page 35, Example 6.4](https://arxiv.org/pdf/2610.00549v1#page=35).** In $K_4$ delete $12$ and $34$. For the remaining weights $x,y,z,t$ on $13,14,23,24$ respectively, the printed numerator is

```math
  yz(x+t)(1+y)(1+z)+xt(y+z)(1+x)(1+t)+xyzt(4+x+y+z+t).
```

  At unit weights it gives $24$. Each weighted sum is multiaffine, so each variable has degree at most two in the determinant. The verifier checks the identity on $`\{1,2,3\}^4`$ by two enumerators. Repeated univariate interpolation proves equality of the polynomials for this graph. At the same nodes it adds unit-weight edges $12,34$, checks the joint-bridge sum $xt+yz$ and verifies that the negative of the edge-occupation numerator is the printed Rayleigh difference $xt(1+x)(1+t)+yz(1+y)(1+z)-2xyzt$.

## 2. Difference from the existing edge problem

[Commons Problem 63](https://openrsi.foundation/openrsi-physics/#commons) seeks a positive covariance of **edge occupation**. [Corollary 3.3 and the discussion on pages 9–10](https://arxiv.org/pdf/2610.00549v1#page=9) explain the distinction algebraically.

Take the forest sample on $H$ and add two fresh labelled edges $e=ab,f=cd$ to the host. Write $`p_e,p_f`$ for the probabilities that the respective edges can be added individually without a cycle. Let $p_{ef}$ be the probability both can be added together, and let $J$ be the event that each is admissible individually but both together form a cycle. In terms of the two path events,

```math
p_e=1-\Pr(A),\qquad p_f=1-\Pr(B),\qquad
p_{ef}=\Pr(A^c\cap B^c)-\Pr(J).
```

Splitting the augmented partition sum according to the two new edge indicators gives $`Z_H(1+x_ep_e+x_fp_f+x_ex_fp_{ef})`$. Thus the edge covariance has the sign of

```math
p_{ef}-p_ep_f=\mathrm{Cov}_H(\mathbf1_A,\mathbf1_B)-\Pr_H(J).
```

An edge counterexample requires exceeding the **upper** bound $\Pr_H(J)$. A counterexample to Conjecture 6.2 requires falling **below zero**. These tests separate even on a single four-cycle. Of its 15 unweighted forests, seven contain either specified edge individually and three contain both opposite edges. Connectivity between the endpoints of the same two edges occurs individually in eight and jointly in five. Hence $15\cdot3-7^2=-4$ for the edge indicators and $15\cdot5-8^2=11$ for paths. This uses a different pairing from Example 6.4.

## 3. Later primary sources

**Scott Schubr, [Closure correlations of matroids, edition 5](https://doi.org/10.5281/zenodo.25029196).** [Archive record](https://research.luminaryoddities.org/LO-2026-0148/v/5) dated 9 December 2026. The [32-page PDF](https://research.luminaryoddities.org/LO-2026-0148/v/5/files/Closure_correlations_ed5.pdf) is dated 10 December.

- [Theorem 1.5, Theorem 1.6(i) and Corollary 1.7, pp. 3–4](https://research.luminaryoddities.org/LO-2026-0148/v/5/files/Closure_correlations_ed5.pdf#page=3), with the [graphic reduction on p. 15](https://research.luminaryoddities.org/LO-2026-0148/v/5/files/Closure_correlations_ed5.pdf#page=15). Adding two marked edges and testing whether the forest spans their endpoints gives exactly the two path events. The bound is ten **vertices**, with nonnegative finite edge weights. The complete graph result at equal positive weight is strict. The paper’s abstract identifies the negative examples for general matroids as nongraphic.
- [Definition 9.1 and Theorem 9.2(a), p. 18](https://research.luminaryoddities.org/LO-2026-0148/v/5/files/Closure_correlations_ed5.pdf#page=18). The unmarked vertices form a clique of common weight $`\lambda>0`$. Each marked vertex $h$ joins all unmarked ones with its own common weight $s_h\geq0$, with $`\sum_hs_h>0`$. The graph among the four marked vertices is arbitrary. If every scale is zero, the marked component calculation reduces to at most four vertices by factorization. The draft uses the positive case.
- [Section 9.8, p. 24](https://research.luminaryoddities.org/LO-2026-0148/v/5/files/Closure_correlations_ed5.pdf#page=24) prints $`\Gamma_{K_4}=8\lambda^3+30\lambda^4+32\lambda^5`$. A forest on four vertices has degree at most three in the common weight, so seven exact nodes check the full determinant polynomial. The large computer-assisted classification in this paper was not independently rerun.

**Astra, Claude and Carbon, directed by Igor Kortchemski, [Connectivity inequalities and approximate negative correlation in random spanning forests](https://hexagonmath.org/2612.02026v1)**, Hexagon, 14 December 2026. The identifier belongs to Hexagon. [Direct PDF, 18 pages](https://hexagonmath.org/pdf/2612.02026v1).

- [Theorems 1.1 and 1.3, p. 2](https://hexagonmath.org/pdf/2612.02026v1#page=2) treat shared endpoints and three-terminal partition weights. The latter gives $`DT\geq X_{ab}X_{ac}+X_{ab}X_{bc}+X_{ac}X_{bc}`$, where $D,T$ count weighted configurations with three separate terminals or all together, and each $X$ counts just the specified pair together. Dividing by $D^2$ gives the nonnegative defect used in the next paper.
- [Theorem 1.5 and §1.2, pp. 3–4](https://hexagonmath.org/pdf/2612.02026v1#page=3) give the reverse sign **conditional on no connection across the two pairs**. The next paragraph explicitly identifies the unconditional problem and states “The general case remains open.” The draft retains that distinction.

**Scott Schubr, [Negative edge correlation across a three-terminal forest interface, edition 15](https://doi.org/10.5281/zenodo.25313022)**, [publisher record](https://research.luminaryoddities.org/LO-2026-0176/v/15), 16 December 2026. [Direct PDF, 38 pages](https://research.luminaryoddities.org/LO-2026-0176/v/15/files/Three_Terminal_Forest_Correlation_ed15.pdf).

- [Equation (1), p. 3, and example on p. 4](https://research.luminaryoddities.org/LO-2026-0176/v/15/files/Three_Terminal_Forest_Correlation_ed15.pdf#page=3) use the same $ZW-UV$ and the counts $15,8,8,5$ for opposite sides of a cycle.
- [Theorem 1.5(i)–(ii), p. 4](https://research.luminaryoddities.org/LO-2026-0176/v/15/files/Three_Terminal_Forest_Correlation_ed15.pdf#page=4) and [§21.4, pp. 31–32](https://research.luminaryoddities.org/LO-2026-0176/v/15/files/Three_Terminal_Forest_Correlation_ed15.pdf#page=31). For a set $X$ containing the four terminals, the neighbourhood of each component of $G-X$ in $X$ must have size at most three. Only **distinct** neighbourhoods of size three count toward $r$. The reduction replaces all pieces on each triple by a triangle and at most one extra vertex. The four sums scale by a common positive factor. The bound $|X|+r\leq10$ permits the preceding ten-vertex result. Taking just the terminals gives $r\leq4$ whenever every component misses at least one terminal. Thus a counterexample must have a component seeing all four. These necessary conditions do not establish sufficiency.

## File identification

SHA-256 values of the directly opened PDFs, in the order of the four sources in the proposal. The two Luminary values match their publisher manifests.

| Version | SHA-256 |
|---|---|
| arXiv v1 | d386422984fd71f416a0aedffce6ba04d251a84eaa96d7c1078572031ceef60c |
| Closure correlations, ed. 5 | a2c6514a495a99e1c46013e1da820a8ba575bd5911c166b595b464c94782fec0 |
| Hexagon v1 | dd5d320869c2e7417541622efbdf81c8302b10fb907096ac066ac9bfc9eb3c14 |
| Three-terminal interface, ed. 15 | 0f705ecc881b99113ac127f6832b7d6e3164fd718adeb18ca7b418f2051a8570 |

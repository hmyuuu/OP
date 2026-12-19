# Evidence for the axial connectivity question

All three arXiv records and primary PDFs were opened directly on 19 December 2026. All page numbers and equation labels below refer to the PDFs. Each record listed only v1 at the check. The two journal references were checked against the publisher pages as well.

## 1. Explicit open status in 2026

Alberto M. Campos and Bernardo N. B. de Lima, *The probability of connection between two vertices cannot be monotone with the distance for Bernoulli Percolation on transitive graphs*. [arXiv:2601.00291](https://arxiv.org/abs/2601.00291), 1 January 2026. [Primary PDF, p. 1](https://arxiv.org/pdf/2601.00291#page=1).

The abstract calls it “an open question” whether the probability of connection from the origin to $(0,n)$ on the square lattice is monotone in $n$. This explicit example supplies the question. Its history predates the 2026 paper.

[Page 2](https://arxiv.org/pdf/2601.00291#page=2) gives the direction of the inequality and distinguishes the settings. The general graph-distance ordering compares arbitrary vertices. Theorem 1 allows the transitive graph to depend on the parameters. Theorem 2 uses a continuous obstruction model with a target at a fraction of a bond length. Neither gives a reversal between consecutive integer targets on the same square-lattice axis. No result about arbitrary pairs ordered just by distance is needed here.

## 2. Published baseline

Bernardo N. B. de Lima, Aldo Procacci and Rémy Sanchis, *A Remark on Monotonicity in Bernoulli Bond Percolation*. [Journal of Statistical Physics 160, 1244–1248](https://doi.org/10.1007/s10955-015-1284-z), [published 23 May 2015](https://link.springer.com/article/10.1007/s10955-015-1284-z). [arXiv:1504.06549](https://arxiv.org/abs/1504.06549), submitted 24 April 2015. The arXiv submission history and publisher dates are used because the PDF also carries a later typesetting date.

- [Section 1, p. 1](https://arxiv.org/pdf/1504.06549#page=1) defines the ordinary independent nearest-neighbor bond model for $d\ge2$. Its first-coordinate axis is carried to the vertical axis by a lattice rotation. The full function includes infinite clusters. The truncated function additionally requires that the source cluster be finite.
- [Theorem 1, p. 2](https://arxiv.org/pdf/1504.06549#page=2) states in part (i) that for some dimension-dependent $`p'>0`$, the full function decreases strictly at every positive integer distance for $`0<p<p'`$. Part (ii) concerns the truncated function for $p$ sufficiently close to 1. The strict statements here exclude the degenerate endpoints. In particular the truncated comparison cannot by itself order the full probabilities, since the probability that both points are in an infinite cluster can depend on distance.
- [Lemma 1 and the ratio calculation, p. 3](https://arxiv.org/pdf/1504.06549#page=3) give the fixed- $p$ subcritical comparison. For $`0<p<p_c`$, the two-dimensional expression has the form $C(p)n^{-1/2}\exp(-n/\xi(p))(1+O(n^{-1}))$ with positive finite correlation length $\xi(p)$. Dividing the term at $n+1$ by the term at $n$ gives a limit of $`\exp(-1/\xi(p))<1`$. This argument controls sufficiently large $n$ at each such $p$. The small- $p$, all- $n$ statement above is attributed separately to Theorem 1(i).

The dimension signs in the statement and lemmas were checked on rendered pages. A plain-text extraction had lost the equality bar in one of them.

## 3. Direction and scope of the stronger conjecture

Philipp König and Thomas Richthammer, *Monotonicity properties for Bernoulli percolation on layered graphs — A Markov chain approach*. [Stochastic Processes and their Applications 181, 104549](https://doi.org/10.1016/j.spa.2024.104549), [March 2025](https://www.sciencedirect.com/science/article/pii/S0304414924002576). [arXiv:2207.13173](https://arxiv.org/abs/2207.13173), submitted 26 July 2022.

[Conjecture 1, Eq. (1.1), p. 2](https://arxiv.org/pdf/2207.13173#page=2) orders the three vertices componentwise. Substituting $d=2$, $o=(0,0)$, $u=(0,n)$ and $v=(0,n+1)$ gives precisely the proposed weak inequality. The [abstract, p. 1](https://arxiv.org/pdf/2207.13173#page=1) describes eventual monotonicity on layered graphs with finite cross-section. The square lattice has an infinite transverse axis, and the question covers every distance.

## Source integrity

The following SHA-256 digests identify the PDF bytes checked. The mathematical references above are to the canonical sources.

| PDF | SHA-256 |
|---|---|
| [2601.00291](https://arxiv.org/pdf/2601.00291) | 5b4b48d26dc71e3034afd6f9a4f18a53fb2d77953b02086a99add36ac19bfead |
| [1504.06549](https://arxiv.org/pdf/1504.06549) | b3fb65018341f19738a7edde9295671da65e9c67c159454565ca318247727c29 |
| [2207.13173](https://arxiv.org/pdf/2207.13173) | d0f4aa0e4b62467a70bc4d64618d96c20d3facbc4f47746716483ae375f981f1 |

The checks concern the cited statements, their hypotheses, and the deduction used in the proposal. The finite-box computation is independent of these results. It does not reprove the papers' asymptotic estimates.

## Commons sources

The [problem form](https://github.com/OpenRSI-Foundation/physics-commons/blob/main/.github/ISSUE_TEMPLATE/submit-problem.yml) and [contribution guide](https://github.com/OpenRSI-Foundation/physics-commons/blob/main/CONTRIBUTING.md) determine the draft format. The [founding export](https://openrsi.foundation/openrsi-physics/data/commons_founding.json), [contributions export](https://openrsi.foundation/openrsi-physics/data/commons_contributions.json) and [all-state issue search](https://github.com/OpenRSI-Foundation/physics-commons/issues?q=is%3Aissue%20percolation) were checked as described in the [research log](log.md).

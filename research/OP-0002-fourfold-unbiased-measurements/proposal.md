# [New problem] Can four nonbinary quantum measurements be algebraically fourfold unbiased?

### Field

Quantum information and foundations — quantum measurements and complementarity

### Statement

Can four projective measurements satisfy algebraic fourfold unbiasedness with more than two outcomes per setting?

Choose integers $n\ge 3$ and $r\ge 1$. For each setting $x\in\lbrace 1,2,3,4\rbrace$, let $P_{a|x}$ for $1\le a\le n$ be mutually orthogonal rank $r$ projections on $\mathbb C^{nr}$ that sum to the identity. A projection satisfies $P=P^\ast=P^2$. Choose one outcome $a_x$ independently at each setting and write $A_x=P_{a_x|x}$. For each fixed $x$, let $\mathcal O_x$ be the six orderings of the other three settings.

The following identity must hold for **every outcome string and every fixed setting** $x$.

```math
A_x\left(\sum_{(u,v,w)\in\mathcal O_x} A_u A_v A_w\right)A_x
=\frac{6}{n^3}\thinspace A_x .
```

This is algebraic fourfold unbiasedness [1, Definition 1]. Summing over the outcomes of one of the other settings gives $A_x(A_y A_z+A_z A_y)A_x=2A_x/n^2$ for all distinct $x,y,z$. Summing again gives $A_x A_y A_x=A_x/n$ for $x\ne y$.

Let $t_\ast$ be the highest order in $\lbrace 2,3,4\rbrace$ achievable on every subset of that size in a single quadruple, allowing $n$ and $r$ to vary. **Is $t_\ast=3$ or $t_\ast=4$?** By heredity, any nonbinary algebraic example with more settings at full order would also give a four-setting example [1, Theorem 3].

### Best known result

Designolle and Farkas (17 September 2026) identify higher orders with more than two outcomes as an unresolved existence problem [1, §VI, pp. 8–9]. Their Theorems 4 and 5 exclude rank one and three outcomes, respectively. Any witness therefore needs $n\ge 4$ and $r\ge 2$.

The current bracket is $3\le t_\ast\le 4$. The upper limit counts the settings. Appendix C, Eq. (C3) of [1] gives four measurements with $n=4$ and $r=2$ for which every triple works. For $S=A_1+A_2+A_3+A_4$, the fourfold identity at those parameters would force $\mathrm{Tr}(S^4)=257/4$ for every string. Their example gives 64 or 65. No resolution of the general existence question was located through 19 December 2026.

**Supporting partial analysis for review.** The accompanying calculation rules out extending any four-outcome Hadamard–Clifford triple of [1, Theorem 7] to algebraic order four, even with arbitrary finite multiplicities. For each outcome of a putative fourth measurement, the linear equations anchored at the first setting force its projector to equal $I/4$. This leaves other triples and larger outcome counts to investigate.

### Why it matters

If an input state gives one outcome with certainty in one setting, a mutually unbiased setting gives all outcomes with equal probability [1, §II.A]. Arbitrarily many settings can meet the pairwise condition if dimension can grow [2, Theorem 2.16], while the triple identities already fix the exact generalized incompatibility robustness [1, §IV.C]. A negative answer would make order three a universal ceiling for full algebraic unbiasedness with more than two outcomes.

### How an answer can be checked

A positive answer can give $n,r$ and the $4n$ exact matrices. Verify dimensions, adjoints, idempotence, traces, within-setting orthogonality and completeness, then test all $4n^4$ anchored identities with all six terms. The accompanying Python checker accepts entries in $\mathbb Q(i)$ and clears denominators using integers. Other exact representations are welcome with a reproducible verification or proof.

A negative answer needs a proof covering all finite ranks and all remaining outcome counts. The supporting calculation illustrates a checkable obstruction for one family, using four integer Gram determinants. Its reduction to those matrices requires mathematical review. A bounded search, a numerical residual or a test of selected-sum spectra alone cannot decide this algebraic question.

### Sources

1. Sébastien Designolle and Máté Farkas, [*k-fold unbiased measurements and maximal incompatibility*](https://arxiv.org/pdf/2609.20728v1), arXiv:2609.20728v1, 17 September 2026. See §III.A–C, pp. 3–5, Eq. (4), Theorems 3–5 and 7, §IV.C, p. 6, §VI, pp. 8–9, and Appendix C, p. 16, Eq. (C3) and the paragraph below.
2. Máté Farkas, Jędrzej Kaniewski and Ashwin Nayak, [*Mutually Unbiased Measurements, Hadamard Matrices, and Superdense Coding*](https://arxiv.org/pdf/2204.11886v2), arXiv:2204.11886v2, 12 October 2023. See Definition 2.2, p. 4, and §2.6, Theorem 2.16, pp. 14–15.

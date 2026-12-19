# Sources and scope of the open question

Checked on 19 December 2026. Page numbers below refer to the numbered PDF pages of the stated versions. The two arXiv papers used in the proposal were downloaded and read. The remaining work below was checked for overlap.

## 1. Primary source and lower bound

Sébastien Designolle and Máté Farkas, [*k-fold unbiased measurements and maximal incompatibility*](https://arxiv.org/abs/2609.20728), arXiv:2609.20728v1 [quant-ph], submitted 17 September 2026 at 17:20:52 UTC. The [versioned PDF](https://arxiv.org/pdf/2609.20728v1) has 24 pages. The version record showed v1 only.

| Location | Relevance |
| --- | --- |
| [§II.A, p. 2, Eq. (1)](https://arxiv.org/pdf/2609.20728v1#page=2) | Pairwise compression relations and their operational meaning. |
| [§III.A, p. 3, Definition 1, Eq. (4)](https://arxiv.org/pdf/2609.20728v1#page=3) | The anchored sum is over permutations of the other settings. Four settings give six terms and coefficient $6/n^3$. |
| [§III.A–B, p. 4](https://arxiv.org/pdf/2609.20728v1#page=4) | Definition 2, Eq. (7) gives a separate spectral condition. Theorem 3, item 1 gives equal-rank projectivity and heredity. Eq. (9) gives the triple conditions. The paragraph below defines order on subsets. Theorems 4 and 5 exclude rank one and three outcomes in the target regime. |
| [§III.C, p. 5, Eqs. (11)–(14), Theorem 7](https://arxiv.org/pdf/2609.20728v1#page=5) | Construction from two real Hadamard matrices and a Clifford family. Eq. (14) fixes the signs of the explicit eight-dimensional example. |
| [§IV.C, p. 6, Eqs. (19)–(20)](https://arxiv.org/pdf/2609.20728v1#page=6) | Exact generalized robustness for a given unbiased triple. For four outcomes the value is $(1+\cos(\pi/9))/3$. |
| [§VI, pp. 8–9](https://arxiv.org/pdf/2609.20728v1#page=8) | Structural open question, distinct from the optimization conjecture in §V.B, Conjecture 10, Eq. (24). |
| [Appendix A, p. 11, Eq. (A1)](https://arxiv.org/pdf/2609.20728v1#page=11) | Summing out one nonfixed setting deletes its factor and counts every smaller ordering equally. This proves heredity. |
| [Appendix B, pp. 14–15](https://arxiv.org/pdf/2609.20728v1#page=14) | Proofs of Theorems 4 and 5, including the three-outcome contradiction after Eqs. (B1)–(B3). |
| [Appendix C, pp. 15–16, Eqs. (C1)–(C3)](https://arxiv.org/pdf/2609.20728v1#page=16) | Four rank-two measurements on $\mathbb C^8$ attain order three. The paragraph following (C3) gives the fourth-moment failure. |

The authors describe the structural gap on p. 8 in these words, “no genuinely higher-order example with $k>3$ and $n>2$ is presently known”. The proposal takes the algebraic part of that question. It is equivalent to asking about **four** settings because of Theorem 3. The order variable $t_\ast$ is a convenient restatement of the paper’s subtuple definition. Four is its definitional upper bound. We make no equivalence assumption about the spectral definition beyond the cases proved in the paper.

The outcome counts of 192 and 64 for the two moments, the general linear obstruction within the four-outcome Theorem 7 family and its Gram determinants are supporting calculations here. Only the example and the two possible moment values are attributed to Appendix C.

## 2. Prior pairwise result

Máté Farkas, Jędrzej Kaniewski and Ashwin Nayak, [*Mutually Unbiased Measurements, Hadamard Matrices, and Superdense Coding*](https://arxiv.org/abs/2204.11886v2), arXiv:2204.11886v2 [quant-ph], submitted 25 April 2022 and revised 12 October 2023 at 20:16:17 UTC. The title page bears the manuscript date 7 April 2023. The version stamp and submission history date the revision. The journal reference is *IEEE Transactions on Information Theory* **69**, 3814–3824 (2023).

- [Definition 2.2, p. 4, Eq. (2.2)](https://arxiv.org/pdf/2204.11886v2#page=4) uses the same two compression relations, with $d$ denoting the outcome count.
- [§2.6, pp. 14–15, Theorem 2.16](https://arxiv.org/pdf/2204.11886v2#page=14) constructs arbitrarily many pairwise unbiased settings at each fixed outcome count using tensor products satisfying Eq. (2.21). Its guarantee is pairwise. The stronger lower bound for four settings comes from source 1.

## 3. Later work screened

David Ganz, [*Sharp universal incompatibility of three four-outcome quantum measurements*](https://hexagonmath.org/2612.00398v1), **Hexagon** 2612.00398v1, 4 December 2026. This identifier belongs to Hexagon. [§§1.1–1.2, pp. 2–3, Definition 1.1 and Theorems 1.2–1.5](https://hexagonmath.org/pdf/2612.00398v1#page=2) explicitly fix **three settings and four outcomes**. The paper claims the $(3,4)$ instance of Conjecture 10 and describes equality for triples. Its scope does not decide existence for four settings. The host flags the text as primarily AI-generated. This was a scope check only, with no reliance on the correctness of its claimed optimization certificate.

## Version fingerprints

SHA-256 of the two downloaded PDFs, identified by their title-page arXiv stamps.

```text
994a5b8a97ae47294fe0d9a658f06f30f3deef9a3f11cbe1e397eb414844f904  2609.20728v1.pdf
11d25034df1405587cbce7798256ec77b178080ef86226d8c02941cb7e4dfe78  2204.11886v2.pdf
```

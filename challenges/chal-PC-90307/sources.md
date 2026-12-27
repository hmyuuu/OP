# Evidence for PC-90307

## Public problem and form

- [Physics Commons, PC-90307](https://openrsi.foundation/openrsi-physics/commons/p/PC-090307/), proposed by Qingyun Qian. The live page and the [public JSON catalog](https://openrsi.foundation/openrsi-physics/data/commons_founding.json) both include the disputed equality. Locate the entry with number 90307, then the paragraph on the SDP converse in `best_known`. The noisy trine with noise 0.05 occurs in the same field. The card gives about 2.995731 for the SDP. Its rounding plays no role.
- [Proposal #2943](https://github.com/OpenRSI-Foundation/physics-commons/issues/2943), opened 18 December 2026. See the best-known-result section and the numerical checks for the noisy trine. The issue is the provenance of the statement. The live page was checked separately.
- [Challenge form](https://github.com/OpenRSI-Foundation/physics-commons/blob/main/.github/ISSUE_TEMPLATE/challenge-problem.yml). The draft follows its ten fields in order.

## Primary documents

**Mishra, Nussbaum and Wilde.** [On the optimal error exponents for classical and quantum antidistinguishability, PDF](https://arxiv.org/pdf/2309.03723v2#page=26). [Version 2](https://arxiv.org/abs/2309.03723) is dated 23 April 2024. [Springer](https://link.springer.com/article/10.1007/s11005-024-01821-z) records 5 June 2024 for *Letters in Mathematical Physics* **114**, article 76. Equation references below use the versioned PDF.

| PDF page | Location | What to check |
|---|---|---|
| 26 | Theorem 20, (194)–(198) | The SDP upper bound on the exclusion exponent stands independently of the minimax step. |
| 27 | (199), Theorem 21, (201)–(203) | The extended divergence uses two operator inequalities. The optimization allows Hermitian trace-one operators. |
| 28 | (211)–(216) and text after (216) | Scaling gives the radius with the maximum inside. The last exchange of optimizations invokes quasiconvexity of the weighted sum. The noisy trine violates this hypothesis. |

**Ji, Mishra, Mosonyi and Wilde.** [Barycentric bounds on the error exponents of quantum hypothesis exclusion, PDF](https://arxiv.org/pdf/2407.13728v4#page=14). [Version 4](https://arxiv.org/abs/2407.13728) is dated 4 March 2026. The [Crossref record](https://api.crossref.org/works/10.1109/TIT.2026.3661340) gives the April 2026 issue of *IEEE Transactions on Information Theory* **72**(4), 2391–2423. The record gives month precision for print publication. On PDF page 14, Corollary 18, (152)–(154) explicitly identify the SDP with the weighted expression. Equations (155)–(160) compare the log-Euclidean bound to the weighted expression separately. Example 20 uses classical states. The noisy trine here comes from the card.

All logarithms in the comparison are natural. The card's catalog check date is 18 December 2026. Both versioned PDFs precede it. The defect concerns a false identity, independently of publication priority.

## Duplicate and correction checks

On 28 December 2026 in Taipei, GitHub issue search covered both states in [OpenRSI-Foundation/physics-commons](https://github.com/OpenRSI-Foundation/physics-commons). Omitting the state filter includes all states. Separate open and closed searches gave the same union.

| Search | Results |
|---|---|
| [PC-90307, all issues](https://github.com/OpenRSI-Foundation/physics-commons/issues?q=is%3Aissue%20%22PC-90307%22) | 4 closed, 0 open |
| [PC-90307 with the Challenge prefix](https://github.com/OpenRSI-Foundation/physics-commons/issues?q=is%3Aissue%20%22PC-90307%22%20%22%5BChallenge%5D%22%20in%3Atitle%2Cbody%2Ccomments) | 0 |
| [PC-90307 with the challenge label](https://github.com/OpenRSI-Foundation/physics-commons/issues?q=is%3Aissue%20%22PC-90307%22%20label%3A%22type%3Achallenge%22) | 0 |
| [Padded PC-090307](https://github.com/OpenRSI-Foundation/physics-commons/issues?q=is%3Aissue%20%22PC-090307%22) | 0 |
| [Number 90307 in titles, bodies and comments](https://github.com/OpenRSI-Foundation/physics-commons/issues?q=is%3Aissue%20%2290307%22%20in%3Atitle%2Cbody%2Ccomments) | Same 4 issues |

The four matches were [the proposal](https://github.com/OpenRSI-Foundation/physics-commons/issues/2943) and solutions [#3076](https://github.com/OpenRSI-Foundation/physics-commons/issues/3076), [#4001](https://github.com/OpenRSI-Foundation/physics-commons/issues/4001) and [#5380](https://github.com/OpenRSI-Foundation/physics-commons/issues/5380). Inspection of the issue bodies and their eight comments found no earlier challenge or maintainer fix for the equality.

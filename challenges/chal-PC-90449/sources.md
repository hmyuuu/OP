# Sources and duplicate check for PC-90449

Accessed 28 December 2026 in Asia/Taipei. This is a source discrepancy. The two primary works predate the card's 19 December 2026 literature check. No later result is needed to establish the error.

## Public wording

- The [PC-90449 problem page](https://openrsi.foundation/openrsi-physics/commons/p/PC-090449/) lists the Chen–Đoković construction under **Best known result → Rank-5 candidate families**. It attributes birank $(8,5)$ to the matrix used before subtraction. The [official catalog](https://openrsi.foundation/openrsi-physics/data/commons_founding.json), entry `PC-090449`, field `best_known`, gives the same bullet. The catalog's `generated` value was `2026-12-24T09:56:37Z`.
- The line containing `birank` in that field matched the HTML page after character-entity decoding. The SHA-256 digest of that single line, stripped of leading and trailing whitespace and encoded as UTF-8 without a newline, was `566572b17a522789787bcfdf4bda6910a80a0cad0213871adae1c3479369f834`. This identifies the wording reviewed even if the page changes.
- [Proposal #3566](https://github.com/OpenRSI-Foundation/physics-commons/issues/3566), opened 19 December 2026, contains the same construction. The [acceptance comment](https://github.com/OpenRSI-Foundation/physics-commons/issues/3566#issuecomment-7874872993) assigns PC-90449. The [challenge form](https://github.com/OpenRSI-Foundation/physics-commons/blob/main/.github/ISSUE_TEMPLATE/challenge-problem.yml) provides the category and fields.

## Primary evidence

1. Lin Chen and Dragomir Ž. Đoković, *Distillability of non-positive-partial-transpose bipartite quantum states of rank four*, [Physical Review A 94, 052318](https://journals.aps.org/pra/abstract/10.1103/PhysRevA.94.052318), published 14 November 2016. The [preprint record](https://arxiv.org/abs/1602.04416) links this publication to [arXiv:1602.04416v1, PDF](https://arxiv.org/pdf/1602.04416v1), submitted 14 February 2016 under the title *Non-positive-partial-transpose quantum states of rank four are distillable*. Page and equation references below use the preprint.
   - Page 2 defines partial transposition on Alice. Page 3, Corollary 6, requires nonzero determinant of the partial transpose for one-copy-undistillable two-qutrit NPT states.
   - Page 3 explicitly gives $`(\mathrm{rank}\,\sigma^\Gamma,\mathrm{rank}\,\sigma)=(8,5)`$ for the birank of $\sigma^\Gamma$. Equations (1) and (2) give $\sigma$ and $\sigma^\Gamma$, respectively.
   - Page 4, Eqs. (5)–(9), identifies the kernel, the product vector, the rank-five subtraction and the Schmidt-rank-two overlap bound. The paper uses unnormalized subtraction in Eq. (7). Dividing by $`1-\epsilon>0`$ preserves rank and all signs.
   - Page 5, Lemma 8, lets the subtraction depend on the copy count. Conjecture 9 asks whether one positive value suffices simultaneously.
2. Lin Chen and Dragomir Ž. Đoković, *Qubit-qudit states with positive partial transpose*, [Physical Review A 86, 062332](https://journals.aps.org/pra/abstract/10.1103/PhysRevA.86.062332), published 27 December 2012. The journal abstract and page 1 of the [version 2 PDF](https://arxiv.org/pdf/1210.0111v2) define the ordered pair with the original rank first. The [arXiv record](https://arxiv.org/abs/1210.0111) dates v2 to 17 December 2012.

## Duplicate and correction checks

The GitHub search scope was `repo:OpenRSI-Foundation/physics-commons is:issue`. Omitting the state filter includes both open and closed issues. Separate open and closed searches for the number confirmed the combined results.

| Search within that scope | Result |
|---|---|
| `"PC-90449" in:title,body,comments` | 0 open and 3 closed, listed below |
| `"[Challenge]" "PC-90449"` | 0 |
| `"PC-90449" "[Challenge]" in:title` | 0 |
| `label:"type:challenge" "90449"` | 0 |
| `"PC-090449"` | 0 |
| `"birank" in:title,body,comments` | Only #3566 |
| `"NPT" "[Challenge]" in:title` | Two unrelated challenges about other problems |

The three numbered hits were the [proposal](https://github.com/OpenRSI-Foundation/physics-commons/issues/3566), [#4191](https://github.com/OpenRSI-Foundation/physics-commons/issues/4191) on the symmetric rank-five family, and [#4202](https://github.com/OpenRSI-Foundation/physics-commons/issues/4202) on PC-90444, which links to #4191. I checked the comments on all three. Searches for `"PC-90449"` and `birank` in pull requests across both states and in commit messages found no matches. No prior challenge or maintainer correction covering this defect was found.

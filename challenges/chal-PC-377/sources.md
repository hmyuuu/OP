# Evidence for PC-377

Checked on 28 December 2026, Asia/Taipei. This is a statement challenge. The dates establish which sources describe the sensing model. No priority or record claim depends on a freeze date.

## Listed comparison

- [Live PC-377](https://openrsi.foundation/openrsi-physics/commons/p/PC-000377/) and [pinned page, lines 59–64](https://github.com/OpenRSI-Foundation/openrsi-physics/blob/69979ef6a32c14bd1c37b8045323a0e7808275f4/commons/p/PC-000377/index.html#L59-L64). Line 59 gives the separate checker scope, line 61 the general problem, and line 64 the remaining question. The page lists 29 November 2026 as its last literature check. The downloaded page matched Git blob `c3a5c27b3f685052b3e62c71f648d6b182bafca5`.
- The [catalogue](https://github.com/OpenRSI-Foundation/physics-commons/blob/05b9b6aa7924c4b4e113e5c0edb261b1ccb14dfc/problems/index.csv) identifies PC-000377 as a Founding problem with a checker confined to two fixed passive sensors. The [challenge form](https://github.com/OpenRSI-Foundation/physics-commons/blob/05b9b6aa7924c4b4e113e5c0edb261b1ccb14dfc/.github/ISSUE_TEMPLATE/challenge-problem.yml) supplies the category and ten fields.

## Primary papers

1. Hoi-Kwan Lau and Aashish A. Clerk, *Fundamental limits and non-reciprocal approaches in non-Hermitian quantum sensing*, Nature Communications **9**, 4320. [Publication record](https://pubmed.ncbi.nlm.nih.gov/30333486/) dated 17 October 2018, DOI `10.1038/s41467-018-06477-7`. In the [PDF of arXiv:1805.11760v1](https://arxiv.org/pdf/1805.11760v1#page=3), 30 May 2018, p. 3, Eq. (2) separates the unknown frequency parameter and a dimensionless Hermitian coupling matrix. The paper uses a circulating-power budget. No numerical limit is imported from it.
2. Jan Wiersig and Stefan Rotter, *Fundamental limits of non-Hermitian sensing from quantum Fisher information*, Reports on Progress in Physics **89**, 067501. [Crossref metadata](https://api.crossref.org/works/10.1088/1361-6633/ae75a2) gives 16 June 2026 as the online publication date, DOI `10.1088/1361-6633/ae75a2`. The [preprint history](https://arxiv.org/abs/2603.10614) dates v2 to 3 June 2026. The [v2 PDF](https://arxiv.org/pdf/2603.10614v2#page=5), p. 5, Eqs. (23)–(26), retains the perturbation matrix inside the scattering response. Section 4.1, pp. 8–9, Eqs. (51)–(55), illustrates the importance of which ring is shifted. The finite-time calculation in the draft is derived separately.

## Prior work and distinction

[Jacob Damböck, solution #110](https://github.com/OpenRSI-Foundation/physics-commons/issues/110), submitted 3 December and [accepted 4 December 2026](https://github.com/OpenRSI-Foundation/physics-commons/issues/110#issuecomment-7402590556). The following materials were read at commit `ee21185c9e9fd6b318ff4915a270033a76116ced`.

- [Comparison, lines 3–7 and 34–38](https://github.com/JD-AI-Research-Labs/physics-commons-pc377/blob/ee21185c9e9fd6b318ff4915a270033a76116ced/comparison.md). An unrestricted signal scale can make a competitor's QFI unbounded.
- [Pulse model and proof, lines 3–34](https://github.com/JD-AI-Research-Labs/physics-commons-pc377/blob/ee21185c9e9fd6b318ff4915a270033a76116ced/pulse.md#L3-L34). The three channels, triangular drift, convolution method and compactness argument come from this calibrated cascade. Its perturbation is an off-diagonal coupling. The draft uses two different, isospectral projectors, derives their kernels, and bounds their finite-time ordering.
- [Stationary comparison](https://github.com/JD-AI-Research-Labs/physics-commons-pc377/blob/ee21185c9e9fd6b318ff4915a270033a76116ced/passive.md) separately specifies a signal norm. A bound on the norm does not say whether changing the mode is admissible.

## Duplicate check

Read-only GitHub issue search in `OpenRSI-Foundation/physics-commons` used `state=all` and no state qualifier. The API returned complete results. Separate open and closed queries reproduced the same union.

| Query within the repository | Results |
|---|---|
| [PC-377, all issues](https://api.github.com/search/issues?q=repo%3AOpenRSI-Foundation%2Fphysics-commons%20is%3Aissue%20%22PC-377%22&state=all&per_page=100) | 6 total, 2 open and 4 closed |
| [PC-377 and the challenge marker](https://api.github.com/search/issues?q=repo%3AOpenRSI-Foundation%2Fphysics-commons%20is%3Aissue%20%22PC-377%22%20%22%5BChallenge%5D%22&state=all&per_page=100) | 0 |
| [Padded number and the challenge marker](https://api.github.com/search/issues?q=repo%3AOpenRSI-Foundation%2Fphysics-commons%20is%3Aissue%20%22PC-000377%22%20%22%5BChallenge%5D%22&state=all&per_page=100) | 0 |
| `"PC-377" label:"type:challenge"` | 0 |

The six matches were #110, #118 and #4188 (solutions), #120 (new problem), #361 (a different sensor problem), and #1802 (review of #118). The padded number alone returned #4188. The issue records, related comments and current card showed no prior challenge or maintainer correction specifying which signal modes are admissible. The earlier calibration discussion in #110 is directly relevant and credited above.

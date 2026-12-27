# PC-90531 evidence register

All access was read-only on 27 December 2026. Dates below identify the editions used. The challenge rests on the first public version of Gu’s proof and the record as checked on 21 December. The later community review provides corroboration.

## Primary evidence

| Evidence | What was checked |
|---|---|
| [Live PC-90531 card](https://openrsi.foundation/openrsi-physics/commons/p/PC-090531/) and [live JSON shard](https://openrsi.foundation/openrsi-physics/data/commons/p/4526.json) | The entry keyed `PC-090531` has `checked=2026-12-21`, `status=open`, `verification=expert`, and `community_status=advanced by the community`. Its twelve source rows and best-known paragraph omit Gu. The verification report for #5344 cites him. |
| [Jinfu Gu, first publication commit](https://github.com/gjf-web/Jinfu-Gu-Research/commit/b7acd73c39a88a6e9182a329470eae20f53c1aa6) | 13 December 2026, 14:36:06 UTC. Includes the PDF and the initial publication page with date, six-page count, edition statement and checksum. |
| [Gu, first-edition PDF](https://raw.githubusercontent.com/gjf-web/Jinfu-Gu-Research/b7acd73c39a88a6e9182a329470eae20f53c1aa6/papers/two-copy-estimation.pdf) | *A full-rank model that attains the Nagaoka–Hayashi bound only after a second copy becomes available*. Public preprint, 13 December 2026. PDF pp. 1–2 give the claim, exact normalization and example. Pages 2–3 derive the support reduction, pp. 3–4 the spin certificates, pp. 4–5 the strict obstruction, and p. 5 the fixed-cost comparison. |
| [Same-day repository snapshot](https://raw.githubusercontent.com/gjf-web/Jinfu-Gu-Research/202c50cecda7d66dc90a18b8112a9615cc4c5d66/papers/two-copy-estimation.pdf) and [current author PDF](https://gjf-web.github.io/Jinfu-Gu-Research/papers/two-copy-estimation.pdf) | The two 13 December snapshots are byte-identical. The current five-page PDF was regenerated on 27 December. Comparison of extracted text confirmed the mathematical content through §6. All page references to Gu use the six-page edition. |
| [Challenge form](https://github.com/OpenRSI-Foundation/physics-commons/blob/main/.github/ISSUE_TEMPLATE/challenge-problem.yml) | Field labels, challenge type, attribution, public-evidence rule and consent fields. |

First-edition PDF SHA-256

```
498789eb7cacd9ae7d93bacad943342a6acc3ca5930061deb8088473f9dea3dd
```

Initial card HTML SHA-256

```
dad57c49354375f725ab25ed69121a59c47fe470b49e14d0c96d4d1bb2cafbc4
```

The verifier checks the three relevant JSON fields individually so that unrelated catalogue changes in this shard do not invalidate the check.

## Every source on PC-90531

All twelve full PDFs were opened directly. Numbers follow the card’s order. Only entries 1, 4 and 5 are needed to distinguish the earlier record and the definition. The other papers are background and carry no priority claim here.

| # | Full paper | Relevance |
|---|---|---|
| 1 | [Conlon et al., The gap persistence theorem for quantum multiparameter estimation](https://arxiv.org/pdf/2208.07386v4) | [v4 of 24 November 2026](https://arxiv.org/abs/2208.07386v4), p. 18, Table II. Full-rank MI versus NH is distinguished from MI versus SLD and from the rank-deficient case. |
| 2 | [Block Extensions of the Quantum Fisher Metric in Multiparameter Estimation](https://arxiv.org/pdf/2612.19789) | Block metrics |
| 3 | [Efficient numerical measurement design and certified risk bounds for multiparameter quantum estimation](https://arxiv.org/pdf/2611.19814) | Finite-copy optimization |
| 4 | [Hayashi and Ouyang, Tight Cramér-Rao type bounds for multiparameter quantum metrology through conic programming](https://quantum-journal.org/papers/q-2023-08-29-1094/pdf/) | Quantum 7, 1094, 29 August 2023. Also checked [arXiv PDF](https://arxiv.org/pdf/2209.05218), [v5 of 22 August 2023](https://arxiv.org/abs/2209.05218). |
| 5 | [Conlon et al., Efficient computation of the Nagaoka–Hayashi bound for multi-parameter estimation with separable measurements](https://arxiv.org/pdf/2008.02612v2) | [v2 of 15 July 2021](https://arxiv.org/abs/2008.02612), p. 3, Eq. (5) and discussion on p. 4. |
| 6 | [Closing a single-copy gap to the Holevo bound with two-copy measurements](https://arxiv.org/pdf/2609.36874) | Holevo comparison |
| 7 | [Schur–Weyl Reduction of Finite-Copy Precision Bounds for Multiparameter Quantum Estimation](https://arxiv.org/pdf/2610.38299v2) | Collective measurements |
| 8 | [Deciding the Attainability of the Multiparameter Quantum Fisher Information is NP-Hard](https://arxiv.org/pdf/2609.35975v1) | Attainability |
| 9 | [Multiparameter quantum metrology for general and adaptive strategies](https://arxiv.org/pdf/2611.01027v1) | Strategies |
| 10 | [Hierarchy of saturation conditions for multiparameter quantum metrology bounds](https://arxiv.org/pdf/2602.12097v2) | Saturation |
| 11 | [Attaining Fundamental Limits of Multiparameter Incoherent Optical Imaging Using Joint-Detection Quantum Measurements](https://arxiv.org/pdf/2608.19524) | Joint detection |
| 12 | [Sharp Collective Enhancement, Universal Single-Copy Bounds, and Exact All-Regime Nagaoka-Hayashi Separation in Quantum Metrology](https://airr.science/papers/ARR-2026-6X01RG9HCM8SDAQN/ARR-2026-6X01RG9HCM8SDAQN-v1.pdf) | [AIRR v1, 17 December 2026](https://airr.science/papers/ARR-2026-6X01RG9HCM8SDAQN/). |

## Duplicate and date checks

[All states for PC-90531](https://api.github.com/search/issues?q=repo%3AOpenRSI-Foundation%2Fphysics-commons%20is%3Aissue%20%22PC-90531%22&state=all&per_page=100) returned three closed issues, with `incomplete_results=false`. [PC-90531 and “[Challenge]” together](https://api.github.com/search/issues?q=repo%3AOpenRSI-Foundation%2Fphysics-commons%20is%3Aissue%20%22%5BChallenge%5D%22%20%22PC-90531%22&state=all&per_page=100) returned zero, also complete. The GitHub connector independently returned the same three matches. The title search, challenge-label query for Nagaoka and padded-ID check yielded no competing challenge. All comments on the following issues were read.

| Issue | Dates in UTC | Disposition |
|---|---|---|
| [#3778](https://github.com/OpenRSI-Foundation/physics-commons/issues/3778) | Submitted 19 December 2026, [accepted 21 December at 12:52:10](https://github.com/OpenRSI-Foundation/physics-commons/issues/3778#issuecomment-7912592619) | Proposal. Maintainer feedback corrected block symmetry and unbiasedness before listing. |
| [#4722](https://github.com/OpenRSI-Foundation/physics-commons/issues/4722) | Submitted 21 December, [accepted 22 December](https://github.com/OpenRSI-Foundation/physics-commons/issues/4722#issuecomment-7960295876) | Restricted persistence result. Huai-Ming Yu is also a contributor there. |
| [#5344](https://github.com/OpenRSI-Foundation/physics-commons/issues/5344) | Submitted 23 December, [accepted 23 December](https://github.com/OpenRSI-Foundation/physics-commons/issues/5344#issuecomment-7994389677) | Later six-level construction. The card’s attached review explicitly recognizes Gu’s prior result. |

The proposal predates the later submissions. The preprint predates all three issues. This audit does not contest any contributor’s credit, claim peer review, or assign a first-discovery date beyond the public evidence.

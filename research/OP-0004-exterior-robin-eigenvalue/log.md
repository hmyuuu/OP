# Research and verification record

19 December 2026, UTC. One local proposal. No content was published.

## Selection and literature search

I ruled out the magnetic Dirichlet rectangle problem after finding [PC-90239, issue 2388](https://github.com/OpenRSI-Foundation/physics-commons/issues/2388). I chose the fixed-perimeter part of [Conjecture 1.2(b)](https://arxiv.org/pdf/2307.14286v1#page=2) because the [October 2026 preprint](https://arxiv.org/pdf/2610.34320v1#page=10) explicitly leaves it open and the disk energy admits an independent numerical certificate.

I searched by article title, arXiv identifiers, both authors and combinations of `second Robin eigenvalue`, `exterior`, `fixed perimeter`, `disk`, `isoperimetric`, `counterexample`, `Steklov` and `modified Helmholtz`. Follow-up searches included results after 25 October, arXiv, GitHub, HAL, Zenodo and Hexagon. I checked the [17 December paper on space forms](https://arxiv.org/pdf/2612.28981#page=3) because its title and perimeter normalization were close. It treats bounded domains. The earlier [Steklov comparison](https://arxiv.org/pdf/2511.09490v4#page=8) gives a binding threshold. Neither resolves the proposed ordering of two negative exterior levels. See the [source checks](sources.md) for the precise distinctions.

## Two live duplicate checks

Both passes retrieved all three feeds and paginated the [Physics Commons issues API with all states](https://api.github.com/repos/OpenRSI-Foundation/physics-commons/issues?state=all&per_page=100&sort=created&direction=asc). The first downloads began at 10:36, with the issue scan complete at 10:40. The fresh catalogue responses at 10:46 and the issue scan at 10:47 preceded drafting. There is no assigned PC number for this proposal. Searching its local reference twice returned no matches. The topic and source searches below supplied the substantive checks.

| Data searched | First pass | Second pass |
| --- | ---: | ---: |
| [Founding feed](https://openrsi.foundation/openrsi-physics/data/commons_founding.json), including community records and auxiliary fields | 5,548 problems | 5,548 problems |
| [Contributions](https://openrsi.foundation/openrsi-physics/data/commons_contributions.json), including revisions, reviews and activity | 416 problems, 1,734 solutions | 416 problems, 1,734 solutions |
| [Original collection](https://openrsi.foundation/openrsi-physics/data/commons.json) | 85 problems | 85 problems |
| Distinct issues, excluding pull requests | 3,358 through #3559 | 3,365 through #3566 |
| Open / closed | 1,672 / 1,686 | 1,679 / 1,686 |
| Titles beginning with [New problem] / [Newly posed problem], case-insensitive | 360 / 139 | 364 / 140 |

The catalogue counts overlap. In the second enumeration all first-pass issue numbers remained present with identical titles and bodies. I reviewed the seven new titles and the one new keyword hit, [#3564](https://github.com/OpenRSI-Foundation/physics-commons/issues/3564), which uses a Robin sign check for the stability of liquid bridges.

A final all-state update at 10:50 queried changes since 10:46:30. Five records returned, including two new issues. [#3567](https://github.com/OpenRSI-Foundation/physics-commons/issues/3567) reviews a lower bound for PC-90382 and [#3568](https://github.com/OpenRSI-Foundation/physics-commons/issues/3568) asks about inverse backscatter. Neither concerns the Robin comparison. Total coverage reached 3,367 distinct issues.

I scanned the full JSON records and issue titles and bodies, folding case and accents and normalizing punctuation for phrase searches. I also checked literal identifiers, including links with version suffixes. Search terms included the three identifiers below, `s00526-024-02824-3`, all seven authors' surnames, `Robin`, `Steklov`, `Weinstock`, `exterior domain`, `planar exterior`, `second eigenvalue`, `fixed perimeter`, `same perimeter`, `perimeter constraint`, `elastic energy` and `isoperimetric`. I inspected hits for combinations of exterior, disk, perimeter, eigenvalues, Laplacian and bound states.

The independent GitHub search used `repo:OpenRSI-Foundation/physics-commons is:issue in:title,body,comments` with each quoted term, without a state restriction. Counts below include indexed comments. The complete enumeration above covers titles and bodies independently of indexing.

| Search term, each run separately | First | Second |
| --- | ---: | ---: |
| `2610.34320`, `2307.14286`, `2511.09490`, `s00526-024-02824-3` | 0 each | 0 each |
| `Krejčiřík`, `Krejcirik`, `Lotoreichik` | 3 each | 3 each |
| `Bundrock` | 0 | 0 |
| `Girouard`, `Grebenkov` | 1 each | 1 each |
| `Levitin`, `Polterovich` | 2 each | 2 each |
| `Robin eigenvalue`, `Robin Laplacian`, `exterior Robin`, `Steklov`, `Weinstock` | 0 each | 0 each |
| `Robin` | 12 | 13 |
| `exterior domain` | 8 | 8 |
| `fixed perimeter`, `second Robin` | 1 each | 1 each |
| `PC-90239` / `PC-090239` | 4 / 0 | 4 / 0 |

### Review of possible overlaps

- Neither pass found a proposal source ID or the journal DOI in any feed or issue body. Both primary authors led only to the magnetic rectangle question above and [#2663](https://github.com/OpenRSI-Foundation/physics-commons/issues/2663) and [#2927](https://github.com/OpenRSI-Foundation/physics-commons/issues/2927), its two solution threads. They concern a magnetic field inside a rectangle with a Dirichlet boundary.
- The phrase `Robin Laplacian` in the catalogues came from a review note attached to [#1493](https://github.com/OpenRSI-Foundation/physics-commons/issues/1493), about eigenvalues of bounded unions of ellipses and rectangles. [PC-11581](https://openrsi.foundation/openrsi-physics/#commons/p/PC-11581) cites Steklov work in connection with isospectral Dirichlet drums. [#3058](https://github.com/OpenRSI-Foundation/physics-commons/issues/3058) treats an absorbing detector boundary with an imaginary coefficient.
- The other author hits involved [interferometers](https://github.com/OpenRSI-Foundation/physics-commons/issues/131), [Bloch–Torrey branch orders](https://github.com/OpenRSI-Foundation/physics-commons/issues/3539) and [vortex Morse index](https://github.com/OpenRSI-Foundation/physics-commons/issues/1807) with [its solution](https://github.com/OpenRSI-Foundation/physics-commons/issues/2057). The `second Robin` search led to [a feedback ODE](https://github.com/OpenRSI-Foundation/physics-commons/issues/2165).

**Finding.** No matching Commons problem, pending proposal or resolution was located. Later submissions, unindexed comments or unpublished work can change that conclusion.

## Verification record

- Compared the headings to the [live issue form](https://github.com/OpenRSI-Foundation/physics-commons/blob/main/.github/ISSUE_TEMPLATE/submit-problem.yml), blob `9a5cb369b79f56574f3d901474a7c4d3b5271283`. The four declarations await human review under the [Contributor Terms](https://openrsi.foundation/openrsi-physics/#terms). No public materials or trajectory URL was assumed.
- Checked the primary PDFs and the sign of the exterior normal. Derived the disk moment bounds from the [NIST integral](https://dlmf.nist.gov/10.32#E9). Exploratory bisection furnished the proposed endpoints. The final checks use exact fractions and bound the uncomputed tail.
- As a separate diagnostic, composite Simpson quadrature on the interval from 0 to 8 with 16,384 panels reproduced opposite residual signs at every negative-level pair of endpoints. This floating-point diagnostic contributes no certified digits.
- Ran Python with `OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 RAYON_NUM_THREADS=1`. Replayed all six certificates and eleven corruptions both in-process and through the command line. Every corruption exited 1 on its own. Optimized Python refused to run. Standard output matched [the recorded replay](verification_output.txt) byte for byte.
- Checked all 12 headings and four unchecked declarations against the form. After replacing two unsupported TeX commands in the README, all 96 formulas converted to MathML locally with no warnings. No draft was sent to an online renderer.

### Catalogue fingerprints

The SHA-256 digests of the decoded JSON downloads agreed across both passes, in the table's catalogue order.

```text
3cd0af9bf8b1f420c483822bdb9b7ca43fe206c812db76998aacdf5e59088e08
5af6c4db3e7d90fc1bc623be6ae72b90d19ae8df8310a414f54c20f35214d7e3
ceae8ef3c59c08016a3b504f59a503cb925dd32ab1c0d7e9752e1e011ca0aa93
```

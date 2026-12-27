# Sources for PC-10279

## Audited record

- [Physics Commons problem page](https://openrsi.foundation/openrsi-physics/commons/p/PC-010279/) gives the full probability model and the last literature check of **13 December 2026**. The static page lists both papers without displaying the numerical comparison.
- [Catalogue JSON at commit 23003b5](https://github.com/OpenRSI-Foundation/openrsi-physics/blob/23003b5ee38d6f6cb9e6cb8c3677b1cef9a75f23/data/commons/p/513.json), key `PC-010279`. Its type is `numerical_bound`. The sole `settled` entry reports the corrected lower bound and the earlier 16-setting value. Its `sources` array contains the stronger paper. The [renderer](https://github.com/OpenRSI-Foundation/openrsi-physics/blob/23003b5ee38d6f6cb9e6cb8c3677b1cef9a75f23/index.html#L2876-L2887) omits the scope panel for open cards without community solutions. The proposed correction concerns the public data.
- [PC-1739 at the same commit](https://github.com/OpenRSI-Foundation/openrsi-physics/blob/23003b5ee38d6f6cb9e6cb8c3677b1cef9a75f23/data/commons/p/86.json), key `PC-001739`. This different problem compares GHZ and W states. Its first `settled` item explicitly recognizes the tighter GHZ upper bound.
- The [issue template](https://github.com/OpenRSI-Foundation/physics-commons/blob/main/.github/ISSUE_TEMPLATE/challenge-problem.yml) supplies the ten fields and challenge category. No separate freeze date appears on the audited card. The improved result was published in 2024, before both the displayed check and the 2026 erratum.

## Stronger upper bound

Sébastien Designolle, Tamás Vértesi and Sebastian Pokutta, [*Symmetric multipartite Bell inequalities via Frank-Wolfe algorithms*](https://doi.org/10.1103/PhysRevA.109.022205), Physical Review A **109**, 022205, published **7 February 2024**. The [version history](https://arxiv.org/abs/2310.20677) dates v2 to 8 February 2024 and v3 to 5 October 2026.

- [v2, Table III, p. 7](https://arxiv.org/pdf/2310.20677v2#page=7) and [v3, Table III, p. 7](https://arxiv.org/pdf/2310.20677v3#page=7) both give the $N=3$, $m=22$ value rounded to $0.49143$. The $m=224$ row is conjectural. The planar lower bound concerns a restricted measurement class.
- [v3, pp. 2–4](https://arxiv.org/pdf/2310.20677v3#page=2), Eqs. (3)–(7) and (28), specify the state, projective measurements, correlator and coefficient symmetries. Section VIII on p. 6 identifies the supplemental data.
- The [v2 source archive](https://arxiv.org/src/2310.20677v2) and [v3 source archive](https://arxiv.org/src/2310.20677v3) contain the same `DVP24_sup.txt`. The SHA-256 of that uncompressed member is `206bafc9bf09c1f1492500b5d580969243f50d8c0716881fb246160d5912cc8f`. See lines 95–99 and 131–135 for `GHZ3_16` and `GHZ3_22`. Neither local bound has the supplement's `(ansatz)` marker. The verifier uses the integer rows and recomputes both ratios.

## Historical comparison and correction

Sébastien Designolle, Gabriele Iommazzo, Mathieu Besançon, Sebastian Knebel, Patrick Gelß and Sebastian Pokutta, *Improved local models and new Bell inequalities via Frank-Wolfe algorithms*, Physical Review Research **5**, 043059. [Crossref publication metadata](https://api.crossref.org/works/10.1103/PhysRevResearch.5.043059) gives **18 October 2023**.

- [Corrected paper, v4](https://arxiv.org/pdf/2302.04721v4#page=16), Appendix E.4, Eqs. (E12)–(E14), gives the same equatorial settings with indices starting at one. The [revision history](https://arxiv.org/abs/2302.04721) dates v4 to 5 October 2026.
- [Publisher's erratum PDF](https://harvest.aps.org/v2/journals/articles/10.1103/knpj-2k73/fulltext), Physical Review Research **8**, 049001(E), DOI `10.1103/knpj-2k73`, published **27 October 2026**. Page 1, Eq. (1), gives the corrected GHZ lower bound $0.463679$. The paragraph immediately following preserves the upper bounds. The 22-setting inequality needs only a single finite set of full correlators.

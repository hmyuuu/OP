# Research and verification log

19 December 2026. Times are UTC. This is a local proposal. Nothing was posted, uploaded or sent for remote rendering.

## Choice and open status

I read the brief first. A background research assistant screened inverse scattering while I searched wavefront design, Fourier phase masks and super-resolution. I set aside a phase-mask lead because of the close topic overlap with [issue #131](https://github.com/OpenRSI-Foundation/physics-commons/issues/131). I selected the off-center part of [the question immediately following Definition 2.1](https://arxiv.org/pdf/2610.30329v1#page=2). The authors ask the existence question explicitly. Their Theorem 3.1 rules out one parameter range and the strictly convex case. The proposal retains the general domain class and the remaining range.

I independently opened the three [primary PDFs](sources.md), compared titles and versions to the arXiv records, rendered the relevant pages and checked the equations and theorem hypotheses. Literature and full-text searches included the authors, title and ID of the main paper, `modified Pompeiu`, `off-centered Pompeiu`, `off-centred Pompeiu`, `shifted circle`, `translated sphere Fourier transform characteristic function`, `single plane wave invisibility` and `nonconvex planar non-scattering`. I also searched for follow-up work after 21 October 2026. Centered Fourier zeros have the wrong center. The later [radial construction](https://arxiv.org/pdf/2611.25999v1#page=4) has different incident data. No resolution of the precise statement surfaced. The literature search cannot prove absence.

## Live duplicate checks

I requested the [founding catalogue](https://openrsi.foundation/openrsi-physics/data/commons_founding.json) and [contributions feed](https://openrsi.foundation/openrsi-physics/data/commons_contributions.json) separately on each pass. Each returned HTTP 200 with last modification at 10:58:00 and identical bytes across the three passes. The first contained 5,548 problems. The second contained 416 problems, 1,734 solutions, four revisions, one review and 14 activity entries. Both include 400 problem numbers at or above 90000, so their counts overlap.

| Feed | First GET | Before drafting | Final GET | SHA-256 |
|---|---|---|---|---|
| Founding | 11:17:53 | 11:25:26 | 11:30:04 | `f443436ce7ffc20a4cae310f3132ee02832deacd41aa5eec6a89fbb6f13ab6a3` |
| Contributions | 11:17:57 | 11:25:28 | 11:30:10 | `5af6c4db3e7d90fc1bc623be6ae72b90d19ae8df8310a414f54c20f35214d7e3` |

The fresh ID scout for OP-0006 ran before work on the candidate, before drafting and at the final check. Each run found no indexed card, accepted solution or issue under this local identifier. There is no assigned PC number. The substantive check used the full text, including source and result fields, across all sections of both feeds.

For GitHub I ran [repository issue searches](https://github.com/OpenRSI-Foundation/physics-commons/issues) without a state restriction, then paged the public [issue listing with state=all](https://api.github.com/repos/OpenRSI-Foundation/physics-commons/issues?state=all&sort=created&direction=asc&per_page=100&page=1) and [repository comments](https://api.github.com/repos/OpenRSI-Foundation/physics-commons/issues/comments?per_page=100&page=1) to the first short page. I excluded pull requests from issue counts and kept all repository issue comments for searching. Later passes fetched changes with `since` set to the preceding start time for each endpoint. I merged by numeric record ID and searched the resulting collections again.

| Pass | Issue listing | Open | Closed | Total | Highest issue | Comment listing | Comments |
|---|---|---:|---:|---:|---:|---|---:|
| Initial | 11:20:49–11:22:08 | 1,711 | 1,686 | 3,397 | 3598 | 11:22:08–11:24:51 | 11,396 |
| Before drafting | 11:25:30–11:25:31 | 1,712 | 1,686 | 3,398 | 3599 | 11:25:31–11:25:32 | 11,403 |
| Final | 11:30:16–11:30:18 | 1,716 | 1,686 | 3,402 | 3603 | 11:30:18–11:30:19 | 11,451 |

Search groups included each of the following, with case, whitespace and dash normalization in the local scan. GitHub searches included `is:issue in:title,body,comments` with quoted ID, surname and topic alternatives. The table counts matching records in the downloaded data. The rows overlap.

| Search | Founding | Contributions | Issues | Comments |
|---|---:|---:|---:|---:|
| `2610.30329`, `2509.19716` or `2611.25999` | 0 | 0 | 0 | 0 |
| Hovsepyan or Hovsepian | 0 | 0 | 3 | 0 |
| Vogelius | 0 | 0 | 1 | 0 |
| Cakoni | 0 | 0 | 1 | 0 |
| Levitin | 0 | 0 | 3 | 0 |
| Pompeiu or Schiffer | 0 | 0 | 0 | 0 |
| Complexified, shifted, displaced or off-center circles and circular zero variants | 0 | 0 | 2 | 0 |
| Nonscattering, zero scattering, invisible or transparent domains, Herglotz waves and transmission eigenvalues | 3 | 2 | 3 | 0 |
| Inverse scattering, inverse medium or obstacle, backscatter data or backscatter at every frequency | 13 | 0 | 2 | 1 |
| Plane wave near scattering, inhomogeneity, invisibility or Helmholtz wording within 120 characters | 6 | 0 | 2 | 0 |
| Fourier transform near indicator, characteristic function, circle or vanishing | 0 | 0 | 3 | 0 |

I also screened broader combinations including `cloaking`, `invisibility`, `refractive index`, `far field` and `Helmholtz`, and looked up short and six-digit PC references for nearby records. I compared the corresponding problem statements, solution summaries and issue threads.

- [#3568](https://github.com/OpenRSI-Foundation/physics-commons/issues/3568) accounts for both the Vogelius and Cakoni matches. It asks about uniqueness from backscatter for all directions and frequencies. Here one asks about all observation directions for one incident wave at one frequency through a necessary Fourier identity.
- Hovsepyan occurs in rheometry work [#3379](https://github.com/OpenRSI-Foundation/physics-commons/issues/3379), [#3447](https://github.com/OpenRSI-Foundation/physics-commons/issues/3447) and [#3456](https://github.com/OpenRSI-Foundation/physics-commons/issues/3456). Levitin occurs in vortex and Robin eigenvalue work [#1807](https://github.com/OpenRSI-Foundation/physics-commons/issues/1807), [#2057](https://github.com/OpenRSI-Foundation/physics-commons/issues/2057) and [#3583](https://github.com/OpenRSI-Foundation/physics-commons/issues/3583).
- [PC-003618, #352](https://github.com/OpenRSI-Foundation/physics-commons/issues/352) bounds the worst total Maxwell scattering over a frequency band. [PC-003615, #330](https://github.com/OpenRSI-Foundation/physics-commons/issues/330) concerns electromagnetic sum rules. [PC-001333, #1842](https://github.com/OpenRSI-Foundation/physics-commons/issues/1842) treats attenuation in an infinite random dielectric.
- [PC-090211](https://github.com/OpenRSI-Foundation/physics-commons/issues/2187) and [#2392](https://github.com/OpenRSI-Foundation/physics-commons/issues/2392) recover sound speed and initial pressure. [PC-090254](https://github.com/OpenRSI-Foundation/physics-commons/issues/1281) and [#2645](https://github.com/OpenRSI-Foundation/physics-commons/issues/2645) optimize cylinder arrays over a discrete frequency grid.
- [PC-090355](https://github.com/OpenRSI-Foundation/physics-commons/issues/3279) and [#3389](https://github.com/OpenRSI-Foundation/physics-commons/issues/3389) recover bubble centers. [PC-090374](https://github.com/OpenRSI-Foundation/physics-commons/issues/3362) and [#3442](https://github.com/OpenRSI-Foundation/physics-commons/issues/3442) concern rainbow angles. [PC-090395](https://github.com/OpenRSI-Foundation/physics-commons/issues/3409) uses finite monopole arrays. [PC-090048](https://github.com/OpenRSI-Foundation/physics-commons/issues/1670) optimizes defocused pupil energy.
- The broad circle matches [#2506](https://github.com/OpenRSI-Foundation/physics-commons/issues/2506) and [#3481](https://github.com/OpenRSI-Foundation/physics-commons/issues/3481) concern a black lens and a magnetic symmetry problem. The comment match [#2917](https://github.com/OpenRSI-Foundation/physics-commons/issues/2917) concerns stochastic inverse scattering for nonlinear Schrödinger dynamics.

**Finding.** I found no duplicate in either live catalogue or among the open and closed issues and comments checked. This finding applies to the snapshots above.

## Verification

All computations set `OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 RAYON_NUM_THREADS=1`. A preliminary 3,200-case comparison checked the squared inequalities against direct numerical roots. The standalone verifier uses exact rational arithmetic. I ran `python3 -B -IS -W error verify_all.py` with Python 3.14.7, saved standard output [verbatim](verification_output.txt) and reproduced it byte for byte. The CLI returned 0 for the oblique triangle and nonzero square probe, 1 for a double-zero probe and 2 for a bad denominator and a centered circle. Optimized mode stopped with exit 1. Three additional in-memory mutations each failed the self-test, changing the threshold comparison to strict, counting zero as a sinc root, and treating booleans as integers.

The [live issue form](https://github.com/OpenRSI-Foundation/physics-commons/blob/main/.github/ISSUE_TEMPLATE/submit-problem.yml) had blob SHA `9a5cb369b79f56574f3d901474a7c4d3b5271283`. The draft uses its twelve headings. Confirmation and credit consent are left for human review under the [Contributor Terms](https://openrsi.foundation/openrsi-physics/#terms). Local issue validation and math lint returned no errors. A local Pandoc render using GitHub-flavored Markdown checked the equations without transmitting the draft.

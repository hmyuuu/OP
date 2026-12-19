# Research log · OP-0009

**Decision on 19 December 2026** — Ready to propose the common-vertex count. No matching Physics Commons question or later resolution surfaced. All online actions were read-only. This is a research summary, with approximate UTC times.

## 13:33–13:36 · Selection and open status

Read the brief first. Checked the [problem form](https://github.com/OpenRSI-Foundation/physics-commons/blob/main/.github/ISSUE_TEMPLATE/submit-problem.yml) and [contribution instructions](https://github.com/OpenRSI-Foundation/physics-commons/blob/main/CONTRIBUTING.md). Searched for 2025–2026 packing, spherical geometry and spectral inequality papers. A full-text literature search on optimal packing of congruent polygons led to [Hass and Schlafly, p. 2](https://arxiv.org/pdf/2612.01131#page=2). Followed their reference 15 to the [April preprint, p. 2](https://arxiv.org/pdf/2604.21451#page=2). Both state the fixed-size question directly. Selected it because an integer answer and explicit feasibility or exclusion evidence suffice.

Searched the web and arXiv for later work using combinations of `regular tetrahedra`, `share a common vertex`, `tetrahedron kissing`, `kissing number of the tetrahedron`, `spherical polygon packings`, `Spomer`, `21`, `22`, `upper bound` and `2604.21451`. Repeated searches with dates after the April preprint and after 1 December. Screened hits for exactly the shared-vertex condition. Some results concern touching a central solid or maximizing periodic density. Neither resolves the selected problem. The December statement is the latest explicit status identified. This is a dated search result, with possible publication and indexing delays.

## 13:35–13:43 · Live duplicate check

Fetched the two public exports directly from Physics Commons with cache revalidation requested. The founding export had an earlier generation date than the contribution feed, so also checked live issues. Hashes below refer to the downloaded bytes.

| Export | Scope | SHA-256 |
| --- | --- | --- |
| [Founding](https://openrsi.foundation/openrsi-physics/data/commons_founding.json) | Generated 2026-12-17T20:44:03Z. 5,557 problems, metadata, benchmark mapping and community sections | `dfc1fc6969e82d1fd393fbbd9e325ed0f58fc620fb9e5affc67005e3f744cf2f` |
| [Contributions](https://openrsi.foundation/openrsi-physics/data/commons_contributions.json) | Activity updated 2026-12-19. 425 problems, 1,752 solutions, 4 revisions, 1 review and activity data | `5c074698d02667ddb287e71376a57712cd5fbba7662555d5d1b65d5b81b9e254` |

Also screened the site's [index](https://openrsi.foundation/openrsi-physics/data/commons/index.json), [text](https://openrsi.foundation/openrsi-physics/data/commons/text.json), [benchmark contributions](https://openrsi.foundation/openrsi-physics/data/commons/own.json), [reviews](https://openrsi.foundation/openrsi-physics/data/commons/review.json) and [benchmark tasks](https://openrsi.foundation/openrsi-physics/data/tasks.json). Read the actual objectives for Problems 25 and 26.

For each main export, serialized each immediate record of every section, including source fields and nested contributions, and searched case-insensitively with nonletter boundaries. In maps the record key was included. Counts are matching records per term, including metadata. A record may match multiple terms.

Searched [GitHub issues](https://github.com/OpenRSI-Foundation/physics-commons/issues?q=is%3Aissue) with `repo:OpenRSI-Foundation/physics-commons is:issue "TERM" in:title,body,comments` for each row below, leaving state unrestricted. Results included 119 distinct issues, 64 open and 55 closed. No search reached the 100-result limit. Separate open and closed searches reproduced the combined sets for both 2026 IDs, Hass, Schlafly, Spomer, tetrahedra, tetrahedron, spherical triangles and common vertex.

| Term | Founding | Contributions | GitHub open | GitHub closed |
| --- | ---: | ---: | ---: | ---: |
| 2612.01131 | 0 | 0 | 0 | 0 |
| 2604.21451 | 0 | 0 | 0 | 0 |
| Hass | 0 | 0 | 0 | 0 |
| Schlafly | 0 | 0 | 0 | 0 |
| Spomer | 0 | 0 | 1 | 0 |
| Vallentin | 5 | 4 | 4 | 6 |
| de Oliveira Filho | 1 | 1 | 1 | 1 |
| Oliveira | 1 | 1 | 3 | 3 |
| Filho | 1 | 1 | 1 | 1 |
| 1005.0011 | 1 | 1 | 0 | 2 |
| Torquato | 16 | 18 | 13 | 21 |
| Jiao | 13 | 13 | 13 | 9 |
| tetrahedra | 13 | 7 | 10 | 6 |
| tetrahedron | 12 | 11 | 15 | 7 |
| tetrahedral | 20 | 11 | 12 | 15 |
| common vertex | 0 | 0 | 9 | 1 |
| share a vertex | 0 | 0 | 3 | 0 |
| sharing a vertex | 0 | 0 | 2 | 0 |
| shared vertex | 0 | 0 | 4 | 0 |
| common apex | 0 | 0 | 0 | 0 |
| spherical triangle | 1 | 1 | 2 | 1 |
| spherical triangles | 1 | 1 | 0 | 0 |
| spherical polygon | 0 | 0 | 0 | 0 |
| spherical polygons | 0 | 0 | 0 | 0 |
| equilateral spherical | 0 | 0 | 0 | 0 |
| spherical equilateral | 0 | 0 | 0 | 0 |
| kissing number | 3 | 2 | 3 | 2 |
| Tammes | 2 | 2 | 1 | 6 |

As a second check, read [the issues endpoint with state=all](https://api.github.com/repos/OpenRSI-Foundation/physics-commons/issues?state=all&per_page=100&sort=created&direction=asc&page=1) in ascending creation order. Numbered pages 1–10 returned 1,000 records through #1005. Later page numbers returned HTTP 422. Continued via GitHub issue search in ascending batches with an inclusive creation-time cursor starting at 2026-12-15T00:59:13Z, deduplicating by issue number. The second set returned 2,534 records through #3734, overlapping at #1005. Searched the 3,533 distinct returned titles and bodies as an additional check. Numbering has gaps. These counts describe visible records at retrieval time. The unrestricted keyword searches above also covered indexed comments.

### Closest matches reviewed

| Match | Reason it is distinct |
| --- | --- |
| [Problem 26](https://openrsi.foundation/openrsi-physics/#task-tetrahedra-packing), [#185](https://github.com/OpenRSI-Foundation/physics-commons/issues/185) and [#478](https://github.com/OpenRSI-Foundation/physics-commons/issues/478) | Both issues cite the 2010 context paper. Their objective is the occupied volume fraction of periodic tetrahedron packings. No shared vertex is imposed. |
| Problem 25 (Tammes spherical codes) and [#2024](https://github.com/OpenRSI-Foundation/physics-commons/issues/2024) | Maximize angular separation of points for fixed counts. The proposed objects are oriented spherical triangles of fixed side. |
| [#3599](https://github.com/OpenRSI-Foundation/physics-commons/issues/3599) | The Spomer match concerns nine cylinders touching a ball. |
| [#86](https://github.com/OpenRSI-Foundation/physics-commons/issues/86), [#561](https://github.com/OpenRSI-Foundation/physics-commons/issues/561) | Global octahedron density and volume of a constant-width body. |
| [#1624](https://github.com/OpenRSI-Foundation/physics-commons/issues/1624), [#1665](https://github.com/OpenRSI-Foundation/physics-commons/issues/1665), [#2846](https://github.com/OpenRSI-Foundation/physics-commons/issues/2846) | High-dimensional sphere contacts or spherical cap covering. |
| [#1683](https://github.com/OpenRSI-Foundation/physics-commons/issues/1683), [#472](https://github.com/OpenRSI-Foundation/physics-commons/issues/472) | A Brownian survival exponent involving a spherical triangle and a photonic design relaxation citing de Oliveira Filho and Vallentin. |

## 13:37–13:44 · Construction and tests

Used an icosahedron as a guide to two types of faces. For the first eight, cyclically permuting $(1,16,25)$ gives equal lengths and the desired half-length-squared dot products. For the other twelve, searched integer vectors of squared norm $2k^2$ close to three target directions near one face. Filtered for exact within-triple dot products and pair separation after expanding coordinate symmetries. A first search through $k=339$ did not find a passing set. Extending the range yielded the second seed at $k=367$. The [seeds](README.md#exact-construction) suffice to reproduce the certificate without the discovery search. No optimality claim is attached to this choice.

Cross-checked the [2010 paper's Fig. 5(b)](https://arxiv.org/pdf/1005.0011#page=20) for the physical context and checked its identifier and author names against all three duplicate sources. Wrote the [derivations](sources.md#independent-checks) independently of the high-precision numerical bound. All local computations used one thread with `OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 RAYON_NUM_THREADS=1`.

Ran the standard-library checks under Python 3.14.7 and captured standard output directly. Normal and optimized runs matched the [saved output](verification_output.txt) byte for byte. The generated JSON passed a separate command-line check. A count mismatch, a repeated cone as a putative 21st piece and malformed JSON each exited with status 1. All 15 built-in negative controls failed for their expected reasons. No public issue or material was created.

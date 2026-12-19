# Search and verification log

**Review date** 19 December 2026 · all times below are approximate UTC. This is a local record of actions and evidence. No issue, comment, upload or other public post was made.

## 14:11–14:14 · Selection and primary evidence

Read the assignment brief first. Checked the repository’s [problem form](https://github.com/OpenRSI-Foundation/physics-commons/blob/main/.github/ISSUE_TEMPLATE/submit-problem.yml) and [contribution guidance](https://github.com/OpenRSI-Foundation/physics-commons/blob/main/CONTRIBUTING.md). Used the form for a previously stated open problem. The form’s blob ID was `9a5cb369b79f56574f3d901474a7c4d3b5271283`.

Searched 2025–2026 literature on compact Wannier functions, flat bands, ferromagnetic spin ordering, Hubbard models and maximal Chern numbers under a hopping cutoff. Searches for “maximum possible Chern number hopping range two band bound tight binding 2026” located [Arriagada Cortés and Juričić](https://arxiv.org/abs/2609.31437v1). Opened the [paper](https://arxiv.org/pdf/2609.31437v1) and the linked [ancillary PDF](https://arxiv.org/src/2609.31437v1/anc/SM-arxiv.pdf) directly. The paper poses an all-range question in the last paragraph of its outlook. A request for a single next shell would have narrowed that question. The draft retains every shell.

Follow-up searches during the review used the exact title, `2609.31437`, `Arriagada Cortés Juričić QWZ`, `"isotropic" "maximal Chern" hopping range QWZ beyond 13th`, `"finite-range hopping" "Chern numbers" universal sharp upper bound general formula 2 bands after:2026-09-25` and variants with “arbitrary range”, “square lattice” and “proof”. Checked the arXiv history again. The results located the preprint, descriptions of it and related work on geometry or model-specific constructions. I found no later proof giving the sharp value for this family at all ranges. Literature searches can miss unindexed or differently named work.

## 14:12–14:27 · Three duplicate checks

Retrieved the two live data files directly from the Physics Commons website. These are the exact input fingerprints for this review.

| Source | Size in bytes | SHA-256 |
|---|---:|---|
| [commons_founding.json](https://openrsi.foundation/openrsi-physics/data/commons_founding.json) | 24,263,196 | `dfc1fc6969e82d1fd393fbbd9e325ed0f58fc620fb9e5affc67005e3f744cf2f` |
| [commons_contributions.json](https://openrsi.foundation/openrsi-physics/data/commons_contributions.json) | 7,539,330 | `5c074698d02667ddb287e71376a57712cd5fbba7662555d5d1b65d5b81b9e254` |

The founding file reported generation at 2026-12-17 20:44:03 UTC and held 5,557 problem records. Contributions contained 425 problems, 1,752 solutions, four revisions and one review. Both activity fields showed 19 December. I searched every section, including statements, references, solutions and metadata. The files overlap.

For [GitHub issues across both states](https://github.com/OpenRSI-Foundation/physics-commons/issues?q=is%3Aissue), I first used repository-scoped `is:issue` searches with no state restriction. Searches included quoted terms for the ID, both authors, accented and unaccented spellings, model names and topic phrases. The initial `"Chern"` search returned 20 open and 25 closed hits. The search for `"Chern" "hopping"` returned seven open and four closed hits. Neither the ID nor the two distinctive surname searches produced a hit. I reviewed the closest issue bodies.

I also read the [public REST feed with state=all](https://api.github.com/repos/OpenRSI-Foundation/physics-commons/issues?state=all&per_page=100). For high page numbers the server rejected page-only requests with HTTP 422. I continued with its pagination cursors through page 36, ending at issue 1. I excluded two pull requests and deduplicated issue 3080. A moving page boundary left a gap at [#2980](https://github.com/OpenRSI-Foundation/physics-commons/issues/2980), which I fetched individually. I added new issues #3780–#3784 from a creation-ordered GitHub search. The resulting scan covered **3,583 distinct issues, 1,879 open and 1,704 closed**, through #3784. Counts describe the retrieved records, which changed during the scan. The local feed scan covered titles and bodies. The separate GitHub search supplemented it. No claim is made about every comment or external attachment.

For the table below I counted whole-token matches after case folding, Unicode decomposition, removal of combining marks and replacement of punctuation by spaces. Thus the ID also matched as `2609 31437`. Each catalogue unit was one item of a top-level array or mapping, or an entire scalar section. For GitHub each unit was one distinct issue. A plus requires both terms within a record. All counts are per record, including the one founding taxonomy rule containing “Chern”.

| Search | Founding | Contributions | GitHub issues |
|---|---:|---:|---:|
| 2609.31437 | 0 | 0 | 0 |
| Arriagada | 0 | 0 | 0 |
| Cortés / Cortes | 2 | 3 | 3 |
| Juričić / Juricic | 0 | 0 | 0 |
| maximal Chern, maximum Chern, largest Chern, maximizing the Chern (each) | 0 | 0 | 0 |
| thirteenth neighbor | 0 | 0 | 0 |
| Qi–Wu–Zhang | 2 | 0 | 1 |
| QWZ | 1 | 2 | 6 |
| hopping range | 2 | 4 | 5 |
| Chern | 64 | 25 | 46 |
| Chern + hopping | 9 | 8 | 11 |
| Chern + finite range | 2 | 3 | 12 |
| Chern + flatness | 4 | 5 | 11 |
| Chern + shell | 2 | 2 | 2 |
| Chern + vortex | 0 | 0 | 0 |

**Closest matches reviewed.** The key distinction is what is optimized.

| Commons problem and original issue | Quantity requested there |
|---|---|
| [PC-850, #18](https://github.com/OpenRSI-Foundation/physics-commons/issues/18) | Small-gap trace-condition excess at fixed absolute degree one under a coordinatewise cutoff. |
| [PC-90317, #2935](https://github.com/OpenRSI-Foundation/physics-commons/issues/2935) | Flattening rate as the rank grows for a Chern-one projector at fixed range one. |
| [PC-90377, #3377](https://github.com/OpenRSI-Foundation/physics-commons/issues/3377) | Two-orbital spectral flatness at degree one without imposing inversion symmetry. |
| [PC-90394, #3408](https://github.com/OpenRSI-Foundation/physics-commons/issues/3408) | Flatness of a single Chern-one band with additional orbitals. |

The proposed maximum varies the degree at two fixed orbitals with a specific isotropic hopping family. Model-name hits included the [lossy half-space example](https://github.com/OpenRSI-Foundation/physics-commons/issues/970) and [nonlinear bulk–edge correspondence](https://github.com/OpenRSI-Foundation/physics-commons/issues/3781). Hits for Cortés concerned Ferri-Cortés, Román-Cortés ([#2414](https://github.com/OpenRSI-Foundation/physics-commons/issues/2414), [#2549](https://github.com/OpenRSI-Foundation/physics-commons/issues/2549)) or [electronic-structure cost estimates, #3744](https://github.com/OpenRSI-Foundation/physics-commons/issues/3744). No matching open question emerged in any of the three sources.

## 14:14 onward · Reproduction

1. Read the signed Chern convention, the mass and hopping normalizations and the exact witness coefficients from the two PDFs. Mapped their locations in [sources.md](sources.md). Kept the two outer orbits independent.
2. Implemented a separate signed-degree calculation using integer Bernstein polynomials and a periodic adaptive tiling. The first run returned every reported magnitude. A second run checked signs. The thirteenth example used 3,712 certified tiles and had degree +51.
3. Cross-checked the full hull area, reduced support areas and Table S3 arithmetic. Tested malformed rows, an incorrect ceiling, conflated orbits, missing coefficients, a gap closing and a falsely claimed witness. Checked the draft against the live form’s heading order and tested altered copies in memory.
4. Ran with Python 3.14.7 and `OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 RAYON_NUM_THREADS=1`. The [verbatim stdout](verification_output.txt) comes from `python3 -IB verify_all.py --proposal proposal.md`. All 11 deliberate failures were caught. The [README](README.md) explains the independent degree calculation and its limits.

**Disposition.** Ready for proposer review. The package contains a problem proposal and finite verification evidence. It does not claim a general solution or authorization to publish.

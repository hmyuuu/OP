# OP-0025 search and verification log

All dates below are 21 December 2026 UTC. Work was read-only online. Nothing was posted.

## Selection

- **09:30–09:37** — Read the brief first and retrieved the [Physics Commons submission form](https://github.com/OpenRSI-Foundation/physics-commons/blob/main/.github/ISSUE_TEMPLATE/submit-problem.yml), blob `9a5cb369b79f56574f3d901474a7c4d3b5271283`. Screened 2025–2026 papers on exclusion, particle exchange, spin systems and percolation. A Lee–Yang candidate already appeared as [#1709](https://github.com/OpenRSI-Foundation/physics-commons/issues/1709). A counting-statistics candidate had a [later paper claiming a proof](https://doi.org/10.5281/zenodo.25235119), whose primary PDF I opened. I also set aside a particle-exchange candidate after a counterexample appeared in the citation index and its deposit could not be verified. None contributes a scientific premise to the proposal.
- **09:37–09:43** — Checked the December [probability](https://arxiv.org/list/math.PR/2026-12?skip=0&show=1000) and [statistical mechanics](https://arxiv.org/list/cond-mat.stat-mech/2026-12?skip=0&show=1000) lists. Selected [Conjecture 8.2, p. 62](https://arxiv.org/pdf/2612.27602v1#page=62). The full dynamics, theorem and target all use the same hitting time. The [source audit](sources.md) records the page-by-page checks.
- Search strings included `"2612.27602" bootstrap "third"`, `"modified two-neighbour bootstrap percolation" "third term"`, `"Non-local third term" Hartarsky`, and the author names with `separable permutations`, `asymptotics` and `proof`. Checked results since 16 December as well as unrestricted results.
- The [OpenAlex record](https://api.openalex.org/works/W7252944243) reported zero indexed citations and its [citing works list](https://api.openalex.org/works?filter=cites:W7252944243) was empty. The [Zenodo ID search](https://zenodo.org/api/records?q=2612.27602&size=20&sort=mostrecent) returned zero. The [exact title phrase search](https://zenodo.org/api/records?q=metadata.title%3A%22bootstrap%20percolation%22&size=10&sort=mostrecent) returned nine records, none addressing this coefficient. I found no subsequent resolution. The paper is recent, so indexing delays are a real limitation.

## Live catalogue checks

Both public JSON responses were HTTP 200 and had Last-Modified 09:12:43 UTC. I parsed the complete documents and searched across all fields, including statements, evidence, sources, contributions and reviews. The founding file's internal generated field says 17 December. Its live contents include community entries checked on 21 December.

| Retrieved UTC | Snapshot | Contents | SHA-256 |
|---|---|---|---|
| 09:31:07 | [Founding](https://openrsi.foundation/openrsi-physics/data/commons_founding.json) | 5,668 problems | `7142ff10dc6b1bf8ba8ffaa05d37560123e10fb6fdd06904c359bbc2b9b17b0c` |
| 09:33:07 | [Contributions](https://openrsi.foundation/openrsi-physics/data/commons_contributions.json) | 536 problem entries and 2,112 solution entries | `554fea5d0b18e372a8c9d374059860023cd819a06a2b0df68fec5f543ac29a41` |

## GitHub checks

Searched [OpenRSI-Foundation/physics-commons](https://github.com/OpenRSI-Foundation/physics-commons/issues) with `is:issue in:title,body,comments` and no state restriction, one quoted term at a time. I also retrieved [state=all with type:problem](https://api.github.com/repos/OpenRSI-Foundation/physics-commons/issues?state=all&labels=type%3Aproblem&sort=created&direction=asc&per_page=100&page=1) across seven pages, and [state=all with new-problem](https://api.github.com/repos/OpenRSI-Foundation/physics-commons/issues?state=all&labels=new-problem&sort=created&direction=asc&per_page=100&page=1). At 09:39 the first set held 679 proposals, 667 open and 12 closed. All 85 from the second label and all 536 contributed problem numbers were in the first set.

For an independent text check, I paged through all issue types by creation time, in ascending batches of 100 with overlapping timestamps, de-duplicated by issue number. A temporary search rate limit interrupted the scan. I resumed from the last successful timestamp after a pause. The 4,296 distinct titles and bodies through 09:28:37 matched [GitHub's count for that cutoff](https://api.github.com/search/issues?q=repo%3AOpenRSI-Foundation%2Fphysics-commons%20is%3Aissue%20created%3A%3C%3D2026-12-21T09%3A28%3A37Z&per_page=1) with `incomplete_results=false`. A subsequent search added #4498 and #4499 through 09:44:01, both unrelated. The combined scan covered 2,224 open and 2,074 closed issues. The text counts below exclude comments. GitHub's indexed comment searches were supplementary.

### Matches by record

I used case-insensitive matching, Unicode NFKC normalization, dash normalization, and both spellings of neighbour. Each count is the number of matching records within a source. Entries overlap across sources.

| Query | Founding | Contributions | GitHub titles and bodies |
|---|---:|---:|---:|
| 2612.27602 | 1 | 1 | 0 |
| Hartarsky | 1 | 1 | 4 |
| Maura | 0 | 0 | 0 |
| Teixeira | 5 | 3 | 9 |
| bootstrap percolation | 2 | 1 | 1 |
| modified two-neighbour or two-neighbor | 1 | 1 | 0 |
| locality for modified | 1 | 1 | 0 |
| infection time or times | 0 | 0 | 0 |
| non-local third term | 0 | 0 | 0 |
| separable permutations | 0 | 0 | 0 |

### Closest matches and disposition

- **[PC-90518 / #3868](https://github.com/OpenRSI-Foundation/physics-commons/issues/3868)** accounts for both ID hits. In each JSON the reference to 2612.27602 is marked `background`. The issue itself asks whether eventual occupation tends to one at a positive blocking probability proportional to the square of the initial density divided by its logarithmic factor. Setting blocking to zero loses that threshold question. Eventual occupation alone gives no third-order estimate for the time to reach the origin. The new target is a different limit.
- [PC-654](https://openrsi.foundation/openrsi-physics/#commons/PC-654) concerns zero-temperature Ising fixation. The Hartarsky hits concern tilings and dimer moves, including [#253](https://github.com/OpenRSI-Foundation/physics-commons/issues/253). Teixeira hits cover gravitational fields, coding, sampling, dipoles and thermodynamics. The two labelled proposals in that surname search were [#544](https://github.com/OpenRSI-Foundation/physics-commons/issues/544) and [#1794](https://github.com/OpenRSI-Foundation/physics-commons/issues/1794).
- Broader GitHub searches for `Conjecture 8.2`, `third term`, `modified bootstrap`, `infection of the origin` and `bootstrap growth` yielded no equivalent question. The ID search alone would have missed the shared background reference in the catalogues.

## Verification

All computations used one thread with `OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 RAYON_NUM_THREADS=1`. Ran Python 3.14.7 with the standard library. Captured stdout directly in [verification_output.txt](verification_output.txt). A second run with optimization produced byte-identical output. Separate malformed drafts with a missing heading, a wrong power and a non-strict inequality each exited 1. The offline checks establish transcription and finite consistency. The proposed asymptotic result remains a question for expert proof review.

**Disposition** — No duplicate or resolution found within the searches above. The draft leaves identity, licensing and credit decisions with the contributor.

STATUS: READY_TO_PROPOSE

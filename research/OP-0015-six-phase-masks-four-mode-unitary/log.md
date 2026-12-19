# OP-0015 research log

Research window on 19 December 2026 UTC (19–20 December in Taipei). Times below are UTC, rounded to minutes. All external actions were reads. No public issue, comment, repository, upload or message was created.

## Selection and literature check

- **15:59–16:02** Read the brief first. Checked the [contribution instructions](https://github.com/OpenRSI-Foundation/physics-commons/blob/main/CONTRIBUTING.md) and [issue form](https://github.com/OpenRSI-Foundation/physics-commons/blob/main/.github/ISSUE_TEMPLATE/submit-problem.yml). Screened recent work on super-resolution of point sources, scattering and phase-only wavefront control. Preferred a finite optical synthesis question with an explicit open statement and an exact test case.
- **16:02–16:04** Followed the fixed Fourier mixer literature to [Álvarez-Vizoso and Barral v3](https://arxiv.org/abs/2510.19397v3). Opened the [primary PDF](https://arxiv.org/pdf/2510.19397v3) directly, checked the title, version, date and printed equations, and rendered pages 4, 7 and 8 locally to check conjugation bars, daggers and the paired basis. The PDF download was 501,794 bytes with SHA-256 `aefaa96ed91f76cb990e494643c713a6f004b132299ad281c40e73e56b406f85`. The v3 text specifically asks about six masks. Its optics cross-list and optical implementation in Eq. (1) support a question about classical coherent wavefronts. No quantum state inference, coding or tomography is involved.
- **16:04–16:08** Followed reference 60 to [Pereira et al.](https://doi.org/10.1103/PhysRevA.111.062603), checked the [version record](https://arxiv.org/abs/2002.01371v5), [author PDF](https://arxiv.org/pdf/2002.01371v5) and [publisher page](https://journals.aps.org/pra/abstract/10.1103/PhysRevA.111.062603). The comparison is numerical. Rechecked the algebra as recorded in [sources.md](sources.md).
- Searched for follow-up results using the primary ID, author names, the title phrase “Fourier absorption”, “six masks” with “four-mode” or “universality”, “six phase masks” with “U(4)”, “N+2” with Fourier phase decomposition, and “circulant” with “diagonal”, “unitary”, “4x4” and “six factors”. Included searches restricted to arXiv and searches after 2 November 2026. I found no subsequent exact coverage proof or certified obstruction for six unrestricted masks with five identical four-mode DFTs. This is a dated literature search.

## Live catalogue checks

Downloaded both JSON files from the public site around 16:00–16:01. Searched decoded text across all top-level sections including sources, evidence, solutions, revisions and community entries. Normalized accents and case, tested common hyphen and space variants and inspected neighboring matches. Counts below refer to these snapshots.

| Live data | Scope | SHA-256 |
|---|---|---|
| [Founding catalogue](https://openrsi.foundation/openrsi-physics/data/commons_founding.json) | 24,325,293 bytes, 5,559 problem rows, generated 2026-12-17 20:44:03 UTC | `4cc639f624dea5361630b52de7565ef1417f464f8b59b771fb819c7c397caa4c` |
| [Contributions](https://openrsi.foundation/openrsi-physics/data/commons_contributions.json) | 7,605,407 bytes, 427 problems, 1,767 solutions, 4 revisions, 1 review, 14 activity records | `14af737fbefe290889b83a2e21d37b7781196564ef233811727ab25ccdd4a5a4` |

- Both files gave zero occurrences for the primary ID 2510.19397, Vizoso (including Álvarez-Vizoso), Barral, the comparison ID 2002.01371 and the comparison journal DOI suffix PhysRevA.111.062603. For the other surnames Pereira, Rojas, Lima, Delgado, Cañas and Cabello the normalized occurrence counts were respectively 1/0, 0/0, 2/1, 0/0, 0/0 and 5/0 in founding/contributions. The hits concern polymers, spacetime backreaction, Bell correlations or nonlocal games.
- Neither file matched phase mask(s), six masks, Fourier absorption, Fourier mixer(s), Fourier interferometer, Fourier multiport, four-mode Fourier, layered programmable, programmable interferometer or unitary circulant in either word order. I also checked phase planes, wavefront shaping, MPLC, multi-plane light conversion, DFT, Fourier and optical terms in proximity to device and factorization terms.
- [PC-1422](https://openrsi.foundation/openrsi-physics/#commons/PC-1422) and [PC-2923](https://openrsi.foundation/openrsi-physics/#commons/PC-2923) concern resolving two sources. [PC-90048](https://openrsi.foundation/openrsi-physics/#commons/PC-90048) optimizes a defocused aperture. [PC-90382](https://openrsi.foundation/openrsi-physics/#commons/PC-90382) concerns MINFLUX pupil symmetry. [PC-90388](https://openrsi.foundation/openrsi-physics/#commons/PC-90388) counts tomography settings. Their variables and success criteria differ from fixed-depth synthesis of an arbitrary four-mode unitary.

## GitHub issues, both states

**16:02–16:11.** Searched [OpenRSI-Foundation/physics-commons](https://github.com/OpenRSI-Foundation/physics-commons/issues?q=is%3Aissue) with `repo:OpenRSI-Foundation/physics-commons is:issue in:title,body,comments` and no state restriction, which includes both open and closed issues. Also used the [REST listing with state=all](https://api.github.com/repos/OpenRSI-Foundation/physics-commons/issues?state=all&sort=created&direction=asc&per_page=100&page=1). Returned counts for selected queries follow. Each term in a row was searched separately unless joined by “and”.

| Query | Returned | Review |
|---|---:|---|
| 2510.19397, 2510.19397v3, 19397v3 | 0 each | The index missed a citation in #131. Direct comment review caught it. |
| Álvarez-Vizoso, Alvarez-Vizoso, Vizoso, Barral | 1 each | #131 only |
| Fourier absorption, Fourier mixers, layered programmable, six-mask and Fourier | 0 each | No indexed match |
| Fourier interferometers, DFT and masks, minimum optical depth | 1 each | #131 only |
| phase masks | 3 | #131, #1909 and #2825. The last two review unrelated width and spectral problems. |
| six masks, Fourier and masks, Fourier and six and masks | 8, 9, 2 | Checked titles and relevant text. No six-mask optical coverage question. |
| phase-only, four-mode, phase planes, MPLC | 80, 38, 5, 1 | Broad searches included unrelated optics and other fields. |
| 2002.01371, Pereira, Rojas, Cañas, Canas | 0 each | No indexed match |
| Lima, Delgado, Cabello | 4, 1, 4 | Unrelated subjects including percolation, fractons and Bell problems |

As a cross-check, the closed-only searches for phase masks, Barral and 2510.19397 returned zero. Other unfiltered queries returned both states. GitHub search tokenizes punctuation, so absence from a single query is weak evidence.

**Direct screening.** The public REST listing returned the first 500 entries before HTTP 403 responses interrupted pagination. I continued through the GitHub connector with successive creation-time windows, newest first, 100 issues per window and no state filter. After a temporary rate limit I waited, then resumed from the prior cutoff. The 32 windows returned 3,200 distinct issues, including 94 from the REST set. I screened titles and bodies for the primary identifier, surnames and topic combinations. Together the scans covered 3,606 distinct issues through #3807 (1,874 open and 1,732 closed). A last chronological search also found #3808 and #3809, both unrelated solutions.

There were 201 unused or unavailable numbers in the combined results through #3807. A direct check of #1550 returned 404. Of those 201 numbers, 103 also occurred as solution keys in the contributions file and none as problem keys. The counts describe the returned public records. Comments were searched by keyword, with a full direct read of the closest thread. No claim of access to deleted or unindexed material is made.

**Closest case.** Read [#131](https://github.com/OpenRSI-Foundation/physics-commons/issues/131) and all four comments. The issue remains open with the label `not-accepted`. The [decision](https://github.com/OpenRSI-Foundation/physics-commons/issues/131#issuecomment-7403798072) and [clarification](https://github.com/OpenRSI-Foundation/physics-commons/issues/131#issuecomment-7670424232) identify the counterexample to the all-even $N+1$ conjecture at four modes and five masks. The suggested refinement asks for a spectral distance at that depth. The proposed exact six-mask problem is logically distinct. The same swap is reachable at six masks. Neither possible six-mask verdict would change the five-mask counterexample.

**Conclusion.** No duplicate of the exact six-mask question was identified in either live catalogue or the all-state issue checks. The open statement is explicit in the primary paper.

## Reproduction and limits

- **16:04–16:10** Checked the note 74 swap, then built an exact standard-library verifier. Direct multiplication also confirmed every permutation at six masks. The proof checks in the source notes cover the continuous steps. No general six-mask verdict is claimed.
- Used `OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 RAYON_NUM_THREADS=1` throughout local computations. No worker pools or large allocations were needed. The [README](README.md) gives the command producing [the verbatim output](verification_output.txt). Checked a valid JSON witness and a one-entry change separately, including nonzero failure status. A second run with Python optimization enabled matched the saved output byte for byte.
- This is a local proposal package. No contributor name was inferred and no publication or credit terms were accepted. Only this research summary is included. The session was not exported.

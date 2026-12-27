# CHAL-0003 audit log

27 December 2026. Times are UTC. This is a condensed record of reproducible actions and outcomes. No content was posted. Original research papers, catalogue downloads and issue payloads are excluded from the deliverables.

## Scope and exclusions

1. Read the brief first. Used only the supplied challenge and chat workspaces for local data. All computations used one process per check with `OMP_NUM_THREADS=1`, `OPENBLAS_NUM_THREADS=1` and `RAYON_NUM_THREADS=1`. No large memory job or worker pool was needed.
2. Read the public repository README and issue form. Searched the [live catalogue index](https://openrsi.foundation/openrsi-physics/data/commons/index.json) and [summaries and tags](https://openrsi.foundation/openrsi-physics/data/commons/text.json), 11,257 rows. Filtered titles, summaries and tags for estimation, Fisher information, Cramér–Rao bounds, sensing, spin squeezing, routing, pulse design, quantum feedback and open dynamics. Excluded PC-7697, tomography and measurement-design work as independent targets. PC-90531 is about persistence of a precision gap with increasing copy count.
3. Retrieved 85 individual HTML cards, each at `https://openrsi.foundation/openrsi-physics/commons/p/PC-NNNNNN/` with a zero-padded number. Screened both Founding and Community cards. Discarded the following 11 prior challenge targets, including closed cases.

| Previously challenged PC | Issue numbers |
|---|---|
| 357, 360, 384 | 4525, 4527, 4636 |
| 1382, 2573, 2715 | 8325, 4661 and 6306, 2100 |
| 3840, 5157, 12686 | 7668, 8265, 2914 and 6209 |
| 90012, 90549 | 2165, 5146 |

The other 74 cards in the screen were

- **Founding (58)**  377, 1086, 1286, 1383, 1386, 1389, 1390, 1422, 1425, 1426, 1427, 1430, 1431, 1432, 1433, 1434, 1552, 2574, 2575, 2920, 2921, 3082, 3400, 3401, 3402, 3403, 3404, 3405, 3406, 3407, 3408, 3841, 3843, 4280, 5158, 5162, 5593, 5594, 5710, 5963, 5964, 5965, 5966, 6178, 6218, 6934, 6935, 6974, 7284, 7824, 8213, 8341, 8890, 11596, 13093, 15135, 15521, 15675.
- **Community (16)**  90063, 90121, 90183, 90187, 90277, 90399, 90469, 90476, 90531, 90612, 90633, 90916, 90983, 91065, 91070, 91133.

The screen is broader than the single completed challenge. For example, the two star-routing cards require different evaluation. PC-90612 is exact worst-case permutation routing with unrestricted local strength. PC-6178 allows error 1/16 for a fixed register swap and bounds local terms. The routing papers [Yin et al.](https://arxiv.org/pdf/2402.07990), [Devulapalli et al.](https://arxiv.org/pdf/2505.16948) and [published version](https://tsapps.nist.gov/publication/get_pdf.cfm?pub_id=958987) did not justify merging those tasks. Post-check-date community progress was never taken as pre-check evidence.

## Priority and duplicate checks

- At 14:43 retrieved the live PC-90531 page and read the best-known entry, sources, statement and reports. At 14:49 checked the corresponding JSON fields. At 15:05 fetched the page and JSON again and found the full PC-90531 JSON object unchanged.
- Read all twelve listed PC-90531 papers directly as PDFs and checked the first-edition example linked through the later review. The Gu PDF served by the author had a 27 December build date. Located the 13 December publication commit, compared its PDF to a second same-day snapshot byte by byte and verified the published SHA-256. Used the archived theorem and equations, avoiding any inference from a cover date alone.
- Queried the repository with no state restriction through the GitHub connector and with `state=all` through the public REST API. Read the three issue threads and all eight comments. The earlier request to correct the NH block definition had already been addressed. No maintainer correction to the record was found.
- Initial access to the label endpoint hit an API quota. After reset, followed the [all-state challenge list](https://api.github.com/repos/OpenRSI-Foundation/physics-commons/issues?state=all&labels=type%3Achallenge&per_page=100&page=1) through all 12 pages from 15:05:31 to 15:07:50. The 1,136 distinct issues comprised 131 open and 1,005 closed. Searching titles and bodies for 90531, Nagaoka, two-copy-estimation and gap persistence produced no hit. The separate all-state issue searches and links are in sources.md.
- Selected the record category. The requested fix concerns a pre-proposal public result. No challenge relies on a gated checker, unpublished answer, or the date of a later accepted solution.

## Verification

Read the six-page first edition and reconstructed the support argument. The script uses a rational square-root representation and one-sided bounds for signs. For the strict obstruction, multiplying by $p(1-p)(1+p)$ makes all entries polynomials. The stationarity residual has degree at most $(3,1)$ and the commutator residual at most $(4,2)$ in $(p,\eta)$. The script evaluates the cleared polynomials, including at grid points where the original rational expressions would be undefined. No division by a grid variable occurs. Polynomial identity and the interval argument then apply at the actual root, where the denominator is positive.

The default run returned 0. The saved verification_output.txt contains stdout only. Runs with -O and -OO returned 1 before the checks. Each mutation was separately invoked and returned 1. The endpoint mutation destroys a score identity, the cost mutation drops one bit’s information, and the corner mutation destroys the commutator identity. The optional first-edition PDF and live shard checks passed. Giving the verifier the regenerated five-page PDF or a modified best-known field caused the expected rejection. The final all-state query again found exactly the same three issues and zero matching challenges. Mathematical implications requiring compactness, local re-centering and dilation are proved in the draft.

## Coverage limits

All evidence for PC-90531 is directly accessible and was opened. The other cards were screened for leads. The broader PDF sweep was incomplete. Several large files closed mid-transfer, some publisher links restricted access, and some API retries failed. The affected large arXiv files included 2510.20392, 2604.01291, 2102.04473, 2609.07892, 2511.20797, 2605.05434, 2311.09474, 2310.07198, 2610.07393 and 2612.16621. Direct byte-range requests recovered opening pages for screening. Several legacy journal PDFs cited as background on the pulse cards could not be fully retrieved either. No claim about any such paper supports this challenge. The screen does not certify the absence of other defects.

This log is a summary. No full session export was accessed outside the authorized workspaces. The issue form’s publication and credit choices remain with the contributor.

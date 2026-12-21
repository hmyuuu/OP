# OP-0028 activity log

21 December 2026, UTC. Times are rounded to minutes. This is a redacted record of actions, public sources and reproducible checks. All online activity was read-only. No uploads, comments, issues or messages to third parties were made.

## Search and verification

| Time | Activity |
|---|---|
| 12:42–12:44 | Read the supplied brief first. Retrieved the [issue form](https://github.com/OpenRSI-Foundation/physics-commons/blob/main/.github/ISSUE_TEMPLATE/submit-problem.yml), the repository’s [participation guide](https://github.com/OpenRSI-Foundation/physics-commons/blob/main/join.txt), the two required live datasets and the additional problem list. A sandbox DNS error on the first request was resolved with approved public downloads. |
| 12:44–12:47 | Searched arXiv abstracts and full text for flat bands, periodic graphs, magic angles, topology and interacting lattice models. Dropped a graph-cover comparison after checking the [original question on p. 3](https://arxiv.org/pdf/2508.17332#page=3) against the [affirmative answer in Theorem 7 on p. 3](https://arxiv.org/pdf/2510.05041#page=3). Also found a [new paper claiming a chiral quantization law](https://arxiv.org/pdf/2612.22737#page=1) after an [earlier statement that spacing remained open](https://arxiv.org/pdf/2612.06926#page=4). |
| 12:46–12:51 | Started GitHub checks. The connector initially had transport errors. A public list request returned the most recent 1,000 issues across ten pages. Deeper page-number requests received HTTP 422. Switched to repository-wide keyword searches, which succeeded after retries. |
| 12:47–12:51 | Located [Huang and Stubbs, Section 5](https://arxiv.org/pdf/2608.31147v1#page=17). Checked the PDF directly and inspected rendered pages for the complex phases, projections, kernel threshold and Taylor coefficients. Searched for follow-ups by author, identifier, model name and alternate spellings. |
| 12:51–12:55 | Screened all decoded registry sections and inspected nearby statements. Checked the [Becker–Zworski PDF](https://arxiv.org/pdf/2308.11555v1#page=9) directly and matched its [DOI metadata](https://api.crossref.org/works/10.1063/5.0174062). Extended the searches to the second paper’s ID and surnames. |
| 12:55–12:59 | Drafted one question. Implemented an offline sparse polynomial calculation over rational coefficients. Reconstructed the original harmonics, zero-mode recurrence and local obstruction. Compared all twelve issue headings with the live form. |
| 12:59–13:01 | Tested every deliberate mutation as a separate failing process. Cross-checked surname search pagination, repeated the main keyword checks and re-read the fixed-momentum Fredholm argument on [page 12](https://arxiv.org/pdf/2608.31147v1#page=12). |
| 13:01 onward | Wrote the source audit and replay guide, captured unedited verifier output and compared the saved run with a second execution. |

## Search details

The GitHub query scope was `repo:OpenRSI-Foundation/physics-commons is:issue` with both open and closed states. The [REST search](https://api.github.com/search/issues?q=repo%3AOpenRSI-Foundation%2Fphysics-commons%20is%3Aissue%20%22Huang%22&state=all&sort=created&order=asc&per_page=100) used `state=all` without an is:open or is:closed restriction. The [local query table](audit/github.tsv) preserves the terms, totals, state splits and issue numbers for successful searches. The local list sample spans issues 3597–4596, with 727 open and 273 closed. Only the supplementary list sample was limited to those numbers.

The surname Huang exceeded the connector’s 100-result cap. Searches split by creation date returned 25 before 15 December, 59 on 15–18 December, 83 on 19 December, 50 on 20 December and 2 on 21 December. The union contained 219 unique IDs. Three REST pages in relevance order initially repeated one issue. Repeating in ascending creation order gave 100, 100 and 19 records, each page reporting complete results. The resulting ID set exactly matched the five connector searches. None of the topical overlaps asked the proposed question. [Sources and comparisons](sources.md) give the detailed counts and nearest matches.

For a local rerun on the saved public registry snapshots, use `python3 -I -B -S audit/screen.py` with the same thread settings as below. This supplementary script regenerates hit lists in the audit directory. It does not refresh online search results. The independent verifier needs no audit files.

## Snapshot fingerprints

| Direct resource | SHA-256 of downloaded bytes |
|---|---|
| [Founding](https://openrsi.foundation/openrsi-physics/data/commons_founding.json) | `d3b3643ccdf2e02b5423d3fba2f736fb7d87bf9e2f31c9c9c1c5c3ed97a486aa` |
| [Contributions](https://openrsi.foundation/openrsi-physics/data/commons_contributions.json) | `237d0f73b1a59fde548b4db72a52eaa3cb3f034af148b94d7572ac44b752b3a5` |
| [Other problems](https://openrsi.foundation/openrsi-physics/data/commons.json) | `4247d7b39091bc02a3a25cd06edf4345b0d0eb97e66ded801c3e666c8376b00f` |
| [Huang–Stubbs v1](https://arxiv.org/pdf/2608.31147v1) | `e0e6de4b128b5421ff420f4246826aade6b89e79b953b31d0077865335c937ec` |
| [Becker–Zworski v1](https://arxiv.org/pdf/2308.11555v1) | `65f0d2b2910d75872c2221f4a58d6eaf55f3c559d01addd53e1c886268ca0790` |

The GitHub connector reported form blob `9a5cb369b79f56574f3d901474a7c4d3b5271283`. The [local form copy](audit/submit-problem.yml) provided the field labels and checkbox text.

## Computation record

Python 3.14.7, standard library only. All computation was single-threaded. The capture command was

```sh
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 RAYON_NUM_THREADS=1
python3 -I -B -S verify_all.py > verification_output.txt
```

The default run exited 0. Each `--inject` invocation exited 1 with the intended rejection. The five mathematical faults were harmonic, reflection, conjugation, coefficient and minimum. The seven draft faults were title, heading, threshold, momentum, adjoint, citation and consent. The math-only run passed without loading proposal text. Optimized Python produced identical output. The verifier checks a local ingredient of the known result and the draft’s structure. The resolution of the open problem remains a matter for expert proof review.

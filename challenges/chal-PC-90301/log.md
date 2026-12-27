# CHAL-0005 audit log

Work began 27 December 2026 and finished 28 December 2026 in Asia/Taipei. This is a concise record of the public research and calculations. No issue was submitted.

## Screening

1. Read BRIEF.md, then checked the public [catalogue](https://openrsi.foundation/openrsi-physics/data/commons/index.json) and the [challenge form](https://github.com/OpenRSI-Foundation/physics-commons/blob/main/.github/ISSUE_TEMPLATE/challenge-problem.yml). Used the full public cards to review candidates in the permitted fields. Excluded the three specified IDs from selection and avoided the estimation, metrology and control topics. This was a targeted screen.
2. Checked potentially disqualifying model differences. The [pure-state tomography paper](https://arxiv.org/pdf/2601.04444) permits the nonadaptive Pauli measurements specified by PC-90299. The [Bell paper](https://arxiv.org/pdf/2008.10100#page=2) makes every Alice setting relevant as required in PC-9857. Direct enumeration of the Clifford action for PC-90162 agreed with its proposed benchmark for two through nine qubits. These checks gave no basis for a challenge.
3. Compared PC-90301 with its original proposal and the cited 2010 PDF. Used pdftotext for the section text and checked rendered pages 11 and 12 because plain-text extraction lost the strict inclusion glyph. The paragraph following Eq. (18) identifies the missing guarantee. Checked Section IV of the 2012 paper and located the all-input result in the 2013 paper. Verified the row and column visually in Table I. See [sources.md](sources.md).

## Duplicate check

Searched OpenRSI-Foundation/physics-commons issues through the GitHub connector on 28 December 2026 Taipei time. Searches covered all states by omitting the state filter and were cross-checked with separate open and closed queries.

| Search | Result |
|---|---|
| [PC-90301 in titles, bodies and comments](https://github.com/OpenRSI-Foundation/physics-commons/issues?q=is%3Aissue%20%22PC-90301%22%20in%3Atitle%2Cbody%2Ccomments) | Zero open, two closed |
| [PC-90301 and the challenge tag](https://github.com/OpenRSI-Foundation/physics-commons/issues?q=is%3Aissue%20%22PC-90301%22%20%22%5BChallenge%5D%22) | No results |
| [PC-90301 with the challenge label](https://github.com/OpenRSI-Foundation/physics-commons/issues?q=is%3Aissue%20label%3Atype%3Achallenge%20%22PC-90301%22) | No results |
| Padded ID PC-090301 and separate searches for the two arXiv numbers 1006.2502 and 1310.4790 | Only the original proposal matched the 2010 identifier |

Reviewed [#2888](https://github.com/OpenRSI-Foundation/physics-commons/issues/2888) and [#3064](https://github.com/OpenRSI-Foundation/physics-commons/issues/3064), including all four comments. The former is the accepted proposal. The latter adds a norm obstruction and special cases for the all-powers question. Neither records this correction. The published field still contains the attribution.

## Exact checks

Ran the Python verifier single-threaded, first with the optional source snapshots and then offline. All four source digests matched. For 4/7, local unitary covariance reduces pure two-qubit inputs to Schmidt form. The partial-transpose coupling is bounded by half the squared contraction, attained at equal Schmidt weights. The worst margin is 1/196, whereas the three-party GHZ expectation is −25/2744. For 7/15 the convex identity holds on all 64 matrix units and the normalized Choi partial transpose has expectation −1/10.

The checks support a correction to the source of the finite-power theorem. Neither finite calculation establishes an all-powers counterexample. No checker, private data, hidden answers or unpublished tests were used.

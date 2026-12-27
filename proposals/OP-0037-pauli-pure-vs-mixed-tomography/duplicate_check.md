# Duplicate check for universal pure-state uniqueness under Pauli measurements

**Result — zero matching problems found.** Checked on 28 December 2026, Asia/Taipei (27 December UTC). The comparison was the implication from injectivity on **all** pure states to uniqueness against all density matrices, for every fixed subset of Pauli expectation values. I also looked for the equivalent rank-two versus one-positive-eigenvalue formulation and for the four-qubit case.

## Live Physics Commons catalogs

Both final GETs returned HTTP 200 and parsed as complete JSON. The response dates were 17:21:52 and 17:22:25 UTC respectively on 27 December. The checksums are over decompressed bytes.

| Public file | Records inspected | Bytes and SHA-256 |
| --- | --- | --- |
| [commons_founding.json](https://openrsi.foundation/openrsi-physics/data/commons_founding.json) | 11,261 problems including community entries, plus 14 other top-level fields | 61,020,923 · `4009342c5b0915be77fddf209069291ded6169006e39839b1520ae0ee296f35e` |
| [commons_contributions.json](https://openrsi.foundation/openrsi-physics/data/commons_contributions.json) | 1,187 problem records, 6,163 solutions, 2 revisions, 6 reviews and activity | 28,151,379 · `a50273b7f4687463d1f3a7aa08a91b8fe28dfd33e09abda02a7f42d42be08f07` |

The founding export's internal `generated` field was `2026-12-24T09:56:37Z`. Both full exports had HTTP Last-Modified 27 December 2026, 17:20:12 UTC. The current [split index](https://openrsi.foundation/openrsi-physics/data/commons/index.json) matched all 11,261 titles by problem number. The [summary and tag file](https://openrsi.foundation/openrsi-physics/data/commons/text.json) had the same ID set. The exports overlap, so their counts cannot be added to obtain a total of unique problems.

Each record was searched as `json.dumps(record, ensure_ascii=False).casefold()` across all fields, including statements, sources and nested data. Each table cell counts records with at least one match. A plus sign joins conditions within the same record. Quoted phrases, identifiers and stems are literal substrings. The five surnames and the two acronyms use complete tokens from `[a-z]+`. Each entry on a grouped zero row was queried separately.

| Catalog query | Founding problems | Contributed problems | Contributed solutions |
| --- | ---: | ---: | ---: |
| `10.1103/physreva.109.022425`, `109.022425`, `2305.10811` | 0 | 0 | 0 |
| `10.1103/p7kb-k52j`, `2501.00327`, `2610.12320` | 0 | 0 | 0 |
| `"unique determinedness"`, `udp`, `uda`, `"omitted pauli"` | 0 | 0 | 0 |
| `"quartic certificates"` | 1 | 1 | 0 |
| `zhang` | 964 | 461 | 897 |
| `zhu` | 73 | 19 | 42 |
| `zeng` | 16 | 4 | 10 |
| `li` | 346 | 81 | 175 |
| `sun` | 373 | 17 | 122 |
| `zhang + pauli + tomograph` | 9 | 5 | 2 |
| `zhu + pauli + tomograph` | 0 | 0 | 0 |
| `zeng + pauli + tomograph` | 0 | 0 | 0 |
| `li + pauli + tomograph` | 3 | 1 | 1 |
| `sun + pauli + tomograph` | 0 | 0 | 0 |
| `"pauli tomography"` | 2 | 0 | 6 |
| `"pauli measurements"` | 27 | 6 | 8 |
| `"pure-state tomography"` | 1 | 1 | 2 |
| `"pure state tomography"` | 1 | 1 | 0 |
| `pauli + tomograph` | 16 | 9 | 11 |
| `pauli + pure + tomograph` | 4 | 2 | 1 |
| `pauli + uniqueness + tomograph` | 2 | 1 | 0 |
| `pauli + uniquely + determined` | 3 | 2 | 0 |
| `pauli + four-set` | 3 | 0 | 1 |
| `pauli + pure + state + mixed` | 35 | 12 | 5 |
| `pauli + pure-state + mixed-state` | 2 | 0 | 0 |
| `"strictly complete" + tomograph` | 0 | 0 | 0 |
| `pauli + "phase retrieval"` | 1 | 1 | 0 |

The same identifier, acronym and unique-determinedness queries had zero matches in the other top-level fields and the split title/summary/tag records. The generic phrase “quartic certificates” found PC-90046, [issue 846](https://github.com/OpenRSI-Foundation/physics-commons/issues/846), on a Bessis–Moussa–Villani inequality.

## GitHub issues, both states

The GitHub connector searched [OpenRSI-Foundation/physics-commons issues](https://github.com/OpenRSI-Foundation/physics-commons/issues) with the exact prefix `repo:OpenRSI-Foundation/physics-commons is:issue ` followed by each suffix below. Searches had no state restriction, equivalent to `state=all`. Each returned fewer than the 100 requested results. Counts are grouped by returned state. For rows marked “yes”, I also repeated the query separately with `state=open` and `state=closed` and checked the union of issue numbers against the unrestricted result. All agreed.

| Exact search suffix | Open | Closed | Both states rerun |
| --- | ---: | ---: | --- |
| `"10.1103/PhysRevA.109.022425"` | 0 | 0 | yes |
| `"PhysRevA.109.022425"` | 0 | 0 | — |
| `"2305.10811"` | 0 | 0 | yes |
| `"2610.12320"` | 0 | 0 | yes |
| `"Zhang" "Pauli" "tomography"` | 0 | 14 | yes |
| `"Zhu" "Pauli" "tomography"` | 0 | 0 | yes |
| `"Zeng" "Pauli" "tomography"` | 0 | 0 | yes |
| `"Li" "Pauli" "tomography"` | 0 | 3 | yes |
| `"Sun" "Pauli" "tomography"` | 0 | 1 | yes |
| `"unique determinedness"` | 0 | 0 | yes |
| `"Quartic Certificates"` | 0 | 1 | — |
| `"UDP"` | 0 | 0 | yes |
| `"UDA"` | 0 | 0 | yes |
| `"Pauli tomography"` | 0 | 12 | yes |
| `"Pauli measurements"` | 2 | 35 | yes |
| `"pure-state tomography"` | 0 | 7 | yes |
| `"Pauli measurement scheme"` | 0 | 0 | yes |
| `"Pauli" "uniqueness"` | 1 | 29 | — |
| `"omitted Pauli"` | 0 | 2 | — |
| `"UDP implies UDA"` | 0 | 0 | — |
| `"10.1103/p7kb-k52j"` | 0 | 0 | yes |
| `"2501.00327"` | 0 | 0 | yes |
| `"pure state" "tomography" "Pauli"` | 0 | 5 | yes |
| `"quartic" "Pauli" "tomography"` | 0 | 1 | yes |
| `"Pauli" "pure state" "mixed state"` | 0 | 17 | — |
| `"Zhang" "Zhu" "Zeng"` | 0 | 2 | — |
| `"uniquely determined" "Pauli"` | 0 | 2 | yes |
| `"rank-two" "Pauli" "tomography"` | 0 | 2 | yes |
| `"uniquely determining" "pure states"` | 0 | 0 | yes |
| `"Zhang" "Pauli" "pure state"` | 1 | 17 | — |
| `"rank-one" "strictly complete"` | 0 | 0 | — |
| `"four-set" "Pauli"` | 1 | 8 | — |

The combined searches yielded 120 distinct issues. No title or body in that union contained a source identifier, the phrase “unique determinedness”, or either standalone acronym. An additional unfiltered `repo:OpenRSI-Foundation/physics-commons is:issue` search sorted by creation time descending returned the latest 100 issues, numbers 10837 through 10738. I screened them for the identifiers, acronyms, Pauli and tomography. None matched the proposed problem. A supplemental unauthenticated REST request for `/repos/OpenRSI-Foundation/physics-commons/issues?state=all&per_page=100&page=1` was rate-limited (403). The successful connector searches above cover both states. These results are limited to the records indexed at the time of the search.

## Closest hits and disposition

| Record | Distinguishing feature |
| --- | --- |
| [PC-90299, issue 2885](https://github.com/OpenRSI-Foundation/physics-commons/issues/2885) | Number of copies for estimating low-rank states to prescribed accuracy using Pauli product settings. The proposed problem asks for exact identifiability with fixed expectation data. |
| [PC-90528, issue 3721](https://github.com/OpenRSI-Foundation/physics-commons/issues/3721) | Number of settings covering all small marginals. Coverage does not decide uniqueness of every global pure state against mixtures. |
| [PC-90388, issue 3386](https://github.com/OpenRSI-Foundation/physics-commons/issues/3386) and [PC-90384, issue 3367](https://github.com/OpenRSI-Foundation/physics-commons/issues/3367) | Unitary settings and quadrature phase retrieval on a continuous space. Both concern distinguishing pure states with different measurement models. |
| [Issue 7738](https://github.com/OpenRSI-Foundation/physics-commons/issues/7738) | Positivity gains in two-qubit process certification with a unitary target and trace-preserving constraints on Choi matrices. |
| [Issue 2939](https://github.com/OpenRSI-Foundation/physics-commons/issues/2939) | Copy complexity of shadow tomography for a list of effects. |

The live [problem form](https://github.com/OpenRSI-Foundation/physics-commons/blob/main/.github/ISSUE_TEMPLATE/submit-problem.yml) had blob `a53bbbec0db3f14e4cda497fbd47214b9852b8d1`. The path `.github/ISSUE_TEMPLATE/new-problem.yml` returned 404. The draft preserves all twelve requested headings and the live form's confirmation and credit wording. License and personal consent decisions remain for the proposer.

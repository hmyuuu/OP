# OP-0010 research and verification log

19 December 2026, UTC. This is a research summary. No public action was taken.

## Selection and literature search

- **13:48–13:50** Read the brief first. Checked the [repository](https://github.com/OpenRSI-Foundation/physics-commons), [guide](https://github.com/OpenRSI-Foundation/physics-commons/blob/main/CONTRIBUTING.md) and [Submit a problem template](https://github.com/OpenRSI-Foundation/physics-commons/blob/main/.github/ISSUE_TEMPLATE/submit-problem.yml) (Git blob 9a5cb369b79f56574f3d901474a7c4d3b5271283). Searched recent arXiv material on particle exclusion, deposition, spin models and percolation inequalities. The [January 2026 abstract](https://arxiv.org/pdf/2601.00291#page=1) explicitly poses the square-lattice axis question. Selected that example alone.
- **13:50–13:54** Checked the cited preprints and their arXiv histories, rendered the key pages, and checked both journal records. The [source notes](sources.md) separate the graph-distance, componentwise and axial questions. In particular, the word “cannot” in the 2026 title refers to counterexamples in other settings. The 2015 finite-cluster estimate near 1 was excluded from the evidence for full connectivity there.
- Searched general web and arXiv results for later proofs, disproofs and improved estimates. Query families included “monotonicity two-point function Bernoulli percolation axis square lattice proof 2026 connection probability de Lima”, “2601.00291 proof planar square lattice monotone”, “monotonicity connectivity function percolation Richthammer 2026”, “percolation van den Berg coordinate axis”, “spatial monotonicity” with “percolation”, and “monotonicity of connection probability along an axis percolation layered graphs Markov chains”. Checked results with the original title and author combinations. No resolution of the stated all-distance, all-density inequality was found. The fixed- $p$ large-distance consequence and the published small- $p$ result do not exhaust the quantifiers.

## Live Commons exports

Both HTTPS requests returned 200. Both resources reported last modification at 13:27:56 UTC. Conditional rechecks at 13:57:29 and 13:57:34 returned 304 with the same respective ETags.

| Export | Retrieved UTC | Main collections | Bytes | SHA-256 |
|---|---|---|---:|---|
| [Founding](https://openrsi.foundation/openrsi-physics/data/commons_founding.json) | 13:49:14 | 5,557 problems | 24,263,196 | dfc1fc6969e82d1fd393fbbd9e325ed0f58fc620fb9e5affc67005e3f744cf2f |
| [Contributions](https://openrsi.foundation/openrsi-physics/data/commons_contributions.json) | 13:49:20 | 425 problems, 1,752 solutions, 4 revisions, 1 review | 7,539,330 | 5c074698d02667ddb287e71376a57712cd5fbba7662555d5d1b65d5b81b9e254 |

The founding payload's internal generation timestamp is 2026-12-17T20:44:03Z. Searches covered the complete decoded objects, including sources, embedded activity and solution text. For occurrence counts, serialize with Unicode preserved, lowercase, apply NFKD, remove combining marks, replace runs outside ASCII letters, digits and periods with spaces, and match whole terms with word boundaries. Check broad hits in their containing records. Counts below are occurrences, so a repeated mention counts again. An initial record-listing pass encountered a non-record taxonomy row. The corrected scan skipped non-dictionary rows during title display and completed. Full-object counts included the taxonomy.

## GitHub issues, both states

At 13:50–13:55 queried [OpenRSI-Foundation/physics-commons](https://github.com/OpenRSI-Foundation/physics-commons/issues?q=is%3Aissue%20percolation) with the GitHub connector. The base query was `repo:OpenRSI-Foundation/physics-commons is:issue`. Appended each search term, quoting phrases, and searched open and closed separately for all-state coverage. Each result set fit within the 100-result limit. An unrestricted search with the term “percolation” in title, body and comments returned the same 46 issue numbers. Repeated the broad topic, primary ID and primary surname searches without state restrictions at 13:57 UTC. The sets matched.

| Term | Founding | Contributions | Open issues | Closed issues |
|---|---:|---:|---:|---:|
| percolation | 407 | 42 | 29 | 17 |
| Bernoulli bond | 7 | 0 | 1 | 0 |
| bond percolation | 27 | 9 | 6 | 4 |
| two-point connectivity | 1 | 0 | 0 | 0 |
| connection probability | 0 | 0 | 3 | 2 |
| connectivity function | 0 | 0 | 0 | 0 |
| spatial monotonicity | 0 | 0 | 0 | 0 |
| layered graphs | 0 | 0 | 0 | 0 |
| transitive graphs | 2 | 1 | 2 | 2 |
| 2601.00291 | 0 | 0 | 0 | 0 |
| 1504.06549 | 0 | 0 | 0 | 0 |
| 2207.13173 | 0 | 0 | 0 | 0 |
| Campos | 2 | 0 | 1 | 0 |
| de Lima | 0 | 0 | 0 | 0 |
| Lima | 3 | 1 | 2 | 1 |
| Procacci | 0 | 0 | 0 | 0 |
| Sanchis | 0 | 0 | 0 | 0 |
| König / Konig | 4 | 0 | 5 | 5 |
| Richthammer | 0 | 0 | 1 | 1 |

The [primary ID search](https://github.com/OpenRSI-Foundation/physics-commons/issues?q=is%3Aissue%20%222601.00291%22%20in%3Atitle%2Cbody%2Ccomments) also returned zero with comments explicitly included. Checked both journal DOIs, “bunkbed”, “pipe-dust”, “probability of connection”, “Bernoulli percolation”, “axial monotonicity”, “square lattice” with “monotonicity”, and “percolation” combined separately with “monotonicity”, “monotone”, “axis”, “connectivity” and “two-point function”. The combined issue queries yielded 77 distinct issues including 30 closed. Screened titles and inspected potentially overlapping statements or hit contexts.

## Near matches and exclusions

- [PC-659](https://openrsi.foundation/openrsi-physics/#commons/PC-659) studies differentiability of the mean cluster density on the same lattice. [PC-5689](https://openrsi.foundation/openrsi-physics/#commons/PC-5689) concerns critical interfaces. [PC-639](https://openrsi.foundation/openrsi-physics/#commons/PC-639) asks for a **site** threshold. The “two-point connectivity” hit [PC-14844](https://openrsi.foundation/openrsi-physics/#commons/PC-14844) concerns a colored FK–Ising scaling limit.
- [Issue 89](https://github.com/OpenRSI-Foundation/physics-commons/issues/89) is a kagome threshold. [1678](https://github.com/OpenRSI-Foundation/physics-commons/issues/1678) joins 3D crossings. [2454](https://github.com/OpenRSI-Foundation/physics-commons/issues/2454) measures a gain from backward steps in oriented percolation. [2551](https://github.com/OpenRSI-Foundation/physics-commons/issues/2551) compares green crossing events in a meandric model. None orders two adjacent axial target probabilities.
- Campos in the catalogs occurs in packing results. [Issue 3109](https://github.com/OpenRSI-Foundation/physics-commons/issues/3109) cites a compound surname in reaction-rate work. Lima hits concern quantum fields or condensates, including [3260](https://github.com/OpenRSI-Foundation/physics-commons/issues/3260). König hits span other subjects. Richthammer occurs in hard-disk [1037](https://github.com/OpenRSI-Foundation/physics-commons/issues/1037) and its [review](https://github.com/OpenRSI-Foundation/physics-commons/issues/2437). The [axial wording hit](https://github.com/OpenRSI-Foundation/physics-commons/issues/2543) concerns a wave-map gauge.

**Assessment.** No duplicate was identified in either live export or the all-state searches. Coverage is time-limited. Indexing delays, new issues or a paper using different terminology could change that assessment.

## Computation and controls

- **13:52–13:54** Compared finite rectangles using free and wired connectivity histograms. Smaller enclosures did not separate the chosen endpoints. A $7\times11$ box gave exact positive coefficient tests for the two intervals in the [derivation](README.md). At $p=1/2$ the proposed lower bound is negative. Retained this as an inconclusive case for testing.
- **13:54–13:57** Built and ran the standard-library checker with Python 3.14.7, one process, and all three requested thread variables set to 1. Independently enumerated a $3\times4$ grid and compared all coefficients with both forms of the transfer calculation. A separate reverse-order run on the $7\times11$ box reproduced all 137 counts for each boundary convention. Invalid comparisons, bad certificate data, a missing heading and a reversed inequality were rejected.
- The [saved output](verification_output.txt) is direct standard output of the [documented command](README.md). The script checks the baseline and form structure. Expert review remains necessary for a general proof. No person was assigned credit or signed up for publication.

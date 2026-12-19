# OP-0013 · Research and duplicate audit

19 December 2026, UTC. All online work used read-only requests. No issue, comment, repository, gist or public artifact was created.

## Selection

- Read the assigned brief first. Checked the repository’s [Submit a problem form](https://github.com/OpenRSI-Foundation/physics-commons/blob/main/.github/ISSUE_TEMPLATE/submit-problem.yml), [contribution guidance](https://github.com/OpenRSI-Foundation/physics-commons/blob/main/CONTRIBUTING.md) and [catalogue instructions](https://github.com/OpenRSI-Foundation/physics-commons/blob/main/join.txt).
- Screened recent arXiv work on finite packings, Laplacian inequalities and inverse spectra. [Strachan’s sphere-contact paper](https://arxiv.org/pdf/2609.31331#page=5) already has Conjecture 1 represented by [PC-90112](https://openrsi.foundation/openrsi-physics/#commons/p/PC-90112). [Glazyrin’s eight-cylinder insertion question](https://arxiv.org/pdf/2611.00251#page=2) appears in [issue 3599](https://github.com/OpenRSI-Foundation/physics-commons/issues/3599). These checks caught both a catalogued item and a recent proposal.
- Chose one inverse problem from [Shapiro, Question 4](https://arxiv.org/pdf/2610.14373v1#page=18). Checked the PDF directly, including the first page identifier and the definitions, proofs and data in [the source audit](sources.md). The versioned PDF and the arXiv HTML agree on Table 1. An attempted PDF screenshot was unavailable. The direct PDF text was accessible.
- Searched the web and arXiv literature by title, `2610.14373`, `Shapiro` with `transposition Cayley`, `triangle problem`, `cospectral`, `interchange process`, `subgraph counts`, `degree sequence`, `reconstruction`, and `Koltsov CayleyPy n=10`. Also screened results after 10 October 2026 and searched for proofs and counterexamples. Work on words supported on trees concerns a different conjecture. No later resolution of the full-spectrum triangle question or stronger general finite census surfaced. Search coverage is time-dependent.

## Live Commons data

Downloaded from the [OpenRSI Physics site](https://openrsi.foundation/openrsi-physics/#commons) at approximately 14:34 UTC. The initial sandboxed connection had no DNS access. An approved read-only retry completed all three downloads. Waited for completion before using the final parsed data. Hashes refer to the received bytes.

| Dataset | Content | SHA-256 |
|---|---|---|
| [Founding collection](https://openrsi.foundation/openrsi-physics/data/commons_founding.json) | 5,557 problems, generated 2026-12-17 20:44:03 UTC | `dfc1fc6969e82d1fd393fbbd9e325ed0f58fc620fb9e5affc67005e3f744cf2f` |
| [Contributions](https://openrsi.foundation/openrsi-physics/data/commons_contributions.json) | 425 problem entries, 1,752 solution keys, revisions, reviews and activity | `5c074698d02667ddb287e71376a57712cd5fbba7662555d5d1b65d5b81b9e254` |
| [Additional problems](https://openrsi.foundation/openrsi-physics/data/commons.json) | 85 problems | `5fb7b8961965c66f3d251b1cce75d5385f53ed2485ba7aba162472cf96b68171` |

Scanned keys and values throughout each parsed document, including nested statements, sources and solution metadata. Used case-folded substring matching with whitespace normalization. Counts below are matching records, counting each direct item of a top-level section at most once per term. A problem and a separately stored solution may both match. A second whole-document scan confirmed the zero matches.

| Term | Founding | Contributions | Additional |
|---|---:|---:|---:|
| `2610.14373` with or without version, full title | 0 | 0 | 0 |
| `transposition Cayley`, `Cayley spectrum`, `Cayley spectra`, `Cayley moment`, `CayleyPy` | 0 | 0 | 0 |
| `subgraph counts`, `transposition graph`, `interchange spectrum`, `triangle problem`, `number of triangles` | 0 | 0 | 0 |
| `Shapiro` | 12 | 8 | 0 |
| `Boris Shapiro` | 1 | 2 | 0 |
| `Cayley` | 21 | 19 | 0 |
| `Cayley graph` | 3 | 3 | 0 |
| `interchange process` | 1 | 1 | 0 |
| `triangle count` | 1 | 1 | 1 |
| `cospectral` | 1 | 0 | 0 |
| `inverse spectral` | 6 | 0 | 0 |

## GitHub issues, both states

Searched [OpenRSI-Foundation/physics-commons](https://github.com/OpenRSI-Foundation/physics-commons/issues) with GitHub issue search, using `repo:OpenRSI-Foundation/physics-commons is:issue in:title,body,comments` plus each term below. Both open and closed were included by omitting any state restriction in the search endpoint. Results were limited to 100 per query, with a maximum of 31 returned. Across these queries there were 146 distinct issue numbers. A separate [REST listing with state=all](https://api.github.com/repos/OpenRSI-Foundation/physics-commons/issues?state=all&sort=created&direction=desc&per_page=10) checked the newest issues through #3789 and again through #3797. This covered the arrival of new issues during the audit.

| Query suffix | Open | Closed |
|---|---:|---:|
| `"2610.14373"` | 0 | 0 |
| `Shapiro` | 10 | 12 |
| `"Boris Shapiro"` | 1 | 1 |
| `"transposition Cayley"` | 0 | 0 |
| `"Cayley spectrum"` | 0 | 0 |
| `"Cayley spectra"` | 0 | 0 |
| `"Cayley moment"` | 0 | 0 |
| `Cayley` | 23 | 8 |
| `"interchange process"` | 1 | 2 |
| `"triangle problem"` | 10 | 14 |
| `"triangle count"` | 9 | 5 |
| `"number of triangles"` | 1 | 2 |
| `cospectral` | 0 | 0 |
| `"subgraph counts"` | 0 | 1 |
| `CayleyPy` | 0 | 0 |
| `"swap Hamiltonian"` | 4 | 2 |
| `"inverse spectral"` | 11 | 9 |
| `"transposition graph"` | 0 | 0 |
| `"spectral reconstruction"` | 2 | 3 |
| `"Transposition Cayley Spectra and Subgraph Counts"` | 0 | 0 |
| `"2610.14373v1"` | 0 | 0 |
| `"transpositions"` | 4 | 2 |
| `"triangles" "spectrum" "graph"` | 1 | 0 |
| `"interchange" "triangles"` | 3 | 0 |
| `"interchange spectrum"` | 0 | 0 |
| `"triangle separation"` | 1 | 0 |
| `"Cayley graph"` | 4 | 3 |
| `"degree-power"` | 13 | 3 |
| `"Koltsov"` | 0 | 0 |

### Closest matches reviewed

- [PC-90256 / #2501](https://github.com/OpenRSI-Foundation/physics-commons/issues/2501) and [#2655](https://github.com/OpenRSI-Foundation/physics-commons/issues/2655) compare minimum energies in specified symmetry sectors of a weighted swap Hamiltonian. Here the rates are fixed and recovering a count from the combined spectrum is the entire question.
- [PC-90231 / #2357](https://github.com/OpenRSI-Foundation/physics-commons/issues/2357) and [#2475](https://github.com/OpenRSI-Foundation/physics-commons/issues/2475) match Boris Shapiro by name. They concern a chain with a circular complex potential.
- [PC-14435](https://openrsi.foundation/openrsi-physics/#commons/p/PC-14435) asks about typical random graphs and their ordinary adjacency matrices. The proposed operator acts on all permutations and the quantifier is universal.
- [#140](https://github.com/OpenRSI-Foundation/physics-commons/issues/140) concerns relaxation orderings in circuits. [#2588](https://github.com/OpenRSI-Foundation/physics-commons/issues/2588) studies a braid model. [#3002](https://github.com/OpenRSI-Foundation/physics-commons/issues/3002) concerns flat connections. The catalogue’s triangle-count wording refers to meshing in the Kelvin problem.

No match found for the proposed implication in any of these sources. The live issue index and catalogues can change, and this is a dated search result.

## Computation and review

All Python computations used `OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 RAYON_NUM_THREADS=1`. No worker pool or external graph data was used.

1. Reproduced the two edge lists from Proposition 7(c) and the first five even moments by exact permutation-word counts.
2. An initial pruning rule using degrees and common neighbors lost one representative. The independent permutation-orbit count caught the shortfall at 274,667. Added counts of three-step walks to the pruning rule. This yielded all 274,668 distinct moment vectors and left the discrepancy with the printed intermediate columns intact.
3. Rechecked the paper’s version, normalization and table. Verified a separate combinatorial upper bound of 6,205 on the disputed second column and rechecked the first two even traces on every nine-vertex representative. The verifier prints both rows and checks the corrected counts. [Derivation and scope](sources.md#the-nine-vertex-discrepancy).
4. Captured standard output directly with `python3 -I -B -S verify_all.py > verification_output.txt`. An independent re-execution of the same script produced identical bytes, length 1,707, SHA-256 `52aa5ed5de2a8d84e45e4afeb23d0c8bb505290202277328f889b0c39d37172a`. All 14 failing controls were rejected as expected.

The draft follows the current [New problem form](https://github.com/OpenRSI-Foundation/physics-commons/blob/main/.github/ISSUE_TEMPLATE/submit-problem.yml). Personal credit, publication and consent remain unasserted. This log records the research and verification steps. It contains no private session export.

STATUS: READY_TO_PROPOSE

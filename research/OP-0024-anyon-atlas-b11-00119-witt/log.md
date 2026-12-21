# OP-0024 research and verification log

21 December 2026, UTC. This is a redacted work log. No issue, comment, message to an external party or public artifact was posted.

## Selection

* **09:02–09:05** — Read the assigned brief first and retrieved the [live issue template](https://github.com/OpenRSI-Foundation/physics-commons/blob/main/.github/ISSUE_TEMPLATE/submit-problem.yml) and [participation guide](https://github.com/OpenRSI-Foundation/physics-commons/blob/main/join.txt). Pulled the three public Commons JSON files. Began with flat bands and strongly correlated spin chains. Dropped a symmetry-algebra candidate with a convention mismatch.
* **09:05–09:08** — Checked several candidate questions against follow-ups. Dropped the three-dimensional Wannier-decay question after locating a later paper answering it. Dropped a spin-chain completeness claim whose authors announced a companion proof. A proposed anyon time-reversal test raised a possible product counterexample and was set aside.
* **09:08–09:11** — Read the conjecture in Appendix D of [The Anyon Atlas](https://arxiv.org/pdf/2610.25439v1#page=69), the rank-11 case in §5, and the [unitary construction](https://arxiv.org/pdf/2611.24753v1#page=4). Chose the fixed category B11-00119. Searched by exact identifier, both paper IDs, titles, author names and related technical terms. Checked the physical equivalence and the mathematical certificate separately.
* **09:11–09:17** — Located the exact catalog data via the authors’ record and public export manifest. Compared the PDF equations with exact cyclotomic arithmetic. Recomputed the size of the product at (D.4), using three weight-one labels for $D_{33}$ plus a separate slack variable. Checked the generator powers and the dimensions of the associator blocks.
* **09:17–09:22** — The first fusion-file comparison failed because the export lists unordered input pairs. Verified its 67 offsets for 66 pairs, checked commutativity of the reconstructed tensor, and compared every stored pair. Checked the [Witt-equivalence criterion](https://arxiv.org/pdf/1009.2117v2#page=23), the additional authors and the [November catalog extension](https://arxiv.org/pdf/2611.24752v1#page=17). Decoded the R data independently and checked all exchanges. An initial continuous F transfer ended early. Retried with bounded sequential requests.
* **09:23–09:25** — Added the one-matrix fusion specification and verified all eleven recovered matrices. A negative test changed the F archive URL but left the digest intact. The first version checked the digest alone and accepted the changed link. Strengthened the URL check and included that mutation in the final suite.
* **09:25–09:27** — Ran the offline suite from both workspaces and compared the transcripts byte for byte. The [bounded streaming check](evidence/f-hash.txt) reached 940,036,472 bytes in 29 ranges. The complete F digest matched the catalog. The offline checker separately matched the 6,048-byte R archive digest. Both compressed data identifiers in the draft are verified.

## Live uniqueness checks

The sources below were downloaded as live JSON. Each scan covered the complete decoded objects including nested metadata, references and activity. The auxiliary scan splits records at the first level below each top-level section, converts case and accent variants and folds punctuation to spaces. The snapshot files carry different publication dates. The absence check is limited to what the services returned.

| Source | Scope returned | SHA-256 of response |
|---|---|---|
| [Founding collection](https://openrsi.foundation/openrsi-physics/data/commons_founding.json) | 5,667 problem records, generated 17 Dec 2026 at 20:44:03 UTC | `989cb5b2339a6c67235c1fc9058eed7cb69d493400ca303823f8093e86e1b15e` |
| [Contributions](https://openrsi.foundation/openrsi-physics/data/commons_contributions.json) | 535 problem records, 2,102 solutions, 4 revisions, 1 review and activity metadata | `eab4dd30655285250506ed3fb4d822c4db7dc4125dc5bdf734efe1225f344454` |
| [Other Commons problems](https://openrsi.foundation/openrsi-physics/data/commons.json) | 85 records | `24e864158b75bf92f48e86cf171bfe6aa7fff4aec57520cdb3d543bcd0dd0a1f` |

For [GitHub issues](https://github.com/OpenRSI-Foundation/physics-commons/issues?q=is%3Aissue%20in%3Atitle%2Cbody%2Ccomments%20%22B11-00119%22) I used the GitHub connector with repository `OpenRSI-Foundation/physics-commons`, query `is:issue in:title,body,comments "<term>"` and no state restriction (state=all). The connector accepts open or closed as filters. Omitting both returns both states. Each search had a limit of 100 and the largest returned 62. Across 43 searches the union contained **148 issues, 86 open and 62 closed**. The evidence folder records the terms, issue numbers, states and titles.

| Search term | Founding | Contributions | Other | Issues |
|---|---:|---:|---:|---:|
| Each of 2610.25439, 2611.24753, 1009.2117, 2611.24752 | 0 | 0 | 0 | 0 |
| B11-00119 | 0 | 0 | 0 | 0 |
| Anyon Atlas | 0 | 0 | 0 | 0 |
| Witt equivalence | 1 | 1 | 0 | 2 |
| Witt class | 1 | 1 | 0 | 1 |
| anyon condensation | 0 | 0 | 0 | 2 |
| modular tensor category | 2 | 2 | 0 | 3 |
| Chern-Simons | 23 | 2 | 0 | 2 |
| Berean-Dutcher | 1 | 1 | 0 | 1 |
| Córdova / Cordova | 2 | 1 | 0 | 1 |
| Parra-Martinez / Parra-Martínez | 2 | 1 | 0 | 2 |
| Tuddenham | 1 | 1 | 0 | 1 |
| Davydov | 0 | 0 | 0 | 0 |
| Müger / Muger | 1 | 1 | 0 | 2 |
| Nikshych and Ostrik, each | 2 | 1 | 0 | 3 |
| Zhu | 34 | 25 | 0 | 62 |
| Zekai Zhu | 0 | 0 | 0 | 0 |

### Nearest matches reviewed

* [PC-90458 / #3777](https://github.com/OpenRSI-Foundation/physics-commons/issues/3777) explains the common author names. Its target is finiteness of braid-group images for weakly integral categories. [PC-8680](https://openrsi.foundation/openrsi-physics/#commons/p/PC-8680) concerns pivotal structures.
* [PC-90337 / #3105](https://github.com/OpenRSI-Foundation/physics-commons/issues/3105) concerns cancellation of boundary algebras of quantum cellular automata. [#4086](https://github.com/OpenRSI-Foundation/physics-commons/issues/4086) concerns Abelian data for mixed phases. [#1626](https://github.com/OpenRSI-Foundation/physics-commons/issues/1626) concerns planon pairings in a lattice code.
* [PC-90005 / #289](https://github.com/OpenRSI-Foundation/physics-commons/issues/289) and [#3603](https://github.com/OpenRSI-Foundation/physics-commons/issues/3603) concern vertex operator algebra reconstruction. [#4377](https://github.com/OpenRSI-Foundation/physics-commons/issues/4377) treats mixed topological orders.
* [PC-1718](https://openrsi.foundation/openrsi-physics/#commons/p/PC-1718) asks for a microscopic derivation from fractional Hall Hamiltonians. [PC-1717](https://openrsi.foundation/openrsi-physics/#commons/p/PC-1717) concerns microscopic realizations of higher-level $\mathrm{SU}(2)$ phases. Neither requires determining the Witt class of B11-00119.

No matching problem was found. The searches include the quantum-information issue range specified in the brief and extend beyond it.

## Literature status

Web and arXiv searches included “B11-00119” with “Witt”, “rank-11 exotic” with “Chern–Simons”, “Anyon Atlas” with “Witt-equivalent”, the paper IDs with “proof” or “counterexample”, and “affine Lie” with “condensation”. Checked for newer results including December 2026 and searched for public resolutions on GitHub, Zenodo and Hexagon. The [INSPIRE citing-paper query](https://inspirehep.net/api/literature?q=refersto%3Arecid%3A3216162) returned three works at the time of the check. They concern Property F, the explicit associator construction and the larger catalog. No proof or counterexample for this Witt-class question was located. This is a dated literature search, with the usual limits of index coverage.

## Validation scope

Single-threaded local Python runs used `OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 RAYON_NUM_THREADS=1`. The verifier tests the arithmetic, small catalog exports, issue structure and thirteen deliberately corrupted inputs in the full run. Its verdict cannot certify a universal nonexistence claim. The authors’ full parent enumeration and complete pentagon/hexagon certification were not rerun.

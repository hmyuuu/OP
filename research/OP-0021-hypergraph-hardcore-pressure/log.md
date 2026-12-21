# Search and verification record

**Decision on 21 December 2026** — Propose the weighted hard-core pressure bound. No resolution for all fugacities and no matching public Physics Commons problem were found in the checks below. Nothing was posted. Times are approximate UTC on 21 December 2026. This redacted record describes actions, evidence and results.

## Search history

| UTC | Check and outcome |
|---|---|
| 08:02–08:04 | Read the task brief first. Retrieved the [current issue form](https://github.com/OpenRSI-Foundation/physics-commons/blob/main/.github/ISSUE_TEMPLATE/submit-problem.yml) and the three public catalogues below. The form blob was `9a5cb369b79f56574f3d901474a7c4d3b5271283`. |
| 08:04–08:05 | Surveyed percolation and interacting particle systems. A percolation lead had recent related results and was set aside. Searched full-text arXiv and web indexes for hard-core occupancy, extremal partition functions and independent sets. |
| 08:05–08:07 | Opened [Sarantis, Tetali and Zheng](https://arxiv.org/pdf/2609.17468#page=3). Distinguished the three parts of Conjecture 1.2. A follow-up search found [Chang, Fang, Gao and Yang](https://arxiv.org/pdf/2611.15486#page=2). Their theorem covers the equal-weight count. Kept only part (ii). |
| 08:05–08:09 | Searched both live Commons datasets, the additional benchmark catalogue and GitHub titles, bodies and comments. Checked nearby statements. Began a second pass through the public GitHub issue bodies. |
| 08:08–08:11 | Checked the matching-deletion formula in [Appendix A](https://arxiv.org/pdf/2609.17468#page=23) and the [graph theorem](https://arxiv.org/pdf/1508.04675#page=2). Derived the integer comparison, including the empty-mark factor. Varying the original number of marked sites in the matching-deletion family gave a density reversal at ten marked sites. |
| 08:11–08:13 | Implemented subset and branching calculations. Checked the six-site census and a nondivisible example. Repeated follow-up searches through 21 December and opened the [earlier construction](https://arxiv.org/pdf/2002.09995#page=1). Ran malformed and equality inputs through the witness command. |
| 08:13–08:17 | Finished the all-state issue census, matched missing issue numbers against public contributions, checked source IDs and surnames again and compared the verbatim verification transcript with fresh executions. Corrected the contributions count for “hard-core gas” to four and checked all 36 rows against the scan. |

### Follow-up literature search

Queries included both 2026 IDs, each exact title, `Sarantis Zheng regular hypergraphs fugacity`, `Balogh Bollobás Narayanan weighted partition function`, `quasi-bipartite weak independent sets`, `regular uniform hypergraphs coefficient`, and combinations with `proof`, `counterexample` and `extremal`. Repeated arXiv searches after 15 September and after 10 November, with the last date window ending before 22 December 2026. Checked the [September record](https://arxiv.org/abs/2609.17468) and [November record](https://arxiv.org/abs/2611.15486) for revisions. Both listed v1. See the [page-by-page source audit](sources.md) for the distinctions between counts, density and pressure. The conclusion concerns the public literature located by these searches.

## Uniqueness audit

### Live catalogue snapshots

| Public source | Coverage | SHA-256 of downloaded bytes |
|---|---|---|
| [Founding collection](https://openrsi.foundation/openrsi-physics/data/commons_founding.json) | 5,661 problems, generated 17 December at 20:44:03 UTC | `5e1514b2cb4f759506ff899b312f22a15f06d695ad73e01d1e6c1d884c319d88` |
| [Contributions](https://openrsi.foundation/openrsi-physics/data/commons_contributions.json) | 529 problems, 2,047 solutions, four revisions and one review. Activity updated 21 December | `bea6f6b59ee699d62c5881f0429580089fee50a6bfcf9a5e4fe964549f92832a` |
| [Bench and frontier catalogue](https://openrsi.foundation/openrsi-physics/data/commons.json) | 85 problems | `24e864158b75bf92f48e86cf171bfe6aa7fff4aec57520cdb3d543bcd0dd0a1f` |

Downloaded fresh data by read-only requests. Scanned all top-level sections, including linked solutions, sources, metadata and activity. A counting unit was one element of a top-level list, one entry of a top-level map or a scalar section. Recursively flattened nested keys and values. The datasets overlap and the counts should not be summed across columns.

### Public GitHub issues in both states

The [repository issue query](https://github.com/OpenRSI-Foundation/physics-commons/issues?q=is%3Aissue) was scoped to `OpenRSI-Foundation/physics-commons` and included open and closed issues. Searched `is:issue in:title,body,comments "<term>"` for the IDs, surnames and topic variants below with no state restriction. Split the common surname Yang across creation dates to stay below the search cap. Also tried `hard-core`, `hardcore`, `weak independence`, `weak independent`, `lattice gas`, `quasi bipartite` and the journal DOI.

A supplemental [REST listing with state=all](https://api.github.com/repos/OpenRSI-Foundation/physics-commons/issues?state=all&sort=created&direction=asc&per_page=100&page=1) returned 1,000 records before page 11 returned HTTP 422. A time-based retry was rate-limited. For the full second pass, used the GitHub connector with `is:issue created:>=<UTC cursor>`, oldest first, 100 per request, omitting the open/closed filter to include both states. Began at 1 January 2026, overlapped the last creation timestamp, de-duplicated by number and resumed after a temporary rate limit.

The 44 batches yielded 4,270 distinct public issues through [#4471](https://github.com/OpenRSI-Foundation/physics-commons/issues/4471), created at 08:12:51 UTC. A refresh at 08:17 UTC added [#4472](https://github.com/OpenRSI-Foundation/physics-commons/issues/4472), about a dilute Bose gas, with zero matches to the terms below. The combined scan covered **4,271 public issues**, 2,213 open and 2,058 closed. All had bodies. This pass catches literal strings that GitHub search can tokenize differently, including the older graph paper's ID in #2726.

The numbering has 201 gaps. Direct probes of #883, #1058 and #1549 returned HTTP 404. No gap was a listed community problem in the contributions snapshot. That snapshot separately covered 103 of those numbers as solutions. The check covers available public records, with no claim about inaccessible or future issues.

### Reproducible match counts

Case-insensitive whole terms were counted once per record, with punctuation treated literally and word boundaries at each end. GitHub counts below use the second pass over titles and bodies. The separate indexed searches also included comments.

| Search term | Founding | Contributions | Bench | GitHub |
|---|---:|---:|---:|---:|
| 2609.17468 | 0 | 0 | 0 | 0 |
| 2611.15486 | 0 | 0 | 0 | 0 |
| 1508.04675 | 0 | 0 | 0 | 1 |
| 2002.09995 | 0 | 0 | 0 | 0 |
| 10.1112/jlms.12056 | 0 | 0 | 0 | 0 |
| Sarantis | 0 | 0 | 0 | 0 |
| Tetali | 1 | 1 | 0 | 1 |
| Zheng | 7 | 7 | 0 | 26 |
| Chang | 6 | 9 | 1 | 19 |
| Fang | 23 | 22 | 0 | 60 |
| Gao | 18 | 13 | 0 | 38 |
| Yang | 149 | 60 | 6 | 178 |
| Davies | 29 | 6 | 0 | 16 |
| Jenssen | 7 | 5 | 0 | 16 |
| Perkins | 6 | 2 | 1 | 11 |
| Roberts | 5 | 4 | 0 | 10 |
| Balogh | 0 | 0 | 0 | 0 |
| Bollobás | 0 | 0 | 0 | 4 |
| Bollobas | 0 | 0 | 0 | 1 |
| Narayanan | 0 | 0 | 0 | 0 |
| regular hypergraph | 0 | 0 | 0 | 0 |
| regular hypergraphs | 0 | 0 | 0 | 0 |
| uniform hypergraph | 2 | 1 | 0 | 1 |
| uniform hypergraphs | 1 | 0 | 0 | 0 |
| weak independent set | 0 | 0 | 0 | 0 |
| weak independent sets | 0 | 0 | 0 | 0 |
| quasi-bipartite | 0 | 0 | 0 | 0 |
| hypergraph | 14 | 11 | 0 | 20 |
| hypergraphs | 5 | 3 | 0 | 5 |
| hard-core model | 7 | 6 | 0 | 8 |
| hard-core gas | 5 | 4 | 0 | 8 |
| occupancy fraction | 2 | 0 | 0 | 0 |
| independence polynomial | 0 | 0 | 0 | 0 |
| independent sets | 10 | 5 | 0 | 9 |
| fugacity | 19 | 9 | 1 | 15 |
| partition function | 33 | 11 | 1 | 31 |

### Closest matches reviewed

- [PC-15172](https://openrsi.foundation/openrsi-physics/#commons/p/PC-15172) and [#2726](https://github.com/OpenRSI-Foundation/physics-commons/issues/2726) concern a degree-sequence **lower** bound on mean occupancy in ordinary graphs. The latter cites the same 2017 graph paper. The proposed observable is the normalized log partition function and the extremum is an upper bound over uniform regular hypergraphs.
- [PC-15173](https://openrsi.foundation/openrsi-physics/#commons/p/PC-15173) compares mean and maximum particle counts on triangle-free graphs at unit activity. [PC-12583](https://openrsi.foundation/openrsi-physics/#commons/p/PC-12583) concerns algorithms on random regular graphs.
- [#645](https://github.com/OpenRSI-Foundation/physics-commons/issues/645), [#1367](https://github.com/OpenRSI-Foundation/physics-commons/issues/1367), [#1240](https://github.com/OpenRSI-Foundation/physics-commons/issues/1240) and [#1336](https://github.com/OpenRSI-Foundation/physics-commons/issues/1336) address lattice Gibbs phase coexistence or uniqueness. #1367 accounts for the Tetali hit. #1336 also appears within the catalogue entry for PC-90111.
- [#1242](https://github.com/OpenRSI-Foundation/physics-commons/issues/1242) studies balance between two parity classes of a hypercube. [#2211](https://github.com/OpenRSI-Foundation/physics-commons/issues/2211) concerns transfer matrices. [#2435](https://github.com/OpenRSI-Foundation/physics-commons/issues/2435) concerns maximal independent sets on the square lattice. [#256](https://github.com/OpenRSI-Foundation/physics-commons/issues/256) uses uniform hypergraphs for a quantum-state problem.

No checked item requested the same inequality, the same comparison at all fugacities in another notation, or a solution to part (ii).

## Verification record

Used a single Python process for each computation, with `OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 RAYON_NUM_THREADS=1`. The [verifier](verify_all.py) needs no network or third-party modules. Its checks concern definitions, exact finite examples and input validation. They do not certify literature completeness.

```sh
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 RAYON_NUM_THREADS=1
python3 -I -B -S verify_all.py --package > verification_output.txt
python3 -I -B -S verify_all.py | diff - verification_output.txt
python3 -I -B -S -O verify_all.py --package | diff - verification_output.txt
```

Both comparisons were byte-identical. Separate witness-mode tests gave exit 1 for equality, a duplicate edge and a zero denominator, and exit 2 for an over-limit numerator. [Unedited verification output](verification_output.txt) records the in-process negative controls. No license, identity or credit consent was supplied on anyone's behalf.

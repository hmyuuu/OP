# Duplicate screening for #12482 (OP-0074)

**Revision of 30 December 2026.** The problem remains the equality $S(9)=80/3$ for the asymptotic mean-impurity exponent of a full-rank state, equivalently the seven simultaneous prefix inequalities on a single mixture. The 2011 paper was missing from the original literature discussion.

| Related result | What remains to check |
|---|---|
| Combes and Wiseman, [Phys. Rev. X **1**, 011012 (2011)](https://doi.org/10.1103/PhysRevX.1.011012), [arXiv:1105.0961, Sec. IV C, Fig. 14](https://arxiv.org/pdf/1105.0961#page=13) | The QFT protocol already provides partly numerical evidence for quadratic speed-up. The present problem asks for equality in a specific full-rank upper bound at nine levels. |
| Same paper, [Sec. VI, p. 17 and Fig. 19](https://arxiv.org/pdf/1105.0961#page=17) | The numerical search uses the binary-state prediction $8\max_{i<j}w_{ij}$. Its odd-dimensional trend gives 32 at nine levels. For full rank, $e_8(0)>0$ forces a mean-impurity exponent at most $80/3$ by section 2 of `sources.md`. Maximizing a single edge cannot certify the joint prefix conditions. |
| Liu et al., [arXiv:2607.07434v2, Eqs. (5) and (15)](https://arxiv.org/pdf/2607.07434#page=4) | The determinant bound specializes to 30 at nine levels for unit efficiency. It leaves equality at $80/3$ undecided. |

**Scope.** The public literature was rechecked for this revision. No source checked resolves the equality. The collection counts and comparisons below are retained from the **29 December** screening. The earlier queries covered the authors' names but did not explicitly include `1105.0961` or `PhysRevX.1.011012`. No new catalog or issue query was run for this revision.

## Original screening record

No duplicate was found in the data screened on 29 December 2026, 00:50–01:21 UTC. The screen was read-only.

## 1. Data that was searched

| Source | Content | Size |
|---|---|---|
| Physics Commons catalog, `data/commons_founding.json` | full problem cards, including `PC-90xxx` community problems | 11,385 problem records |
| Project problems, `data/commons.json` | problems with checking programs | 85 records |
| Community data, `data/commons_contributions.json` | problems, solutions, revisions, reviews, activity | 8,386 records (1,311 problems, 7,048 solutions) |
| GitHub issues and pull requests, open and closed | titles and full bodies from the REST API | 12,249 items, up to #12448 |
| Newer GitHub issues | titles #12449–#12480, read by hand | 32, unrelated |

The repository clone was at commit `05b9b6aa7924c4b4e113e5c0edb261b1ccb14dfc`. At that time GitHub reported 12,275 issues and 5 pull requests, which equals 12,249 + 31. Issue #12480 appeared after that count. Issue comments were not downloaded.

## 2. Local text searches

Case-insensitive `grep -E` over every full record. The numbers count distinct records. The 85 project problems gave 0 hits for every pattern.

| Pattern | Catalog | Contributions | Issues |
|---|---|---|---|
| `1005\.4230\|82\.022307` (source 1) | 0 | 0 | 0 |
| `0803\.2705\|101\.230403` (source 2) | 0 | 0 | 0 |
| `quant-ph/0512154\|s11080-006-8220` (source 3) | 0 | 0 | 2 |
| `quant-ph/0508007\|96\.010504` (source 4) | 0 | 0 | 0 |
| `2607\.07434\|2607\.09118\|0712\.3620\|100\.160503` (source 5 and related papers) | 1 | 1 | 2 |
| `rapid.{0,3}(state.reduction\|purification\|measurement)` | 0 | 0 | 0 |
| `purif… near measurement, feedback or monitor…` (within 40 characters) | 8 | 5 | 10 |
| `Combes` | 9 | 11 | 17 |
| `Wiseman` | 7 | 6 | 21 |
| `Shabani` | 1 | 1 | 1 |
| `Tadej` | 1 | 1 | 2 |
| `complex Hadamard\|Hadamard matri` | 17 | 12 | 17 |
| `unbiased.bas[ie]s` | 40 | 17 | 55 |
| `continuous(ly)? (weak )?(quantum )?(measure\|monitor)` | 33 | 8 | 28 |
| `feedback control` | 24 | 6 | 15 |

I read the titles of the first hits for each pattern, and all hits for the source identifiers and for `Tadej`. I opened the closest items, listed in section 4. Most `Combes` hits are the mathematician J.-M. Combes or parts of other words.

## 3. Live GitHub searches

Search API, repository `OpenRSI-Foundation/physics-commons`, all states.

| Query | Hits |
|---|---|
| `rapid purification` | 4 including #2758, #3026, #4042, #2333 |
| `feedback purification` | 11, including #6079, #107, #125 |
| `unbiased basis measurement feedback` | 0 |
| `complex Hadamard matrix` | 23, including #10020, #3423, #2849 |
| `continuous measurement feedback` | 40, including #11332, #107, #1004 |
| `Combes Wiseman` | 2 including #107 and #11276 |
| `Shabani Jacobs` | 0 |
| `1005.4230` | 0 |
| `0803.2705` | 0 |
| `PhysRevA.82.022307` | 0 |
| `quantum purification speed-up qudit` | 0 |

## 4. Closest items and why they differ

| Item | Its question | Difference |
|---|---|---|
| PC-357 (solutions #107, #125, #4179, #11332) | Does coherent feedback beat measurement feedback at equal coupling limits? | It compares two controller types with a bound on the size of the coupling. #107 gives exact results for a qubit. #125 gives a lower bound on the error from the two largest eigenvalues. Neither treats a fixed equally spaced observable, unbiased bases or Hadamard matrices. Both cite related work of Liu et al. |
| PC-2573 (#465, #5933, #6135, #10834) | Best steady-state fidelity of measurement feedback with limited resources | Noise and a bounded feedback Hamiltonian. The benchmark is a four-qubit Dicke state. Here measurement is efficient and the question concerns the decay of mean impurity. |
| PC-3407 (#339, #1524, #6079) | Stationary laws and mixing of feedback-controlled quantum filters | It asks for ergodic theory with persistent noise. It has no optimal rate. |
| PC-1426 (#8999) | Gap between measurement feedback and coherent feedback over a field link | Finite-time cost comparison. |
| PC-15287 (#9336) | Purification of a monitored atom in a cavity | It asks if the state purifies at all. There is no control. |
| PC-11818 (#2849) and PC-11808 (#3041) | Mutually unbiased bases, or bases for a diagonal gate | They cite the same Hadamard guide [3]. They have no measurement dynamics and no weights with level values. |
| PC-259, PC-5142, PC-5143 | Largest number of mutually unbiased bases | The present problem needs only pairs of unbiased bases, and optimises a different quantity. |

None asks for a purification speed-up in unbiased bases, or for the weights $`w_{ij}`$ of a complex Hadamard matrix of order 9.

## 5. Topics already used in this project

I compared the list in `BRIEF.md` by topic. No entry treats purification by measurement or feedback. The entries on mutually unbiased bases (OP-0042, OP-0050) ask about incompatibility and random access codes. The control entries (OP-0052, OP-0055, OP-0060, OP-0062, OP-0064, OP-0072) treat unitary pulses without measurement.

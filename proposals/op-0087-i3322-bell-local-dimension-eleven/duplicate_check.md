# Duplicate check for OP-0087

**Result on 29 December 2026.** No matching problem found. The test for a duplicate was whether arbitrary bipartite strategies can exceed $1/4$ for $I_{3322}$ with both local dimensions at most eleven. Asking if twelve is the first crossing, asking for the same threshold under an input or output relabelling, or asking for the entire fixed-dimension sequence would also count as overlap. The published numerical observation and the subsequent explicit open question are the basis of this proposal.

## Physics Commons catalog

I downloaded [commons_founding.json](https://openrsi.foundation/openrsi-physics/data/commons_founding.json) and checked all 11,422 distinct problem numbers, including community entries. The JSON reported `generated = 2026-12-24T09:56:37Z`. The 65,226,559-byte file had SHA-256 `c1451a2549166c6a1cf759e3466af636df923b9716104a926eb1eafb0f749bb4`. This snapshot predates the latest preprint revision. The issue search below also covered later submissions.

For each object in `problems` I searched the entire serialized entry, including statement, sources, checker scope, evidence and community fields. I applied Unicode case folding, NFKD decomposition and removal of combining marks to `json.dumps(entry, ensure_ascii=False)`. Counts below are numbers of matching records per query. Punctuation in identifiers was literal. Surnames used word boundaries.

| Query or normalized pattern | Hits | Relevant numbers or interpretation |
|---|---:|---|
| `1006.3032`, `2608.29734`, `2612.40716` | 0 each | All three arXiv identifiers |
| `10.1103/physreva.82.022116`, `physreva.82.022116` | 0 each | Journal DOI and suffix |
| `pal` | 10 | 113, 139, 5012, 5544, 8562, 9127, 852, 90762, 90824, 90829 |
| `vertesi` | 13 | 279, 1723, 4358, 5544, 8562, 8720, 10058, 10279, 11819, 11820, 852, 90301, 90321 |
| `pauwels` | 6 | 1722, 7280, 11110, 90145, 90305, 91223 |
| `falconi` | 0 | No match |
| `3322` | 39 | Includes unrelated number fragments, journal locators and identifiers |
| `\bi[\W_]*3[\W_]*3[\W_]*2[\W_]*2` | 5 | 284, 5546, 10281, 852, 90321 |
| `0.250875` | 0 | Prefix of a commonly reported numerical value |
| `dimension witness` | 5 | 5648, 4358, 10058, 5056, 5650 |
| `schmidt number` | 23 | Includes unrelated meanings of Schmidt number |
| `three.setting` | 19 | Dot matches one separator |
| `bell inequality` and `dimension` | 31 | Both substrings, either order |
| `bell` and `local dimension` | 36 | Both substrings, either order |
| `bell` and `eleven` | 7 | Includes PC-91332 on overlapping tomography |
| `bell` and `twelve` | 4 | 292, 1816, 11107, 6925 |

The five direct matches divide as follows.

| Entry | What varies in that problem |
|---|---|
| PC-284 | Secret key extraction from nonsignaling devices. The $I_{3322}$ benchmark concerns a public-input zero-key decomposition. |
| PC-5546 | Completeness of a finite *set* of inequalities for detecting nonlocal states at fixed dimension. |
| PC-10281 | Two-spin marginals of translation-invariant ground states. |
| PC-852 | Detector efficiency with a prescribed spin singlet and losses. |
| PC-90321 | Transitivity of nonlocality across pairs in a three-qubit extension. |

I also checked PC-5544 (white noise and balanced observables), PC-9857 (prescribed measurement incompatibility), PC-11819 and PC-11820 (specific qubit measurement families). None asks for the unrestricted eleven-dimensional maximum. The exclusions in the brief were checked separately. In particular, Bell-pair measurements for spin correlations, overlapping Bell tomography and the metrology value of noisy Bell pairs use different experiments and objectives.

## GitHub issues

I used the GitHub issue search connector with the repository selector [OpenRSI-Foundation/physics-commons](https://github.com/OpenRSI-Foundation/physics-commons/issues), `topn=100` and separate `state=open` and `state=closed` requests. For each fragment in the first column prepend `is:issue in:title,body ` unless the row already starts with `is:issue`. Quoted groups were entered together. Transient transport errors were retried. An asterisk denotes hitting the result cap, **not** a total. Unicode-only and punctuation-heavy queries in particular can return unrelated records.

| Query | Open | Closed |
|---|---:|---:|
| `"1006.3032"` | 0 | 0 |
| `"2608.29734"` | 0 | 0 |
| `"2612.40716"` | 0 | 0 |
| `"10.1103/PhysRevA.82.022116"` | 0 | 0 |
| `"PhysRevA.82.022116"` | 0 | 0 |
| `"Pál"` | 8 | 27 |
| `"Pal"` | 8 | 27 |
| `"Vértesi"` | 3 | 26 |
| `"Vertesi"` | 3 | 26 |
| `"Pauwels"` | 1 | 10 |
| `"Falconi"` | 1 | 1 |
| `"I3322"` | 0 | 4 |
| `"I_3322"` | 0 | 1 |
| `"I_{3322}"` | 1 | 3 |
| `"I₃₃₂₂"` | 100* | 100* |
| `"3322"` | 3 | 7 |
| `"dimension witness"` | 6 | 40 |
| `"Schmidt number"` | 5 | 36 |
| `"three-setting"` | 20 | 52 |
| `"0.250875"` | 0 | 0 |
| `"Bell inequality" "dimension"` | 3 | 33 |
| `"Bell" "eleven"` | 2 | 9 |
| `"Bell" "twelve"` | 1 | 6 |
| `"Bell" "local dimension"` | 0 | 41 |
| `"I 3322"` | 1 | 5 |
| `"3322" "Bell"` | 1 | 5 |
| `"3,3,2,2" "Bell"` | 0 | 0 |
| `"I_{3,3,2,2}"` | 0 | 0 |
| `"I₃₃₂₂" "Bell"` | 57 | 100* |
| `"Bell" "Schmidt rank"` | 3 | 21 |
| `"I3322" "dimension"` | 0 | 1 |
| `"Pál" "Vértesi"` | 1 | 8 |
| `"Bell" "1/4" "dimension"` | 16 | 100* |
| `is:issue in:title "Bell" "new problem"` | 6 | 11 |
| `is:issue in:title "Bell" "newly posed problem"` | 0 | 0 |
| `is:issue in:title,body,comments "I3322"` | 0 | 5 |
| `is:issue in:title,body,comments "3322" "Bell"` | 1 | 5 |

To check the broad results independently of how GitHub tokenizes subscripts, I also searched `is:issue in:title,body "Bell"`. There were 58 open results. The closed search reached the limit, including on the intermediate 17–24 and 17–20 December partitions. Splitting by `created:` gave the following disjoint final partitions, each below the limit.

| Closed issue creation dates | Results |
|---|---:|
| Before 2026-12-01 | 0 |
| 2026-12-01 through 2026-12-16 | 88 |
| 2026-12-17 through 2026-12-18 | 99 |
| 2026-12-19 through 2026-12-20 | 46 |
| 2026-12-21 through 2026-12-24 | 70 |
| From 2026-12-25 through the search | 85 |

This pass returned 446 distinct issues. Across all searches, deduplicating by issue number yielded **794 issues**. I scanned the returned titles and bodies after NFKC normalization for `I[\W_]*3[\W_]*3[\W_]*2[\W_]*2` case-insensitively, the three identifiers and the DOI suffix, then examined the matches and related proposal titles. The exact-topic hits are below. The links identify the public issue records read through the connector.

| Issues | Why the questions differ |
|---|---|
| [#235](https://github.com/OpenRSI-Foundation/physics-commons/issues/235) | Loss threshold for a spin singlet, PC-852. |
| [#467](https://github.com/OpenRSI-Foundation/physics-commons/issues/467), [#1394](https://github.com/OpenRSI-Foundation/physics-commons/issues/1394) | PC-284 solution and review, with a different feasible set defined by public-setting decompositions. |
| [#3036](https://github.com/OpenRSI-Foundation/physics-commons/issues/3036), [#3170](https://github.com/OpenRSI-Foundation/physics-commons/issues/3170) | Three-qubit transitivity and a solution for three settings per party. |
| [#4058](https://github.com/OpenRSI-Foundation/physics-commons/issues/4058) | Many-copy activation for a bound entangled state. |
| [#7875](https://github.com/OpenRSI-Foundation/physics-commons/issues/7875) | Prescribed biased trine qubit effects. |
| [#12159](https://github.com/OpenRSI-Foundation/physics-commons/issues/12159) | Challenge concerning the use of every setting of an incompatibility family. |

The broader title search also located #4150 on synchronous correlations with five settings, #11530 and #12103 on copies of isotropic states, and #13201 on CHSH tests in fixed planes. None has the same score and feasible set. This is a dated screen of the catalog and indexed public issues. It cannot exclude an unindexed submission, a later issue, or an equivalent formulation lacking these search terms.

The draft follows the [repository issue form](https://github.com/OpenRSI-Foundation/physics-commons/blob/main/.github/ISSUE_TEMPLATE/submit-problem.yml) as read in this review, blob `a53bbbec0db3f14e4cda497fbd47214b9852b8d1`. No issue was opened.

# Duplicate screening for the six-state Bell discrimination threshold

**29 December 2026 · No matching problem found.** The comparison unit is the minimum cardinality of a subset of the cyclic Weyl Bell basis of $\mathbb C^{13}\otimes\mathbb C^{13}$ defeating perfect, unassisted, single-copy, one-way LOCC. A question asking for $f_{\rm GBS}(d)$ in general or a solution covering $d=13$ would also count. The exclusions supplied in the OP-0089 brief were applied. The problem concerns the local identification of entangled states and does not ask about an incompatibility threshold, an entangled measurement's implementation cost, verification of a known state or a Bell-inequality violation.

## Catalog snapshots

| Directly inspected source | Generated UTC | Records | SHA-256 of downloaded JSON |
|---|---|---:|---|
| [Public commons_founding.json](https://openrsi.foundation/openrsi-physics/data/commons_founding.json) | 2026-12-24 09:56:37 | 11,422 | `38637949cdaff495686243176cc0f4aa19719e0f8cc1c5c15c008ae894be386a` |
| [Repository index at 1216d71](https://raw.githubusercontent.com/OpenRSI-Foundation/physics-commons/1216d71f2cef8c1e9ebf1ddbc48d846e19b23832/problems/index.json) | 2026-12-27 04:24:48 | 11,272 | `dc1d124d07b083c5dd8b6be86b5dc591f082d1238b7b46d86b3ae38960c45e58` |

The two exports differ by 87 IDs only in the index and 237 only in the public export. Both were searched separately. The form used was the repository's [submit-problem.yml](https://github.com/OpenRSI-Foundation/physics-commons/blob/1216d71f2cef8c1e9ebf1ddbc48d846e19b23832/.github/ISSUE_TEMPLATE/submit-problem.yml), blob `a53bbbec0db3f14e4cda497fbd47214b9852b8d1`.

I scanned all records in each `problems` array. The first four passes use the complete JSON record serialized with Unicode characters preserved, including statements and sources where present. I applied Unicode NFKC normalization, case folding, replacement of Unicode dashes and minus signs by ASCII hyphens and whitespace collapsing. The last pass uses titles only. Counts overlap.

| Pass | Public export | Repository index |
|---|---:|---:|
| Bibliographic identifiers | 0 | 0 |
| Generalized Bell, GBS, Weyl–Bell and Bell basis variants | 20 | 3 |
| Distinguishability or discrimination together with a subject term | 55 | 3 |
| One-way communication together with a subject term | 14 | 0 |
| Broad title screen | 27 | 27 |
| Unique records flagged | 102 | 29 |

The following regular expressions specify the passes. Each line is a separate pattern. Passes three and four require the same record to match the subject line as well.

```text
1  1805\.09211|2503\.23073|2504\.11747|2102\.07400|s11128-019-2257-y|s40507-025-00393-8|physreva\.111\.042408|physreva\.103\.052429|physrevlett\.92\.177905|0311026
2  \bgeneral(?:is|iz)ed[ -]+bell\b|\bgbs(?:s)?\b|\bf[ _{}]*gbs|\bweyl[ -]+bell\b|\bbell[ -]+basis\b|\bbell[ -]+bases\b
3  \b(?:indistinguish|distinguish|discriminat|inaccessib)\w*
4  \b(?:one|1)[ -]?way\b|\b1[ -]?locc\b
subject  \b(?:locc|maximally entangled|bell states?|weyl|generalized pauli|generalised pauli|heisenberg.weyl)\b
5  \blocc\b|\bmaximally entangled\b|\bbell states?\b|\blocal (?:in)?distinguish|\blocal discrim|\bweyl.heisenberg\b|\b(discriminat|distinguish)\w*\b.*\bbell\b
```

I reviewed the flagged titles and read the problem descriptions for potential matches. The broad patterns pick up Gaussian boson sampling, unrelated Weyl terminology and unrelated uses of discrimination. The closest records are discussed below.

## GitHub issues in both states

Search scope was `repo:OpenRSI-Foundation/physics-commons is:issue`. I used the GitHub connector and the public GitHub search API at `https://api.github.com/search/issues` with `per_page=100` and each query below added to the scope. The API calls used both states by default and were checked by each item's state. Every response in this table had `incomplete_results=false` and the returned item count equalled `total_count`. The table gives issue numbers. A dash means zero.

| Query suffix | Open | Closed |
|---|---|---|
| `"generalized Bell"` | — | 4121, 5415, 4288, 4291, 3616, 2889, 3127, 3592, 365 |
| `"generalized Bell" in:title,body,comments` | — | Same nine |
| `"LOCC" "distinguish"` | — | 2220, 9430, 2889, 3088, 1279, 3351, 1684, 4058, 1985 |
| `"Bell" "indistinguishable" in:title` | — | — |
| `"GBS" "LOCC"` | — | — |
| `"1805.09211" OR "2503.23073" OR "s11128-019-2257-y" OR "s40507-025-00393-8"` | — | — |
| `"Bell" "discrimination" in:title` | — | 365, 1019, 857 |
| `"LOCC" "indistinguishability"` | — | — |
| `"one-way" "distinguishable"` | — | 2889, 3088, 3127, 1995 |
| `"Bell" "distinguish" in:title` | — | — |
| `"LOCC" in:title` | 13237, 13275, 13367 | 3645, 3646, 4151, 1477, 845, 2365, 1407, 2220, 1427, 4399, 1786, 1279, 5533, 3088, 2937, 2936, 2891, 9430, 4155, 2889, 3234, 208, 351, 2366, 3269, 3626 |
| `"maximally entangled" in:title` | 13382, 13245 | 3637, 5192, 6647, 3997, 2400, 3127, 3088, 2889, 4044, 4037 |
| `"GBS" in:title` | — | — |
| `"LOCC" "discrimination"` | 13382, 13339 | 3088, 2889, 5533, 3127, 3351, 6647, 3997, 2943 |
| `"one-way" "maximally entangled"` | 13382, 12580 | 3088, 2889, 3127, 3351, 2220, 9556, 5533, 4155, 1337, 1985, 11378, 2578 |
| `"GBSs" "distinguishability"` | — | — |
| `"Weyl" "one-way" "LOCC"` | — | 208, 5533 |
| `"Bell" "distinguishability" in:title` | — | 2968 |
| `"Bell" "distinguishable" in:title` | — | 2968 |

The API queries above returned 61 distinct issues, seven open and 54 closed. I also ran explicit `is:open` and `is:closed` searches for `"generalized Bell"` (0 and 9) and `"one-way" "maximally entangled"` (2 and 12). The connector's separate state searches for `"generalised Bell"`, `"f_GBS"` and `"s40507-025-00393-8"` had no matches in either state. The connector query `"generalized Bell states" in:title,body,comments` had no open and six closed results, all among the nine broader hits. The combination `"indistinguishable" "Bell states"` added an open physics result about indistinguishable photons from an hBN defect. Failed transport calls were excluded from the counts and key searches were repeated through the public API.

The open photon result is #11819. A further `"one-way" "Bell states"` connector pass returned no open issues and closed #2220, #3645, #2889, #3127, #4155, #4058, #2938, #3291 and #3139. The remaining extra hits concern distillation or a measurement loss threshold.

### Final check of recent submissions

A separate refresh using `created:>=2026-12-28` and each quoted phrase below returned the following hits. These overlap the earlier table and are excluded from its total. I also checked the latest 100 records from the repository issues endpoint with `state=all`, ordered by creation (#13617 through #13716). A follow-on page transfer was incomplete, so the refresh used the three targeted searches. None of the hits described the proposed threshold.

- `generalized Bell` returned 0 open and 0 closed results.
- `LOCC` returned 17 open and 2 closed results. Open IDs were 13275, 13237, 12087, 13367, 13339, 13319, 13294, 13286, 13255, 13212, 13382, 12998, 13010, 13386, 12103, 12580, 11545. Closed IDs were 11372, 12759.
- `maximally entangled` returned 13 open and 6 closed results. Open IDs were 13382, 13245, 12179, 13339, 12135, 11530, 12103, 13550, 12293, 13347, 13261, 12580, 11814. Closed IDs were 11211, 11436, 11201, 11435, 11500, 11378.

## Closest matches inspected

| Catalog or issue | Reason for separation |
|---|---|
| PC-90312, [#2889](https://github.com/OpenRSI-Foundation/physics-commons/issues/2889), [#13382](https://github.com/OpenRSI-Foundation/physics-commons/issues/13382) | These concern **three** arbitrary orthogonal maximally entangled states. The parent asks about two-way protocols. The follow-up investigates whether feedback is needed for triples. Here all triples from the chosen basis already have a one-way protocol by the five-state argument. |
| PC-90339, [#3088](https://github.com/OpenRSI-Foundation/physics-commons/issues/3088), [#13339](https://github.com/OpenRSI-Foundation/physics-commons/issues/13339) | Message count and first measurements for triples in dimension four. The proposed variable is set size at fixed dimension 13 and fixed direction. |
| PC-90485, [#3616](https://github.com/OpenRSI-Foundation/physics-commons/issues/3616) | Same Weyl basis, different operational quantity. This optimizes a convex roof for mixed Bell-diagonal states. |
| Problem 80, [#365](https://github.com/OpenRSI-Foundation/physics-commons/issues/365) | Optical discrimination of dual-rail Bell states with auxiliary photons and a success-probability objective. The proposed observers are spatially separated, with arbitrary local measurements and exact success required. |
| PC-90145, PC-90492, PC-90307 and PC-91332 | Respectively the entanglement cost of a joint measurement, finite-copy purification, asymptotic state exclusion and overlapping tomography. None asks for identification of an unknown label from the fixed basis. |

This is an indexed public search, supplemented by direct retrieval of the relevant issue texts and catalog records. It cannot cover private drafts, unavailable material or later changes. Nothing was posted.

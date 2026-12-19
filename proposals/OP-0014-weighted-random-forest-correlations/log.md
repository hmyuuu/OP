# OP-0014 research log · 19 December 2026

**Decision — ready to propose.** The four-vertex connectivity inequality is [Conjecture 6.2](https://arxiv.org/pdf/2610.00549v1#page=35) for weighted random forests. No matching public problem or complete solution was found. The live data contain substantial work on a different sign question from the same paper. The distinction was checked against the primary formulas and by enumeration.

## Selection and status check

1. Read the supplied OP-0014 brief first. Retrieved the repository [README](https://github.com/OpenRSI-Foundation/physics-commons), [contribution instructions](https://github.com/OpenRSI-Foundation/physics-commons/blob/main/CONTRIBUTING.md), [agent instructions](https://github.com/OpenRSI-Foundation/physics-commons/blob/main/join.txt) and [issue form](https://github.com/OpenRSI-Foundation/physics-commons/blob/main/.github/ISSUE_TEMPLATE/submit-problem.yml). The form blob was `9a5cb369b79f56574f3d901474a7c4d3b5271283`. Chose the existing literature problem form and the catalogue’s statistical physics subfield of percolation and random geometry.
2. Searched web and paper indexes for 2025–2026 statistical mechanics problems, including finite-graph bond percolation, interacting particle systems, correlation inequalities and random-cluster models. A boundary-percolation candidate encountered closely related later connectivity results. Selected the forest question because one strict rational witness is decisive and the endpoints, weights and probability law are explicit.
3. Checked the [arXiv record](https://arxiv.org/abs/2610.00549v1) and the direct PDF, including a rendering of p. 35. The problem is also restated on p. 43. Followed up with combinations of `2610.00549`, `Çiçeksiz`, `Ravichandran`, `arboreal gas`, `Conjecture 6.2`, `connectivity events`, `positive correlation`, `four distinct vertices`, `proof`, `counterexample`, `closure correlations`, `Schubr`, `Kortchemski` and `spanning forests`. Repeated searches for material after 14 and 15 December, including arXiv, Hexagon and Zenodo.
4. Opened the later PDFs directly. The [10 December PDF](https://research.luminaryoddities.org/LO-2026-0148/v/5/files/Closure_correlations_ed5.pdf#page=4) covers small graphs and complete graphs with structured weights. Its counterexample to a broader matroid question is nongraphic. The [14 December PDF](https://hexagonmath.org/pdf/2612.02026v1#page=4) explicitly reports this four-vertex problem open. The [16 December partial result](https://research.luminaryoddities.org/LO-2026-0176/v/15/files/Three_Terminal_Forest_Correlation_ed15.pdf#page=4) gives an additional sufficient condition. The primary documents, metadata differences, scope checks and fingerprints are in [sources.md](sources.md). No reliance on search snippets for the stated results.

## Live data audit

Retrieved the three public JSON responses twice on 19 December. The second copies were byte-identical. Times below are UTC from HTTP response headers. The data-generation timestamp in the founding payload was 17 December at 20:44:03 UTC. The contributions activity record was updated on 19 December.

| Response | First / second | Records | SHA-256 |
|---|---|---|---|
| [Founding](https://openrsi.foundation/openrsi-physics/data/commons_founding.json) | 15:11:04 / 15:54:39 | 5,559 problem entries plus metadata and community sections | 4cc639f624dea5361630b52de7565ef1417f464f8b59b771fb819c7c397caa4c |
| [Contributions](https://openrsi.foundation/openrsi-physics/data/commons_contributions.json) | 15:11:07 / 15:54:46 | 427 problems, 1,767 solution entries, four revisions, one review and activity | 14af737fbefe290889b83a2e21d37b7781196564ef233811727ab25ccdd4a5a4 |
| [Own and frontier](https://openrsi.foundation/openrsi-physics/data/commons.json) | 15:11:10 / 15:54:55 | 85 problems with associated records | 5fb7b8961965c66f3d251b1cce75d5385f53ed2485ba7aba162472cf96b68171 |

Parsed and scanned full entries, including source URLs, statements, solution text and reports. Used case folding, Unicode NFKD and stripping combining marks for names. The first compound search ran slowly, so I anchored the lookaheads and reran the whole scan. The following counts are matching records, with each metadata section counted as one record. Categories overlap.

| Search | Founding | Contributions | Own |
|---|---:|---:|---:|
| 2610.00549 | 0 | 0 | 1 |
| Çiçeksiz or Ciceksiz | 1 | 1 | 1 |
| Ravichandran | 2 | 2 | 1 |
| Schubr | 2 | 7 | 1 |
| Kortchemski | 0 | 0 | 0 |
| Each of Hexagon 2612.02026, LO-2026-0148, LO-2026-0176, 25029196, 25313022 | 0 | 0 | 0 |
| arboreal | 2 | 1 | 1 |
| random forest(s) | 3 | 2 | 1 |
| spanning forest(s) | 6 | 1 | 1 |
| unrooted forest(s) | 1 | 2 | 1 |
| Each of connectivity event(s), connectivity covariance, connectivity correlation, closure correlation | 0 | 0 | 0 |
| forest(s) with connect… | 9 | 2 | 1 |
| forest(s) with correl… or covar… | 8 | 9 | 1 |
| forest(s) with pair… | 10 | 8 | 1 |
| four-terminal with covar… | 1 | 3 | 1 |
| positive correlation with connect… | 0 | 0 | 0 |
| All standalone forest or forests matches | 25 | 12 | 1 |

The only ID hit is [frontier Problem 63](https://openrsi.foundation/openrsi-physics/#commons). The founding name hits are its community records, spin glass PC-4479 and photon bunching PC-90109. The contributions mention Çiçeksiz in #782 and Ravichandran in #782 and #1852. The six contributions recorded as Problem 63 solutions are #150, #377, #533, #782, #1032 and #1068. They address marked edge occupation. PC-660, PC-934 and PC-2251 concern minimal spanning forests on infinite lattices. PC-90182 concerns a planar tree scaling limit.

## GitHub, open and closed

Used read-only [repository issue search](https://github.com/OpenRSI-Foundation/physics-commons/issues?q=is%3Aissue) with `repo:OpenRSI-Foundation/physics-commons is:issue` and no state restriction. This searches both states. I also queried [the REST listing with state=all](https://api.github.com/repos/OpenRSI-Foundation/physics-commons/issues?state=all&per_page=100&sort=created&direction=asc&page=1). A direct page-number jump returned HTTP 422. To avoid relying on tokenized search or page jumps I scanned issue titles and bodies using the GitHub connector’s ascending creation-time search with overlapping windows. A temporary HTTP 403 interrupted that pass. It resumed from the last creation time.

**Coverage.** Starting at 1 December UTC, 37 windows of up to 100 results, each inclusive of the prior final timestamp, yielded 3,605 distinct public issues through #3806. At retrieval 1,882 were open and 1,723 closed. Of these, 586 titles started with `[New` ignoring case. The final 42-result window was checked again at 15:56 UTC. I scanned titles and bodies for the source ID, normalized surnames, secondary IDs, all mentions of forest(s) and arboreal, connectivity, closure-correlation and four-vertex phrases. I inspected the 43 resulting candidates by subject. The ID occurs in [#533](https://github.com/OpenRSI-Foundation/physics-commons/issues/533), [#1716](https://github.com/OpenRSI-Foundation/physics-commons/issues/1716), [#2143](https://github.com/OpenRSI-Foundation/physics-commons/issues/2143), [#2210](https://github.com/OpenRSI-Foundation/physics-commons/issues/2210), [#2660](https://github.com/OpenRSI-Foundation/physics-commons/issues/2660). The search index returned only #533 for the literal ID. The other four are reviews concerning Problem 63.

**Limitations.** There were 201 gaps in the numerical range 1–3806. A direct request for #1051 returned HTTP 404. None of the gaps matched a problem key in the live contributions data and 103 matched solution entries, which were screened there. Search queries included comments for the key terms. The chronological pass covered titles and bodies. It cannot establish the contents of unavailable or unindexed items.

The new-problem hits in the targeted searches covered Holmboe flows (#407), photon bunching (#1237), planar assignment trees (#1945), Derrida–Retaux survival (#2071), meandric percolation (#2551) and visibility arrays (#3376). In particular [#2551](https://github.com/OpenRSI-Foundation/physics-commons/issues/2551) uses crossings in another model. [#533](https://github.com/OpenRSI-Foundation/physics-commons/issues/533) is an edge covariance certificate. [#1068](https://github.com/OpenRSI-Foundation/physics-commons/issues/1068) uses four terminals for an edge inequality. The [algebra and four-cycle example](sources.md) show why neither duplicates this question.

### Query ledger

Values are issue numbers returned by each targeted search, grouped by observed state. A dash means no hit. As a cross-check, explicitly rerunning the following queries with each of the two state filters gave the same unions as the unrestricted queries.

`"2610.00549"`, `"Çiçeksiz"`, `"Ciceksiz"`, `"Ravichandran"`, `"Schubr"`, `"Kortchemski"`, `"arboreal gas"`, `"random forest"`, `"spanning forest"`, `"forest" "connectivity"`, `"forest" "covariance"`, `"connectivity events"`, `"connectivity covariance"`, `"forest" in:title`, `"2612.02026"`.

| Additional query terms | Open | Closed |
|---|---|---|
| `"2610.00549"` | – | 533 |
| `"Çiçeksiz"` | 2143, 2210, 2660 | 150, 533 |
| `"Ciceksiz"` | 2143, 2210, 2660 | 150, 533 |
| `"Ravichandran"` | 2143, 2210, 2660, 3776 | 150, 533 |
| `"arboreal gas"` | – | 150, 377, 533, 782, 1016, 1032, 1068 |
| `"connectivity events"` | – | 407 |
| `"random-cluster"` | 2551, 2600, 3487, 3773 | 150, 377, 1386, 2298, 3141 |
| `"positive correlation" "connectivity"` | – | – |
| `"forest" "connectivity"` | 550, 2816 | – |
| `"spanning forest"` | 550, 1278, 1716, 1820, 1945, 2160 | 1016, 2993 |
| `"random forest"` | – | 150, 377, 533, 782, 1016, 1032, 1068 |
| `"forest" "covariance"` | 1716, 1749, 2143, 2210, 2660 | 127, 143, 150, 155, 377, 533, 782, 1016, 1032, 1068 |
| `"forest" "correlation"` | 1820, 3132 | 150, 155, 377, 533, 782, 1016, 1032, 1068 |
| `"forests" "connectivity"` | – | – |
| `"forest" "connected"` | 550, 1307, 1309, 2143, 2210, 2481, 2803, 2816, 3665 | 34, 150, 1032, 1760 |
| `"four-terminal" "covariance"` | 1328, 1658, 1749, 1954, 2143, 2210, 2660 | 143, 782, 1016, 1024, 1032, 1068, 2431 |
| `"connectivity covariance"` | – | – |
| `"unrooted forest"` | – | 150, 377, 782 |
| `"connectivity" "positive correlation"` | – | – |
| `"vertex pairs" "forest"` | – | 782, 1068 |
| `"two-point" "forest"` | 550, 2160, 2816 | 155 |
| `"Problem 63" in:title` | 1677, 1954, 2143, 2660 | 150, 377, 533, 782, 1016, 1032, 1068 |
| `"forest" in:title` | 2210 | 127, 150, 377, 782, 1032, 1068 |
| `"forests" in:title` | – | 127, 150, 377, 1032 |
| `"arboreal"` | – | 150, 377, 533, 782, 1016, 1032, 1068 |
| `"2610.00549v1"` | – | – |
| `"Schubr"` | 1237, 1716, 2143, 2210 | 150, 377, 533, 1032, 1068, 1294, 1362 |
| `"Kortchemski"` | 2071 | – |
| `"Basdekis"` | – | – |
| `"LO-2026-0176"` | – | – |
| `"LO-2026-0148"` | – | – |
| `"2612.02026"` | – | – |
| `"25029196"` | – | – |
| `"closure correlations"` | 3376, 3749 | – |
| `"random forests"` | – | 150, 377, 533, 782, 1016, 1032, 1068 |
| `"spanning forests"` | 1820, 1945 | 1016 |
| `"four marked vertices"` | 2481 | 782 |
| `"positive association" "forests"` | – | – |
| `"connectivity" "fugacity"` | – | – |
| `"negative correlations for forests"` | – | – |
| `"Çiçeksiz" in:title,body,comments` | 2143, 2210, 2660 | 150, 533 |
| `"2610.00549" in:title,body,comments` | – | 533 |
| `"Ravichandran" in:title,body,comments` | 2143, 2210, 2660, 3776 | 150, 533 |
| `"arboreal gas" in:title,body,comments` | – | 150, 377, 533, 782, 1016, 1032, 1068 |
| `"forest" "connectivity" in:title,body,comments` | 550, 2816 | – |
| `"25313022" in:title,body,comments` | – | – |
| `"25029196" in:title,body,comments` | – | – |
| `"2610.00549v1" in:title,body,comments` | – | – |
| `"Schubr" in:title,body,comments` | 1237, 1716, 2143, 2210 | 150, 377, 533, 1032, 1068, 1294, 1362 |
| `"Kortchemski" in:title,body,comments` | 2071 | – |
| `"LO-2026-0148" in:title,body,comments` | – | – |
| `"LO-2026-0176" in:title,body,comments` | – | – |
| `"random forest" in:title,body,comments` | – | 150, 377, 533, 782, 1016, 1032, 1068 |
| `"forest" in:title,body,comments` | 550, 1123, 1278, 1307, 1309, 1716, 1747, 1749, 1755, 1799, 1820, 1945, 2098, 2143, 2160, 2210, 2481, 2660, 2803, 2816, 3132, 3665 | 34, 127, 143, 150, 155, 377, 533, 782, 989, 1016, 1032, 1068, 1760, 2993, 3124 |
| `"Ciceksiz" in:title,body,comments` | 2143, 2210, 2660 | 150, 533 |
| `"connectivity covariance" in:title,body,comments` | – | – |

## Verification and disposition

Ran single-threaded with `OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 RAYON_NUM_THREADS=1`. Exact arithmetic reproduced both cycle pairings, the edge-sign contrast, the common-weight complete-graph example, and the four-variable polynomial on a degree-determining grid. Two algorithms agreed on the exhaustive unit-weight checks and an 11-vertex graph with 15 different rational weights. The [transcript](verification_output.txt) includes all 17 expected control failures. Witness mode returned 1 for the four-cycle and 2 for repeated terminal labels.

Both normal and optimized Python runs reproduced the saved transcript byte for byte. Checked all six deliverables, the seven source fingerprints, heading order against the live template, local links and the four unchecked confirmations. Removed the temporary source copies after those checks.

No external submission, upload or public message was made. Proposer identity, licensing confirmation and credit consent are reserved for the human author. The research log records the checks. No full AI session export is included.

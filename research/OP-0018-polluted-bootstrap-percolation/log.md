# Research and duplicate-check log

20 December 2026, UTC+8 (19 December UTC). Read-only online research. Outputs stayed local.

## Selection and open status

- **01:16–01:18** Read the brief and the [Physics Commons form](https://github.com/OpenRSI-Foundation/physics-commons/blob/main/.github/ISSUE_TEMPLATE/submit-problem.yml). Searched 2025–2026 arXiv results for explicit questions on Ising inequalities, exclusion processes and percolation. A trial search on [Watanabe's PDF](https://arxiv.org/pdf/2612.02542#page=2) demonstrated the need for more than an identifier query. A quoted ID search missed [#1709](https://github.com/OpenRSI-Foundation/physics-commons/issues/1709), which both the surname and Lee–Yang searches found. Discarded that candidate. Also excluded cases already answered in the [Hamming graph paper](https://arxiv.org/pdf/2612.28216#page=4).
- **01:18–01:21** Read [the selected paper](https://arxiv.org/pdf/2503.15746v1#page=2), including the explicit question below Figure 1 and both main statements. Checked the model, the lower-bound construction and the bibliographic record. The publisher served an HTML page at the journal PDF address. Used the arXiv version for every mathematical locator.
- **01:19–01:26** Searched by title, authors, arXiv ID and variants including `polluted bootstrap percolation`, `modified rule`, `obstacles`, `log log`, `logarithmic correction` and `sharp threshold`. Used web and arXiv full-text searches and OpenAlex title and citation searches. An optional Semantic Scholar request returned HTTP 429. OpenAlex's expanded results accounted for both citing works. Checked each PDF and the later Lean statement. See [the source audit](sources.md). No later proof, disproof or improved bound for the stated question surfaced.

## Live catalogue checks

Read the full JSON objects, including source fields and summaries, and searched their decoded text case-insensitively. For counts, group by record and count a match once per record. The founding rows comprise the problems and the three community collections. Contribution rows comprise problems, solutions, revisions and reviews. Also checked the remaining metadata for the distinctive terms.

| Download | Data and scope | SHA-256 of response body |
|---|---|---|
| [Founding](https://openrsi.foundation/openrsi-physics/data/commons_founding.json) | Generated 2026-12-17 20:44:03 UTC. 5,562 problems, 87 own entries, 2 community solutions and 4 community revisions. | `b5bae956bc693085d7c364583955ab6c6e50828f532054ab271d3e92a3647000` |
| [Contributions](https://openrsi.foundation/openrsi-physics/data/commons_contributions.json) | Activity updated 2026-12-19. 430 problems, 1,806 solutions, 4 revisions and 1 review. | `52a8a1ee815247a44413613fddc07b0caf738c3a29cdaba25333d32486879194` |

Cross-checked the site's [index](https://openrsi.foundation/openrsi-physics/data/commons/index.json), [text](https://openrsi.foundation/openrsi-physics/data/commons/text.json) and [own entries](https://openrsi.foundation/openrsi-physics/data/commons/own.json). The index reports the same 5,562 entries. No additional match emerged.

## GitHub, open and closed

Read [the issues API with state=all](https://api.github.com/repos/OpenRSI-Foundation/physics-commons/issues?state=all&per_page=100&page=1) in pages of 100 through the short 37th page. Refreshed page one, kept the newest copy by issue number, and excluded two pull requests. The last pass at **01:26 Taipei** reached #3857. The 3,656 distinct issue titles and bodies comprised 1,898 open and 1,758 closed issues as fetched, matching the independent [issue-only count](https://api.github.com/search/issues?q=repo%3AOpenRSI-Foundation%2Fphysics-commons%20is%3Aissue&per_page=1) in total. All 32 numbers from #3509 through #3540 were present. None matched the percolation or distinctive source terms.

In addition to the full title and body scan, used GitHub search without a state restriction, with `repo:OpenRSI-Foundation/physics-commons is:issue`. Repeated distinctive searches using `in:title,body,comments`. Separate queries for [the exact phrase](https://github.com/OpenRSI-Foundation/physics-commons/issues?q=is%3Aissue%20%22bootstrap%20percolation%22), [the arXiv ID](https://github.com/OpenRSI-Foundation/physics-commons/issues?q=is%3Aissue%20%222503.15746%22), `25-ECP713`, `polluted`, `modified bootstrap`, `Gravner`, `Holroyd`, `Sivakoff`, `Sangchul Lee` and `"Lee" "percolation"` each returned zero. The surname `Lee` by itself returned 105 indexed results. The table uses the direct record scan, which also handles words joined with punctuation and variants of percolation. No complete download of comments was assumed.

## Search results by matching record

| Search term or combination | Founding | Contributions | GitHub issues |
|---|---:|---:|---:|
| `2503.15746` | 0 | 0 | 0 |
| `25-ECP713` | 0 | 0 | 0 |
| `Gravner` | 0 | 0 | 0 |
| `Holroyd` | 0 | 0 | 0 |
| `Sivakoff` | 0 | 0 | 0 |
| `Lee` as a whole word | 63 | 43 | 106 |
| `Sangchul` | 0 | 0 | 0 |
| `bootstrap percolation` with whitespace or hyphens | 1 | 0 | 0 |
| `modified bootstrap` with whitespace or hyphens | 0 | 0 | 0 |
| `pollut` | 5 | 0 | 0 |
| `chimney` | 0 | 0 | 0 |
| `percolat` | 121 | 19 | 49 |
| `percolat` and `bootstrap` anywhere in one record | 2 | 0 | 1 |
| `percolat` and whole-word `Lee` | 2 | 1 | 0 |

## Closest records and disposition

- [PC-654](https://openrsi.foundation/openrsi-physics/#commons/p/PC-654) contains the exact phrase in its keywords. It asks about fixation under asynchronous majority-spin dynamics with random tie breaking. This proposal studies irreversible growth amid permanent obstacles, with a separate condition on each axis.
- [PC-5699](https://openrsi.foundation/openrsi-physics/#commons/p/PC-5699) uses bootstrap methods for critical Potts correlations. [#3181](https://github.com/OpenRSI-Foundation/physics-commons/issues/3181) uses a bootstrap standard error in cosmological bubble percolation. Those are the other two records combining the broad terms.
- The `Lee` and `percolat` overlap came from [PC-793](https://openrsi.foundation/openrsi-physics/#commons/p/PC-793) on condensates and [PC-4479](https://openrsi.foundation/openrsi-physics/#commons/p/PC-4479) on spin glasses, including [#1852](https://github.com/OpenRSI-Foundation/physics-commons/issues/1852). The five `pollut` matches concern stellar enrichment or aerosols. None uses the proposed update rule.
- [PC-639](https://openrsi.foundation/openrsi-physics/#commons/p/PC-639) concerns independent site connectivity. [#3762](https://github.com/OpenRSI-Foundation/physics-commons/issues/3762) asks about bond connectivity. [#2454](https://github.com/OpenRSI-Foundation/physics-commons/issues/2454) scores paths in a random bond environment. They share a lattice with the proposed question.
- Additional wording searches included `threshold growth`, `permanently blocked`, `closed sites`, `occupied neighbor`, `occupied neighbour`, `obstacle density` and `eventually occupied`. The issue matches concern jamming, sandpiles, a review or a hard-core Gibbs measure. No equivalent question was identified.

## Reproduction and limits

The local verifier was run with all three requested thread variables set to 1. It compares exact probabilities and tests ten intentional failures including changes to the update rule, theorem and issue headings. Additional full-process trials with a malformed heading and an exponent changed to six each exited with code 1. The [saved output](verification_output.txt) is the unchanged standard output from a clean run on the draft.

The searches support a proposal as of the dates above. They cannot exclude unindexed work, newly opened issues or a differently worded equivalence. The draft leaves all contributor commitments pending. No online submission was made.

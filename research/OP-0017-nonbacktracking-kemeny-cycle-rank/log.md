# OP-0017 · Redacted activity log

**20 December 2026, UTC+8.** This record lists searches, observations, decisions and checks. It omits local paths, credentials and private deliberations. No issues, comments, repositories or other materials were published.

## Selection and source review

1. Read the local OP-0017 brief first. Checked the [live issue form](https://github.com/OpenRSI-Foundation/physics-commons/blob/main/.github/ISSUE_TEMPLATE/submit-problem.yml) (blob `9a5cb369b79f56574f3d901474a7c4d3b5271283`) and the repository's [participation instructions](https://github.com/OpenRSI-Foundation/physics-commons/blob/main/join.txt).
2. Screened recent arXiv work on spectral inequalities and packing. Excluded a packing lead because [issue 1241](https://github.com/OpenRSI-Foundation/physics-commons/issues/1241) and [issue 1353](https://github.com/OpenRSI-Foundation/physics-commons/issues/1353) already cover closely related contact optimization. Discarded a spectral lead after the current PDF differed from its search abstract.
3. Chose only the last question of [Li, Sun and Yang, §6](https://arxiv.org/pdf/2612.12817v1#page=22). Matched the [arXiv record](https://arxiv.org/abs/2612.12817v1) to the PDF, checked the hypotheses, hitting-time convention, formulas and theorem numbers against the printed pages, then checked the earlier [Breen et al. PDF](https://arxiv.org/pdf/2203.12049v1) and [record](https://arxiv.org/abs/2203.12049v1). See the [source map](sources.md).
4. Searched the web and arXiv literature for the title, ID, surnames, and combinations including `"nonbacktracking" "Kemeny" "tricyclic"`, `"Kemeny" "cyclomatic number" non-backtracking maximum bicyclic graphs cycle barbell`, and `nonbacktracking Kemeny tricyclic bicyclic fixed cyclomatic number maximum extremal graph cycle barbell`. Checked results after 8 December as well as searches without a date restriction. Found the source and earlier work on other graph classes or observables. No subsequent solution to the fixed-rank classification was found.

## Live Commons data

Downloaded the three public JSON documents directly by GET during this run. The first two are the mandatory sources. File sizes and SHA-256 digests identify the exact responses. The data files are unnecessary to run the numerical verifier.

| Feed | Contents at retrieval | Bytes | SHA-256 |
|---|---|---:|---|
| [Founding](https://openrsi.foundation/openrsi-physics/data/commons_founding.json) | 5,559 problems, generated 2026-12-17T20:44:03Z | 24325293 | `4cc639f624dea5361630b52de7565ef1417f464f8b59b771fb819c7c397caa4c` |
| [Contributions](https://openrsi.foundation/openrsi-physics/data/commons_contributions.json) | 427 problems, 1,767 solutions, 4 revisions, reviews and activity | 7605407 | `14af737fbefe290889b83a2e21d37b7781196564ef233811727ab25ccdd4a5a4` |
| [Own problems](https://openrsi.foundation/openrsi-physics/data/commons.json) | 85 problems | 755473 | `5fb7b8961965c66f3d251b1cce75d5385f53ed2485ba7aba162472cf96b68171` |

Searched the entire decoded objects, including references and contributions. Counts below are case-insensitive occurrences, so repeated references count more than once. For reproducibility, use `str(json.load(file))` in Python and `re.findall(pattern, text, re.I)`. Use a word boundary before a term, a trailing word boundary for names, escaped periods for IDs, and `[\s‐‑–-]+` between words. Also test `non[\s‐‑–-]*backtrack\w*`.

| Query | Founding | Contributions | Own |
|---|---:|---:|---:|
| Each of `2612.12817`, `2203.12049`, Kemeny, nonbacktracking and variants | 0 | 0 | 0 |
| Each of cyclomatic, tricyclic, bicyclic, barbell, random target | 0 | 0 | 0 |
| Cycle rank | 11 | 11 | 3 |
| Hitting time | 3 | 3 | 0 |
| Directed edge | 3 | 0 | 0 |
| First passage | 45 | 11 | 0 |
| Li / Sun / Yang | 205 / 272 / 385 | 134 / 26 / 102 | 12 / 0 / 21 |
| Each of Wei Li, Wensheng Sun and Yujun Yang | 0 | 0 | 0 |
| Breen / Faught / Glover / Kempton / Knudson / Oveson | 0 / 0 / 2 / 0 / 0 / 0 | 0 / 0 / 1 / 0 / 0 / 0 | 0 / 0 / 1 / 0 / 0 / 0 |

Inspected broader matches by record. Examples include PC-661 on rays in a mirror grid, PC-90127 on Lee–Yang zeros, PC-90270 on motor passage-time skewness, PC-90325 on Markov response, and Problem 63 on forest correlations. None ask for extremal directed-edge search times. A match on a common surname alone has little specificity.

## GitHub issues, both states

Used [OpenRSI-Foundation/physics-commons issue search](https://github.com/OpenRSI-Foundation/physics-commons/issues?q=is%3Aissue%20in%3Atitle%2Cbody%2Ccomments%20%22nonbacktracking%22) with `repo:OpenRSI-Foundation/physics-commons is:issue in:title,body,comments` and each quoted term. The GitHub connector exposes only open, closed or no state restriction. For `state=all` I used no restriction and also ran separate `is:open` and `is:closed` searches for the two principal topic terms. Both unions agreed with the unfiltered results. I split Li and Yang by creation date to stay below 100 results per request, using `created:<2026-12-16`, `created:2026-12-16..2026-12-17` and `created:>=2026-12-18`.

| Search | Hits and review |
|---|---|
| [2612.12817](https://github.com/OpenRSI-Foundation/physics-commons/issues?q=is%3Aissue%20%222612.12817%22) and [2203.12049](https://github.com/OpenRSI-Foundation/physics-commons/issues?q=is%3Aissue%20%222203.12049%22) | Zero for each, also zero suffixed with `v1` |
| [Kemeny](https://github.com/OpenRSI-Foundation/physics-commons/issues?q=is%3Aissue%20%22Kemeny%22) | 1 open, 0 closed. [#3823](https://github.com/OpenRSI-Foundation/physics-commons/issues/3823) cites a researcher named Kemeny in a decoding problem. |
| Nonbacktracking | 2 open, 1 closed. [#3725](https://github.com/OpenRSI-Foundation/physics-commons/issues/3725) is a separation bound, [#3126](https://github.com/OpenRSI-Foundation/physics-commons/issues/3126) concerns random matrices and [#2636](https://github.com/OpenRSI-Foundation/physics-commons/issues/2636) concerns ice entropy. |
| Non-backtracking, non backtracking, nonbacktracking Kemeny, Kemeny's constant, Kemeny’s constant, cyclomatic, tricyclic, bicyclic, cycle barbell, barbell | Zero each |
| Cycle rank / hitting time / mean hitting time | 19 / 5 / 2. Reviewed titles and relevant snippets. No common objective. |
| Li / Sun / Yang | 224 / 54 / 127, of which 101 / 23 / 66 closed. Each full author name gave zero. Combining each surname with nonbacktracking gave only #2636 for Yang. |
| Breen / Faught / Glover / Kempton / Knudson / Oveson | 1 / 0 / 2 / 0 / 0 / 0. [#3499](https://github.com/OpenRSI-Foundation/physics-commons/issues/3499) concerns a stellar model. [#838](https://github.com/OpenRSI-Foundation/physics-commons/issues/838) and [#821](https://github.com/OpenRSI-Foundation/physics-commons/issues/821) concern spherical codes. |

Rechecked Kemeny, nonbacktracking, the main arXiv ID, cyclomatic and tricyclic before finalizing. **No duplicate found** in the live feeds or in open and closed issues. The feed generation dates and search indexing limit this finding.

## Numerical and submission checks

- Used Python 3.14.7, standard library only, with `OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 RAYON_NUM_THREADS=1`. All computations were sequential. Ran `python3 -ISB verify_all.py > verification_output.txt`. A second run compared equal byte for byte using `cmp`.
- Checked 103 isomorphism classes from 72,201 labeled graphs, including the known rank-two extremizers. The characteristic-polynomial scores and the first-visit systems agreed. All 16 negative controls were rejected for the intended reason.
- Ran `--check` on all four rank-three witnesses in the output. Each exited 0. Adding the denominator to the numerator of each claimed score produced exit 1. Missing fields and malformed JSON also failed.
- The exact finite checks do not settle the general inequality. The proposer fields and all consent boxes are unfilled. No submission action was taken.

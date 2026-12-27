# Duplicate check for finite-copy Gaussian sensing

**Result on 28 December 2026 (Asia/Taipei)** — No duplicate found in either live catalog or among the open and closed GitHub search results. The comparison target was the maximum classical Fisher information over fixed joint Gaussian seeds for identical *mixed* one-mode probes with both mean and covariance varying. In particular, the proposed equality asks whether the measurement may factorize after concentrating the displacement.

## Physics Commons catalogs

I downloaded the two public JSON files, parsed them to completion and searched full records, including source and status fields. The two collections overlap, so their counts should be read separately.

| Live export | Scope | Bytes | SHA-256 of downloaded file |
|---|---|---:|---|
| [commons_founding.json](https://openrsi.foundation/openrsi-physics/data/commons_founding.json) | 11,261 problem records, generated 2026-12-24T09:56:37Z | 61,020,923 | `4009342c5b0915be77fddf209069291ded6169006e39839b1520ae0ee296f35e` |
| [commons_contributions.json](https://openrsi.foundation/openrsi-physics/data/commons_contributions.json) | 1,187 problems, 6,163 solutions, 2 revisions and 6 review keys | 28,151,379 | `a50273b7f4687463d1f3a7aa08a91b8fe28dfd33e09abda02a7f42d42be08f07` |

Each row below gives an exact query string. For each problem or solution value `v`, the Python predicate was `all(term in json.dumps(v, ensure_ascii=False).casefold() for term in query.split("&"))`. Ampersands therefore require all substrings within the same record. Short stems deliberately overmatch. I also screened the revision and review entries and each remaining top-level metadata value. None matched there. The two eight-digit numbers identify the pure-state follow-up archive and version.

| Query | Founding problems | Contribution problems | Contribution solutions |
|---|---:|---:|---:|
| `10.1088/2058-9565/aec629` | 0 | 0 | 0 |
| `aec629` | 0 | 0 | 0 |
| `0450f4` | 0 | 0 | 0 |
| `2512.20534` | 0 | 0 | 0 |
| `navarro` | 7 | 2 | 3 |
| `morelli` | 2 | 0 | 3 |
| `sanz` | 2 | 0 | 2 |
| `mehboudi` | 0 | 0 | 0 |
| `fully gaussian metrology` | 0 | 0 | 0 |
| `gaussian fisher information` | 0 | 0 | 0 |
| `gaussian measurement` | 11 | 3 | 3 |
| `general-dyne` | 0 | 0 | 0 |
| `bright mode` | 0 | 0 | 0 |
| `gaussian&superadditiv&fisher` | 0 | 0 | 0 |
| `gaussian&homodyne&fisher` | 0 | 0 | 0 |
| `gaussian&displacement&fisher&cop` | 1 | 0 | 0 |
| `gaussian&metrolog&cop` | 7 | 1 | 0 |
| `gaussian&fisher&cop` | 18 | 4 | 1 |
| `gaussian&fisher&measur&covariance` | 6 | 2 | 0 |
| `gaussian&fisher&metrolog` | 3 | 0 | 0 |
| `gaussian&fisher&squeez` | 2 | 0 | 0 |
| `gaussian&fisher&joint&mode` | 11 | 2 | 0 |
| `gaussian&fisher&finite-copy` | 0 | 0 | 0 |
| `gaussian&fisher&few copies` | 0 | 0 | 0 |
| `gaussian&fisher&two copies` | 1 | 0 | 0 |
| `gaussian&fisher&two-copy` | 0 | 0 | 0 |
| `homodyne&fisher&cop` | 2 | 0 | 0 |
| `superadditiv&fisher` | 1 | 0 | 0 |
| `bright&dark&fisher` | 5 | 0 | 1 |
| `23837732` | 0 | 0 | 0 |
| `one bright mode is enough` | 0 | 0 | 0 |
| `super additivity of fisher` | 0 | 0 | 0 |
| `23837733` | 0 | 0 | 0 |
| `gaussian fi&copies` | 2 | 0 | 0 |
| `gaussian&displacement&metrology&covariance` | 1 | 0 | 0 |
| `homodyne&fisher&copies` | 0 | 0 | 0 |
| `gaussian&joint measurement&fisher` | 0 | 0 | 0 |
| `gaussian&fisher&copies` | 2 | 0 | 0 |
| `gaussian&fisher&copy` | 2 | 0 | 0 |

## GitHub issues, all states

The [live issue listing](https://api.github.com/repos/OpenRSI-Foundation/physics-commons/issues?state=all&sort=created&direction=desc&per_page=40&page=1) was queried through the GitHub connector with `state=all`. As a check for recent entries missed by the search index, I scanned the newest 40 titles and bodies, #10798 through #10837, with the case-insensitive pattern `gaussian|navarro|sanz|morelli|mehboudi|2512\.20534|aec629|bright mode|general-dyne|fisher information`. The three hits were #10835 (Lindblad poles), #10832 (inverse-square energy) and #10817 (PPT spin probes).

For the full issue history I used the [GitHub issue search API](https://docs.github.com/en/rest/search/search#search-issues-and-pull-requests). Each request was `GET https://api.github.com/search/issues?q=<encoded query>&per_page=100`. The query was `repo:OpenRSI-Foundation/physics-commons is:issue ` followed by the exact suffix below, with no state restriction. This includes both open and closed issues. I counted returned states and checked that `incomplete_results` was false and `total_count` equaled the number returned for each query. There were 58 distinct issues across the 33 searches.

| Exact suffix | Open | Closed | Issue numbers |
|---|---:|---:|---|
| `"10.1088/2058-9565/aec629"` | 0 | 0 | — |
| `"aec629"` | 0 | 0 | — |
| `"2512.20534"` | 0 | 0 | — |
| `"Navarro"` | 8 | 8 | 1773, 2125, 5271, 5741, 6926, 7468, 8532, 8573, 8643, 8714, 8809, 8829, 9947, 10402, 10426, 10543 |
| `"Morelli"` | 0 | 0 | — |
| `"Sanz"` | 1 | 6 | 2166, 3526, 4787, 7359, 8116, 9705, 9990 |
| `"Mehboudi"` | 1 | 0 | 9177 |
| `"fully Gaussian metrology"` | 0 | 0 | — |
| `"Gaussian Fisher information"` | 2 | 2 | 5679, 8630, 9669, 9682 |
| `"bright mode" "Fisher"` | 0 | 0 | — |
| `"joint Gaussian" "Fisher"` | 0 | 3 | 93, 3152, 5285 |
| `"Gaussian" "superadditivity" "Fisher"` | 0 | 0 | — |
| `"Gaussian" "finite-copy" "metrology"` | 0 | 1 | 3033 |
| `"Gaussian" "homodyne" "copies" "Fisher"` | 0 | 0 | — |
| `"Gaussian" "displacement" "Fisher" "copies"` | 0 | 2 | 1844, 2808 |
| `"Gaussian" "metrology" in:title` | 0 | 0 | — |
| `"Gaussian measurements"` | 0 | 18 | 296, 297, 619, 1899, 2840, 2940, 3033, 3034, 3183, 3240, 3615, 3869, 5033, 6846, 7116, 7212, 7422, 7702 |
| `"general-dyne"` | 0 | 0 | — |
| `"Gaussian" "Fisher" "metrology" in:title,body` | 0 | 2 | 5033, 8861 |
| `"Gaussian" "Fisher" "homodyne" in:title,body` | 0 | 1 | 9669 |
| `"Gaussian" "Fisher" "copies" in:title,body` | 1 | 4 | 1844, 2808, 2812, 8815, 8869 |
| `"bright" "dark" "homodyne"` | 0 | 2 | 385, 3085 |
| `"0450f4"` | 0 | 0 | — |
| `"one bright mode is enough"` | 0 | 0 | — |
| `"23837733"` | 0 | 0 | — |
| `"23837732"` | 0 | 0 | — |
| `"super additivity" "Fisher"` | 0 | 0 | — |
| `"Gaussian FI" "copies"` | 0 | 0 | — |
| `"Gaussian" "squeezing" "Fisher" "copies"` | 0 | 0 | — |
| `"Gaussian" "displacement" "metrology" "covariance"` | 0 | 0 | — |
| `"homodyne" "Fisher" "copies"` | 0 | 1 | 1004 |
| `"Gaussian" "joint measurement" "Fisher"` | 0 | 0 | — |
| `"Gaussian" "few copies" "Fisher"` | 0 | 0 | — |

## Closest matches examined

- **PC-384** treats estimation and discrimination of bosonic thermal loss with general channel strategies. **PC-8890** studies a phase prior with a finite dose. **PC-5963** optimizes electron spin squeezing. Their probes, resources or objectives differ from the prescribed Gaussian readout problem.
- **PC-90633**, [#5033](https://github.com/OpenRSI-Foundation/physics-commons/issues/5033), asks for an asymptotic energy-constrained quantum Fisher information rate for bosonic phase diffusion with arbitrary probes and controls.
- **PC-90332**, [#2940](https://github.com/OpenRSI-Foundation/physics-commons/issues/2940), optimizes a two-copy transformation of non-Gaussian entanglement with a trace-distance target. **PC-90335**, [#3033](https://github.com/OpenRSI-Foundation/physics-commons/issues/3033), concerns an optical state conversion rate. Neither optimizes parameter information.
- **PC-90786** and **PC-90901**, the two founding hits for `gaussian&fisher&copies`, ask about a compact KPZ model and quantum thermalization at the Landauer bound. The broader topic terms also match classical Fisher calculations, Gaussian fields and optical discrimination.
- [#9177](https://github.com/OpenRSI-Foundation/physics-commons/issues/9177) cites Mehboudi for an Ising thermometer. [#9669](https://github.com/OpenRSI-Foundation/physics-commons/issues/9669) addresses electron time–energy uncertainty. [#10836](https://github.com/OpenRSI-Foundation/physics-commons/issues/10836) concerns Bayesian estimation with Bell pairs. No author-name or topic hit asked for the same finite-copy Gaussian optimum.

This is a dated search of public records. Index lag, paraphrases and later submissions remain possible. See [sources.md](sources.md) for the distinct check of published and preprint literature.

## Issue form

The requested `.github/ISSUE_TEMPLATE/new-problem.yml` returned HTTP 404. The repository README links the current [submit-problem.yml](https://github.com/OpenRSI-Foundation/physics-commons/blob/main/.github/ISSUE_TEMPLATE/submit-problem.yml) (blob `a53bbbec0db3f14e4cda497fbd47214b9852b8d1`). Its twelve field labels match the brief. The draft leaves the publisher licensing and personal credit choices for the contributor. No submission was made.

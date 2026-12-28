# Duplicate check

**Result on 28 December 2026 (07:36 UTC): no duplicate found.** A duplicate would be any problem or result that asks for, or proves, an upper bound on the gain of joint over separate Gaussian measurements for independent modes with unequal widths.

## Live catalogs

Downloaded on 28 December 2026 from `https://openrsi.foundation/openrsi-physics/data/`.

| File | Bytes | Content | SHA-256 |
| --- | ---: | --- | --- |
| `commons_founding.json` | 61,401,496 | 11,293 problems, generated 2026-12-24T09:56:37Z | `9e2e72b57449fec5466a8cfb9a463d6dcbbad3a428a95a99998e0b3e43fb7629` |
| `commons_contributions.json` | 28,541,424 | 1,219 problems, 6,424 solutions, 4 revisions, 6 reviews | `6cec79fd3042b3c3a66b7d9778787d91489233891cb1916265a22682db266e5c` |

Search method: case-folded, accent-stripped substring match on each full record. `&` means both strings in one record. The two files overlap, so counts can double.

| Query | Records |
| --- | ---: |
| `2110.02098`, `q-2022-06-23`, `cenni`, `mehboudi` | 0 each |
| `2512.20534`, `navarro & fisher` | 0 each |
| `2610.02625`, `zuoxian`, `danyue` | 0 each |
| `gaussian fisher`, `bell homodyne`, `collective gaussian` | 0 each |
| `gaussian measurement & fisher`, `four modes & gaussian` | 0 each |
| `superadditiv & fisher` | 1 (channel capacity) |
| `joint gaussian` | 13 (probability and statistics uses) |
| `thermal modes & temperature` | 4 |
| `homodyne & fisher` | 8 |
| `heterodyne & homodyne` | 12 |
| `gaussian measurement` | 17 |
| `homodyne & metrolog` | 22 |
| `gaussian & metrolog` | 23 |
| `thermometry` | 25 |
| `homodyne & thermal` | 28 |

I screened the titles that the search printed, up to 14 per query. None concerns this bound. For the last five rows the list was longer than 14, so the remainder was not read title by title. The narrower queries above cover them.

## GitHub issues, open and closed

GitHub search API, prefix `repo:OpenRSI-Foundation/physics-commons is:issue in:title,body,comments`, no state filter.

| Query | Issues |
| --- | ---: |
| `"10.22331/q-2022-06-23-743"`, `"2110.02098"`, `"Cenni"` | 0 each |
| `"2512.20534"`, `"2610.02625"`, `"Zuoxian Wang"`, `"Danyue Ma"` | 0 each |
| `"Bell homodyne"`, `"superadditive" "Fisher information"` | 0 each |
| `"Gaussian measurements" "thermometry"`, `"heterodyne" "thermometry"` | 0 each |
| `"homodyne" "temperature estimation"`, `"thermal modes" "Fisher information"` | 0 each |
| `"heterodyne" "homodyne" "Fisher information"` | 0 |
| `"beam splitter" "homodyne" "Fisher information"` | 0 |
| `"Lagrangian subspace" "Fisher information"` | 0 |
| `"Navarro" "Fisher information"` | 1 (#10882) |
| `"joint Gaussian measurements"` | 1 (#619) |
| `"joint Gaussian measurement"` | 2 (#619, #10882) |
| `"Mehboudi"` | 3 (#9177, #10882, #11030) |
| `"quantum metrology" "Gaussian measurement"` | 4 (#3033, #3615, #5033, #10882) |
| `"Gaussian Fisher information"` | 6 |
| `"four modes" "Gaussian"` | 8 |
| `"Gaussian seed"` | 11 |

Some searches that cite `2512.20534` by author but not by number still return #10882. Index coverage is therefore not perfect.

## Nearest items

- **[#10882](https://github.com/OpenRSI-Foundation/physics-commons/issues/10882)** (our OP-0038) is the closest. It treats **identical copies** whose mean **and** covariance change. It asks whether one bright output is optimal. Here the mean is fixed and the modes have **different** widths. With no change of mean, #10882 reduces to known additivity. Neither answer implies the other.
- **OP-0039** (single-mode phase and loss) has one mode and two parameters.
- **[#9177](https://github.com/OpenRSI-Foundation/physics-commons/issues/9177)** and OP-0043 concern Ising thermometers, with no Gaussian measurement.
- **[#619](https://github.com/OpenRSI-Foundation/physics-commons/issues/619)** concerns state discrimination, not Fisher information.
- **#3033, #3615, #5033** concern state conversion, secret-key capacity and finite-energy estimation rates.

The titles of all proposals in the brief's exclusion list were checked. None poses this question.

## Outside the Commons

- arXiv API and web search by title, constant, author and topic.
- Citation lists of [1] from Semantic Scholar (30 entries) with a check of the closest titles. The Semantic Scholar citation request for arXiv:2610.02625 was rate-limited twice, so that list was **not obtained**.
- DataCite, which indexes Zenodo: `"2610.02625"` 0, `"Bell homodyne"` 8, `"Gaussian Fisher information"` 15, `"Gaussian measurement" AND "Fisher information"` (from October 2026) 7. The relevant hits are in `sources.md`, Sec. 4.

**Limit of this check.** It is a dated search of public indexes. Search again immediately before posting.

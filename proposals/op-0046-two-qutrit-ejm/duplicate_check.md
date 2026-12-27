# Duplicate check for the two-qutrit distance bound

**Result on 28 December 2026 (Taipei).** No matching problem was found in either live catalog or in the open and closed GitHub issues returned by the 25 searches below. The test for a duplicate was the optimization over one orthonormal basis in $\mathbb C^3\otimes\mathbb C^3$, with one common trace distance for all 36 pairs on each side. A problem asking for the optimal value, the inequality itself or a general theorem explicitly covering it would count.

## Public catalog snapshots

Both files were obtained by HTTP GET from the live Physics Commons site on 27 December 2026 UTC. Counts can overlap between files.

| JSON | Size in bytes | Coverage and date in file |
| --- | ---: | --- |
| [commons_founding.json](https://openrsi.foundation/openrsi-physics/data/commons_founding.json) | 61,203,107 | 11,264 entries in `problems`, generated `2026-12-24T09:56:37Z` |
| [commons_contributions.json](https://openrsi.foundation/openrsi-physics/data/commons_contributions.json) | 28,346,424 | 1,190 problems, 6,225 solutions, 2 revisions and 6 reviews. Activity updated 2026-12-27. |

SHA-256 of the response bodies, in the same order

```text
a85b4b1c86f33fc1f7475d651f135d3507de260e41d381eb5fb96b80d3672a12
a6d87067cbe2cbb112f2122caf13ec168a3f4da64622595f517c9aca2020b16f
```

Each quoted phrase in the table is a literal substring for the catalog search. All phrases in one row must match the same record. I searched complete parsed records, including nested statements, source metadata and notes, with the following Python normalization.

```python
import unicodedata

def norm(s):
    return ''.join(c for c in unicodedata.normalize('NFKD', s.casefold())
                   if not unicodedata.combining(c))

def matches(record, phrases):
    body = norm(str(record))
    return all(norm(phrase) in body for phrase in phrases)
```

The three catalog columns count matching records in the founding problems (F), contributions problems (P) and contributions solutions (S). No review or revision matched. I also scanned the remaining top-level data. No DOI, arXiv ID, title or single-sided distinguishability hit appeared there. Ancillary matches included a triangle-network task identifier containing `ejm` and work on two-qutrit separability. A substring like `EJM` can also occur inside `DEJMPS`.

## GitHub issues, both states

The raw GET `https://api.github.com/repos/OpenRSI-Foundation/physics-commons/issues?state=all&per_page=100&sort=created&direction=asc&page=1` returned HTTP 403 with `x-ratelimit-remaining: 0`. The GitHub connector provided the all-state searches. Its state choices are open, closed or no filter. For each row I used the following exact prefix followed by a space and the quoted query in the first column.

```text
repo:OpenRSI-Foundation/physics-commons is:issue in:title,body,comments
```

I ran each query with `topn=100` and `state=null` (no filter), then again with `state=open` and `state=closed`. For every query the union of the latter two sets agreed by issue number and state with the unfiltered result. The largest result had 64 issues. No search reached the limit. For example, see [all issues mentioning the measurement](https://github.com/OpenRSI-Foundation/physics-commons/issues?q=is%3Aissue%20in%3Atitle%2Cbody%2Ccomments%20%22elegant%20joint%20measurement%22).

| Exact query suffix | F | P | S | Open | Closed | All |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| `"10.22331/q-2021-04-26-442"` | 0 | 0 | 0 | 0 | 0 | 0 |
| `"2010.14868"` | 0 | 0 | 0 | 0 | 0 | 0 |
| `"Czartowski"` | 1 | 0 | 1 | 0 | 3 | 3 |
| `"Życzkowski"` | 8 | 3 | 5 | 1 | 26 | 27 |
| `"Zyczkowski"` | 8 | 3 | 5 | 1 | 26 | 27 |
| `"single-sided distinguishability"` | 0 | 0 | 0 | 0 | 0 | 0 |
| `"single sided distinguishability"` | 0 | 0 | 0 | 0 | 0 | 0 |
| `"elegant joint measurement"` | 3 | 1 | 2 | 0 | 8 | 8 |
| `"two-qutrit"` | 21 | 5 | 17 | 3 | 61 | 64 |
| `"two qutrits"` | 9 | 4 | 5 | 0 | 17 | 17 |
| `"qutrit" "trace distance"` | 2 | 0 | 1 | 1 | 4 | 5 |
| `"qutrit" "equidistant"` | 0 | 0 | 0 | 0 | 0 | 0 |
| `"qutrit" "reduced states"` | 1 | 0 | 1 | 0 | 2 | 2 |
| `"qutrit" "simplex"` | 5 | 2 | 1 | 0 | 7 | 7 |
| `"single-party distinguishability"` | 0 | 0 | 0 | 0 | 0 | 0 |
| `"one-party distinguishability"` | 0 | 0 | 0 | 0 | 0 | 0 |
| `"bipartite quantum measurements"` | 0 | 0 | 0 | 0 | 1 | 1 |
| `"EJM"` | 2 | 2 | 1 | 1 | 5 | 6 |
| `"qutrit" "marginals" "basis"` | 2 | 0 | 2 | 1 | 2 | 3 |
| `"q-2021-04-26-442"` | 0 | 0 | 0 | 0 | 0 | 0 |
| `"Bipartite quantum measurements with optimal single-sided distinguishability"` | 0 | 0 | 0 | 0 | 0 | 0 |
| `"qutrit" "distinguishability" "basis"` | 2 | 1 | 0 | 0 | 0 | 0 |
| `"trace distance" "orthonormal basis" "marginals"` | 0 | 0 | 0 | 0 | 2 | 2 |
| `"equidistant" "reduced states"` | 0 | 0 | 0 | 0 | 0 | 0 |
| `"single-sided mutual state distinguishability"` | 0 | 0 | 0 | 0 | 0 | 0 |

After deduplication there were **111 issues** (7 open and 104 closed). I screened their titles and inspected the statements or results of the closest matches. GitHub's phrase matching and comment indexing differ from the literal local search.

## Closest matches and disposition

- [PC-90148, issue 1804](https://github.com/OpenRSI-Foundation/physics-commons/issues/1804) and [solution 2191](https://github.com/OpenRSI-Foundation/physics-commons/issues/2191) involve ten mutually unbiased bases of two qutrits with a shared Schmidt spectrum. The present problem uses one basis and a pairwise distance condition. The other Czartowski hits are [review 2260](https://github.com/OpenRSI-Foundation/physics-commons/issues/2260) and [challenge 8301](https://github.com/OpenRSI-Foundation/physics-commons/issues/8301) about cyclic measurements.
- [PC-90145, issue 1786](https://github.com/OpenRSI-Foundation/physics-commons/issues/1786) and [solution 2366](https://github.com/OpenRSI-Foundation/physics-commons/issues/2366) concern the entanglement cost of implementing a fixed two-qubit measurement.
- [PC-11625](https://github.com/OpenRSI-Foundation/physics-commons/issues/9603), [PC-11626](https://github.com/OpenRSI-Foundation/physics-commons/issues/7480) and [Problem 71](https://github.com/OpenRSI-Foundation/physics-commons/issues/906) optimize network witnesses or certify nonlocality. The objective here is local binary discrimination.
- [PC-90002, issue 246](https://github.com/OpenRSI-Foundation/physics-commons/issues/246) asks for SIC existence across dimensions. This draft starts from nine explicit qutrit rays. [Issue 10913](https://github.com/OpenRSI-Foundation/physics-commons/issues/10913) asks about noise robustness of four measurements on a single qutrit.
- The founding hits for `"qutrit" "trace distance"` were PC-001409 (three-qutrit Bell violation) and PC-015929 (qubit dynamical maps). [Issue 8798](https://github.com/OpenRSI-Foundation/physics-commons/issues/8798), returned for the partial paper title, concerns planar qubit Specker measurements. The broader search for trace distance, orthonormal basis and marginals found [review 1907](https://github.com/OpenRSI-Foundation/physics-commons/issues/1907) on visibility and [issue 3591](https://github.com/OpenRSI-Foundation/physics-commons/issues/3591) on PPT entanglement cost.
- The six exclusions in the brief were checked separately. None poses the equal-distance problem for a single two-qutrit basis.

## Issue numbers for reproducibility

Open

```text
62 3218 4109 5122 10690 10786 10913
```

Closed

```text
29 107 208 246 304 428 429 430 431 441 462 677
788 803 839 906 943 1028 1034 1045 1046 1278 1379 1644
1679 1699 1714 1726 1786 1804 1907 1950 1993 1994 2017 2022
2138 2142 2191 2234 2243 2260 2289 2355 2366 2652 2735 2834
2849 2883 2889 2891 2933 2943 3041 3064 3293 3345 3425 3427
3455 3531 3566 3591 3592 3616 3637 3791 4057 4133 4155 4202
4288 4291 4340 4362 4525 4587 4698 4842 5118 5301 5350 5434
5531 5532 5887 6613 6622 6712 7480 7546 7547 7646 7745 7877
8271 8301 8568 8798 9160 9488 9603 9623
```

This is a date-stamped search of the public exports and indexed issues. The result is limited by their coverage and possible indexing delay.

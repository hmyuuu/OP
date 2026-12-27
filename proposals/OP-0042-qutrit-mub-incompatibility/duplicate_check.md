# Duplicate check for OP-0042

Checked 28 December 2026, Asia/Taipei. **Zero matching problems found.** The identity test was the sharp generalized joint-measurement visibility $(3+\sqrt5)/8$ for four finite POVMs in dimension three, equivalently optimality of the standard complete qutrit bases against every such quadruple. A match could use an inverse robustness convention, so the screening also covered measurement and steering terms without any numeric filter.

## Live catalogs

| GET | Problem records | Bytes | SHA-256 of downloaded JSON |
|---|---:|---:|---|
| [commons_founding.json](https://openrsi.foundation/openrsi-physics/data/commons_founding.json) | 11,261 | 61,020,923 | `4009342c5b0915be77fddf209069291ded6169006e39839b1520ae0ee296f35e` |
| [commons_contributions.json](https://openrsi.foundation/openrsi-physics/data/commons_contributions.json) | 1,187 | 28,151,379 | `a50273b7f4687463d1f3a7aa08a91b8fe28dfd33e09abda02a7f42d42be08f07` |

The founding file reports `generated=2026-12-24T09:56:37Z`. The two problem collections overlap. The figures below count records once per query within each collection. All nested values of each `problems` record were searched, including the source list. The other sections were checked separately. Among the 6,163 solution records in the contributions file, `2509.10381` appeared in #2963, #3273 and #8702, and `2609.20728` in #4007. These belong to different target problems, discussed below.

## GitHub, both open and closed

Repository [OpenRSI-Foundation/physics-commons](https://github.com/OpenRSI-Foundation/physics-commons/issues). Two independent retrieval methods covered the issue index and the proposal texts.

1. The GitHub issue search used the exact prefix `repo:OpenRSI-Foundation/physics-commons is:issue in:title,body,comments ` followed by the quoted term in each row. No state qualifier was supplied, so both open and closed results were returned. The table reports hits in the index, with a limit of 100 per query. All listed queries returned fewer than 100. Direct REST search also returned `incomplete_results=false` for `"2509.10381"`, `"2609.20728"`, `"Designolle"` and `"incompatibility"`. The last gave 34 issues, 3 open.
2. The direct issue list used [state=all, type:problem, ascending](https://api.github.com/repos/OpenRSI-Foundation/physics-commons/issues?state=all&labels=type%3Aproblem&sort=created&direction=asc&per_page=100&page=1) and [descending](https://api.github.com/repos/OpenRSI-Foundation/physics-commons/issues?state=all&labels=type%3Aproblem&sort=created&direction=desc&per_page=100&page=1). Exact pattern below. Pages 1–10 ascending gave 1,000 issues from #2 through #7888. Plain ascending page 11 returned HTTP 422. Pages 1–4 descending gave 400 issues from #10891 back through #6879. The 65 overlapping issue numbers agreed in reverse order. Deduplication gave **1,335 distinct proposals, 286 open and 1,049 closed**, with no pull requests. The label includes newly posed problems. Retrieval ran from 18:06 to 18:07 UTC on 27 December. A separate unfiltered [state=all first page](https://api.github.com/repos/OpenRSI-Foundation/physics-commons/issues?state=all&per_page=100&page=1) also covered the latest mixed issue types at the earlier check.

```text
GET https://api.github.com/repos/OpenRSI-Foundation/physics-commons/issues?state=all&labels=type%3Aproblem&sort=created&direction={asc|desc}&per_page=100&page={page}
GET https://api.github.com/search/issues?q={URL-encoded search query}&per_page=100
```

The raw proposal scan used title plus body. This matters because the issue index missed some IDs embedded in links. For example, searching `"2609.20728"` returned zero, while #3537 and #3554 contain that identifier. Index counts are search hits, not counts of literal matches.

## Exact queries and results

For the two catalogs and raw proposals, remove the outer quotation marks, case-fold the text, normalize to Unicode NFKD, strip combining marks and test substring inclusion. For GitHub search retain the quotation marks. The last column is all open plus closed GitHub issue search hits, including solutions and comments regardless of label.

| Term | Founding | Contributions | Raw proposals | GitHub search |
|---|---:|---:|---:|---:|
| `"10.1088/1367-2630/ae72ba"` | 0 | 0 | 0 | 0 |
| `"2509.10381"` | 2 | 0 | 0 | 2 |
| `"10.1103/PhysRevLett.122.050402"` | 0 | 0 | 0 | 0 |
| `"1805.09609"` | 1 | 0 | 0 | 0 |
| `"2609.20728"` | 3 | 2 | 2 | 0 |
| `"2612.00398"` (Hexagon) | 0 | 0 | 1 | 0 |
| `"Designolle"` | 10 | 2 | 2 | 31 |
| `"Skrzypczyk"` | 4 | 0 | 0 | 2 |
| `"Fröwis"` | 1 | 0 | 0 | 2 |
| `"Brunner"` | 15 | 3 | 4 | 33 |
| `"Farkas"` | 15 | 6 | 8 | 35 |
| `"Ganz"` | 1 | 0 | 1 | 1 |
| `"most incompatible measurements"` | 1 | 0 | 1 | 4 |
| `"generalised incompatibility"` | 0 | 0 | 0 | 0 |
| `"generalized incompatibility"` | 0 | 0 | 1 | 3 |
| `"incompatibility robustness"` | 3 | 0 | 1 | 4 |
| `"maximally incompatible"` | 2 | 1 | 2 | 6 |
| `"measurement incompatibility"` | 11 | 0 | 2 | 15 |
| `"incompatible measurements"` | 6 | 0 | 2 | 17 |
| `"qutrit measurements"` | 2 | 0 | 0 | 10 |
| `"mutually unbiased bases"` | 34 | 3 | 4 | 37 |
| `"joint measurability"` | 12 | 0 | 2 | 12 |
| `"0.654508"` | 0 | 0 | 0 | 0 |
| `"0.64656"` | 0 | 0 | 0 | 0 |

Additional GitHub queries with the same prefix gave `"qutrit" "incompatible"` → 5, `"qutrit" "joint measurability"` → 1 (#8702), `"mutually unbiased" "incompatibility"` → 2 (#6944, #3537), `"MUBs"` → 22, `"generalised robustness"` → 0 and `"generalized robustness"` → 3. The two indexed `"2509.10381"` results were #6944 and #8702. Broader topic searches and the catalog scans recovered additional references.

The following extra condition screened both catalogs and the raw proposals for alternate phrasings. Here each quoted fragment means substring inclusion in the normalized record.

```text
("incompatib" OR "joint measur" OR "jointly measur" OR "steering robust")
AND ("qutrit" OR "povm" OR "mutually unbiased" OR "mubs" OR "steering")
```

## Closest matches and decisions

- **PC-012419** is the closest catalog entry. It prescribes $\eta E+(1-\eta)\mathrm{Tr}(E)I/d$. See [#2963](https://github.com/OpenRSI-Foundation/physics-commons/issues/2963), [#3273](https://github.com/OpenRSI-Foundation/physics-commons/issues/3273) and [#4405](https://github.com/OpenRSI-Foundation/physics-commons/issues/4405). The present question optimizes arbitrary residual POVMs. A depolarizing threshold gives only a one-sided generalized bound. Even for the same four bases the two visibility parameters are different. This distinction also explains the shared references to `1805.09609`, `2509.10381` and `2609.20728`.
- **PC-013541**, [#8702](https://github.com/OpenRSI-Foundation/physics-commons/issues/8702), is the other founding hit for `2509.10381`. It optimizes a pair of qutrit bases under probabilistic noise. **PC-013543**, [#6944](https://github.com/OpenRSI-Foundation/physics-commons/issues/6944), treats two bases under jointly measurable noise.
- **PC-090446**, [#3537](https://github.com/OpenRSI-Foundation/physics-commons/issues/3537), asks for the existence of algebraically fourfold unbiased measurements. **PC-090448**, [#3554](https://github.com/OpenRSI-Foundation/physics-commons/issues/3554) and [#4007](https://github.com/OpenRSI-Foundation/physics-commons/issues/4007), concerns a spectral lower bound on selected sums. Such a bound on an upper estimate of visibility does not establish parent feasibility. These are the two community problem hits for `2609.20728`.
- **PC-090047**, [#824](https://github.com/OpenRSI-Foundation/physics-commons/issues/824), concerns simulating a single qutrit measurement by projective measurements. **PC-090148**, [#1804](https://github.com/OpenRSI-Foundation/physics-commons/issues/1804), asks about the Schmidt spectra of bases of two qutrits. [#3139](https://github.com/OpenRSI-Foundation/physics-commons/issues/3139) studies loss.
- [#10827](https://github.com/OpenRSI-Foundation/physics-commons/issues/10827) is the excluded seven-axis binary qubit problem. The other excluded subjects involve two-qubit Lindblad control, pure-versus-mixed Pauli tomography and Hamiltonian routing. None is part of this proposal.

The search is a dated snapshot. The counts include unrelated surname matches and shared references. The zero-duplicate finding follows from comparing the mathematical targets of the plausible matches.

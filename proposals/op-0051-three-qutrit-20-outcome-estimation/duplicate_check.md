# Duplicate check for the three-qutrit outcome minimum

**Result, 28 December 2026, 04:46–05:05 UTC (approximate).** No duplicate was found in the live catalogs, in the open and closed GitHub issues returned by the searches, or among the local proposals. A duplicate would ask for the minimum number of outcomes of an optimal three-copy qutrit measurement, or for the minimum size of a weighted projective 3-design in $\mathbb C^3$.

## Live catalogs

| File | Bytes | Records searched |
| --- | ---: | --- |
| [commons_founding.json](https://openrsi.foundation/openrsi-physics/data/commons_founding.json) | 61,299,531 | 11,287 problems, plus all other top-level data |
| [commons_contributions.json](https://openrsi.foundation/openrsi-physics/data/commons_contributions.json) | 28,438,669 | 1,213 problems, 6,397 solutions, 4 revisions, 6 reviews, activity data |

SHA-256, in the same order

```text
478857cb32abc1a6a2637b5ee0efa79de5bf03b6c3cdfbf48406aacebed894d0
43383159fdbc0c2550ae97f7b3d5b4eca0cefac19b608ec6b6caec0e63045408
```

The search was a case-insensitive and accent-insensitive substring match on each complete record. A `+` means that all terms must occur in the same record. F and C count hits in the founding and contributions files. The files overlap.

| Query | F | C |
| --- | ---: | ---: |
| `10.1103/physreva.61.022113` | 0 | 0 |
| `quant-ph/9904056` | 0 | 0 |
| `10.4171/rmi/1329` | 0 | 0 |
| `1908.00885` | 1 | 2 |
| `10.1016/j.laa.2020.08.010` | 0 | 0 |
| `10.1103/physrevlett.81.1351` | 0 | 0 |
| `quant-ph/9803066` | 0 | 0 |
| `2609.40210` | 1 | 2 |
| `Acin` + `Latorre` | 1 | 1 |
| `Latorre` + `Tarrach` | 0 | 0 |
| `Bilyk` | 3 | 4 |
| `Waldron` | 0 | 0 |
| `projective 3-design` | 0 | 0 |
| `3-design` + `qutrit` | 0 | 0 |
| `weighted` + `3-design` | 0 | 0 |
| `three copies` + `qutrit` | 2 | 1 |
| `three identical qutrits` | 0 | 0 |
| `minimal optimal` | 0 | 0 |
| `optimal generalized quantum measurements` | 0 | 0 |
| `outcomes` + `copies` + `fidelity` + `qutrit` | 0 | 0 |
| `SIC` + `mutually unbiased` + `weight` | 11 | 4 |
| `cubature` + `projective` | 0 | 0 |
| `21 outcomes` | 2 | 2 |
| `20 outcomes` | 0 | 0 |
| `minimal` + `POVM` + `copies` | 4 | 2 |
| `state estimation` + `qutrit` | 0 | 0 |

## GitHub issues, open and closed

GitHub issue search with the prefix `repo:OpenRSI-Foundation/physics-commons is:issue`. No state filter was set, so both open and closed issues are included. I screened the titles of all returned issues (up to 30 per query).

| Query | Issues |
| --- | ---: |
| `"PhysRevA.61.022113"` | 0 |
| `"9904056"` | 0 |
| `"rmi/1329"` | 1 |
| `"1908.00885"` | 0 |
| `"laa.2020.08.010"` | 0 |
| `"PhysRevLett.81.1351"` | 0 |
| `"quant-ph/9803066"` | 0 |
| `"2609.40210"` | 0 |
| `"Latorre" "Tarrach"` | 0 |
| `"Latorre"` | 6 |
| `"Bilyk"` | 7 |
| `"Waldron" design` | 0 |
| `"Popescu" "Massar"` | 2 |
| `"projective 3-design"` | 1 |
| `"3-design" qutrit` | 4 |
| `"weighted" "3-design"` | 16 |
| `"projective design"` | 9 |
| `"weighted projective"` | 11 |
| `"complex projective" design` | 4 |
| `"three copies" qutrit` | 4 |
| `"three qutrits" measurement` | 0 |
| `"identical qutrits"` | 0 |
| `"three identical copies"` | 1 |
| `"state estimation" qutrit` | 2 |
| `"optimal measurement" outcomes qutrit` | 1 |
| `"number of outcomes" optimal` | 4 |
| `"minimum number of outcomes"` | 0 |
| `"minimal POVM"` | 2 |
| `"20 outcomes"` | 4 |
| `"21 outcomes"` | 2 |
| `"optimal generalized quantum measurements"` | 0 |
| `"spherical design"` | 5 |
| `"p-frame"` (first 30 screened) | 41 |

I also read the titles of all 86 issues created since 26 December 2026 with "New problem" in the title. The search index can lag, and wording differences can hide a match.

## Closest matches

- [PC-011808](https://github.com/OpenRSI-Foundation/physics-commons/issues/2999) and PC-010476: the minimum number of *orthonormal bases* in exact or approximate projective **2-designs**. This proposal counts single rays in a **3-design** and does not group them into bases.
- [PC-90413](https://github.com/OpenRSI-Foundation/physics-commons/issues/3543): the target-group size in one construction of weighted 2-designs.
- [PC-90506](https://github.com/OpenRSI-Foundation/physics-commons/issues/3730) and [PC-90512](https://github.com/OpenRSI-Foundation/physics-commons/issues/3731): finite support and exponent range of energy minimizers. They cite the source of the 21 rays or its authors. Neither asks for the minimum size of a design.
- PC-90395 (issue 3409): cites the 2026 $S^2$ cubature preprint for planar magnetic sources.
- PC-90448 (issue 3554): the `21 outcomes` hit. It concerns a bound on sums of outcome projectors.
- PC-90484 and PC-008556: the `three copies` hits. They concern channel capacity and extensions of PPT states.
- [Issue 10787](https://github.com/OpenRSI-Foundation/physics-commons/issues/10787): a ratio of precision bounds for four qutrit parameters.
- [Issue 11052](https://github.com/OpenRSI-Foundation/physics-commons/issues/11052) and [issue 10913](https://github.com/OpenRSI-Foundation/physics-commons/issues/10913): unbiased qutrit bases for random access codes and incompatibility. Both use one qutrit copy.

## Local proposals

I compared the topic with every exclusion in the brief and with all 28 directories in the local `OP/proposals/`, including OP-0049 (stellar interferometry). None concerns multi-copy pure-state estimation or the size of a projective 3-design.

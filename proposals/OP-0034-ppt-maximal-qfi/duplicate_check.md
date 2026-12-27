# Duplicate check for the PPT quantum Fisher information conjecture

**Result on 28 December 2026 in Taipei** — zero matching problems found in either live catalog or the repository's open and closed issues. The comparison target is [Pál et al., Conjecture 1](https://www.gtoth.eu/Publications/PRR21.pdf#page=2), with arbitrary PPT states on $(2d)\times(2d)$, generator $`Z_A+Z_B`$ and proposed maximum $16\sqrt d/(1+\sqrt d)$. A paper citation or a common keyword alone is insufficient to identify the same task.

## Live catalogs

Both public JSON responses were downloaded by GET and parsed in full. The contributions download was repeated with compression after a partial transfer. Only the complete parsed responses were counted.

| File | Bytes after decompression | Problem records | SHA-256 |
| --- | ---: | ---: | --- |
| [commons_founding.json](https://openrsi.foundation/openrsi-physics/data/commons_founding.json) | 60,999,640 | 11,261 | `471883be58ae48c7329a4d5dea15717b94dc34294d2078cd4a5839d886ae473f` |
| [commons_contributions.json](https://openrsi.foundation/openrsi-physics/data/commons_contributions.json) | 28,147,433 | 1,187 | `672a5a54855c630932cce01ac2f3d4b8c71b08431d276e3ae6a688ce3d566e7f` |

The first file reports `generated=2026-12-24T09:56:37Z`. The second includes 6,163 solution entries, 2 revisions, 6 reviews and 15 activity entries outside `problems`. The problem sets overlap. Counts are per file.

For each complete record under `problems`, serialize with `json.dumps(record, ensure_ascii=False)`, case-fold, normalize with Unicode NFKD, and discard combining marks. For each term below, count at most once per record with the Python regular expression `r"(?<![a-z0-9])" + re.escape(term) + r"(?![a-z0-9])"`. Each row gives the exact normalized term.

| Term | Founding | Contributions |
| --- | ---: | ---: |
| `10.1103/physrevresearch.3.023101` | 0 | 0 |
| `2002.12409` | 0 | 0 |
| `bound entangled singlet` | 0 | 0 |
| `pal` | 8 | 3 |
| `toth` | 17 | 2 |
| `bene` | 8 | 1 |
| `vertesi` | 12 | 3 |
| `metrology` | 106 | 5 |
| `metrological` | 7 | 2 |
| `quantum fisher information` | 24 | 3 |
| `qfi` | 16 | 1 |
| `ppt` | 86 | 34 |
| `positive partial transpose` | 21 | 3 |
| `bound entangled` | 14 | 3 |
| `bound entanglement` | 30 | 9 |
| `singlet-like` | 4 | 0 |
| `ppt singlets` | 0 | 0 |

A separate literal case-insensitive scan of both entire files also returned zero for `physrevresearch.3.023101`, `2002.12409`, `singlet-like states for quantum metrology`, `10.1103/physrevlett.120.020506`, `10.1088/2058-9565/ae24a6` and `2206.02820`.

For broader screening the following expressions were run over the same normalized records, including the other top-level record collections. The screening rule was `((first OR second) AND third)`, with automatic inclusion for any of the first three table terms.

```text
\bppt\b|positive.partial.transpos|bound.entangl|singlet.like|partial.transpos|private.bit
\b(?:pal|toth|bene|vertesi)\b
metrolog|fisher|\bqfi\b|phase.estimat|sensin[g]|f[_ ]?q\b
```

- The 13 founding problem matches concern channel capacities or thresholds (PC-247, 306, 15095, 90169, 90192, 90477, 90479), electron beams (6807), projective designs (10476), spectroscopy (8400, where ppt denotes parts per trillion), transfer matrices (15262), thermal entanglement (90599) and positive maps (90809). A taxonomy rule also matched.
- The two contributions problem matches are PC-90477 and PC-90479. Solutions [#5154](https://github.com/OpenRSI-Foundation/physics-commons/issues/5154) and [#5182](https://github.com/OpenRSI-Foundation/physics-commons/issues/5182) concern PC-90599 and PC-90169 respectively.
- As a further check, `(?:fisher|metrolog|\bqfi\b)` in title or summary together with `\bppt\b|partial transpos|bound.entangl|singlet.like` across title, summary and statement gave zero records in each file.

## GitHub issues, both states

The GitHub search connector takes `open`, `closed` or an omitted state filter. For `state=all` coverage the filter was omitted, with `is:issue` excluding pull requests. Counts below are split by the returned state. The principal identifiers, title fragment, `"PPT" "Fisher"` and `"PPT" "QFI"` were also queried separately with explicit open and closed filters. All repeated checks returned zero in both states.

Each exact query is the prefix `repo:OpenRSI-Foundation/physics-commons is:issue in:title,body ` followed by the text of one row below. The result limit was 100. The broad `"PPT"` search hit this limit and was replaced by three disjoint creation-date queries, yielding 131 unique issue numbers. Every reported row is below the limit.

| Query suffix | Open | Closed |
| --- | ---: | ---: |
| `"10.1103/PhysRevResearch.3.023101"` | 0 | 0 |
| `"PhysRevResearch.3.023101"` | 0 | 0 |
| `"2002.12409"` | 0 | 0 |
| `"bound entangled singlet"` | 0 | 0 |
| `"singlet-like states"` | 0 | 0 |
| `"PPT singlets"` | 0 | 0 |
| `"Pál"` | 2 | 20 |
| `"Pal"` | 2 | 20 |
| `"Tóth"` | 5 | 20 |
| `"Toth"` | 5 | 20 |
| `"Bene"` | 1 | 11 |
| `"Vértesi"` | 1 | 24 |
| `"Vertesi"` | 1 | 24 |
| `"metrology"` | 4 | 20 |
| `"metrological"` | 2 | 5 |
| `"quantum Fisher information"` | 4 | 17 |
| `"QFI"` | 3 | 16 |
| `"positive partial transpose"` | 1 | 36 |
| `"bound entangled"` | 2 | 43 |
| `"singlet-like"` | 0 | 1 |
| `"PPT" created:<2026-12-16` | 0 | 21 |
| `"PPT" created:2026-12-16..2026-12-19` | 0 | 74 |
| `"PPT" created:>=2026-12-20` | 4 | 32 |
| `"PPT" "Fisher"` | 0 | 0 |
| `"PPT" "QFI"` | 0 | 0 |
| `"PPT" "metrology"` | 0 | 2 |
| `"PPT" "metrological"` | 0 | 0 |
| `"PPT" "sensing"` | 0 | 0 |
| `"PPT" "phase estimation"` | 0 | 0 |
| `"positive partial transpose" "Fisher"` | 0 | 0 |
| `"positive partial transpose" "metrology"` | 0 | 0 |
| `"bound entanglement" "metrology"` | 0 | 1 |
| `"Fisher information" "bound entanglement"` | 0 | 0 |
| `"bound entangled" "Fisher information"` | 0 | 1 |
| `"Toth" "Fisher"` | 0 | 1 |
| `"10.1103/PhysRevLett.120.020506"` | 0 | 0 |
| `"10.1088/2058-9565/ae24a6"` | 0 | 0 |
| `"2206.02820"` | 0 | 0 |

The additional unscoped queries with prefix `repo:OpenRSI-Foundation/physics-commons is:issue ` and suffixes `"10.1103/PhysRevResearch.3.023101"`, `"2002.12409"`, `"bound entangled singlet"` and `"PPT metrology"` also returned zero each.

The union of the single surname and topic queries plus the three PPT date slices contained 268 distinct issues (23 open and 245 closed). Screening their returned titles and bodies for the two groups of concepts produced four candidates. [#3565](https://github.com/OpenRSI-Foundation/physics-commons/issues/3565) and [#3615](https://github.com/OpenRSI-Foundation/physics-commons/issues/3615) cite both metrology and PPT work in capacity questions. [#93](https://github.com/OpenRSI-Foundation/physics-commons/issues/93) cites Tóth on a different Fisher-information question. [#7211](https://github.com/OpenRSI-Foundation/physics-commons/issues/7211) uses PAL for a Langevin integration method.

### Nearby questions with different objectives

- [#10787](https://github.com/OpenRSI-Foundation/physics-commons/issues/10787) asks for a four-parameter qutrit estimation-bound ratio. [#3778](https://github.com/OpenRSI-Foundation/physics-commons/issues/3778) asks about persistence of a multiparameter measurement gap. The present task optimizes a single phase's QFI over PPT states.
- [#5033](https://github.com/OpenRSI-Foundation/physics-commons/issues/5033) concerns bosonic phase diffusion under an energy constraint. Here the phase is unitary, the probe finite and the constraint positivity under partial transpose.
- [#1993](https://github.com/OpenRSI-Foundation/physics-commons/issues/1993) maximizes Schmidt number over PPT states. Schmidt number and QFI for a specified Hamiltonian are different objectives.

These checks cover the live snapshots and indexed issue text at the time of retrieval. The literature screen, including the separate second-family existence claim, is in `sources.md`.

# Duplicate check for the single-mode phase and loss question

**Result on 28 December 2026 (Taipei)** — No matching open problem found. The comparison required both local QFIs on one unassisted output, a hard input cutoff tending to infinity, and a simultaneous approach to both single-parameter limits. I treated a question for all fixed transmissivities as potential overlap even if it did not mention 90%.

## Live catalog snapshots

Read-only GET requests downloaded both public JSON files from the [Physics Commons site](https://openrsi.foundation/openrsi-physics/#commons). Digests refer to the uncompressed bytes.

| Source | Scope | SHA-256 |
| --- | --- | --- |
| [commons_founding.json](https://openrsi.foundation/openrsi-physics/data/commons_founding.json) | 11,261 problem records, generated 2026-12-24T09:56:37Z, 61,020,923 bytes | `4009342c5b0915be77fddf209069291ded6169006e39839b1520ae0ee296f35e` |
| [commons_contributions.json](https://openrsi.foundation/openrsi-physics/data/commons_contributions.json) | 1,187 problem records and 6,163 solution records, 28,151,379 bytes | `a50273b7f4687463d1f3a7aa08a91b8fe28dfd33e09abda02a7f42d42be08f07` |

For each record, serialize every field using `json.dumps(record, ensure_ascii=False)`. Casefold, normalize to NFKD, remove combining marks, replace en dash, nonbreaking hyphen and minus sign with ASCII hyphen, and collapse whitespace. Apply the same normalization to each term below and test for literal containment. The first three counts are matching records, counted once per term. The remaining top-level fields in each file were also searched and yielded no additional hits for the listed terms. The two catalogs can overlap.

A second catalog screen required all three regex searches to match the same normalized record. The expressions were `phas`, `loss|attenuat|transmissivit` and `quantum fisher|\bqfi|metrolog|interferomet|fock state|parameter estimation`. It returned 67 founding records, 1 contribution problem (PC-090515, Fourier mixers), and 8 contribution solutions. I screened their titles or problem IDs and inspected the closest statements below.

## GitHub issues in both states

The public REST request `GET https://api.github.com/repos/OpenRSI-Foundation/physics-commons/issues?state=all&per_page=100&page=1` encountered a rate limit. I completed the all-state search with the connected GitHub issue search. For every term in the table I sent the following exact query with `<term>` replaced verbatim, once with `state="open"` and once with `state="closed"`, each with `topn=100`.

```text
repo:OpenRSI-Foundation/physics-commons is:issue in:title,body,comments "<term>"
```

Open plus closed covers `state=all`. I checked the state returned on each hit. The largest result set was 46, below the per-query limit. The searches returned 157 distinct issue numbers after merging all terms and both states. The GitHub columns report search hits, including the platform's tokenization of phrases, punctuation and common words. They are not literal substring counts. The adjacent [live form](https://github.com/OpenRSI-Foundation/physics-commons/blob/main/.github/ISSUE_TEMPLATE/submit-problem.yml) is named `submit-problem.yml` and uses the requested headings.

| Exact term | Founding | Contribution problems | Contribution solutions | GitHub open | GitHub closed |
| --- | ---: | ---: | ---: | ---: | ---: |
| `10.1088/1751-8121/ade516` | 0 | 0 | 0 | 0 | 0 |
| `2504.02893` | 0 | 0 | 0 | 0 | 0 |
| `Bezerra` | 0 | 0 | 0 | 1 | 0 |
| `Albarelli` | 1 | 0 | 2 | 0 | 5 |
| `Demkowicz-Dobrzanski` | 0 | 0 | 0 | 0 | 4 |
| `Demkowicz-Dobrzański` | 0 | 0 | 0 | 0 | 4 |
| `probe incompatibility` | 0 | 0 | 0 | 0 | 0 |
| `phase and loss` | 1 | 0 | 0 | 10 | 27 |
| `phase-loss` | 0 | 0 | 0 | 11 | 46 |
| `loss estimation` | 1 | 0 | 1 | 1 | 2 |
| `lossy phase` | 2 | 0 | 1 | 1 | 4 |
| `single-mode metrology` | 0 | 0 | 0 | 0 | 0 |
| `optical phase` | 14 | 1 | 1 | 6 | 34 |
| `photon loss` | 22 | 1 | 4 | 10 | 38 |
| `transmissivity` | 22 | 10 | 9 | 2 | 20 |
| `10.1103/PhysRevX.12.011039` | 0 | 0 | 0 | 0 | 0 |
| `2104.11264` | 0 | 0 | 0 | 0 | 0 |
| `ade516` | 0 | 0 | 0 | 0 | 0 |
| `Ohno` | 0 | 0 | 0 | 1 | 0 |
| `simultaneous optical phase` | 0 | 0 | 0 | 0 | 0 |
| `phase and transmissivity` | 0 | 0 | 0 | 0 | 0 |
| `lossy interferometry` | 1 | 0 | 0 | 0 | 2 |
| `photon-number cutoff` | 1 | 0 | 1 | 0 | 2 |
| `phase and attenuation` | 0 | 0 | 0 | 0 | 0 |
| `2607.03636` | 0 | 0 | 0 | 0 | 0 |

## Disposition of near matches

- The only founding hit for `phase and loss`, PC-004530, concerns electron holography near a passive structure. The loss there is an inelastic signal penalty.
- [PC-384](https://openrsi.foundation/openrsi-physics/#commons/PC-384), issues [74](https://github.com/OpenRSI-Foundation/physics-commons/issues/74), [1775](https://github.com/OpenRSI-Foundation/physics-commons/issues/1775) and [7574](https://github.com/OpenRSI-Foundation/physics-commons/issues/7574), allow adaptive probes of a thermal-loss channel and address loss estimation or discrimination. They have no second phase objective.
- [PC-8890](https://openrsi.foundation/openrsi-physics/#commons/PC-8890) and [4215](https://github.com/OpenRSI-Foundation/physics-commons/issues/4215) assume known transmission and a broadly unknown phase with a dose budget. PC-006212 and PC-006810 concern electron microscopy and multipass dose constraints. PC-007824 asks about lossless phase readout.
- [PC-1086](https://openrsi.foundation/openrsi-physics/#commons/PC-1086), the Albarelli catalog match, uses coherent illumination of a passive non-Hermitian sensor. Issues [2925](https://github.com/OpenRSI-Foundation/physics-commons/issues/2925) and [4404](https://github.com/OpenRSI-Foundation/physics-commons/issues/4404) concern this model. Issues [5308](https://github.com/OpenRSI-Foundation/physics-commons/issues/5308) and [5837](https://github.com/OpenRSI-Foundation/physics-commons/issues/5837) estimate a phase-diffusion variance. [3778](https://github.com/OpenRSI-Foundation/physics-commons/issues/3778) concerns a finite-copy measurement gap. These account for the five Albarelli hits.
- The two Demkowicz spelling searches returned the same four issues. In addition to 2925 and 3778, [6020](https://github.com/OpenRSI-Foundation/physics-commons/issues/6020) addresses three-axis homodyne collection and [6635](https://github.com/OpenRSI-Foundation/physics-commons/issues/6635) a finite-reference delay problem. [9716](https://github.com/OpenRSI-Foundation/physics-commons/issues/9716) and [10023](https://github.com/OpenRSI-Foundation/physics-commons/issues/10023), the Bezerra and Ohno surname hits, concern a random energy model and critical phenomena.
- The four excluded subjects concern the qutrit NH/Holevo ratio, maximal QFI with PPT states, Bayesian SU(2) estimation, and mixed Gaussian displacement metrology. This proposal concerns a different optical channel and an unrestricted single-mode input under a hard cutoff.

The conclusion is limited to these public snapshots and indexed issue searches, including open submissions that may not yet appear in a catalog.

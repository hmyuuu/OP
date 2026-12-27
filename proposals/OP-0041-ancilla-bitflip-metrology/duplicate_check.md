# Duplicate check for the one-ancilla phase-sensing coefficient

**Result on 28 December 2026, Asia/Taipei — zero matching problems found.** The identity test was the combination of independent bit flips before each rotation, the same sensing qubit and one persistent noiseless qubit, arbitrary interleaved unitaries, final-only measurement, and the sharp asymptotic local QFI per call. I also considered equivalent Pauli bases, known operating-point shifts and broader questions that could subsume the proposed case.

## Live catalogs

Both files were retrieved with HTTPS GET from the public Physics Commons site during this check. Counts refer to the decoded snapshots. The feeds overlap, so the counts should be read separately.

| Catalog | Records searched | SHA-256 of decoded file |
|---|---|---|
| [commons_founding.json](https://openrsi.foundation/openrsi-physics/data/commons_founding.json) | All 11,261 entries in `problems`. The feed's generated timestamp was 2026-12-24T09:56:37Z. | `4009342c5b0915be77fddf209069291ded6169006e39839b1520ae0ee296f35e` |
| [commons_contributions.json](https://openrsi.foundation/openrsi-physics/data/commons_contributions.json) | 1,187 problems, 6,163 solutions, 6 reviews and 2 revisions. | `a50273b7f4687463d1f3a7aa08a91b8fe28dfd33e09abda02a7f42d42be08f07` |

The search used entire JSON records including sources and nested values. In the query column, ` & ` joins literal substrings required within the same record. Stems such as `metrolog` are intentional. Counts include incidental mentions and surnames inside longer strings. The following reproduces the predicate for a parsed feed and one row of the table.

```python
import json

def count(feed, query, founding):
    if founding:
        rows = feed["problems"]
    else:
        rows = [row for k in ("problems", "solutions", "reviews")
                for row in feed[k].values()] + feed["revisions"]
    total = 0
    for row in rows:
        s = json.dumps(row, ensure_ascii=False).casefold()
        total += all(term in s for term in query.casefold().split(" & "))
    return total
```

| Query | Founding | Contributions |
|---|---:|---:|
| `10.1103/physrevlett.133.170801` | 0 | 0 |
| `133.170801` | 0 | 0 |
| `2402.18765` | 0 | 0 |
| `limits of noisy quantum metrology` | 0 | 0 |
| `restricted quantum controls` | 0 | 0 |
| `zhou` | 1545 | 1803 |
| `sisi zhou` | 0 | 0 |
| `zhou & metrolog` | 38 | 6 |
| `zhou & dephasing` | 45 | 29 |
| `zhou & quantum fisher` | 13 | 4 |
| `unital control` | 1 | 2 |
| `ancilla & metrolog` | 14 | 2 |
| `ancill & quantum fisher` | 3 | 0 |
| `ancilla & qfi` | 4 | 2 |
| `bounded ancilla` | 0 | 0 |
| `ancilla size` | 0 | 0 |
| `dephasing & qfi` | 4 | 2 |
| `dephasing & quantum fisher` | 3 | 0 |
| `sequential & qfi` | 1 | 0 |
| `heisenberg scaling & ancilla` | 0 | 0 |
| `ancilla rate` | 0 | 0 |
| `quantum metrology` | 29 | 6 |
| `quantum fisher information` | 24 | 10 |
| `dephasing-class` | 0 | 0 |
| `10.22331/q-2024-12-18-1571` | 0 | 0 |
| `2403.09519` | 0 | 0 |
| `10.1103/vmd7-twd5` | 0 | 0 |
| `2403.04585` | 0 | 0 |
| `2606.19628` | 0 | 0 |
| `2608.11042` | 0 | 0 |
| `liu & metrolog` | 12 | 2 |
| `yang & metrolog` | 3 | 1 |
| `naikoo` | 1 | 1 |
| `unital & metrolog` | 0 | 0 |
| `ancillary qubits & metrolog` | 0 | 0 |
| `memory & qfi` | 4 | 1 |
| `ancill & sensing & dephas` | 1 | 2 |
| `ancill & fisher & noise` | 2 | 0 |
| `metrolog & dephas` | 8 | 1 |
| `dephasing & unital` | 3 | 0 |
| `qiushi liu` | 0 | 0 |
| `yuxiang yang` | 0 | 0 |
| `liu` | 1104 | 955 |
| `yang` | 378 | 331 |
| `liu & fisher information` | 13 | 6 |
| `yang & fisher information` | 2 | 1 |
| `liu & qfi` | 5 | 4 |
| `yang & qfi` | 0 | 0 |
| `unitary control & qfi` | 0 | 0 |
| `unitary control & metrolog` | 1 | 0 |
| `bit flip noise` | 0 | 0 |
| `bit-flip noise` | 1 | 0 |
| `bit flip & metrolog` | 0 | 0 |
| `bit-flip & metrolog` | 1 | 1 |
| `ancilla & phase estimation` | 2 | 1 |
| `one ancilla & fisher` | 1 | 1 |
| `qubit & qfi` | 3 | 2 |
| `sequential & fisher information` | 5 | 2 |
| `control-enhanced quantum metrology` | 0 | 0 |
| `heisenberg-limited quantum metrology without ancillae` | 0 | 0 |
| `ancilla & fisher information` | 5 | 1 |
| `ancilla & fisher & qubit` | 3 | 1 |
| `qubit & metrolog & dephas` | 3 | 0 |
| `10.22331/q-2026-01-29-1991` | 0 | 0 |
| `2506.16524` | 0 | 0 |
| `2612.04655` | 0 | 0 |
| `santos & metrolog` | 0 | 0 |
| `nimmrichter & metrolog` | 0 | 0 |
| `dulian & metrolog` | 0 | 0 |
| `kurdziałek & metrolog` | 0 | 0 |
| `demkowicz & metrolog` | 0 | 0 |
| `ancillary qubit & fisher information` | 0 | 0 |
| `bit flip & fisher information` | 0 | 0 |
| `coherent feedback & metrolog` | 9 | 0 |
| `control-enhanced & metrolog` | 1 | 0 |

## GitHub issues in both states

Searched [OpenRSI-Foundation/physics-commons](https://github.com/OpenRSI-Foundation/physics-commons/issues) using GitHub issue search. The exact tool inputs were `repository_full_name="OpenRSI-Foundation/physics-commons"`, `query="is:issue " + suffix`, `topn=100`. For `state=all` the connector takes an omitted state filter, so both open and closed issues are included. The equivalent web search prefix is `repo:OpenRSI-Foundation/physics-commons is:issue`. The default search covers title, body and comments. I repeated both primary DOIs, both primary arXiv IDs, `"unitary control" "QFI"` and `"quantum metrology"` with explicit open and closed filters. All six pairs of counts agreed with the combined search.

The unqualified query `"Zhou"` and its first refinement `"Zhou" created:>=2026-12-19` each reached the 100-result limit. Five disjoint date ranges below returned 220 distinct issues in total, all below the per-query limit. Screening the returned Zhou titles and bodies for metrology, quantum Fisher information, QFI, bit-flip noise, unital control, ancilla size, noiseless ancilla or the source IDs left #343, #994, #1832, #2939 and #5308. These concern thermodynamic capacity, coherence cost, tomography or bosonic diffusion. Liu and Yang were checked by full name and surname plus field terms. Across all uncapped rows there were 293 distinct issue numbers.

| Exact suffix | Open | Closed | Issue numbers for short lists |
|---|---:|---:|---|
| `"10.1103/PhysRevLett.133.170801"` | 0 | 0 | — |
| `"2402.18765"` | 0 | 0 | — |
| `"restricted quantum controls"` | 0 | 0 | — |
| `"ancilla-free" "metrology"` | 0 | 1 | 343 |
| `"dephasing" "unital"` | 0 | 4 | 31, 125, 3023, 2750 |
| `"Zhou" "metrology"` | 0 | 1 | 343 |
| `"Sisi Zhou"` | 0 | 0 | — |
| `"Zhou" "dephasing"` | 2 | 1 | 8145, 73, 1341 |
| `"dephasing-class"` | 0 | 1 | 2767 |
| `"quantum Fisher information" "control"` | 6 | 8 | 118, 120, 10766, 10785, 10890, 8861, 7124, 346, 1004, 74, 7906, 4215, 10882, 8879 |
| `"sequential" "quantum metrology"` | 0 | 0 | — |
| `"Zhou" "quantum Fisher"` | 0 | 1 | 5286 |
| `"unital" "metrology"` | 0 | 0 | — |
| `"ancilla" "metrology"` | 1 | 4 | 10817, 5033, 343, 3033, 2925 |
| `"noiseless ancilla" "Fisher"` | 0 | 0 | — |
| `"ancilla size"` | 0 | 7 | 3819, 989, 3550, 2650, 7733, 1127, 7134 |
| `"bounded ancilla"` | 2 | 12 | 8489, 7986, 4694, 3822, 7240, 2774, 997, 1127, 374, 2983, 7711, 3549, 7685, 4064 |
| `"dephasing" "QFI"` | 0 | 2 | 1802, 31 |
| `"Heisenberg scaling" "qubit"` | 0 | 0 | — |
| `"quantum metrology" in:title` | 0 | 0 | — |
| `"QFI" "memory"` | 2 | 6 | 118, 120, 8861, 7086, 74, 361, 93, 1775 |
| `"ancillary qubits" "metrology"` | 0 | 0 | — |
| `"Zhou" created:<2026-12-11` | 0 | 10 | 178, 227, 94, 315, 283, 73, 343, 475, 359, 289 |
| `"Zhou" created:2026-12-11..2026-12-18` | 2 | 56 | See count |
| `"10.22331/q-2024-12-18-1571"` | 0 | 0 | — |
| `"2403.09519"` | 0 | 0 | — |
| `"10.1103/vmd7-twd5"` | 0 | 0 | — |
| `"2403.04585"` | 0 | 0 | — |
| `"2606.19628"` | 0 | 0 | — |
| `"2608.11042"` | 0 | 0 | — |
| `"Liu" "metrology"` | 0 | 2 | 2925, 3712 |
| `"Yang" "metrology"` | 0 | 3 | 3778, 4455, 2925 |
| `"Naikoo"` | 0 | 1 | 2925 |
| `"dephasing" "quantum Fisher"` | 0 | 1 | 31 |
| `"unital controls"` | 0 | 1 | 2003 |
| `"ancilla" "quantum Fisher"` | 1 | 1 | 10817, 2925 |
| `"Fisher information" "noiseless"` | 1 | 1 | 8630, 74 |
| `"sequential" "QFI"` | 0 | 1 | 5308 |
| `"Heisenberg scaling" "ancilla"` | 0 | 0 | — |
| `"ancilla rate"` | 0 | 4 | 4694, 261, 343, 3089 |
| `"PhysRevLett.133.170801"` | 0 | 0 | — |
| `"Limits of Noisy Quantum Metrology"` | 0 | 0 | — |
| `"Zhou" created:2026-12-19..2026-12-22` | 0 | 23 | See count |
| `"Zhou" created:2026-12-23..2026-12-25` | 9 | 66 | See count |
| `"Zhou" created:>=2026-12-26` | 41 | 13 | See count |
| `"Fisher information" "unital"` | 0 | 2 | 31, 1004 |
| `"noisy quantum metrology"` | 1 | 0 | 10890 |
| `"quantum metrology"` | 9 | 13 | See count |
| `"ancilla" "Heisenberg limit"` | 0 | 0 | — |
| `"qubit" "metrology" "dephasing"` | 0 | 1 | 7076 |
| `"metrology" "memory"` | 0 | 2 | 8861, 361 |
| `"control-enhanced quantum metrology"` | 0 | 0 | — |
| `"ancilla" "QFI"` | 1 | 2 | 10817, 5308, 343 |
| `"ancilla" "Fisher information"` | 1 | 4 | 10817, 5033, 8700, 5308, 2925 |
| `"bit flip noise"` | 0 | 1 | 1327 |
| `"bit-flip" "metrology"` | 0 | 0 | — |
| `"one ancilla" "Fisher"` | 0 | 1 | 8700 |
| `"unitary control" "QFI"` | 0 | 0 | — |
| `"unitary controls" "metrology"` | 1 | 0 | 10785 |
| `"Liu" "Fisher information"` | 1 | 5 | 10139, 1004, 2885, 31, 9682, 2925 |
| `"Yang" "Fisher information"` | 0 | 2 | 3778, 2925 |
| `"Qiushi Liu"` | 0 | 0 | — |
| `"Yuxiang Yang"` | 0 | 0 | — |
| `"Liu" "QFI"` | 0 | 1 | 31 |
| `"Yang" "QFI"` | 0 | 0 | — |
| `"Liu" "bit flip"` | 1 | 3 | 7482, 7490, 400, 1264 |
| `"Yang" "bit flip"` | 0 | 0 | — |
| `"QFI" "qubit"` | 1 | 5 | 10817, 994, 343, 93, 31, 483 |
| `"phase estimation" "ancilla"` | 1 | 2 | 10817, 3550, 5033 |
| `"sequential" "Fisher information"` | 0 | 1 | 5308 |
| `"Fisher information" "qubit" "ancilla"` | 1 | 1 | 10817, 8700 |
| `"10.22331/q-2026-01-29-1991"` | 0 | 0 | — |
| `"2506.16524"` | 0 | 0 | — |
| `"2612.04655"` | 0 | 0 | — |
| `"Santos" "metrology"` | 0 | 0 | — |
| `"Nimmrichter" "metrology"` | 0 | 0 | — |
| `"Dulian" "metrology"` | 0 | 0 | — |
| `"Kurdziałek" "metrology"` | 0 | 0 | — |
| `"Demkowicz" "metrology"` | 1 | 2 | 10890, 3778, 2925 |
| `"ancillary qubit" "fisher information"` | 0 | 0 | — |
| `"bit flip" "Fisher information"` | 1 | 0 | 10748 |
| `"coherent feedback" "metrology"` | 0 | 0 | — |
| `"control-enhanced" "metrology"` | 0 | 0 | — |

## Closest results reviewed

- [PC-90633 and issue #5033](https://github.com/OpenRSI-Foundation/physics-commons/issues/5033) and [#5308](https://github.com/OpenRSI-Foundation/physics-commons/issues/5308) optimize optical phase diffusion under an energy constraint. [PC-8890 and #4215](https://github.com/OpenRSI-Foundation/physics-commons/issues/4215) use Bayesian loss and a dose budget.
- [PC-6935 and #7124](https://github.com/OpenRSI-Foundation/physics-commons/issues/7124) treat delayed emitter feedback with a mandatory reset. [PC-6934 and #8861](https://github.com/OpenRSI-Foundation/physics-commons/issues/8861) study interferometric QFI in driven Markovian emitters. Neither gives a converse for the two-qubit unitary recurrence here.
- [#10785](https://github.com/OpenRSI-Foundation/physics-commons/issues/10785) concerns phase precision in multipass electron microscopy. [#8700](https://github.com/OpenRSI-Foundation/physics-commons/issues/8700) concerns a thermal bath and the Landauer bound. The catalog's PC-5963 and [#7076](https://github.com/OpenRSI-Foundation/physics-commons/issues/7076) concern electron spin squeezing.
- [#10817](https://github.com/OpenRSI-Foundation/physics-commons/issues/10817), [#10836](https://github.com/OpenRSI-Foundation/physics-commons/issues/10836) and [#10890](https://github.com/OpenRSI-Foundation/physics-commons/issues/10890) concern PPT probes, Bayesian estimation of a qubit rotation, and optical phase and loss, respectively. [#10882](https://github.com/OpenRSI-Foundation/physics-commons/issues/10882) treats Gaussian displacement and [#10787](https://github.com/OpenRSI-Foundation/physics-commons/issues/10787) asks for a four-parameter qutrit bound ratio. All five excluded targets are distinct from the sequential coefficient.

**Scope.** Zero duplicates means no equivalent target was identified in the fetched records and indexed issues at check time. The catalog timestamp, search indexing lag and subsequent edits limit the claim. The follow-up literature assessment is in [sources.md](sources.md#follow-up-review). The repository's former `new-problem.yml` path returned 404. The draft uses the twelve headings requested in the brief, which match the [current issue form](https://github.com/OpenRSI-Foundation/physics-commons/blob/main/.github/ISSUE_TEMPLATE/submit-problem.yml). No issue was opened.

# Duplicate check for the end-qubit CNOT on a three-qubit Ising chain

**Result on 28 December 2026: zero matching problems found.** The test was whether an entry already asks for the minimum time of a CNOT, or a locally equivalent gate, between qubits 1 and 3 of an Ising chain with free local control, or a broader question that covers it.

## Live Physics Commons catalogs

Both public JSON files were downloaded and searched on 28 December 2026 between about 05:05 and 05:15 UTC. A second download at 05:18 UTC gave the same hashes, and the core issue searches still found no match. The newest proposal at that time was #11306, on qutrit estimation.

| Live file | Problems scanned | SHA-256 |
| --- | ---: | --- |
| [Founding](https://openrsi.foundation/openrsi-physics/data/commons_founding.json) | 11,287 | `478857cb32abc1a6a2637b5ee0efa79de5bf03b6c3cdfbf48406aacebed894d0` |
| [Contributions](https://openrsi.foundation/openrsi-physics/data/commons_contributions.json) | 1,213 | `43383159fdbc0c2550ae97f7b3d5b4eca0cefac19b608ec6b6caec0e63045408` |

The two files overlap. Every field of each problem record was searched without regard to case. The 6,397 solutions, 4 revisions and 6 reviews in the contributions file were also searched, together with the community sections of the founding file.

| Search | Founding | Contributions |
| --- | ---: | ---: |
| `10.1103/PhysRevA.75.012322` | 0 | 0 |
| `10.1088/1751-8113/44/14/145302` | 0 | 0 |
| `10.1088/1751-8113/46/4/045307` | 0 | 0 |
| `10.1103/PhysRevA.89.042315` | 0 | 0 |
| `10.1016/j.cplett.2014.08.007` | 0 | 0 |
| `quant-ph/0605071`, `1009.5968`, `1209.0404`, `1309.3837` | 0 each | 0 each |
| Khaneja, Carlini, Schulte-Herbr(üggen) | 0 each | 0 each |
| Koike | 1 | 1 |
| Glaser | 4 | 0 |
| indirectly coupled, indirect coupling, end qubits, `CNOT(1,3)` | 0 each | 0 each |
| time-optimal | 7 | 6 |
| brachistochrone | 1 | 1 |
| gate time | 3 | 1 |
| Ising chain | 58 | 16 |

The Koike record concerns boundary control of advection and diffusion. A second screen combined CNOT, CZ or entangling gate with minimum time, gate time, fastest, speed limit or time-optimal. Its hits are covered below.

## GitHub issues, open and closed

Read-only searches of [OpenRSI-Foundation/physics-commons](https://github.com/OpenRSI-Foundation/physics-commons/issues) used the form below, with a limit of 100.

```sh
gh issue list --repo OpenRSI-Foundation/physics-commons --state all \
  --search 'khaneja' --limit 100 --json number,title,state
```

| Query | Issues |
| --- | ---: |
| `10.1103/PhysRevA.75.012322`, `"012322"`, `"145302"`, `"045307"` | 0 each |
| `1009.5968`, `"0605071"`, `"1209.0404"`, `"1309.3837"` | 0 each |
| `carlini` | 0 |
| `khaneja` | 2 (#1443, #1229) |
| `"Schulte-Herbrüggen"` | 3 (#10789, #1229, #1443) |
| `glaser` | 7 |
| `koike` | 6 |
| `"indirectly coupled"` | 0 |
| `"Ising chain" CNOT` | 0 |
| `"CNOT" "minimum time"` | 0 |
| `"Ising" "gate time"` | 0 |
| `"time-optimal"` | 23 |
| `"three-qubit" "time-optimal"` | 6 |
| `"gate time"` | 7 |
| `"speed limit" gate` | 17 |
| `brachistochrone` | 2 |
| `CNOT in:title` | 22 |
| `fastest in:title` | 5 |

Titles were checked for every query with few hits. For the longer lists the first 7 to 12 titles were checked, and the catalog screen above covers the rest of the problem records.

## Nearby entries

- **PC-90469 / #3689** asks for the number of exchange pulses in a CNOT between two encoded qubits, each made of three spins. It counts pulses. It does not minimize time under an Ising drift.
- **PC-90370 / #3314** and **Problem 101** concern CZ gates on Rydberg atoms with bounded lasers. The interaction and cost are different.
- **PC-90121 / #1229** concerns GHZ state preparation in Rydberg chains. It targets a state and a fixed protocol class.
- **PC-3082** asks for the asymptotic time to prepare GHZ and W states with bounded all-to-all couplings.
- **PC-6178** asks for the scaling of routing time on a large star graph with controllable couplings. A three-qubit chain is a small star, but the question there is a power law for swaps, not this constant or gate.
- **PC-90399 / #1443** concerns pulses for a single spin.

## Existing proposals by the same proposer

All 29 directories in the [proposal list](https://github.com/hmyuuu/OP/tree/main/proposals) were compared by title, and their text was searched for CNOT and Ising chain with no match. The closest are:

- **OP-0030 and OP-0040:** the scaling of Hamiltonian routing time on a star or a general graph.
- **OP-0033 / #10789:** spectra reachable by two qubits with one decaying qubit.
- **OP-0048 / #11002:** the number of calls to an unknown gate.

None asks for the minimum time of a fixed gate under a fixed coupling.

## Limits

This is a dated negative result. Issue search uses tokens and can miss other wording. Repeat the check immediately before any submission.

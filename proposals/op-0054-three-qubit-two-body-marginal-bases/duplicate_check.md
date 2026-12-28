# Duplicate check: six bases for the two-qubit marginals of three qubits

**Result on 28 December 2026: zero matching problems found.** The test was whether an entry asks for the minimum number of arbitrary measurement bases that determine all two-qubit marginals, or a broader question that covers it.

## Live Physics Commons catalogs

Both public JSON files were downloaded on 28 December 2026 at 05:54 UTC. Every field of each problem record was searched without regard to case. The other sections of both files were searched too.

| Live file | Problems scanned | SHA-256 |
| --- | ---: | --- |
| [Founding](https://openrsi.foundation/openrsi-physics/data/commons_founding.json) | 11,287 | `478857cb32abc1a6a2637b5ee0efa79de5bf03b6c3cdfbf48406aacebed894d0` |
| [Contributions](https://openrsi.foundation/openrsi-physics/data/commons_contributions.json) | 1,213 | `43383159fdbc0c2550ae97f7b3d5b4eca0cefac19b608ec6b6caec0e63045408` |

The two files overlap.

| Search | Founding | Contributions |
| --- | ---: | ---: |
| `10.1103/t6qb-kdcp` | 0 | 0 |
| `2408.05730`, `Hansenne`, `overlapping tomography`, `partial tomography` | 1 each (PC-90528) | 1 each (PC-90528) |
| `2610.36525` | 0 | 0 |
| `collective spin moment` | 0 | 0 |
| `two-qubit marginal` | 3 | 2 |
| `two-body marginal` | 1 | 1 |
| `projective measurement setting` | 1 | 0 |
| `measurement settings` | 23 | 4 |
| `orthonormal bases` | 34 | 3 |
| `mutually unbiased` | 39 | 4 |
| `feed-forward` / `feedforward` | 15 / 23 | 3 / 10 |

A combined screen looked for a marginal, reduced state or tomography term together with a count of settings, bases or measurements. It returned 17 founding and 3 contributed records. All titles were read. Only PC-90528 concerns settings for marginals.

## GitHub issues, open and closed

Read-only searches of [OpenRSI-Foundation/physics-commons](https://github.com/OpenRSI-Foundation/physics-commons/issues) used `gh issue list --state all --search '<query>' --limit 100`. The newest issue at that time was #11392.

| Query | Issues |
| --- | ---: |
| `"t6qb-kdcp"`, `"2408.05730"` | 1 each (#3721) |
| `"2610.36525"` | 0 |
| `hansenne` | 2 (#3721, #4686) |
| `"overlapping tomography"` | 6 |
| `"two-qubit marginals"` | 2 (#497, #3036) |
| `"two-body marginals"` | 1 (#2541) |
| `marginals bases in:title` | 0 |
| `marginals in:title` | 10 |
| `"measurement settings"` | 15 |
| `settings in:title` | 24 |
| `bases in:title` | 25 |
| `"orthonormal bases"` | 20 |
| `tomography in:title` | 19 |
| `"feed-forward"` | 13 |

At most the first 9 titles were read for each query. The catalog screen covers the remaining accepted problem records.

## Nearest entry

**PC-90528 / #3721** asks for the minimum number of **single-qubit Pauli** settings for $k$-body overlapping tomography, with $k=3,4$, and finite targets at 40 and 100 qubits. Each qubit has a fixed Pauli axis, so it is a covering-array problem. The new question differs in three ways.

- It allows every orthonormal basis, including entangled ones and feed-forward.
- It concerns pairs among three qubits. In the Pauli problem this case is settled: the answer is nine.
- Its bracket is 6 to 7. No covering-array bound applies to it.

An answer to either problem would not answer the other.

## Other nearby entries

- **PC-11808 and PC-10476** ask for the number of bases in projective 2-designs. Those bases determine the full state.
- **PC-90388** concerns unitary settings for pure states on $L^2(\mathbb R)$.
- **PC-10281, PC-90321 / #3036 and #497** concern Bell nonlocality or steering of marginals.
- **#11386** asks for the number of rank-one outcomes that identify every **pure** state of three qubits. It uses one measurement, a pure-state promise and full identification.

## Existing proposals by the same proposer

The topics listed in the brief were compared by title. The closest are:

- **OP-0037 / #10881:** Pauli measurements for pure versus mixed states.
- **OP-0035, OP-0042 and OP-0044:** noise thresholds for joint measurability.
- **OP-0050 / #11052:** decoding with mutually unbiased bases.
- **OP-0051 / #11306:** the number of outcomes in optimal estimation.

None asks for the number of bases that determine marginals.

## Limits

This is a dated negative result. Issue search uses tokens and can miss other wording. Repeat the check immediately before any submission.

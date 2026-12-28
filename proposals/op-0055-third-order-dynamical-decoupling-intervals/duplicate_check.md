# Duplicate check: shortest third-order decoupling sequence for one qubit

**Result on 28 December 2026: zero matching problems found.** The test was whether an entry asks for the minimum number of pulses or intervals in a dynamical decoupling sequence, or a broader question that covers it.

## Live Physics Commons catalogs

Both public JSON files were downloaded on 28 December 2026 at 06:30 UTC. The full JSON record of every problem was searched without regard to case.

| Live file | Problems scanned | SHA-256 |
| --- | ---: | --- |
| [Founding](https://openrsi.foundation/openrsi-physics/data/commons_founding.json) | 11,293 | `9e2e72b57449fec5466a8cfb9a463d6dcbbad3a428a95a99998e0b3e43fb7629` |
| [Contributions](https://openrsi.foundation/openrsi-physics/data/commons_contributions.json) | 1,219 | `6cec79fd3042b3c3a66b7d9778787d91489233891cb1916265a22682db266e5c` |

The two files overlap.

| Search | Founding | Contributions |
| --- | ---: | ---: |
| `PhysRevLett.104.130501`, `0908.4490` | 0 | 0 |
| `PhysRevA.83.022306`, `1006.1601` | 0 | 0 |
| `bvkl-8pq2`, `2602.05343` | 0 | 0 |
| `West, Fong`, `Near-optimal dynamical` | 0 | 0 |
| `Uhrig` | 1 | 1 |
| `Lidar` | 9 | 0 |
| `Marvian` | 3 | 0 |
| `dynamical decoupling` | 3 | 1 |
| `decoupling sequence` | 0 | 0 |
| `pulse sequence` | 7 | 4 |
| `refocus` | 8 | 3 |
| `spin echo` / `Hahn echo` | 3 | 1 |
| `toggling` / `free-evolution interval` | 3 | 1 |
| `Magnus` | 7 | 1 |
| `necklace` | 3 | 2 |

All titles returned by these searches were read. The three records that mention dynamical decoupling are PC-11442 (adiabatic quantum computation), PC-15862 (spin coherence in boron nitride) and PC-90973 (diffusion encoding in magnetic resonance). None asks for a shortest sequence.

## GitHub issues, open and closed

Read-only searches of [OpenRSI-Foundation/physics-commons](https://github.com/OpenRSI-Foundation/physics-commons/issues) used `gh issue list --state all --search '<query>' --limit 100`. The newest issue at that time (06:48 UTC) was #11404.

| Query | Issues |
| --- | ---: |
| `"PhysRevLett.104.130501"`, `"0908.4490"` | 0 |
| `"PhysRevA.83.022306"`, `"1006.1601"` | 0 |
| `"bvkl-8pq2"`, `"2602.05343"` | 0 |
| `"quadratic dynamical decoupling"` | 0 |
| `"dynamical decoupling"` | 1 (#8648) |
| `Uhrig` | 6 |
| `Lidar` | 8 |
| `Marvian` | 5 |
| `decoupling in:title` | 10 |
| `pulses in:title` | 25 |
| `pulse in:title` | 79 |
| `"pulse sequence"` | 7 |
| `"control pulses"` | 5 |
| `decoherence in:title` | 7 |
| `"spin echo"` | 2 |
| `qubit bath in:title` | 3 |
| `intervals in:title` | 28 |
| `"toggling frame"` | 1 |

At most the first 9 titles were read for each query. The catalog screen covers the remaining accepted problem records.

## Nearest entries

- **#11198** (open, newly posed) asks for the asymptotic time cost of a dipolar spin echo through fifth degree. It concerns many coupled spins without a bath. It allows collective rotations about three axes and asks for a limit as the number of intervals grows. The new question concerns one qubit, an arbitrary bath and a finite count at third order. An answer to one does not answer the other.
- **PC-90469 / #3689** asks for the fewest exchange pulses in an exact CNOT between encoded qubits. It is gate synthesis without a bath.
- **PC-90973 / #8648** concerns gradient waveforms for diffusion imaging.
- **PC-90399 / #1443** concerns shaped rotation pulses that tolerate amplitude and frequency errors.
- **#10960** concerns the fastest two-pulse echo of a Rydberg atom.

## Existing proposals by the same proposer

The topics listed in the brief were compared by title. The closest are:

- **OP-0052 / #11316:** the fastest CNOT in a three-qubit Ising chain. It asks for a gate time in a closed system.
- **OP-0033 / #10789:** two-qubit spectral control under Lindblad noise. The noise is Markovian and there is no pulse count.
- **OP-0040 / #10891:** qubit routing time on graphs.
- **OP-0048 / #11002:** the number of calls that transpose an unknown qutrit gate.

None concerns decoupling a qubit from a bath.

## Limits

This is a dated negative result. Issue search uses tokens and can miss other wording. Repeat the check immediately before any submission.

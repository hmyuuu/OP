# Duplicate check

Repository: `OpenRSI-Foundation/physics-commons`. Final screening: 29 December 2026, 02:15 UTC.

**Result: no duplicate found.**

## What was searched

- **Catalog:** all 11,272 records in `problems/index.json` (every field).
- **Issues and pull requests:** all 12,483 items that the GitHub API returned, open and closed, numbers 1 to 12682. The search covers title and body. It does not cover comments.
- **GitHub search:** a second search with the site's own index.
- **Brief:** the list of earlier proposals OP-0008 to OP-0075.

The API lists at most 10,000 items in one order. I combined the newest-first and oldest-first lists to cover all items.

## Catalog and full-text searches

All patterns are case-insensitive regular expressions.

| Pattern | Catalog | Issues | Result |
|---|---|---|---|
| `Fredkin` | 1 | 7 | Fredkin spin chains (PC-90609, PC-5230) and one Lean proof for PC-307 (#10900). Not this gate cost. |
| `controlled[- ]swap\|CSWAP\|c-SWAP` | 1 | 7 | PC-5045 is about Floquet level spacing. No CNOT cost of this gate. |
| `Shende\|Markov, I` | 1 | 4 | #3515 and #3670 (PC-90405, below). #5777 and #12235 are about kagome magnets. |
| `0803\.2316` | 0 | 0 | — |
| `qic8\.5\|QIC9\.5\|qic\.8` | 0 | 0 | — |
| `2305\.18128\|0187026` | 0 | 0 | — |
| `032302\|1301\.3727` | 0 | 0 | — |
| `2007\.02490\|021-03031` | 0 | 0 | — |
| `032315\|0308006` | 0 | 4 | Includes #3515. SWAP-bound source only; no title concerns Fredkin. |
| `Murta` | 0 | 1 | #1634, Bose–Hubbard chains. |
| `Smolin.*DiVincenzo\|DiVincenzo.*Smolin` | 0 | 17 | Titles concern capacities, distillation and related topics. |
| `CNOT[- ](count\|cost)\|CNOTs` | 7 | 35 | See the near neighbours below. |
| `six CNOT\|6 CNOT\|seven CNOT\|7 CNOT` | 0 | 4 | #3670, #3938, #5419, #5771. Other gates or code states. |
| `Toffoli gate\|Peres gate` | 0 | 7 | T cost, codes and other topics. |
| `three-qubit gate` | 2 | 9 | PC-90129 (antipodal spectra) and Problem 73 (Rydberg exposure). |
| `minimum .{0,30}(CNOT\|two-qubit gate)` | 3 | 14 | Fault-tolerant state preparation, field multiplication, routing. |

For patterns with many hits I judged the items by title. I opened #3515 and #3670.

## GitHub site search (open and closed)

| Query | Hits | Result |
|---|---|---|
| `Fredkin` | 7 | the same seven items as above |
| `"controlled-swap"` | 6 | no gate-cost problem |
| `CNOT-cost` | 15 (display limit) | no Fredkin problem |
| `"0803.2316"` | 0 | — |
| `"Shende" CNOT` | 0 | — |

## Nearest neighbours

| Item | Its question | Why this problem is different |
|---|---|---|
| PC-90405 (#3515) | Worst-case CNOT count over all three-qubit gates | The worst case is at least 14. It gives no lower bound for one fixed gate. The issue does not mention Fredkin. |
| PC-307, PC-1063 | CNOT cost per copy for many copies | Asymptotic. This problem is one exact gate. |
| PC-90319, PC-90502, PC-90529 | CNOTs to prepare code states | States, not a gate. |
| PC-91265 (#11316, our OP-0052) | Fastest CNOT in a three-qubit Ising chain | Continuous-time control and minimum time. This problem counts discrete gates. |
| Our OP-0048 | Calls needed to transpose an unknown qutrit gate | Black-box queries, not CNOTs. |
| #3701 | T cost of multi-controlled Z | Counts T gates, not CNOTs. |

No earlier proposal in the brief asks for the CNOT count of a fixed gate.

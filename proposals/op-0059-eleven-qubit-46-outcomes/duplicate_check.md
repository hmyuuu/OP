# Duplicate check

**Result: no duplicate found.** Checked on 28 December 2026, up to 10:26 UTC. All access was read-only.

## What was searched

| Data | Size | How |
| --- | --- | --- |
| Live founding catalog, `data/commons_founding.json` | 11,309 problems, generated 2026-12-24 | Full records |
| Live own problems, `data/commons.json` | 85 problems | Full records |
| Live contribution catalog, `data/commons_contributions.json` | 1,235 problems, 6,470 solutions | Full records |
| Repository list, `problems/index.json` | 11,272 problems | Full records |
| GitHub issues, `state=all` | 11,630 records up to #11830 | Titles and bodies, not comments |
| Newest issues, #11831 to #11907 | 77 records | Titles only |
| GitHub live search, open and closed | — | 8 queries |

The numbers up to #11830 have 200 gaps. Some are pull requests. I did not look at each gap.

Among #11831 to #11907 there is one new problem, #11850, on trapped Coulomb chains. The others are solutions or progress reports.

## Results by identifier

| Term | Founding | Own | Contributions | Issues |
| --- | --- | --- | --- | --- |
| `81.1351`, `9803066` (PRL article) | 0 | 0 | 0 | 1: #11306 |
| `physleta.2006`, `0410237` | 0 | 0 | 0 | 0 |
| `PhysRevA.60.126`, `9812068` | 0 | 0 | 0 | 0 |
| `1963-0159418` (McLaren) | 0 | 0 | 0 | 0 |
| `jcd.21979`, `2405.19353` | 0 | 0 | 0 | 0 |
| `2609.40210` | 1: PC-90395 | 0 | 2 | 4: #3409, #3453, #3458, #11306 |

## Results by author and topic

| Term | Finding |
| --- | --- |
| Tarrach | #21, #11378: solutions to other problems. #11306: see below |
| Latorre | 7 issues. By title, none except #11306 concerns the number of outcomes |
| Iblisdir | PC-1731 and one solution, on tensor networks |
| Elzenaar, Waldron | #11306, and #11461 on equilibrium states |
| Massar–Popescu, pure-state estimation, direction estimation | Bell tests and nonlocal boxes only |
| "number of outcomes" near "optimal" or "estimate" | #11306, and #6992 on joint measurability |
| "spherical design", "cubature" | See the nearest entries |
| "eleven qubits", "eleven copies" | #3037 on an error-correcting code; #4320, #5284 and #7412 are solutions to other problems |

## Nearest entries

- **#11306, "Can an optimal measurement of three identical qutrits have only 20 outcomes?"** This is OP-0051, by the same proposer. It has the same theme but a different question. It treats three copies in dimension 3. This proposal treats eleven copies in dimension 2. The polynomial systems, bounds and conjectured values differ. Neither answer gives the other.
- **PC-90395 (#3409)** asks for the growth rate of the number of planar monopoles for large order. Its array must also have the smallest aperture. It does not ask for a minimum at a fixed degree.
- **PC-91068 (#9467)** counts Michelson interferometers. Its equations involve arm directions and degree 4.
- **PC-11808 and PC-10476** count orthonormal bases in 2-designs.
- **#3742** asks how many regular tetrahedra can share a vertex.

## Earlier proposals in `hmyuuu/OP`

The list in the brief, OP-0008 to OP-0058, was compared by title. A code search for "Latorre" in the repository returned only files of OP-0051. The nearest are:

- **OP-0051**, discussed above. A reviewer may see the two as siblings. The overlap is stated here on purpose.
- **OP-0053**, 26 outcomes that identify every pure state of three qubits. This concerns injectivity, not optimal estimation.
- **OP-0057**, order-3 anticoherent states of spin 9/2. This concerns one state, not a measurement.

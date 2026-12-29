# Duplicate check — 29 December 2026

**Result: no duplicate found** in the catalog or in the issues.

## Coverage

- **Catalog:** `problems/index.json` from the default branch, generated 2026-12-27T04:24:48Z, 11,272 problems. All fields of each record were searched.
- **Issues:** 12,205 open and closed items out of numbers 1–12407. Titles and bodies were searched, not comments. Two listings were merged, because the REST listing stops at 10,000 items.
- **Numbers not in the listings:** 202. Of these, 199 return 404. The other three (#11447, #12182, #12254) are solution submissions; their openings were read and they concern other problems.

Catalog problems accepted after 27 December would appear only as issues. The issue search covers those.

## Local searches (case-insensitive regular expressions)

| Topic | Expression | Catalog | Issues |
|---|---|---|---|
| arXiv IDs and DOIs of all sources | `quant-ph/0012045`, `quant-ph/0012006`, `quant-ph/0106155`, `quant-ph/9901072`, `quant-ph/0010085`, `2002\.07364`, `2606\.18040`, `PhysRevA\.64\.022305`, `PhysRevA\.63\.052309`, `PhysRevLett\.83\.432`, `PhysRevLett\.86\.4160`, `PhysRevLett\.124\.060502`, `PhysRevLett\.96\.150503`, `bgxx-s3qj` | 0 | 0 |
| Orienteering | `orienteer` | 0 | 0 |
| Spin flips | `spin flips? and quantum` | 0 | 0 |
| Direction or rotation estimation | `(direction\|rotation\|frame) estimation\|estimat\w+ (a \|an \|the )?(unknown )?(direction\|rotation)` | 0 | 0 |
| Sending a direction | `direction indicator\|communicat\w+ (of )?(a \|spin )?direction\|transmi\w+ (a \|of a )?(spatial )?direction\|encod\w+ (a )?direction\|send\w* a direction` | 0 | 3 |
| Antiparallel spins | `anti-?parallel (spin\|pair\|qubit)` | 0 | 5 |
| Reference frames | `align\w* (of )?(\w+ )?reference frames\|reference[- ]frame alignment\|shared reference frame\|gyroscope` | 0 | 1 |
| Cartesian frame | `Cartesian frame` | 1 | 1 |
| Author surnames | `Bagan`, `Baig`, `Muñoz-Tapia`, `Scudo`, `Sacchi`, `Tarrach`, `Demkowicz` | 0 | 16 |
| Surnames with direction | `(Gisin\|Popescu\|Massar\|Peres).{0,200}(direction\|orient)` | 0 | 4 |
| Product-state probes | `(product\|separable\|unentangled) (state\|probe\|input)s?.{0,120}(estimat\|metrolog\|fidelity\|sens)` | 0 | 3 |
| Covariant measurements | `covariant (measurement\|POVM)` | 1 | 3 |
| Rotosensors, anticoherent states | `rotosens\|anticoheren` | 0 | 2 |
| Polynomial zero | `largest zero.{0,80}(Jacobi\|Legendre)` | 0 | 0 |

All hits were screened by title. None concerns sending or estimating a direction with spins. Catalog titles were also scanned for metrology, tomography, Fisher information, POVM, sensing and discrimination terms.

## GitHub issue search

Run with `gh search issues --repo OpenRSI-Foundation/physics-commons`, open and closed:

| Query | Hits |
|---|---|
| `orienteering` | 0 |
| `direction estimation product states` | 0 |
| `communicating a direction` | 0 |
| `quant-ph/0012045` | 0 |
| `PhysRevA.64.022305` | 0 |
| `antiparallel spins` | 584, 7066, 7198, 7207 (magnetism and electron gas) |
| `reference frame alignment` | 8119 (ion transference numbers) |
| `Bagan` | 2943 (error exponent of state exclusion) |

## Closest items and why they differ

| Item | Its question | Difference |
|---|---|---|
| #11978 | Fewest outcomes of an optimal measurement on 11 identical qubits | State fixed to identical copies; counts outcomes. Here the signal state is optimised. |
| #11306 | Optimal 20-outcome measurement of three identical qutrits | Same difference; qutrits |
| #11773, #12177 | Anticoherent states and subspaces of one large spin | Moment conditions on one spin; no estimation score, no product states |
| #3778 | Gap between two multiparameter bounds at finite copy number | Local bounds for full-rank states; no direction signal |
| #10890 | Phase and loss sensed with one optical mode | Optical mode, different parameters |
| #2943 | Exponent of state exclusion | Hypothesis testing |
| PC-009504 | Simulation of covariant measurements | Measurement simulation, not signal design |

## Topics listed in `BRIEF.md`

The listed titles from OP-0008 to OP-0072 were compared. OP-0030 and OP-0031 have no descriptive title there. No listed title concerns sending a direction or choosing product signals. The nearest are OP-0047 (spin-4 quantum protractor), OP-0057 and OP-0067 (anticoherent states), and OP-0059 (outcome count for 11 qubits). They differ as described above.

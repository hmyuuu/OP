# Duplicate check (28 December 2026)

**Result: no duplicate found.** No listed problem or issue asks for the number of pulses per order of amplitude-error correction.

## What was searched

| Collection | Snapshot | Entries |
|---|---|---|
| Live website catalog `data/commons_founding.json` | generated 2026-12-24 | 11,344 |
| Live website contributions `data/commons_contributions.json` | downloaded 2026-12-28 | 1,270 problems, 6,642 solutions |
| Repository `problems/index.json` (main) | generated 2026-12-27 | 11,272 |
| All GitHub issues, open and closed, titles and full text | downloaded 2026-12-28, up to #12130 | 11,928 |
| Live GitHub issue search (`state:all`) | 2026-12-28 | — |

The first four were searched locally with regular expressions over the full JSON text.

## Queries by identifier and author

| Query | Catalogs | Issues |
|---|---|---|
| `10.1103/PhysRevA.89.022341`, `1307.2211` (main source) | 0 | 0 |
| `2012.14692`, `10.1103/PhysRevA.104.012609` | 0 | 0 |
| `1603.03996`, `10.1103/PhysRevX.6.041067` | PC-91006, PC-91241 | #11064, #12034 |
| Yoder | PC-6852, PC-90475, PC-91241 | 13, all on codes, fault tolerance or PC-91241 |
| Vitanov | PC-4298, PC-13564, PC-90591 | 6, none on composite pulses |
| Gevorgyan, `2612.18435`, `2609.22728` | 0 | #11064 only |

## Queries by topic

| Query | Hits that needed a look |
|---|---|
| composite pulse(s), composite gate, composite rotation | PC-90399, PC-91022, PC-91006, PC-91241; #3712, #7107 |
| amplitude error, control error, over-rotation, rotation error, miscalibration | PC-90121, Problem 44 |
| pulse length error, number of pulses, pulse count, pulse sequence | #11416, PC-90469, PC-1434 |
| quantum signal processing | PC-91124, #4138 |
| pulses per order, maximally flat | none |
| broadband pulse, robust pulse, robust gate | PC-90399, Problem 44 |

## Nearest entries and why they differ

| Entry | Its question | Difference |
|---|---|---|
| PC-91241 (#11064) | How fast does the worst-case leakage over a fixed frequency band fall when the number of wave plates is limited? | Fixed band and conversion probability; plate thicknesses are free and the output phase is ignored. Here: Taylor order at zero error, full gate including phase, equal pulses, partial rotation. |
| PC-90399 (#1443) | Shortest shaped pulses that meet a fixed error on a band of offsets and drive strengths | Finite numerical design; no order $n$ and no limit |
| PC-91022 (#9028) | Point symmetry of the shortest rolling loop for a radius-insensitive half-turn | Curve length and symmetry at a fixed low order; no pulse count against $n$ |
| Problem 44, PC-90121 | Duration of amplitude-robust Rydberg CZ and GHZ pulses | Two or more atoms, pulse time, first-order robustness |
| PC-90469 (#3689) | Fewest exchange pulses for an exact CNOT | Exact gate without errors |
| #4138 | Which Laurent polynomials have a complement in multivariable signal processing? | Algebraic characterisation in several variables; no order of flatness |
| #11416 (OP-0055) | Fewest intervals for third-order dynamical decoupling | Unknown bath, fixed order 3, no gate and no amplitude error |
| #12053 (OP-0060) | Fastest second-order **detuning**-robust NOT gate | Detuning error, gate time at fixed order 2; here amplitude error, pulse count, order to infinity |

## Earlier proposals by the same proposer

All proposal folders OP-0008 to OP-0063 named in the brief were compared by topic. Only OP-0055 and OP-0060 concern robust single-qubit control. The table above explains the difference. The automatic intake may still flag these two as similar.

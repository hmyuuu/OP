# Activity log

**28 December 2026.** Read-only research and local single-threaded computation. Nothing was posted. AI assistance: Claude Opus 5.6 (claude-opus-5-6) did the screening, source reading, programming and drafting. This log is a summary, not a session export.

## Selection

Downloaded the live catalogue and the list of challenge issues. Removed the problems excluded by the brief and those with an existing challenge. Screened the statements of the remaining quantum cards, first by quantitative sentences and then in full for selected cards. Recomputed selected constants.

| Problem | Outcome |
| --- | --- |
| PC-1739 | Two listed records together settle it. Accepted issue #9068 already does so. Dropped |
| PC-90162 | Benchmark formula checked by enumeration for k = 1 to 8. Correct |
| PC-90177 | Counts 495 and 19,635 are correct |
| PC-90426, PC-90432, PC-90446, PC-90492, PC-90954, PC-91205 | Selected formulas and values checked by hand. Correct |
| PC-11462 | The quoted deceleration looked too large in a rough estimate. Outside the brief's subject area and not pursued |

The arXiv titles were also compared with the titles on the cards. No wrong citation was found among the entries that carry a title.

## Evidence checks

1. Read the full card. The raw ratio is the stated pass quantity in `statement` and `still_open`.
2. Read the exponent definitions in the listed sources and checked them on rendered pages of the three papers that state the limit.
3. Computed the blind-guess ratio. It exceeds the 6 dB target for M ≤ 7022 and the 3 dB ceiling for M ≤ 14044 at the cited parameters.
4. Derived the coherent homodyne error from the moments in Tan et al. and found the crossover.
5. Considered whether "M >> 1" or "asymptotically" rescues the text. M = 7000 is large. "Asymptotically" describes the ceiling, not the measured quantity.
6. Tested the suggested replacement on the blind guess, on the coherent radar and on a toy record that should pass.
7. Read the argument of #4834. Its exponent bound holds for all block lengths, so it is not affected.

## Duplicate checks

Searched open and closed issues.

| Query | Relevant results |
| --- | --- |
| `PC-12691`, `12691` | #4834 (solution) |
| `PC-012691` | none |
| `quantum illumination` | #4834, solutions and challenges on other cards |
| `Chernoff exponent`, `error exponent` | nothing on this defect |
| `2310.06049`, `2303.18206` | #4834, #6990 (solution to PC-8341), #6007 (solution to PC-1421) |
| `2211.05684`, `Assouly`, `blind guess`, `pairwise receiver` | none |

## Computation

The first verifier draft did not terminate. Its rounding unit was larger than its stopping threshold. It was stopped and the enclosures were rewritten. The next run failed a self-test because the reference value of erfc(1) had fewer digits than the enclosure. An independent continued fraction agreed with the enclosure, and the self-test now allows for the truncated reference. The final version runs in about 0.2 s.

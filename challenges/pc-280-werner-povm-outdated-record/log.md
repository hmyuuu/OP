# Log

Summary of AI-assisted work, 28 December 2026. All network actions were read-only. Nothing was posted.

## Selection

1. Read the CHAL-0035 brief and its exclusion list.
2. Screened quantum information, metrology, measurement and control entries. Dropped candidates that had no provable defect or were already reported.
3. Saw that PC-280 and PC-1740 define the same v_POVM but give different lower bounds.
4. Selected PC-280, because its sentence "The best listed … reaches v > 0.5751923676" is contradicted by accepted results.

## Timeline of the defect (UTC)

| Time | Event |
| --- | --- |
| 17 Dec, 18:19 | #2323 closed as accepted (0.57519) |
| 21 Dec, 17:07 | #4156 accepted under PC-1740 (0.625) |
| 23 Dec, 01:53 | #5117 accepted under PC-1740 (0.631964) |
| 23 Dec | #6062 opened; proposes the present sentence |
| 24 Dec, 23:41 | #6062 repair announced as live |
| 28 Dec, 10:18 | Commit `d2075b3a7f`: the sentence is still there |

The first snapshot was commit `66e59ecf18`. A newer commit touched the card file during the work. The card was read again: PC-280, PC-1740 and PC-104 were unchanged.

## Duplicate check

Repository `OpenRSI-Foundation/physics-commons`, issues in all states. GitHub search matches loosely, so titles were read and relevant issues were opened.

| Search | Relevant result |
| --- | --- |
| `PC-280`, `PC-000280` | Challenges #2253 and #6062; solution #2323; review #2336 |
| `PC-1740` | Challenge #2911; solutions #4156 and #5117 |
| `#5117`, `157991`, `0.631964` | #5117 only |
| `2612.05955` in titles | None |
| `v_POVM`, `0.625 POVM`, `werner POVM` | #4156, #6062, #780 |
| `Werner` with label `type:challenge` | #2911, #2252, #2253, #6062; others concern different problems |
| `POVM` with label `type:challenge` | No further report on this threshold |
| `PC-104`, `Problem 104` | No report of the wrong ID |
| Newest 100 challenges and newest 100 issues | No PC-280 or PC-1740 report |

- #2253 (upheld) added #780 and Goel's preprint.
- #6062 (upheld) added #2323.
- #2911 (partly upheld) concerns the projective interval on PC-1740.
- None of the three mentions #4156 or #5117.

This result depends on GitHub's search index at the time of the search.

## Verification

1. Opened the preprint, both issues, Goel's Theorem 1.4 and the Lemmata entry. Compared every quoted number.
2. Read the proof of the 0.631964 bound. Checked by hand the POVM reduction, the group transport, the norm bounds and the absorption step.
3. Wrote `verify_challenge.py`. Ran it in one thread with Python 3.12.14 and numpy 2.5.5. Exit 0, 21 checks, 6 negative controls rejected.
4. Ran the card check on an altered card. It failed with exit 1, as intended.

**One check was changed after it failed.** The first full run stopped at a guard on float error. The guard asked for an error below 1e-13. That number was a guess. The measured error is 1.9e-13, and the smallest margin is 3.8e-10. The guard now compares the margin with the measured error (factor 1000). It also requires an exact recheck of every orbit within 1e-7 of the bound. There is one such orbit, and it passes.

**Not done.** The first plan was to run the authors' own verifiers for #5117 and #4156. The session's permission system blocked both commands, so they were not run. The checker above was written instead. It does not execute any downloaded code. The Lean build was not run.

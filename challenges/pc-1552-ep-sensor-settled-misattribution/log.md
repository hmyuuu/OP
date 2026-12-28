# Redacted activity log

Work date: 2026-12-28. This is a curated account. It omits private session data and machine paths.

## 1. Select a candidate

- Read the brief and applied its exclusion list.
- Loaded the public catalogue data and all public `[Challenge]` issues of `OpenRSI-Foundation/physics-commons`.
- Read quantum information, metrology, measurement and control cards against their cited papers. About 50 cards were consistent and were dropped.
- Dropped two other leads because public issues already cover them.
- Compared the words of each `settled` item with the text of its cited paper. PC-1552 stood out in this check.

## 2. Establish the defect

- Read settled[1] on the live page and in the pinned repository version. The text is the same.
- Read arXiv:2603.10614v2 and the published PDF. Compared abstract, Secs. 1, 3.3, 4, 5 and 6 with the card.
- Searched the paper for "SNR", "signal-to-noise" and "diverg". Sec. 1 only reports the views of other authors. In the paper's own results the QFI diverges only when a decay rate or coupling vanishes. Single terms of Eq. (61) diverge at the EP, but they cancel in the sum.
- Read Ref. [72] (Loughlin and Sudhir) for comparison.
- Tested the most favourable reading of the card. With internal loss, the EP is not always better. The draft states this openly.

## 3. Screen for duplicates

Live GitHub search in `OpenRSI-Foundation/physics-commons`, all states, 2026-12-28 11:32 UTC:

| Query | Hits | Result |
|---|---|---|
| `"PC-1552"` | #361, #4837 | Accepted solutions; no report on this item |
| `"PC-001552"` | none | |
| `"PC-1552" Challenge in:title` | none | |
| `"2603.10614"` | #2925, #4188 | Solutions that cite the paper |
| `"ae75a2"` | none | |
| `"Wiersig"` | #110, #2925, #4404, #5793, #10880 | #10880: see below. #5793 is unrelated. The others are solutions that cite the paper |
| `"exceptional-point sensors"` | #120, #361, #2925, #4837 | Solutions and one problem proposal |
| `"decay rate" "exceptional point"` | #10880, #11290 | #10880: see below. #11290 is unrelated |
| `"regular resonances"` | #1719, #4254 | Unrelated |

- Also searched the full text of all downloaded challenge issues for the card number and the arXiv number.
- #10880 is a separate open challenge by the same contributor on PC-377. It cites this paper as evidence on signal-mode dependence. It does not mention PC-1552 or this item.
- No issue reports the misstatement in PC-1552 settled[1].

## 4. Compute

- Set the thread variables to 1. Used Python fractions only.
- Rebuilt the effective Hamiltonians, Green's functions and QFI for the two-ring, three-ring, mirror and single-ring devices.
- Checked the lossless QFI by two routes: the transmission derivative and the local density of states.
- Proved that each ring-chain EP is one full Jordan block. Checked equal decay rates before each ring comparison.
- Added seven negative controls. All seven are rejected.
- Saved the output in [verification_output.txt](verification_output.txt).

## 5. Release state

Drafted the files in this directory. Posted nothing. Left the licence and credit boxes open for the contributor.

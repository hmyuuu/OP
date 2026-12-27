# CHAL-0006 audit log

28 December 2026, Asia/Taipei. This redacted record lists actions, evidence and outputs. It omits local paths and contains no raw session export. Repository access was read-only.

## Screening

1. Read `BRIEF.md` and applied the exclusions before selecting cards. Retrieved the public Physics Commons index, catalogue instructions and challenge form through the GitHub connector. Filtered for quantum estimation, metrology and control. Used the public statements and linked problem proposals for individual checks. No gated files or private tests were used.
2. The first full catalogue transfers stopped early. Read complete JSON objects from the returned ranges and independently obtained the entire selected card at a fixed commit. The live and pinned statement digests agreed. The screening was selective.
3. Examples screened include the Founding cards on cooling (PC-6974), star routing (PC-6178), exceptional-point sensing (PC-377), optical loss (PC-384) and feedback (PC-7284). The Community checks included Rydberg control (PC-90121 and PC-90370), star routing (PC-90612) and phase diffusion (PC-90633). The reviewed star-routing paper distinguishes smooth or piecewise-constant controls from the arbitrary-time case. A partial result on one version does not settle a different target.
4. Set aside the PC-377 signal-calibration concern. The [accepted solution #110](https://github.com/OpenRSI-Foundation/physics-commons/issues/110) already gives an explicit unbounded comparison in [its pinned analysis](https://github.com/misterjac/physics-commons-pc377/blob/ee21185c9e9fd6b318ff4915a270033a76116ced/comparison.md). Community advances on other cards were not counted as record errors.

## PC-7284

- Read the statement and the separate progress entries. The cited paper's v2 PDF specifies a single monitored operator immediately before Theorem 5. Opened the multi-channel feedback paper and checked the two dissipators in Eq. (43). Bibliographic dates and locators are in [sources.md](sources.md).
- Checked a fixed-readout example first. In three dimensions, separate unit-efficiency homodyne records for $E_{11}$ and $E_{22}$ in the real quadratures would require both projectors to compress to scalars on the same two-plane. Each has rank one, so both compressions must vanish. Their common kernel has dimension one. Changing the quadratures can evade this example, so the submitted witness allows all diffusive readouts.
- At 16:14 UTC the site repository had a public revision beginning `23003b5`. Retrieved bytes 32800000–34199999 and parsed the full PC-7284 entry. The byte range and hash for just that entry appear in [sources.md](sources.md).
- At 16:17 UTC the targeted GitHub checks had returned the results below. Read #7461, all six comments and the accepted solution at commit `e188228`. Subsequent searches for the challenge label and title terms also returned no duplicate.

## Duplicate checks

Searched [OpenRSI-Foundation/physics-commons](https://github.com/OpenRSI-Foundation/physics-commons) using GitHub issue search. Omitting the state filter covers both states. Repeating the first two queries separately for open and closed issues confirmed the totals.

| Query | Open | Closed |
|---|---:|---:|
| `is:issue "PC-7284"` | 0 | 1, solution #7461 |
| `is:issue "PC-7284" "[Challenge]"` | 0 | 0 |
| `is:issue "PC-007284"` | 0 | 1, solution #7461 |
| `is:issue "PC-7284" in:title,body,comments` | 0 | 1, solution #7461 |
| `is:issue "PC-7284" "[Challenge]" in:title,body,comments` | 0 | 0 |
| `is:issue "PC-7284" label:"type:challenge"` | 0 | 0 |
| `is:issue "Ticozzi" "[Challenge]"` | 0 | 0 |
| `is:issue "Decoupling criteria" "[Challenge]"` | 0 | 0 |

All-state pull request search for the identifier returned no results. Commit-message searches for the identifier in Physics Commons and the public site repository returned no results. The pinned authoritative statement still contained the unqualified claim. No matching challenge or maintainer correction was found.

## Verification

Ran `python3 -I -B verify_challenge.py` with `OMP_NUM_THREADS=1`, `OPENBLAS_NUM_THREADS=1` and `RAYON_NUM_THREADS=1`. The exact Gram identity passed on all 625 pairs. The compressed alternating form has ranks 0, 4, 4 and 6 for the four ordered multiplicity patterns. Only scalar compression could cancel the rank-two contribution. The final pairing in that case equals 2 independently of the remaining coordinates. The full output is [verification_output.txt](verification_output.txt). The universal argument is written out in [challenge.md](challenge.md).

No public action was taken.

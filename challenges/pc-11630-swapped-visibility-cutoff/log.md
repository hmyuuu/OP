# Research log for PC-11630

Work date 28 December 2026 in Taipei, 27 December 2026 UTC. This is an AI-assisted work log. It records the checks and their outcomes. A complete session export is not included. A separate read-only research pass checked the public challenge form and instructions. All numerical work ran single-threaded.

## Finding and source checks

- Compared the brief's exclusions with the existing challenge directories. Neither listed PC-11630. A GitHub code search for `"PC-11630"` in `hmyuuu/OP` also returned no files.
- The local catalogue copy was truncated. Read the live [founding data](https://openrsi.foundation/openrsi-physics/data/commons_founding.json) in memory to screen Bell, POVM, measurement and tomography statements. Compared the [problem page](https://openrsi.foundation/openrsi-physics/commons/p/PC-011630/) with the selected statement. The same paragraph and thresholds were present on the repeat read.
- Checked the review's cited PDF against its arXiv version. The quotation in the card is faithful. Followed Ref. [86] to the original chain analysis and checked the independent two-link comparison in the published *Physical Review A* paper. [Source notes](sources.md) give the page numbers, version boundaries and derivation.
- Distinguished source visibility from swapped visibility and counted links independently of parties. Tested the quoted threshold as an exact cutoff and as an asymptotic comparison. The weaker order-of-growth reading survives. The finite thresholds differ, and the leading CHSH noise tolerance is half the one suggested by the quotation.
- Compared the [contribution records](https://openrsi.foundation/openrsi-physics/data/commons_contributions.json) against the two number formats, title and topic phrases, both arXiv numbers and the chain paper's DOI suffix. The relevant entry was solution [#6445](https://github.com/OpenRSI-Foundation/physics-commons/issues/6445). The second pass included the revisions list and returned the same result.

## GitHub duplicate search

Searched issues in [OpenRSI-Foundation/physics-commons](https://github.com/OpenRSI-Foundation/physics-commons/issues) including titles, bodies and comments. Ran each query separately for open and closed issues, with a limit of 100 per state. No query reached that limit. The repeated search before drafting finished at 19:17:00 UTC. The following table gives the results of both passes. A dash means no returned issues.

| Search terms in addition to `is:issue in:title,body,comments` and state | Open | Closed |
|---|---|---|
| [`"PC-11630"`](https://github.com/OpenRSI-Foundation/physics-commons/issues?q=is%3Aissue%20in%3Atitle%2Cbody%2Ccomments%20%22PC-11630%22) | — | 6445 |
| [`"PC-011630"`](https://github.com/OpenRSI-Foundation/physics-commons/issues?q=is%3Aissue%20in%3Atitle%2Cbody%2Ccomments%20%22PC-011630%22) | — | — |
| `"11630"` | — | 6445 |
| `"entangled relay"` | — | 6445 |
| `"chain-network" "visibility"` | — | 6445 |
| `"end-to-end CHSH"` | — | — |
| `"1411.4188"` | — | — |
| `"2104.10700"` | — | 7480 |
| `"s11128-015-0971-7"` | — | — |
| `"entanglement swapping" "visibility"` | — | — |
| `"CHSH" label:"type:challenge"` | 9418 | 6013, 6679, 2250, 1457, 2141 |

Read [#6445](https://github.com/OpenRSI-Foundation/physics-commons/issues/6445), both [intake](https://github.com/OpenRSI-Foundation/physics-commons/issues/6445#issuecomment-8030892295) and [acceptance](https://github.com/OpenRSI-Foundation/physics-commons/issues/6445#issuecomment-8031300704) comments, its [versioned argument](https://github.com/fykuang02/PC-11630/blob/v1/README.md) and [log](https://github.com/fykuang02/PC-11630/blob/v1/log.md). It uses overlapping triples on different trials and addresses separable relays. It does not flag the chain-wide threshold error. The challenge leaves that submission untouched. [#7480](https://github.com/OpenRSI-Foundation/physics-commons/issues/7480) cites the same review for PC-11626, an Elegant Joint Measurement problem. The CHSH challenge results target different problems.

At 19:18:46 UTC a further search of both states again found only #6445 for the short ID, the bare number and `"separable relay"`. The padded ID, `"chain network" "CHSH"`, `"chain" "swapping" label:"type:challenge"` and the DOI suffix returned no hits. At 19:24:47 UTC the live statement was unchanged and the short-ID search still returned only #6445. No indexed open or closed issue located in these checks reported the defect. This is a dated search result, subject to GitHub indexing.

## Verification and scope

- First checked the strict integer-power comparisons for $v=4/5$. The same visibility works on both sides of the quoted cutoff by changing the length from two to three.
- Computed the conditional and unnormalized states directly from the Bell projectors. Tested the bilinear identity at the four visibility corners for all label triples. Evaluated CHSH and the chain functional separately, keeping every relay outcome. The ordinary local mixture reproduced all 64 and 256 network table cells for the two lengths.
- Ran `python3 -B -IS -W error verify_challenge.py` with Python 3.14.7. It exited zero. The four rejected controls are visible in [the transcript](verification_output.txt). An optimized run exited one as intended.
- Tested four additional source mutations in memory, one at a time. Replacing the quoted exponent $m+1$ by $2m$, deleting the $ZZ$ parity factor, reversing one off-diagonal sign of Pauli $X$ and changing the record probability to $4^{-m}$ each failed an assertion.
- Checked the ten form headings in order, the red-team contributor field, unchecked consent fields and local Markdown math syntax. No remote Markdown rendering, posting, upload or change to any repository was made.
- A clean replay matched `verification_output.txt` byte for byte. The package contained exactly the six requested files.

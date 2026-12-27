# PC-90916 audit log

**28 December 2026, Asia/Taipei** (27 December UTC). This is a redacted summary of AI-assisted work, without a raw session export. All remote actions were read-only. Nothing was posted.

## Selection and primary checks

1. Read the CHAL-0024 brief and checked its exclusions against the existing challenges. Screened quantum metrology, sensing and control entries. Selected the static magnetometry QFI problem PC-90916, outside the measurement and tomography assignment. The truncated local catalogue was discarded in favor of the complete live data.
2. Read the [live page](https://openrsi.foundation/openrsi-physics/commons/p/PC-090916/) and its catalogue entry. Confirmed that the range claim remains in the background supplied by the proposer. The short listed question takes precedence. Its QFI floor and optimization domain can remain unchanged.
3. Opened the journal article and read the published PDF and the cited preprint. Checked the sign, multiplier, distance dependence, Fig. 4 static comparison, Fig. 3 reference parameter, noise model and normalized readout. The sign affects individual settings, and the multiplier changes the span even for a symmetric scan.
4. Read the published CODATA table and the NIST tabulation. Reconstructed the static example with one spin- $1/2$ nucleus using the problem's own equations. The article's modulated protocol is never used as a proposed static candidate. See [sources.md](sources.md) for locators.

## Duplicate check

Searched GitHub issues in `OpenRSI-Foundation/physics-commons` with `is:issue`. Ran the following queries with separate `open` and `closed` filters. The search limit was 100 per query. No listed query reached that limit.

| Search terms | Open issues | Closed issues |
| --- | --- | --- |
| `"PC-90916"` | None | #7906, #8879 |
| `"PC-090916"` | None | None |
| `"90916"` | None | #7906, #8879 |
| `"2506.21389"` | None | #7906, #8879 |
| `"4l3h-b66c"` | None | #7906, #8879 |
| `"0.0976" "QFI"` | None | #7906 |
| `"interradical" "exchange"` | None | #7906 |
| `"90916" label:"type:challenge"` | None | None |
| `"7906" label:"type:challenge"` | None | None |
| `"8879" label:"type:challenge"` | None | None |
| `"interradical" label:"type:challenge"` | None | None |
| `"exchange" "MHz" label:"type:challenge"` | None | None |
| `"radical-pair" "exchange" label:"type:challenge"` | None | None |
| `"radical pair" label:"type:challenge"` | None | #567 |

- Read [#7906](https://github.com/OpenRSI-Foundation/physics-commons/issues/7906) and all five comments. The [requested revision](https://github.com/OpenRSI-Foundation/physics-commons/issues/7906#issuecomment-8080429094) concerned the allowed limiting parameters, the state and readout, and a second question. The revised text retains the claim about matching the scan.
- Read [#8879](https://github.com/OpenRSI-Foundation/physics-commons/issues/8879) and both comments. It reports a saturation construction and a successful check of the one-nucleus benchmark. It does not flag the exchange conversion. Its acceptance is recorded on the problem page and in the contributions data.
- [#567](https://github.com/OpenRSI-Foundation/physics-commons/issues/567) concerns duplicate avian compass problems PC-782 and PC-404. The catalogue revision list had no matching entry for PC-90916.

No prior report or correction of this exchange-range mismatch was located in the public records checked. This is a dated search result, subject to GitHub indexing and future changes.

## Verification runs

- Executed `python3 -I -B -S verify_challenge.py` using Python 3.14.7, in one thread. Exit status 0. The captured stdout is [verification_output.txt](verification_output.txt). The program needs no network or third-party libraries.
- Verified both signs at the exchange boundary and just outside it. Reproduced all four one-nucleus quantities rounded to six decimal places and the coarser reference QFI and efficiency. Copying the label, changing only the sign and correcting only the magnitude each failed the QFI floor. The converted and copied tests still straddled the floor under the frequency perturbations.
- Compared fresh standard and optimized Python runs against the saved stdout. Both matched byte for byte. Changing the interval grid in memory from $10^{-100}$ to $10^{-150}$ also produced identical displayed bounds.
- Tested six intentionally broken in-memory variants. Exchange maps $J_0$, $+2J_0$ and $-J_0$ were rejected by the span or signed Fig. 3 test. Halving the relaxation term, doubling the hyperfine term or omitting the trace derivative in normalization each failed the six-decimal benchmark. These variants were never saved.
- Checked the current form against the pinned revision in [sources.md](sources.md). The factual confirmations reflect the checks above. The license and credit choices remain with the contributor.

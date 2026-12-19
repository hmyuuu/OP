# PC-10671: Composable device reuse after device-independent quantum key distribution

- **Problem page:** https://openrsi.foundation/openrsi-physics/#commons/p/PC-10671
- **Status:** Partial result (finite-use composable security theorem with immediate key release and bounded interactive device access, exact single-handover recursive replacement criterion, and unrestricted record-disclosure converse)
- **Verification:** `python3 -B -IS -W error verify_all.py` reproduces `verification_output.txt` byte-for-byte; `python3 -O verify_all.py` exits non-zero as designed.

## Summary of Results

1. **Unrestricted record-disclosure converse (Section 1):** If the post-run resource permits the public transcript and one party's classical measurement dialogue to be recoverable with error at most $\eta$, then with initial shared seed size $D \le M$, success probability $p$, and unconditional key-mismatch probability $e$, the distinguishing distance from an independent uniform $M$-ary key resource satisfies $d \ge p(1 - D/M) - e - \eta$.
2. **Constructive finite-use composable security with immediate key release (Sections 2–8):** For two isolated untrusted measurement boxes with arbitrary finite memory and no reset, we construct a cumulative magic-square DIQKD protocol supporting $N$ consecutive key blocks (stopping publicly on first failure) plus arbitrary adaptive classical black-box access between blocks and after termination through a finite interaction tree with $L$ successful leaves. Keys are released immediately and may be used adaptively in later queries with quantum side information. Using an exact one-round tripartite magic-square bound $\delta \ge 1/37$, a 16-block instance ($65{,}536$ rounds/block, 128 bits of arbitrary external interactive traffic) delivers $27{,}152$ secret bits ($25{,}264$ bits with polynomial-time decoding) with distinguishing advantage below $2^{-68}$ and no preshared pads.
3. **Exact single-handover process criterion (Section 9):** For any specified finite classical post-handover interface with quantum side information, a recursive operator-valued tree functional $\chi$ equals the exact distinguishing distance to key replacement and satisfies $`\chi/2 \le d_* \le \chi`$.

## Files

- `proof.md` — Self-contained proofs, exact protocol and simulator specification, parameter budgets, and literature comparison.
- `verify_all.py` — Standalone Python 3 standard-library exact-arithmetic verifier (including 4 expected-rejection negative controls).
- `verification_output.txt` — Verbatim stdout from `python3 -B -IS -W error verify_all.py`.
- `sources.md` — Primary literature links.
- `log.md` — Research and verification log.
- `trace/` — Sanitized run summary.
- `SHA256SUMS` — File integrity checksums.

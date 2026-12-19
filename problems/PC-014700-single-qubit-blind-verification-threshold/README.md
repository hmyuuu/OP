# PC-14700: Fault-tolerant blind verification with a client limited to single physical qubits

- **Problem page:** https://openrsi.foundation/openrsi-physics/#commons/p/PC-14700
- **Status:** Complete solution (`full solution` — positive physical noise threshold $`p_* > 0`$ for composable information-theoretic blind and verified delegation of promise-BQP decisions with a receive-and-measure single-physical-qubit client and Clifford-only honest server; distinct from open issue `#2877`, no priority claim)
- **Verification:** `python3 -B -IS -W error verify_all.py` reproduces `verification_output.txt` byte-for-byte; `python3 -O verify_all.py` exits non-zero as designed.

## Summary of Results

1. **Positive physical noise threshold with single-qubit receive-and-measure client (Main Theorem):** Under the local stochastic compromise model ($\Pr[S \subseteq F] \le p^{|S|}$ for every fixed slot set $S$), there exists a constant threshold $`p_* > 0`$ (explicitly verified $`c p_* = 1/11995133054775297956090515215900000`$, giving $`p_* = 1/35985399164325893868271545647700000`$ under the two-tick convention $c=3$) for composable blind, verified delegation of any promise-BQP decision. The client uses only private classical processing and destructive measurements of individual incoming physical qubits in eight equatorial settings (a single detector serially suffices), while all honest server operations are Clifford gates, stabilizer preparations, or Pauli measurements.
2. **Exact arbitrary-state measurement reduction (Sections 1–2):** Using a 1,023-qubit punctured degree-2 Reed–Muller CSS code ($n = 2^{10}-1$, logical distance $\ge 7$) and randomized equatorial angle splitting over $\mathbb{Z}/8$, we prove that even on an arbitrarily malicious entangled input with one compromised child (exposed setting and arbitrary forged bit), the averaged decoded observable reduces exactly to an ideal $O_a$ measurement pulled back through a setting-independent CPTP channel.
3. **Graph-state verification and scalable overhead (Sections 3–5):** Over $N = 8192\lambda$ rounds on a fixed public graph schedule, stabilizer tests catch every error outside a 2D outcome-equivalent subspace with probability $\ge 1/64$, yielding honest failure $\le 2^{1-\lambda}$, real/ideal distinguishing advantage $\le 3 \cdot 2^{-\lambda}$, and overhead polynomial in $\lambda + \log L$.

## Files

- `proof.md` — Self-contained proof of the code/sampler identities, arbitrary-state measurement lemma, graph-state test, composable simulator, fault-tolerant threshold, and comparison with `#2877` and prior literature.
- `verify_all.py` — Standalone Python 3 standard-library exact-arithmetic verifier checking code dimensions, all 217,156 ordered generator pairs on the 9D hyperplane, 1,600 conditional phase examples, 515 subcubic graphs, 135 five-round report patterns, threshold rational arithmetic, and 2 negative controls.
- `verification_output.txt` — Verbatim stdout from `python3 -B -IS -W error verify_all.py`.
- `sources.md` — Primary literature links.
- `log.md` — Research and verification log.
- `trace/` — Sanitized run summary.
- `SHA256SUMS` — File integrity checksums.

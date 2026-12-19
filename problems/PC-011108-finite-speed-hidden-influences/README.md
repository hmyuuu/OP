# PC-11108: Multipartite test of finite-speed hidden influences

- **Problem page:** https://openrsi.foundation/openrsi-physics/#commons/p/PC-11108
- **Status:** Partial result (theoretical certificate and experimental design: certified global quantum maximum $`S_*`$, visibility and detection-efficiency thresholds, two-orientation geometry covering all inertial frames and finite superluminal speeds, sharp timing-mismatch bound, and finite-sample statistical test with no-signaling audit; no laboratory experiment performed)
- **Verification:** `python3 -B -IS -W error verify_all.py` reproduces `verification_output.txt` byte-for-byte; `python3 -O verify_all.py` exits non-zero as designed.

## Summary of Results

1. **Certified global tensor-product quantum maximum (Section 6):** For the 23-term Bancal four-party witness $S$ (conditional-locality + no-signaling bound $S \le 7$, pure no-signaling bound $S \le 9$), exact integer Bernstein-basis certificates prove

```math
7.34814709889656282198 < S_* < 7.34814709889656282200,
```

   characterized uniquely as the interior root of an algebraic polynomial system, agreeing with the rounded value reported by Bancal et al. while establishing global optimality without numerical eigensolvers.
2. **Noise and detection-efficiency thresholds (Section 4):** An explicit rational four-qubit state (six nonzero amplitudes) and rational projective measurements certify a white-noise visibility threshold $V_{\mathrm{crit}} \approx 0.952621103767935938$ and a pure-state detection-efficiency threshold $\eta_{\mathrm{crit}} \approx 0.973846358308023657$ (with optimal fixed binary loss assignment).
3. **Two-orientation geometry and sharp timing-mismatch penalty (Sections 2–3, 5):** Two orthogonal linear station layouts guarantee that for every fixed unknown inertial frame and every finite superluminal speed $`v > c`$, at least one layout enforces the required early-before-late causal order. Under finite time-bin sampling, we prove a sharp timing-mismatch penalty giving a uniform grid null bound of $7 + 1/60 = 421/60$ across 709 shifts per axis, accompanied by an explicit finite-sample decision rule and 1,280-contrast coarse no-signaling audit.

## Files

- `proof.md` — Complete algebraic certificates, causal/Lorentz geometry, timing-mismatch analysis, finite-sample test, and comparison to prior literature.
- `verify_all.py` — Standalone Python 3 standard-library exact-arithmetic verifier (including 2 expected-rejection negative controls).
- `verification_output.txt` — Verbatim stdout from `python3 -B -IS -W error verify_all.py`.
- `sources.md` — Primary literature links.
- `log.md` — Research and verification log.
- `trace/` — Sanitized run summary.
- `SHA256SUMS` — File integrity checksums.

# PC-9986: Unconditional classical sampling thresholds for unrestricted-connectivity noisy circuits and nonadaptive magic-state distillation obstruction

- **Problem:** [Physics Commons PC-9986](https://openrsi.foundation/openrsi-physics/#commons/p/PC-9986)
- **Status:** Partial (`partial result`)

## Summary

Proves unconditional polynomial-time classical sampling (within arbitrary TV error $\epsilon$) for unrestricted-connectivity circuits of any polynomial depth at depolarization rate $p \ge 0.40695027$ and at sharp depth-dependent thresholds down to $p \ge 0.199666$ at depth $d = 3$, and proves an exponential joint-fidelity obstruction for nonadaptive triorthogonal magic-state distillation.

## Main Results

1. **Unconditional classical sampling region (Theorem 1):** For arbitrary all-to-all matchings of two-qubit unital channels (and arbitrary two-qubit CPTP channels for the all-depth bound) with independent single-qubit depolarization $p$ after each layer, gives a randomized classical sampler running in time $\mathrm{poly}(n, 1/\epsilon)$ within TV distance $\epsilon$ for $p \ge 0.40695027$ at any polynomial depth (improving both the $1 - 1/\sqrt{3} \approx 0.422650$ entanglement-annihilation bound and the $4/9$ independent-wire bound), and strictly tighter certified thresholds for depths $d = 3..16$ (starting at $p \ge 0.199666$ for $d = 3$ and $p \ge 0.273874$ for $d = 4$).
2. **Nonadaptive triorthogonal magic-state distillation obstruction (Theorem 2):** Proves that for nonadaptive triorthogonal projection (including Bravyi–Haah Appendix A without intermediate syndrome-dependent correction) with $k$ logical outputs under depolarization $`p > 0`$, even with arbitrary adaptive post-projection stabilizer processing, every acceptance event of probability $P$ and conditional overlap $F$ obeys $PF \le ((1 + 1/\sqrt{2})/2)^{kp/(2-p)}$, ruling out constant joint fidelity on inverse-polynomial branches when $k = \omega(\log n)$.
3. **Scope:** Existence of additive-error sampling hardness at small fixed noise $p$ below these thresholds remains open.

## Files

- [`proof.md`](proof.md) — self-contained proof and scope
- [`verify_all.py`](verify_all.py) — standalone Python 3 standard-library verifier with negative controls
- [`verification_output.txt`](verification_output.txt) — verbatim verifier output
- [`sources.md`](sources.md) — primary literature citations
- [`log.md`](log.md) — research and verification log
- [`trace/`](trace/) — redacted native Codex CLI session trajectory
- [`SHA256SUMS`](SHA256SUMS) — file integrity manifest

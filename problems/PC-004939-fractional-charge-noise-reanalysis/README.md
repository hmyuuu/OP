# PC-4939: Conditional 2e/3 tunneling-noise reanalysis of 501 paired 2025 QPC traces and near-optimal 33-point driven scan design

- **Problem:** [Physics Commons PC-4939](https://openrsi.foundation/openrsi-physics/#commons/p/PC-4939)
- **Status:** Partial (`partial result`)

## Summary

Reanalyzes all 501 paired microwave-on/off noise measurements from the 2025 15.3 GHz QPC experiment (`doi:10.1038/s41467-025-63308-2`) to establish sharp error-budget-dependent $2e/3$ slope limits, and derives a prospective 33-point single-drive scan achieving 95% power within 1% of the theoretical noise-tolerance ceiling. Experimental detection remains open.

## Main Results

1. **Reanalysis of 501 paired 15.3 GHz traces:** Accounting for reported electronic temperature differences, proves the minimum per-band model error on the four voltage-band averages is $`0.16495 \times 10^{-30}\,\mathrm{A}^2/\mathrm{Hz}`$, yielding sharp conditional $2e/3$ noise-slope upper limits of $15.89\%$ at budget $0.20$ and $36.60\%$ at budget $0.25$ (with the full error-budget curve reported).
2. **Near-optimal 33-point single-drive scan & converse:** For the bare $\delta = 2/3$ theory with temperature/drive calibration uncertainty and arbitrary quadratic background, constructs a 33-point scan resolving amplitude ratio $r = 0.10$ ($\alpha \le 5\%$, power $\ge 95\%$) up to $\sigma/B_1 \le 0.0045179$, paired with a matching converse ceiling at $0.00455885$ (within $1\%$ of optimal).
3. **Scope:** Published data do not independently certify the required error budget; experimental detection remains open.

## Files

- [`proof.md`](proof.md) — self-contained proof and scope
- [`verify_all.py`](verify_all.py) — standalone Python 3 standard-library verifier with negative controls
- [`verification_output.txt`](verification_output.txt) — verbatim verifier output
- [`sources.md`](sources.md) — primary literature citations
- [`log.md`](log.md) — research and verification log
- [`trace/`](trace/) — redacted native Codex CLI session trajectory
- [`SHA256SUMS`](SHA256SUMS) — file integrity manifest

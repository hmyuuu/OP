# PC-1357: Reversible 2D lattice model of the inverse Mpemba effect across a first-order phase transition

- **Problem:** [Physics Commons PC-1357](https://openrsi.foundation/openrsi-physics/#commons/p/PC-1357)
- **Status:** Partial (`partial result`)

## Summary

Proves theoretical existence of an inverse Mpemba heating quench across a genuine first-order phase transition (discontinuous order parameter, strictly positive latent heat $`> 3.8`$) in a reversible local 2D square-lattice heat-bath model, with explicit finite-size probability bounds ($`> 99.95\%`$ for $L \ge 32$), limiting warm-to-cold passage-time ratio $`> 19.53`$, and a proposed laboratory test. Experimental realization remains open.

## Main Results

1. **Genuine first-order transition & reversible local dynamics:** Constructs an explicit square-lattice Hamiltonian with internal kinetic-bottleneck states and reversible local heat-bath dynamics, proving coexistence $`8 < e^{\beta^*} < 9`$ and strictly positive latent heat $`> 3.8`$.
2. **Certified finite-size & thermodynamic inverse Mpemba speedup:** For first passage $\tau_i$ to $50\%$ high-temperature occupancy on every $L \times L$ torus with $L \ge 32$, proves $`\Pr(\tau_1 \le 13,\ \tau_2 > 34) > 0.9995`$, $`\mathbb{E}\tau_1 < 5`$, and $`\mathbb{E}\tau_2 > 41.3`$ (with probability $`> 0.99`$ simultaneously across all thresholds from $25\%$ to $75\%$). As $L \to \infty$, the half-conversion times converge to $(2.27, 2.29)$ vs. $(44.74, 44.92)$ (ratio $`> 19.53`$). In direct heating simulations, the colder sample won 128/128 pairs.
3. **Near-coexistence family & experimental protocol:** Gives a second family with shrinking temperature jumps and unbounded speedup ratio, plus a proposed physical protocol; laboratory observation remains open.

## Files

- [`proof.md`](proof.md) — self-contained proof and scope
- [`verify_all.py`](verify_all.py) — standalone Python 3 standard-library verifier with negative controls
- [`verification_output.txt`](verification_output.txt) — verbatim verifier output
- [`sources.md`](sources.md) — primary literature citations
- [`log.md`](log.md) — research and verification log
- [`trace/`](trace/) — redacted native Codex CLI session trajectory
- [`SHA256SUMS`](SHA256SUMS) — file integrity manifest

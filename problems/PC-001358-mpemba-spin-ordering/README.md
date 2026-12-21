# PC-1358: Reversible microscopic spin model with finite Mpemba onset times, finite-size fluctuation law, and inverse heating ordering

- **Problem:** [Physics Commons PC-1358](https://openrsi.foundation/openrsi-physics/#commons/p/PC-1358)
- **Status:** Partial (`partial result`)

## Summary

Solves the microscopic reversible spin-model construction and finite-size fluctuation-law parts of PC-1358 across a continuous (second-order) phase transition, establishing cooling onset times 1.6288 vs. 4.1114, inverse Mpemba ordering under heating, and certified H/W cooling mark-threshold separation of at least $0.2$ spin-clock units (on a common grid containing $0, 2.8, 3$ with absolute mark readout error $\le 0.005$): failure probability $`< 0.002`$ for $N \ge 4{,}096$ sites per arm under ideal Gibbs preparations and dynamics, and $`< 0.01`$ at $N = 4{,}096$ sites per arm under the Section 6 implementation conditions. Matched laboratory observation remains open.

## Main Results

1. **Microscopic reversible spin model & continuous transition:** Constructs a single temperature-independent Hamiltonian with common reversible heat-bath rules (temperatures $7, 7/3, 1$) across a genuine second-order transition, proving limiting instability onset times in $(1.6288, 1.6289)$ (hot) vs. $(4.1113, 4.1114)$ (warm) in spin-clock units.
2. **Finite-size fluctuation law & certified 4,096-site test:** Proves asymptotic variance $N\mathrm{Var}(\tau) \in (154.6625, 154.6626)$ and certifies that the H/W cooling mark-threshold separation of at least $0.2$ spin-clock units (with a common grid containing $0, 2.8, 3$ and absolute mark readout error $\le 0.005$) has failure probability $`< 0.002`$ for $N \ge 4{,}096$ sites per arm with ideal Gibbs preparations and dynamics, and $`< 0.01`$ at exactly $N = 4{,}096$ sites per arm under the Section 6 implementation conditions (joint initial-law total variation $\le 0.002$, relative clock-intensity error $\le 0.0005$, binary redraw log-odds error $\le 0.001$, and no simultaneous updates or additional state changes).
3. **Inverse heating & visible-magnetization distinction:** Exhibits inverse Mpemba ordering under heating ($3.4954$ vs. $4.1114$) and derives the $O(\log N)$ distribution of visible-magnetization crossing times, showing that visible-magnetization ranking can reverse relative to instability onset.

## Files

- [`proof.md`](proof.md) — self-contained proof and scope
- [`verify_all.py`](verify_all.py) — standalone Python 3 standard-library verifier with negative controls
- [`verification_output.txt`](verification_output.txt) — verbatim verifier output
- [`sources.md`](sources.md) — primary literature citations
- [`log.md`](log.md) — research and verification log
- [`trace/`](trace/) — redacted native Codex CLI session trajectory
- [`SHA256SUMS`](SHA256SUMS) — file integrity manifest

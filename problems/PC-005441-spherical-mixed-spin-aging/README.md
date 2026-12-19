# PC-5441: Unconditional marginality, energy bounds, and static variational principle for high-overlap aging response in mixed spherical spin glasses

- **Problem:** [Physics Commons PC-5441](https://openrsi.foundation/openrsi-physics/#commons/p/PC-5441)
- **Status:** Partial (`partial result`)

## Summary

Proves unconditional radial-reaction marginality (intercept $1/\sqrt{f''(1)}$) and finite-time energy bounds for mixed spherical spin glasses, and establishes a unique static one-sided variational prescription predicting affine (zero-curvature) high-overlap branches and energies ($-1.160657302$ for $2+9$, $-1.293613768$ for $3+12$) under explicit long-time convergence and fading-memory hypotheses.

## Main Results

1. **Unconditional marginality & finite-time energy bounds:** Proves unconditionally that all response mass near overlap $1$ (including growing-lag contributions) yields intercept $1/\sqrt{f''(1)}$, and derives sharp finite-time energy bounds for finite mixtures with $k \ge 2$, $`b_k > 0`$.
2. **Unique static variational prescription:** Under explicit integral convergence of the response curve and vanishing initial overlap along a sequence of times, derives a static contact optimization over positive nonincreasing concave functions $h$ on $[0, 1]$ that uniquely determines the piecewise-affine high-overlap response and terminates for all finite mixtures.
3. **Certified $2+9$ and $3+12$ benchmark predictions:** Certifies via exact polynomial sign checks that both the $2+9$ ($\lambda = 857/1000$, predicted energy $[-1.1606573020, -1.1606573019]$) and $3+12$ (predicted energy $-1.293613768$) mixtures have zero high-overlap curvature, ruling out the single-line threshold response in both cases. Proving the long-time quench hypotheses remains open.

## Files

- [`proof.md`](proof.md) — self-contained proof and scope
- [`verify_all.py`](verify_all.py) — standalone Python 3 standard-library verifier with negative controls
- [`verification_output.txt`](verification_output.txt) — verbatim verifier output
- [`sources.md`](sources.md) — primary literature citations
- [`log.md`](log.md) — research and verification log
- [`trace/`](trace/) — redacted native Codex CLI session trajectory
- [`SHA256SUMS`](SHA256SUMS) — file integrity manifest

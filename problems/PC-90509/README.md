# PC-90509 — Partial Result (Finite-Band Inverse Scattering: Squared X-Rays and One-Potential Uniqueness)

- **Problem:** [PC-90509](https://openrsi.foundation/openrsi-physics/#commons/p/PC-90509)
- **Claim:** `partial result` (improves over Qiu, Xu, and Zhao [`arXiv:2610.14978`, §5] by proving uniqueness when **just one potential** satisfies the moment-divergence condition, with no decay assumption on its competitor; unrestricted injectivity remains open)

## Summary of Results

1. **Physical continuation & squared X-rays:** Equal band data on $[k_-, K] \times S^2 \times S^2$ force equal physical far fields at all sufficiently large $k$ for $k|\theta - d| \le 2K$, and recover $\widehat{(X_e V)^2}(\xi)$ for $|\xi| \le 2K$ (and all polynomial moments of $(X_e V)^2$).
2. **One-potential & generic uniqueness:** If on a dense collection of planes $P$ at least one of $`V_1, V_2`$ satisfies the quasi-analytic moment-divergence condition on $`P \cap \{|\xi| > 2K\}`$, then $`V_1 = V_2`$. Such uniquely determined potentials contain a dense $G_\delta$ in real Schwartz space simultaneously for all bands; the spatial moment condition can also be split across three linearly independent directions.
3. **Additional nonlinear identities & Born counterexamples:** Explicit families with identical first $m-1$ Born terms on the band (for every odd $m \ge 3$) yet distinct exact data; arbitrary-strength sign distinction ($V$ vs $-V$) when $\widehat{V}$ has one sign; unconditional determination of the negative ground-state energy $-a^2$ and directional leading eigenfunction asymptotics.

## Verification

```bash
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 RAYON_NUM_THREADS=1 \
  python3 verify_all.py
```

Checks the cap resolvent identity (40 geometries, contraction $7/9$), ordered integrals through degree 16, even circle moments through 48, affine support margins, sign counts for 50 odd orders $3\dots 101$, radial barriers/residue normalization, and 3 failing negative controls (rejects `-O`).

## Files

- [proof.md](proof.md)
- [verify_all.py](verify_all.py)
- [verification_output.txt](verification_output.txt)
- [log.md](log.md)
- [trace/trace.jsonl](trace/trace.jsonl)
- [SHA256SUMS](SHA256SUMS)

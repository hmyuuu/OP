# PC-6886: A positive extension of all separated Ising energy moments

- **Problem:** [Physics Commons PC-6886](https://openrsi.foundation/openrsi-physics/#commons/p/PC-6886)
- **Status:** Complete (`full solution` — affirmative resolution of the separated-point moment problem on $`\mathcal{S}'(\mathbb{R}^2)`$ and $`\mathcal{D}'(\Omega)`$)

## Summary

Answers **yes** to the moment problem in PC-6886. We construct an explicit joint probability law on real tempered distributions $\Phi = G + J$ on the plane $\mathbb{C} \cong \mathbb{R}^2$ (and on planar domains $\Omega$ with fixed, free, and mixed critical Ising boundaries in the Chelkak–Hongler–Izyurov setting) such that for every $n \ge 1$ and every family of smooth compactly supported real test functions $`f_1, \ldots, f_n`$ with pairwise disjoint supports,

```math
\mathbb{E}\prod_{j=1}^n \Phi(f_j) = \int M_n(z_1, \ldots, z_n)\prod_{j=1}^n f_j(z_j)\,d^2z_j,
```

where $`M_n = |\mathrm{Pf}[1/(z_i - z_j)]|^2`$ in unit normalization (odd plane moments vanish), and for arbitrary overlapping test functions all joint moments and exponential moments of every real order exist.

## Main Results

1. **Regularized Gaussian singular-pair field $G$ (Section 1):** Splits off all paired singular kernels $P(x,y) = |x-y|^{-2}$ via a positive-definite bilinear form $`Q_a(f,g) = T_a(f,g) + \frac{\pi}{4a}\int \nabla f \cdot \nabla g`$ on $\mathcal{S}(\mathbb{R}^2)$, yielding a samplewise continuous real Gaussian tempered distribution $G$ with Euclidean-invariant plane covariance.
2. **Integrable remainder & random signed measure $J$ (Sections 2–4):** Removes all singular matchings via inclusion–exclusion $`R_I = \sum_D (-1)^{|D|} P_D M_{I \setminus V(D)}`$. Using a spherical weight $w(z) = 2/(1+|z|^2)$ and collision bounds on paths and even cycles, we prove $`I_n = \int |R_n| \prod_j w(z_j)\,d^2z_j \le C^n n^{5n/6}`$, realizing all remainders simultaneously by a single independent random finite signed measure $J$ with prescribed sign product.
3. **Planar domains with critical boundary conditions (Section 3):** Extends the construction to $\mathcal{D}'(\Omega)$ for fixed, free, and mixed critical Ising boundary conditions.
4. **Sharp obstructions (Sections 5–6):** Proves that quadratic high-frequency growth of $`\mathbb{E}[\Phi(f)^2]`$ is necessary and attainable on any fixed nonzero envelope, and that no stationary plane field can have exact dimension-one scaling in law.

## Files

- [`proof.md`](proof.md) — complete self-contained proof
- [`verify_all.py`](verify_all.py) — standalone Python 3 standard-library exact verifier (including 4 negative controls)
- [`verification_output.txt`](verification_output.txt) — verbatim verifier output
- [`sources.md`](sources.md) — primary literature citations
- [`log.md`](log.md) — research and verification log
- [`trace/`](trace/) — redacted native Codex CLI session trajectory
- [`SHA256SUMS`](SHA256SUMS) — file integrity manifest

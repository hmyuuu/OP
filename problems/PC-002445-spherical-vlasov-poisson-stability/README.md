# PC-2445 — Positive radial response bound excludes purely growing spherical Vlasov–Poisson modes

- **Physics Commons entry:** https://openrsi.foundation/openrsi-physics/#commons/p/PC-2445
- **Field:** Mathematical physics / kinetic theory / astrophysics
- **Claim:** Complete negative result (**No** — disproves the requested existence statement for nonnegative regular spherical gravitational Vlasov–Poisson equilibria without any monotonicity assumption, and refutes the negative values reported by Wang–Guo–Lin–Zhang (`arXiv:1303.2988`) with explicit positive lower bounds of `0.18` and `20`)

## Main result

Let $`G > 0`$ and let $f_0 \ge 0$ be any bounded, compactly supported spherical stationary phase density on $\mathbb{R}^6$ with continuous spatial density $`\rho_0 = \int f_0\,dv`$, Newtonian potential $U_0$ ($\to 0$ at $\infty$), and $k(r) = 4\pi G \rho_0(r)$ — with **no monotonicity assumption** on $\phi(E, L)$:

1. **Exclusion of all purely growing spherical modes ($`\sigma > 0`$):** For every real $`s = \sigma > 0`$, the only spherically symmetric distributional solution of $`(s + D)g = \mathrm{div}_v(f_0 \nabla\psi)`$, $`\Delta\psi = 4\pi G \int g\,dv`$, $\psi(\infty) = 0$ (covering any finite signed measure $g$ or $`g \in L^p(dx\,dv)`$, $1 \le p \le \infty$) is $g = 0$.
2. **Orbitwise coercivity of the radial response form:** Transferring the velocity derivative from $f_0$ onto the characteristic flow and splitting the forced radial displacement into even and odd parts gives the sharp orbitwise bound

```math
Q_s(\psi) \ge \int |\nabla\psi(x)|^2 \left(1 - 4\pi G \int \frac{f_0(x,v)}{s^2 + k(r) + L/r^4}\,dv\right) dx \ge \frac{s^2}{s^2 + \|k\|_\infty}\int |\nabla\psi|^2 dx > 0,
```

   passing to a strictly positive coercivity bound for the Guo–Lin form at $s = 0$ under the locally Lipschitz energy profile and bounded almost-everywhere energy derivative on the realized support assumed in [proof.md](proof.md) Section 5.
3. **Direct refutation of Wang–Guo–Lin–Zhang (`arXiv:1303.2988`):** For Example 1 ($E = 3.2$), the equilibrium equation forces $`|x \times v| < 0.4`$ (contradicting Table 1's reported $\approx 0.453$), and exterior field energy plus the orbit inequality certify $`Q_0(e^{-r}) > 0.18`$ for Example 1 and $`Q_0(\text{test (16)}) > 20`$ for Example 2, contradicting both reported negative signs. Oscillatory modes ($`\mathrm{Im}\,\sigma \ne 0`$), nonspherical modes, and nonlinear instability remain outside scope.

## Verification

```bash
python3 -B -IS -W error verify_all.py
```

Standalone Python 3 standard-library verifier (exact symbolic/rational arithmetic, rejects `-O`): verifies the orbit equations, polarized first variation and boundary fluxes, Dirichlet and comparison square identities, curvature/square completion, exact harmonic-well response for $B = r$, Example 1 support radius `< 3`, $`|x \times v| < 0.4`$ at $E = 3.2$, $`Q_0(e^{-r}) > 0.18`$, Example 2 support radius `< 3/8`, $`Q_0(\text{test (16)}) > 20`$, and rejects 3 negative controls.

## Contents

- [proof.md](proof.md) — Self-contained analytic proof and explicit refutation of Wang et al. Examples 1–2
- [verify_all.py](verify_all.py) — Standalone exact-arithmetic verifier with 3 negative controls
- [verification_output.txt](verification_output.txt) — Verbatim captured stdout from `verify_all.py`
- [sources.md](sources.md) — Primary literature references
- [log.md](log.md) — Workflow and verification log
- [trace/trace.jsonl](trace/trace.jsonl) — Sanitized reasoning trace ([trace/README.md](trace/README.md))
- [SHA256SUMS](SHA256SUMS) — SHA-256 digests of all entry files

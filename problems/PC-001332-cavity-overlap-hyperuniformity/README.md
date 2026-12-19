# PC-1332 — Cavity-overlap tail law and independence from the hyperuniformity direct-correlation length

- **Physics Commons entry:** https://openrsi.foundation/openrsi-physics/#commons/p/PC-1332
- **Field:** Statistical physics / supercooled liquids / hyperuniformity
- **Claim:** Partial result (proves an exact same-state large-cavity asymptotic relation $`Q_N(R) = \frac{v}{|B_R|}\frac{1}{1+\rho\xi_c^d} + O((\log R)/R^{d+1})`$ for the fixed-count cell-count cavity overlap and a sharp Gibbs-free lower bound $`\liminf_{R\to\infty} \frac{|B_R|Q_N(R)}{v} \ge \frac{1}{1+\rho\xi_c^d}`$, proves conditional local independence of $\xi_c$ and finite-radius PTS lengths on any finite temperature grid, and constructs a rigorous dilute pair-potential counterexample with opposite cooling trends and threshold-dependent trend reversal; the finite-radius scaling law in actual supercooled glass formers remains open)

## Main result

For a homogeneous, isotropic $d$-dimensional point process of density $\rho$ with $`0 < S(0) < 1`$ and hyperuniformity direct-correlation length $`\xi_c = [-\tilde{c}(0)]^{1/d} = ((\rho S(0))^{-1} - \rho^{-1})^{1/d}`$, distinguishing the fixed-cavity-count overlap $Q_N(R)$ (conditioned on exterior configuration plus interior count $N$) from the open-cavity overlap $Q_o(R)$ (exterior only):

1. **Exact large-cavity tail law & Gibbs-free lower bound:** Without any Gibbs assumption, $`\liminf_{R\to\infty} \frac{|B_R| Q_N(R)}{v} \ge S(0) = \frac{1}{1+\rho\xi_c^d}`$ (ruling out pure stretched-exponential ultimate decay for $Q_N$). Under explicit mixing and local count assumptions,

```math
Q_N(R) = \frac{v}{|B_R|} \frac{1}{1 + \rho\,\xi_c^d} + O\!\left(\frac{\log R}{R^{d+1}}\right),
```

   showing that increasing $\xi_c$ at fixed $\rho$ **decreases** the large-radius amplitude of $Q_N(R)$, whereas open-cavity conditioning $Q_o(R)$ need not retain this term.
2. **Conditional independence at finite overlap thresholds:** On any finite temperature grid, under explicit regularity of a homogeneous Gibbs branch under finite-range perturbations, $\xi_c$ and finite-radius PTS lengths $\ell_\epsilon$ can be varied independently with a single Hamiltonian.
3. **Rigorous dilute pair-potential counterexample:** In the dilute regime with pair forces alone, proves independent variation across any finite list of temperatures and radii, exhibits opposite cooling trends for $\xi_c$ and $\ell_\epsilon$, and constructs a pair model where the cooling trend reverses as the overlap threshold $\epsilon$ is lowered.

## Verification

```bash
python3 -B -IS -W error verify_all.py
```

Standalone Python 3 standard-library verifier (exact rational arithmetic, identical output with `-O`): verifies the independent Bernoulli identity ($`n Q_N = S(0) = 1/2, Q_{\mathrm{open}} = 0`$), repulsive Markov chain exact convergence to $S(0) = 1/6$ up to $n = 255$, hard-sphere shell leading derivatives for $d = 1, 2, 3, 4$, separated-product $6 \times 6$ response determinant (`-644405/509607936`), 1D pair-grid $9 \times 9$ full-rank determinant, and rejects 5 negative controls.

## Contents

- [proof.md](proof.md) — Self-contained proof, protocol comparison, and dilute pair-potential counterexample
- [verify_all.py](verify_all.py) — Standalone exact-rational verifier with 5 negative controls
- [verification_output.txt](verification_output.txt) — Verbatim captured stdout from `verify_all.py`
- [sources.md](sources.md) — Primary literature references
- [log.md](log.md) — Workflow and verification log
- [trace/trace.jsonl](trace/trace.jsonl) — Sanitized reasoning trace ([trace/README.md](trace/README.md))
- [SHA256SUMS](SHA256SUMS) — SHA-256 digests of all entry files

# PC-5702 — Rigorous upper bound for the in-field soft-cluster range on long-range regular rings

- **Physics Commons entry:** https://openrsi.foundation/openrsi-physics/#commons/p/PC-5702
- **Field:** Statistical physics / spin glasses
- **Claim:** Partial result (proves $\rho_{\mathrm{lc}} \le 2$ for every finite degree $z$, plus high-field exclusion $h \ge 13/2$ at $z = 6$ for all $`1 < \rho < 3`$, and persistent zero-energy atom separation; exact endpoint and existence of a transition for $`\rho < 2`$ remain open)

## Main result

For simple labelled $z$-regular graphs on $N$ sites around a ring weighted by $`\prod_{ij \in E} d_{ij}^{-\rho}`$ with independent standard Gaussian Ising bonds and uniform field $`h > 0`$ at zero temperature:

1. **Exclusion of $`2 < \rho < 3`$ ($\rho_{\mathrm{lc}} \le 2$):** Fix any $`h_0 > 0`$ and $`\rho > 2`$. For all $h \ge h_0$ and every energy interval $I \subset (0, h_0/2)$, both the zero-energy atom $`a_{ij} = \mu_{ij}(\{0\})`$ and the regular excitation measure satisfy

```math
a_{ij} \le C(1 + r(i,j))^{-\rho}, \qquad \mu_{ij}(I) \le C |I| (1 + r(i,j))^{-\rho},
```

   uniformly in $N$, giving $`\sup_{N, h \ge h_0} \sum_j p_{ij} < \infty`$ with tail $O(R^{1-\rho})$ and ruling out the proposed divergent in-field critical scaling for all $`\rho > 2`$ without assuming Bethe scaling.
2. **Factorial moment bound for the exact degree-constrained ensemble:** Via reflection of the degree generating function, $`\mathbb{P}(F \subseteq E) \le B^{|F|} \prod_{e \in F} w_e`$ uniformly in $N$ for every $`\rho > 1`$.
3. **High-field exclusion at $z = 6$:** For degree $z = 6$, $h \ge 13/2$ excludes criticality throughout the entire range $`1 < \rho < 3`$.
4. **Zero-energy atom & marginal $\rho = 2$ scaling:** Identifies a persistent point mass $a_{ij}$ at zero excitation energy even at $z = 6$ (separating it from the regular density $p_{ij}$) and excludes the fixed-amplitude propagator (77) at $\rho = 2$ under the paper's scaling form.

## Verification

```bash
python3 -B -IS -W error verify_all.py
```

Standalone Python 3 standard-library verifier (exact integer/rational arithmetic, rejects `-O`): verifies the $z=6, h=13/2$ integer Gaussian upper sum (`25 * upper_sum <= 964731614/1000000000 < 1`), exact reflection enumeration for $`(N,z) \in \{(5,2),(6,2),(6,3)\}`$, all 6,561 three-spin energy tables including ties, isolated zero-gap components for $z = 2, \dots, 6$ (up to 65,536 states), and rejects 3 negative controls. The general infinite- $N$ graph and gap bounds are analytical (not Lean-formalized) and require independent expert review.

## Contents

- [proof.md](proof.md) — Self-contained analytic proof and scope discussion
- [verify_all.py](verify_all.py) — Standalone exact-arithmetic verifier with 3 negative controls
- [verification_output.txt](verification_output.txt) — Verbatim captured stdout from `verify_all.py`
- [sources.md](sources.md) — Primary literature and problem statement references
- [log.md](log.md) — Workflow and verification log
- [trace/trace.jsonl](trace/trace.jsonl) — Sanitized reasoning trace ([trace/README.md](trace/README.md))
- [SHA256SUMS](SHA256SUMS) — SHA-256 digests of all entry files

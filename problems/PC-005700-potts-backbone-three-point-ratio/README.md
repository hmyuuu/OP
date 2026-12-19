# PC-5700 — Bridge deletion and backbone–FK three-point structure-constant equality at Q = 1 and Q = 4

- **Physics Commons entry:** https://openrsi.foundation/openrsi-physics/#commons/p/PC-5700
- **Field:** Statistical physics / conformal field theory / random-cluster models
- **Claim:** Partial result (proves bulk large-separation equality $`R_{\mathrm{BB}}(g) = R_{\mathrm{FK}}(g)`$ on the square lattice for the dilute $Q = 1$ ($g = 4/3$) lattice gas throughout the entire retention interval $(1 - e^{-2J_c}, 1]$ and for ordinary critical $\mathrm{FK}_4$ ($g = 1$) using the cited CLE/loop-convergence theorems, identifies exact continuum values $2^{1/4}$ at $g = 1$ and $(1.3767320, 1.3767332)$ at $g = 4/3$ plus $\sqrt{2}$ as $g \to 3/2$, and derives a sufficient criterion for other tricritical dilute models; the full tricritical branch remains open)

## Main result

On the square lattice in the infinite-volume bulk limit with distinct marked points $`v_i / N \to z_i`$, comparing common connectivity $P_{1,I}^X$ (FK cluster) against bridge-deleted connectivity $P_{2,I}^X$ (backbone) via $`\mathcal{R}(P) = P_{123}/(P_{12}P_{13}P_{23})^{1/2}`$:

1. **Asymptotic factorization & equality at $Q = 1$ ($g = 4/3$) and $Q = 4$ ($g = 1$):** Proves that bridge deletion modifies any fixed $m$-point connectivity asymptotically by an independent local multiplier per mark (without requiring a positive lower bound on the multipliers in the scaling limit), so the local factors cancel identically in $\mathcal{R}(P)$, yielding $`\lim \mathcal{R}(P_2^X) = \lim \mathcal{R}(P_1^X)`$:
   - **$Q = 1$ ($g = 4/3$):** Zero-field critical Ising plus spins with independent bond retention $`1 - e^{-2J_c} < p \le 1`$ (including the actual dilute $Q = 1$ lattice gas of Li–Deng–Jacobsen–Salas Eq. (8)), giving a common constant strictly in `(1.3767320, 1.3767332)`.
   - **$Q = 4$ ($g = 1$):** Ordinary critical square-lattice $\mathrm{FK}_4$ ($p = 2/3$, using `arXiv:2610.08507` Theorem 1.2 as input), giving $2^{1/4} \in (1.1892066, 1.1892076)$.
2. **Continuum CLE carpet identification & tricritical criterion:** Identifies the limiting constants via imaginary DOZZ / natural CLE carpet measures (including $\to \sqrt{2}$ as $Q \to 0^+, g \to 3/2$) and gives a sufficient scaling-limit criterion for other dilute tricritical models.

## Verification

```bash
python3 -B -IS -W error verify_all.py
```

Standalone Python 3 standard-library verifier (exact integer/rational arithmetic, rejects `-O`): exhaustively verifies all 512 site occupations, 4,096 $3 \times 3$ bond sets, and 19,716 bridge contours for dilute $Q = 1$ and $\mathrm{FK}_4$, 4,096 circuit configurations, 315,524 subtree triples on 120 rooted trees, exact Laurent factorization for every $g$, certified rational enclosures at $g = 1, 4/3, 3/2$, and rejects 4 negative controls (including exact finite-size equality on the $3 \times 3$ grid). The scaling-limit and CLE proofs are analytical (not Lean-formalized) and require independent expert review.

## Contents

- [proof.md](proof.md) — Self-contained analytic proof and CLE identification
- [verify_all.py](verify_all.py) — Standalone exact-arithmetic verifier with 4 negative controls
- [verification_output.txt](verification_output.txt) — Verbatim captured stdout from `verify_all.py`
- [sources.md](sources.md) — Primary literature references
- [log.md](log.md) — Workflow and verification log
- [trace/trace.jsonl](trace/trace.jsonl) — Sanitized reasoning trace ([trace/README.md](trace/README.md))
- [SHA256SUMS](SHA256SUMS) — SHA-256 digests of all entry files

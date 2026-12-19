# PC-11799 — Operator-norm propagation in one-dimensional Haar random circuits

- **Physics Commons entry:** https://openrsi.foundation/openrsi-physics/#commons/p/PC-11799
- **Field:** Quantum information / many-body dynamics
- **Claim:** Partial result (proves a strictly subluminal operator-norm front bound $`v_* < 1`$ for every $q \ge 2$ with certified qubit bound $`v_* < 19979/20000 = 0.99895`$, strict typical exponential decay-rate separation $`\ell_2 < \ell_\infty < 0`$ near the geometric edge and across all normalized Schatten norms $`2 \le a < a' \le \infty`$, and almost-sure Gaussian Hilbert–Schmidt front convergence for individual circuits; whether the operator-norm order-one front strictly exceeds $v_B$ remains open)

## Main result

For a 1D chain of $q$-dimensional sites ($q \ge 2$) evolved by alternating brickwork layers of independent Haar-random two-site unitaries $U(t)$ (infinite-chain limit first), comparing $`N_\infty(x,t) = \|[U(t)^\dagger W U(t), V_x]\|_{\mathrm{op}}`$ and $N_2(x,t) = \tau(K^\dagger K)^{1/2}$:

1. **Strictly subluminal operator-norm upper cone:** For every fixed $q \ge 2$, there exist $`\lambda > 0`$ and $`v_B < v_* < 1`$ with $`\mathbb{E} N_\infty(x,t) \le C_q e^{-\lambda(|x| - v_* t)}`$ (giving almost-sure exponential decay for $`|x|/t \ge v_* + \epsilon`$). For qubits ($q=2$), exact rational arithmetic certifies $`v_* < 19979/20000 = 0.99895`$.
2. **Strict edge-rate separation across Schatten norms:** Deterministic constants $`-\infty < \ell_2 < \ell_\infty < 0`$ ($`\ell_2 < \frac{1}{2}\log p`$) govern $`t^{-1}\log N_a(x,t) \to \ell_a`$ almost surely along every reachable sequence with $|x|/t \to 1$, with $`\ell_{a'} - \ell_a \ge c_q(1/a - 1/a') > 0`$ for all $`2 \le a < a' \le \infty`$. On a strip $|x| \ge (1-\delta_q)t$ of fixed subluminal rays, $`N_\infty/N_2 \ge e^{c_q t}`$ while $`N_\infty \le e^{-c_q t}`$.
3. **Typical diffusive Hilbert–Schmidt front & near-front decay:** Almost surely for individual circuits, $`\sup_x |N_2(x,t)^2 - 2wz\,\Phi((v_B t - |x|)/(\sigma\sqrt{t}))| \to 0`$, giving an order-one operator-norm lower bound throughout the butterfly front, together with the leading decay constant $\frac{t}{h^2}\log N_2(x,t) \to -\frac{1}{4\sigma^2}$ in probability for $h = |x| - v_B t$ with $h/\sqrt{t} \to \infty$, $h/t \to 0$.
4. **Moment-order transition:** Every normalized Schatten norm of order $a(t) = o(t)$ decays above $v_B$, whereas orders $\Theta(t)$ track $N_\infty$ within a constant factor.

## Verification

```bash
python3 -B -IS -W error verify_all.py
```

Standalone Python 3 standard-library verifier (exact rational arithmetic, rejects `-O`): certifies $1 - F(1/20) \ge 0.0015785528$ and $`v_* < 19979/20000 = 0.99895`$ for qubits, endpoint walk and interior Bernoulli law for $`q \in \{2,3,5\}`$ through depth 6, local traceless sandwich factor $-1/(q^2-1)$ for $q = 2 \dots 7$, Eq. (13) across all 256 one-qubit label tuples, block witness row supports for $q = 2 \dots 10$, exact buffer ranks $q^2 - 1$ for $q = 2 \dots 6$, and rejects 2 negative controls. The general asymptotic proofs are analytical and require independent expert review.

## Contents

- [proof.md](proof.md) — Self-contained analytic proof and scope discussion
- [verify_all.py](verify_all.py) — Standalone exact-arithmetic verifier with 2 negative controls
- [verification_output.txt](verification_output.txt) — Verbatim captured stdout from `verify_all.py`
- [sources.md](sources.md) — Primary literature and problem statement references
- [log.md](log.md) — Workflow and verification log
- [SHA256SUMS](SHA256SUMS) — SHA-256 digests of all entry files

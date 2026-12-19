# PC-5030 — Conditional nonlinear bulk–edge theorem, Kerr QWZ obstruction, and bulk-indistinguishable boundary flows

- **Physics Commons entry:** https://openrsi.foundation/openrsi-physics/#commons/p/PC-5030
- **Field:** Condensed matter physics / nonlinear topological photonics
- **Claim:** Partial result (proves a conditional self-consistent nonlinear bulk–edge degree theorem at arbitrary coupling under bulk exclusion, derives the exact correction relating ordinary signed flow to degree, constructs canonical Hamiltonian pairs with identical homogeneous plane-wave data in neighborhoods of all homogeneous states yet boundary flows `0` vs. `2n`, and proves sharp obstructions, triple crossings, and bulk-soliton coexistence in the Kerr QWZ model; general classification without the compactness/bulk-exclusion hypothesis remains open)

## Main result

1. **Conditional self-consistent bulk–edge theorem at arbitrary coupling (Theorem 1):** Under a real-space **bulk exclusion** criterion (no nonzero full-line $\ell^2$ stationary state of squared norm $\le P$ in the gap interval $J$), normalized half-line edge solutions at fixed transverse power $P$ are compact and exponentially decaying, with homotopy-invariant oriented degree $D = -C(\mathbf{1}_{(-\infty,E)}(L))$ equal to the **zero-amplitude** linear bulk Chern count. Derives the exact ordinary-flow correction $`\mathrm{SF}_{\mathrm{ord}} = -C_{\mathrm{vac}} + 2\sum_{\epsilon_i=-1}\mathrm{sgn}\,E_i'(k)`$.
2. **Sharp counterexamples to any Bloch-only rule:** Constructs canonical Hamiltonian pairs agreeing in neighborhoods of **all** homogeneous plane-wave states (same $`C_{\mathrm{NL}} = -1, C_{\mathrm{vac}} = 0`$, no low-power bulk solutions in the test window) whose ordinary signed boundary flows are `0` and `2n` for any prescribed integer $n$.
3. **Kerr Qi–Wu–Zhang model at fixed transverse power $P = w$:**
   - **Empty gap despite $C_{\mathrm{NL}} = -1$:** At $(u, P) = (-5, 7/2)$, every unmodified open strip width excludes $`|E| < 3/8`$.
   - **Robust crossing despite $C_{\mathrm{NL}} = 0$:** At $(u, P) = (5/4, 1)$, a left edge branch crosses the full Bloch gap downward.
   - **Triple crossing (`SF_ord = -3`, degree `-1`) at $C_{\mathrm{NL}} = +1$:** At $(u, P) = (1/50, 6/5)$, exactly three simple downward crossings at $E = 0$ (certified across 18 boxes).
   - **Coexistence with a transverse bulk soliton:** At $(u, P) = (-17/10, 171/50)$, an upward edge bridge coexists with a transverse bulk soliton at $E = 0$.

## Verification

```bash
python3 -B -IS -W error verify_all.py
```

Standalone Python 3 standard-library verifier (exact integer/rational arithmetic, rejects `-O`): verifies the Kerr QWZ empty-gap exclusion, strip bridges, 18-box partition and strict margins for the 3-root crossing (`SF_ord = -3, D = -1`), Kerr bulk-soliton coexistence, Hamiltonian pair isolation/Schur margins (`flow = 2n vs 0`), and rejects 3 negative controls.

## Contents

- [proof.md](proof.md) — Self-contained proof of Theorem 1, Kerr QWZ analysis, and Hamiltonian counterexamples
- [verify_all.py](verify_all.py) — Standalone exact-arithmetic verifier with 3 negative controls
- [verification_output.txt](verification_output.txt) — Verbatim captured stdout from `verify_all.py`
- [sources.md](sources.md) — Primary literature references
- [log.md](log.md) — Workflow and verification log
- [trace/trace.jsonl](trace/trace.jsonl) — Sanitized reasoning trace ([trace/README.md](trace/README.md))
- [SHA256SUMS](SHA256SUMS) — SHA-256 digests of all entry files

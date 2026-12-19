# PC-1466 — Local monopole fluctuations in projected kagome Dirac spin-liquid wave functions

- **Physics Commons entry:** https://openrsi.foundation/openrsi-physics/#commons/p/PC-1466
- **Field:** Condensed matter physics / quantum spin liquids
- **Claim:** Complete solution (**Yes** — constructs projected trial states with localized monopole–antimonopole flux-quantum pairs on 48-, 108-, and 192-site periodic kagome tori and proves rigorously that coherent mixing with a single finite-duration localized pair strictly lowers the projected Dirac spin-liquid energy, corroborated by exact 12- and 18-site spin sums and 24-chain 48-site VMC for the fully relaxed static pair)

## Main result

For the spin- $1/2$ nearest-neighbor kagome Heisenberg antiferromagnet $`H = \sum_e \mathbf{S}_i \cdot \mathbf{S}_j`$ ($J = 1$) on periodic $N = 3wh$ tori, starting from the Gutzwiller-projected $(0, \pi)$ Dirac spin-liquid state $D = P\Phi$:

1. **Rigorous energy lowering on 48-, 108-, and 192-site tori:** Switching on a localized opposite-charge flux-quantum pair (only six directed hopping phases modified around two antipodal hexagons, compact relative fluxes $(-1, +1)$ in flux units, zero net flux change) for finite auxiliary imaginary time $`t > 0`$ produces a projected Slater determinant $`M_p(t) = P e^{-t(K(h_p)-\epsilon_0)}\Phi`$ whose coherent real linear combination $\Psi = D + \lambda M_p(t)$ strictly lowers the total energy below $\langle D|H|D\rangle / \langle D|D\rangle$ on $N = 48, 108, 192$ (certified with integer error bounds, no floating-point or sampling dependence). Repeated local switches generate the full spin-singlet subspace.
2. **Fully relaxed static monopole–antimonopole pair:**
   - **Exact complete spin sums ($N = 12$ (924 configs) & $N = 18$ (48,620 configs)):** The isolated static pair costs energy (`+0.187046 J` at $N=12$, `+0.560504 J` at $N=18$), whereas coherent two-state mixing strictly lowers the energy (`-0.000129 J` at $N=12$, `-0.0000167 J` at $N=18$, certified to `1e-10`).
   - **48-site variational Monte Carlo (24 independent chains, determinant check `< 1.02e-10`):** The static pair alone costs `0.53835(238) J`, while mixing with $D$ lowers the total energy by `0.000638(85) J` at the preselected coefficient (`0.000649(98) J` Ritz optimum), with both halves of the run showing a gain.
3. **Explicit scope:** Establishes strict variational improvement on large periodic clusters ($N = 48, 108, 192$); makes no claim of thermodynamic-limit gain per site or monopole proliferation.

## Verification

```bash
python3 -B -IS -W error verify_all.py
```

Standalone Python 3 standard-library verifier (rejects `-O`): certifies the geometry, localized flux cores, signed translations, Fourier functional, exact 12- and 18-site spin sums (`<= 1e-10`), integer-bounded local energy differences and nonzero amplitudes on $N = 48, 108, 192$ (certifying strict gain $`> 10^{-18} J`$, $`> 10^{-34} J`$, $`> 10^{-58} J`$ in the pulse span), 24-chain 48-site static VMC, and rejects a negative control (missing phase on the six directed links).

## Contents

- [proof.md](proof.md) — Self-contained proof, flux conventions, exact small-cluster sums, and 48-site VMC details
- [verify_all.py](verify_all.py) — Standalone verifier with negative control
- [verification_output.txt](verification_output.txt) — Verbatim captured stdout from `verify_all.py`
- [sources.md](sources.md) — Primary literature references
- [log.md](log.md) — Workflow and verification log
- [trace/trace.jsonl](trace/trace.jsonl) — Sanitized reasoning trace ([trace/README.md](trace/README.md))
- [SHA256SUMS](SHA256SUMS) — SHA-256 digests of all entry files

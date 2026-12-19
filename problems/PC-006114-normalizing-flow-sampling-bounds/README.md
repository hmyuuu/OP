# PC-6114 — A displacement obstruction to sampling a supercooled liquid

- **Physics Commons entry:** https://openrsi.foundation/openrsi-physics/#commons/p/PC-6114
- **Field:** Statistical physics / computational physics / normalizing flows
- **Claim:** Partial result (proves exponential loss of global sampling overlap for three restricted hot-to-cold flow classes, derives separate energy and specific-heat sampling cost lower bounds, and constructs an explicit zero-population-ESS failure example at $`N \in \{43, 172, 344\}`$; the unrestricted speedup question remains open)

## Main result

For a 2D polydisperse canonical continuum liquid on a square torus ($V = N/\rho$, short-range $r^{-12}$ repulsive core with optional bounded attractive well, e.g. the ternary Kob–Andersen 2D benchmark at $T_0 = 0.359 \to T = 0.205$):

1. **Exponential overlap loss across three flow classes:** Proves an explicit output event $A_N$ with $`P(A_N^c), Q(A_N) \le e^{-\lambda_N}`$ for:
   - Class 1 (globally coordinated displacement cap $D$): $`\lambda_N = c N \exp[-C(1+D)^2]`$ (requiring at least $D = \Omega(\sqrt{\log N})$ for polynomial overlap);
   - Class 2 (fixed number of local synchronous stages with polynomial move/state bounds);
   - Class 3 (fixed explicit pair-force stages with exponentially decaying Lipschitz kernels, covering bounded-parameter Runge–Kutta Gaussian pair flows as in Köhler–Klein–Noé).
   Thus the best possible population effective sample fraction is $`\exp[-\Theta(N)]`$ under uniform parameter bounds.
2. **Separate observable cost lower bounds:** Derives exponential sampling cost lower bounds separately for equilibrium energy and specific heat (high-precision asymptotic regime for self-normalized importance sampling; finite-sample regime for stationary independence Metropolis–Hastings).
3. **Explicit finite- $N$ failure witness:** Constructs an invertible three-species local flow with exact Jacobian `17125/16384` and shift `9/256` at $`N \in \{43, 172, 344\}`$ having zero population effective sample fraction due to repulsive-core collisions.

## Verification

```bash
python3 -B -IS -W error verify_all.py
```

Standalone Python 3 standard-library verifier (exact rational arithmetic, rejects `-O`): verifies the KA2D pair parameters, temperature gap at $T_0 = 0.359, T = 0.205$, packing inequalities ($k = 2 \dots 10000$), central binomial bounds ($m = 1 \dots 200$), local map Jacobian/eigenvalue bounds, explicit collision witnesses at $N = 43, 172, 344$, 729 three-state law-pair balance checks, 5,460 exact stationary Metropolis paths, and rejects 3 negative controls (swapped temperatures, zero displacement, inverted Metropolis ratio). No trained neural network or MD wall-clock timing is run; the unrestricted flow question remains open.

## Contents

- [proof.md](proof.md) — Self-contained analytic proof and scope discussion
- [verify_all.py](verify_all.py) — Standalone exact-arithmetic verifier with 3 negative controls
- [verification_output.txt](verification_output.txt) — Verbatim captured stdout from `verify_all.py`
- [sources.md](sources.md) — Primary literature and benchmark references
- [log.md](log.md) — Workflow and verification log
- [SHA256SUMS](SHA256SUMS) — SHA-256 digests of all entry files

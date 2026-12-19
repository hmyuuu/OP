# PC-7672 — Exact finite-spin Fano-factor correction to levitated-ferromagnet torque shot noise

- **Physics Commons entry:** https://openrsi.foundation/openrsi-physics/#commons/p/PC-7672
- **Field:** Quantum physics / levitated optomechanics / magnetism
- **Claim:** Partial result (proves the exact calibrated zero-frequency ratio $q_{\mathrm{dc}} = q F$ where $F$ is the event-count Fano factor, establishes exponential suppression $`|F - 1| < 2 \times 10^{-45}`$ for $2S \ge 32$ in the resonant bifurcation regime without assuming Poisson statistics, plus finite-window and nonzero-frequency bounds and an exact endpoint impulse estimator; experimental confirmation and transfer exclusivity remain open)

## Main result

For an optically levitated single-domain ferromagnetic sphere in a dilute gas under circularly polarized microwave FMR drive (`Sato–Oue–Matsuo–Kato`, Phys. Rev. B 108, 094428):

1. **Exact count-correlation identity:** After subtracting gas noise $G(\nu)$ and dividing out the driven mechanical response $|\chi(\nu)|^2$ and mean torque $\beta v$, the calibrated zero-frequency ratio is $q_{\mathrm{dc}} = q F$, where $`F = \lim_{T\to\infty} \mathrm{Var}(N_T)/\mathbb{E}[N_T]`$ is the relaxation-event Fano factor. Even a single $S_-$ channel has $F \ne 1$ at finite spin (and at fixed finite $S$, exact equality $q_{\mathrm{dc}} = q$ holds at only finitely many speeds on the resonant scan).
2. **Exponential suppression near the mechanical bifurcation:** Derives an exact finite-spin dual formula for $F$ (verified against direct primal spin dynamics on 33 exact rational cases) and proves exponential suppression of $|F - 1|$ below the collective spin threshold. On the stable side of the resonant fold ($0.49 \le u \le 0.51$, $2S \ge 32$):
   - Zero-frequency limit: $`|F - 1| < 2 \times 10^{-45}`$ (contrasting with the preprint's approximate correlation term of $\approx -2.65\%$),
   - Integrated torque on any rectangular time window (via exact endpoint impulse estimator $`U_T = I[x(T)-x(0)] + \epsilon\int_0^T x(t)\,dt`$): $`< 10^{-19}`$,
   - Spectrum at any frequency within the measurement model: $`< 3 \times 10^{-12}`$.
3. **Angular-momentum transfer scope:** Under exclusive axial transfer ($`[\hbar S_z + L_z, S_- \otimes R] = 0`$), $q = \hbar$ and $q_{\mathrm{dc}}/\hbar$ is exponentially close to `1`; experimental measurement and exclusivity in a real particle remain open.

## Verification

```bash
python3 -B -IS -W error verify_all.py
```

Standalone Python 3 standard-library verifier (exact rational arithmetic, rejects `-O`): verifies primal-vs-dual agreement on 33 spin/drive pairs, weak-drive expansion (`-3` within `1/50000`), fold and stable-side bounds for $2S \ge 32$, preprint Eq. (57)/(54) comparison (`-0.02646` to `-0.02645`), synthetic calibration recovery, and rejects 3 negative controls (single lowering implies Poisson; bare gas drag response; doubled-spectrum factor-of-2 error).

## Contents

- [proof.md](proof.md) — Self-contained derivation, finite-spin Fano-factor bounds, and calibration estimator
- [verify_all.py](verify_all.py) — Standalone exact-rational verifier with 3 negative controls
- [verification_output.txt](verification_output.txt) — Verbatim captured stdout from `verify_all.py`
- [sources.md](sources.md) — Primary literature references
- [log.md](log.md) — Workflow and verification log
- [trace/trace.jsonl](trace/trace.jsonl) — Sanitized reasoning trace ([trace/README.md](trace/README.md))
- [SHA256SUMS](SHA256SUMS) — SHA-256 digests of all entry files

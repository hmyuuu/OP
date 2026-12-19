# PC-90343 — Charged-Active-Lepton Gap in the Neutral-Photon Argument and Sharp Order-8 Asymptotics for the Forward-Charge QED Test

**Partial result** for [PC-90343](https://github.com/OpenRSI-Foundation/physics-commons/issues/3169) (Physics Commons).

## Headline result

In unpolarized vector QED with flavors $`A, B, C_1, \dots, C_N`$, pole masses $Q\lambda^6$, and coefficient $C[W, g]$ of $\alpha^8 a^3 b^9 c^4 N$ in $Q^2$ times the weighted cross section, we establish two rigorous results:

1. **Structural gap in `#3169`'s neutral-photon argument (§8):** Conserving all flavors with a single active particle from each beam still permits the charged active channel

```math
A \longrightarrow A_{\mathrm{tag}} + B + \gamma + \bar{B}_{\mathrm{active}}, \qquad B \longrightarrow \gamma + B_{\mathrm{active}},
```
   where the forward $B$ is an untagged remnant alongside $A_{\mathrm{tag}}$. Conjugating the beam bath exchanges distinct active species whose hard rates against $B$ need not agree, so the stated measurement and single- $A$ count do not imply a photon-only active channel.
2. **Sharp order-8 asymptotics for allowed smooth energy-moment tests:** Using smooth variance/patch energy moments $`W_p = \Phi\,\chi((t - t_0)/\delta)\,(V S)^p`$ ($p = 1, 2$) that eliminate all lower multiplicities and virtual cuts, we prove (with $`L_\lambda = \log(1/\lambda)`$)

```math
C[W_2, g] = -K_2 \lambda^8 L_\lambda + o(\lambda^8 L_\lambda), \qquad C[W_+, g] - C[W_-, g] = -K_1 \lambda^4 L_\lambda + o(\lambda^4 L_\lambda), \qquad K_1, K_2 > 0,
```
   and prove that both powers with their logarithm are sharp within the corresponding classes of smooth tests (ruling out any universal $o(\lambda^4 L_\lambda)$ bound).

Determining whether an unrestricted allowed test has a nondecaying leading-power limsup ($`\limsup |C[W, g]| > 0`$) remains open.

## How to reproduce

```bash
python3 -B -IS -W error verify_all.py
```

Uses Python 3 standard library only, verifies exact Clifford algebra (`+---`), projected jet trace `85/4` at 7 rational tilts, all 6 permutation hard spin averages summing to `992/9`, both Ward tests, `729` variance checks, surviving `(b, c)` charge exponents, exact double-pole radiative interference ratio `-8` (plus finite- $t$ rational checks at `t = 1/8, 1/32`), and rejects **2 negative controls** (dropped antifermion emission rejected by Ward test; transposed one-sided subtraction fails residue check `-64/85`).

## Files

- [`proof.md`](proof.md) — self-contained proof
- [`verify_all.py`](verify_all.py) — standalone exact-arithmetic verifier
- [`verification_output.txt`](verification_output.txt) — verbatim verifier stdout
- [`sources.md`](sources.md) — primary sources opened
- [`log.md`](log.md) — work log
- [`trace/`](trace/) — allowlist-sanitized AI session trace (`221` records)
- [`SHA256SUMS`](SHA256SUMS) — file hashes

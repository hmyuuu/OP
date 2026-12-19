# PC-90210 — Unaveraged Euler-Scale Limit, Certified Propagation Speed Bound ($`v < 1.79265851`$), and Ballistic Second-Moment Bound ($`< 69/250`$) for the Tilted-Field Ising Chain

**Partial result** for [PC-90210](https://github.com/OpenRSI-Foundation/physics-commons/issues/2183) (Physics Commons).

## Headline result

Whether the fixed chaotic tilted-field Ising chain exhibits a rigorous Gaussian energy-diffusion limit with strictly positive diffusivity $`D > 0`$ remains open. We prove three exact, independently certified partial results:

1. **Unaveraged Euler-scale limit & finite-matrix diffusion criterion:** Establishes an ordinary (non-time-averaged) limit on the ballistic scale $q \sim 1/t$ in the Pauli-word representation, and reduces Gaussian energy diffusion (and the value of $D$) to an explicit finite-matrix commutator-approximation error curve with controlled Pauli-word truncation error on diffusive timescales $t \sim q^{-2}$.
2. **Certified propagation speed bound ($`v < 1.79265851`$):** Improves the direct propagation speed bound from $2$ to $`v < 1.79265851`$ sites per unit time via an exact $63 \times 63$ integer-checked leading-minor certificate on three-letter Pauli-word prefixes (`234` prefix relations verified against direct evolution at 4 phases; relaxation optimum lies in `(1.79265847, 1.79265851)`).
3. **Ballistic second-moment bound ($`< 69/250 = 0.276`$):** Reduces the normalized ballistic second-moment coefficient from the direct bound ($\approx 1.038$) to $`< 69/250 = 0.276`$ via an exact 10-site Pauli-word current residual rebuilt through length 11 (`5211588990650903451149650119441871 / 18890601250000000000000000000000000 < 69/250`).

## How to reproduce

```bash
python3 -B -IS -W error verify_all.py
```

Uses Python 3 standard library only, refuses `-O`, verifies Pauli multiplication through length 5, `234` prefix relations, the `63 x 63` speed certificate (`v < 1.79265851`), the exact 10-site ballistic residual (`< 69/250`), and rejects the negative control (`v = 1.79` fails at pivot `42`). Single-threaded runtime is about `104 s`.

## Files

- [`proof.md`](proof.md) — self-contained proof
- [`verify_all.py`](verify_all.py) — standalone exact-arithmetic verifier
- [`verification_output.txt`](verification_output.txt) — verbatim verifier stdout
- [`sources.md`](sources.md) — primary sources opened
- [`log.md`](log.md) — work log
- [`trace/`](trace/) — allowlist-sanitized AI session trace (`173` records)
- [`SHA256SUMS`](SHA256SUMS) — file hashes

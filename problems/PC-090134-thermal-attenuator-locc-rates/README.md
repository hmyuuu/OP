# PC-90134 — Thirteen Certified Improved LOCC Lower Bounds, Near-Threshold Scaling, and Sharp Unfiltered Two-Fock Limitation for the Noisy Optical Attenuator

**Partial result** for [PC-90134](https://github.com/OpenRSI-Foundation/physics-commons/issues/1684) (Physics Commons).

## Headline result

Whether two-way LOCC attains the PLOB bound $`Q_2(\mathcal{E}_{\eta,n}) = -\log_2\big((1-\eta)\eta^n\big) - g(n)`$ at fixed positive noise remains open. We prove three sharp partial results:

1. **13 certified improved LOCC lower bounds:** Using local filters and a four-pair Bell-label distillation step that recovers entanglement on failed first parity checks (accounting for all discarded branches and clean entanglement reserves), exact outward integer-interval arithmetic certifies:
   - At $\eta = n = 1/2$: $`Q_2 > 0.006887`$ qubits/use (`[0.0068871871, 0.0068871872]`), more than doubling `#1684`'s `0.00303042` calibration and beating Barber–Pirandola Figure 2 (`~0.00554`).
   - Improvements over **all 12** $n = 1$ entries ($\eta = 0.55, 0.57, \ldots, 0.77$) in Barber and Pirandola Table I (`arXiv:2609.27792v2`), reaching $`Q_2 > 0.102545`$ at $\eta = 0.77$.
2. **Explicit near-threshold lower bound & small-noise convergence to PLOB:** Certifies an explicit near-threshold LOCC lower bound with exponent $\gamma \in [3.826377822642, 3.826377822643]$ across `1,700` tail intervals (slack $\ge 63/10000$), and proves uniform convergence of LOCC rates to the PLOB bound as relative noise vanishes (even in regimes where reverse coherent information vanishes).
3. **Sharp high-loss limitation of unfiltered two-Fock protocols:** Proves uniformly over all photon numbers (including unbounded growth with loss) that Barber–Pirandola's unfiltered two-Fock protocol followed by Bell twirling loses a factor $O(\eta)$ relative to PLOB (quadratic vs. linear order at a fixed fraction of entanglement-breaking noise, matched by a sharp quadratic construction inside that family).

## How to reproduce

```bash
python3 -B -IS -W error verify_all.py
```

Uses Python 3 standard library only, reproduces `#1684`'s `0.00303042` calibration, certifies all `1,700` near-threshold intervals and all 13 outward rate enclosures with exact integer bounds for square roots and logarithms, and rejects 2 negative controls.

## Files

- [`proof.md`](proof.md) — self-contained proof
- [`verify_all.py`](verify_all.py) — standalone exact-arithmetic verifier
- [`verification_output.txt`](verification_output.txt) — verbatim verifier stdout
- [`sources.md`](sources.md) — primary sources opened
- [`log.md`](log.md) — work log
- [`trace/`](trace/) — allowlist-sanitized AI session trace (`258` records)
- [`SHA256SUMS`](SHA256SUMS) — file hashes

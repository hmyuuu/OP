# PC-90151 — Phase-Concentration Decomposition, Two-Bath Entropy Ceiling ($`C_* < B_L`$), and One-Window Error Bounds for the Ball–Piston Chain

**Partial result** for [PC-90151](https://github.com/OpenRSI-Foundation/physics-commons/issues/1695) (Physics Commons).

## Headline result

For the even- $n \ge 4$ mechanical ball–piston chain with endpoint heat baths at temperatures $`T_L > T_R > 0`$ and collision depth $`\epsilon > 0`$, whether the long-time and rare-collision limits commute ($`\lim_{\epsilon \to 0} \lim_{S \to \infty} A_\epsilon(S) = J_n`$) remains open. We prove four rigorous results valid along arbitrary sequences of depths and times without assuming energy tightness or invariant-measure ergodicity:

1. **Single-mass phase-concentration decomposition (vanishing depth):** For any sequence $S_i \to \infty$, $\epsilon_i \to 0$, and subsequential current limits $`j_*, k_*`$, defining the exceptional mass $`p = \lim_{K \to \infty} \lim_i \eta_i\{f_i > K\}`$ concentrating on sets of vanishing thermal volume,

```math
(1 - p) J_n \le k_* \le j_* \le (1 - p) J_n + p C_*, \qquad 0 < J_n < C_* < B_L,
```
   where $`C_*`$ is a scalar two-bath relative-entropy ceiling ($`F_L(q) + F_R(q) \le \delta q`$) that strictly improves the proposal's finite-time upper bound ($B_L$) in the long-time regime (with $`j \le C_* + O(S^{-1})`$ uniformly in depth).
2. **Fixed-depth invariant-measure characterization:** At fixed small depth $`\epsilon > 0`$, $`p = \mu_0(C_\epsilon^c)`$ where $C_\epsilon$ is the maximal support modulo volume of absolutely continuous invariant probabilities, and $`I_\epsilon \le k_* \le j_* \le I_\epsilon + p C_*`$. In particular, existence of an invariant probability equivalent to phase volume suffices for the inner limit without moment, ergodicity, or mixing-rate assumptions.
3. **Near-equilibrium expansion and tail/storage bound:** Evaluates $`C_*`$ through second order near equal temperatures ($`\delta = \beta_R - \beta_L \to 0`$) and bounds the sum of missing endpoint moments and energy storage by $O(p \delta^2)$.
4. **Quantitative one-window error bound:** Derives an explicit estimate of $`|A_\epsilon(S) - J_n|`$ from bounded one-window tests without assuming tightness of the mechanical states.

## How to reproduce

```bash
python3 -B -IS -W error verify_all.py
```

Uses Python 3 standard library only, verifies exact rational checks and a series enclosure for $\ln 2$ across cutoff inequalities (`6,300` pairs), reversed-edge identities (`343` pairs), simultaneous defects & storage (`140` feasible cases), two-sweep Jacobians for even $n = 4, \dots, 18$ (`128` boxes, `88` columns), gamma recurrence & tilted flux (`36` ceiling inversions), bulk detailed-balance (`2,600` points), quadratic storage optimum (`2,100` points), centered one-bath Poisson equations (`729` instances), and rejects **6 negative controls** (including the one-sweep claim).

## Files

- [`proof.md`](proof.md) — self-contained proof
- [`verify_all.py`](verify_all.py) — standalone exact-arithmetic verifier
- [`verification_output.txt`](verification_output.txt) — verbatim verifier stdout
- [`sources.md`](sources.md) — primary sources opened
- [`log.md`](log.md) — work log
- [`trace/`](trace/) — allowlist-sanitized AI session trace (`213` records)
- [`SHA256SUMS`](SHA256SUMS) — file hashes

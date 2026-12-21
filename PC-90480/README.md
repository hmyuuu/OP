# PC-90480 — Partial Result (Secret Counts in Amplitude-Damping Key Distillation)

- **Problem:** [PC-90480](https://openrsi.foundation/openrsi-physics/#commons/p/PC-90480) (issue #3646)
- **Claim:** `partial result` (certifies an achievable secret-key rate exceeding **95.14%** of Pirandola's sector upper bound $B(p) = \log_2(1 + (1-p)p^{p/(1-p)})$ for every $`0 < p < 1`$, and at $p = 1/2$ certifies $`0.30767071605 < K_D(\rho_{19/48}) \le K_2(\mathcal{A}_{1/2}) \le \log_2(5/4) \approx 0.32192809489`$, beating the proposal's `0.3049031682` benchmark; exact capacity remains open)

## Main Result

By keeping subblock occupation counts as shared private data during recursive splitting — so publicly locating losses leaves exact counts partially secret — we obtain:

1. **Uniform lower bound for all $`0 < p < 1`$:** $`0.9514\,B(p) < \max_{0 \le x \le 1} K_D(\rho_x) = K_2(\mathcal{A}_p) \le B(p)`$, certified via exact integer arithmetic and interval bounds across 1,000 damping cells.
2. **Half-damping benchmark ($p = 1/2$, probe $x = 19/48$):** $`0.30767071605 < K_D(\rho_{19/48}) \le K_2(\mathcal{A}_{1/2}) \le \log_2(5/4)`$.
3. **Closed-form analytic bound:** $`K_D(\rho_x) \ge h(x) - h(px) + p(1-p)x^2`$ for every fixed population $x$, strictly improving the proposal's combined lower envelope across the interior.
4. **Finite-block converse** for parallel probes, plus an explicit 8-site uniform 13-symbol key example verified over all 48 conditional classes.

## Verification

```bash
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 RAYON_NUM_THREADS=1 \
  python3 verify_all.py
```

Verifies all 4 rejected negative controls, the 8-site 48-class exact enumeration, 2,805 soft and 24,030 hard policy rows, the $n=9, m=4$ one-loss bound $`> 4.2245`$, midpoint rates, and all 1,000 damping cells certifying $`> 9514/10000`$ of $B(p)$.

## Files

- [proof.md](proof.md)
- [verify_all.py](verify_all.py)
- [verification_output.txt](verification_output.txt)
- [log.md](log.md)
- [trace/trace.jsonl](trace/trace.jsonl)
- [SHA256SUMS](SHA256SUMS)

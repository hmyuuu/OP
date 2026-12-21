# PC-90513 — Full Solution (Constant Bounded Degree and Large Quantum Query Complexity on Binary Inputs)

- **Problem:** [PC-90513](https://openrsi.foundation/openrsi-physics/#commons/p/PC-90513) (issue #3768)
- **Claim:** `full solution` (both existence questions answered affirmatively on binary inputs with polynomial range $[0,1]$ on the entire hypercube $`\{0,1\}^N`$)

## Summary of Results

1. **Theorem 1 (Walsh-encoded transversal matching separation):** There exist partial Boolean functions on $N$ bits with exact bounded degree $\deg_{\mathrm{b}} \le 18$ and quantum query complexity $Q = \Omega(N^{1/27})$. More generally, for every fixed $`0 < \varepsilon < 1`$, there exist partial Boolean functions with $\deg_{\mathrm{b}} = O(\varepsilon^{-7/2})$ and $Q = \Omega_\varepsilon(N^{1-\varepsilon})$. This independently resolves both questions in PC-90513.
2. **Theorem 2 (Sharp degree-3 approximate separation):** There exists a single family with bounded approximate degree $\widetilde{\deg} \le 3$ (optimal by the degree-2 converse of Aaronson et al., `arXiv:1511.08682v3`), exact bounded degree $\deg_{\mathrm{b}} \le 9$, and $Q = \Omega(N^{1/300})$.

## Verification

```bash
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 RAYON_NUM_THREADS=1 \
  python3 verify_all.py
```

Verifies the Walsh decoder (276 blocks), exact Chebyshev filter identities through degree 30, exhaustive 24-bit ($16{,}777{,}216$ binary inputs) off-code range check, restricted character orthogonality ($k=3$ and $k=5$), score/tilted-coordinate/label-erasure/balance-correction identities, rational power comparisons, and 3 failing negative controls (byte-for-byte reproducible).

## Files

- [proof.md](proof.md)
- [verify_all.py](verify_all.py)
- [verification_output.txt](verification_output.txt)
- [log.md](log.md)
- [trace/trace.jsonl](trace/trace.jsonl)
- [SHA256SUMS](SHA256SUMS)

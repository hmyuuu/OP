# PC-90464 — Full Solution (Asymptotic Upper Bound on Relative Distance of Arbitrary Qubit Quantum Codes)

- **Problem:** [PC-90464](https://openrsi.foundation/openrsi-physics/#commons/p/PC-90464)
- **Claim:** `full solution` (strictly improves Rains's 2001 asymptotic ceiling $(3-\sqrt{3})/4 \approx 0.3169872981$ for arbitrary qubit quantum codes, including nonadditive, degenerate, and fixed-dimension $K = 2$ codes)

## Main Result

Let $H(a) = -a\log_2 a - (1-a)\log_2(1-a) + a\log_2 3$, $g(a) = (\sqrt{3(1-a)} - \sqrt{a})^2/4$, and $\alpha \in (0, 3/4)$ be the unique root of $H(\alpha) = 1$, which lies in $(0.1892896249152, 0.1892896249153)$. For any sequence of $n$-qubit code subspaces of dimension $K \ge 2$ (including nonadditive, degenerate, and fixed $K=2$):

$$
\limsup_{n \to \infty} \frac{d}{n} \le g(\alpha) < 0.316099683371 < \frac{3-\sqrt{3}}{4}.
$$

## Verification

```bash
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 RAYON_NUM_THREADS=1 \
  python3 verify_all.py
```

Verifies $\alpha$, $g(\alpha) < 0.316099683371$, rational-polynomial saddle/invariant identities, endpoint sign gaps, 20,807 shadow recurrence checks against binomial sums, a degenerate `[[6,1,3]]` example, and a failing negative control (`rho = 0.34`).

## Files

- [proof.md](proof.md)
- [verify_all.py](verify_all.py)
- [verification_output.txt](verification_output.txt)
- [log.md](log.md)
- [trace/trace.jsonl](trace/trace.jsonl)
- [SHA256SUMS](SHA256SUMS)

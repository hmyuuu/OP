# PC-90486 — Partial Result (Exact Order-Nine Minimal-Support AME Frontier: N(9) = 10)

- **Problem:** [PC-90486](https://openrsi.foundation/openrsi-physics/#commons/p/PC-90486) (issue #3637)
- **Claim:** `partial result` (closes the order-nine case completely, proving $\mathcal{N}(9) = 10$ including arbitrary nonlinear arrays and improving the proposal's $10 \le \mathcal{N}(9) \le 16$; general $\mathcal{N}(d)$ remains open)

## Main Result

Using either of two published order-9 classification theorems (Egan–Wanless 2014 Table 6: 15 paratopism classes of 6 MOLS of order 9, or Lam–Kolesova–Thiel 1991: 4 projective planes of order 9), we prove that no index-one orthogonal array $A(11, 5)$ exists over an alphabet of size 9 — including arbitrary nonlinear arrays — and hence **$\mathcal{N}(9) = 10$** (attained by extended Reed–Solomon $`R_5(\mathbb{F}_9 \cup \{\infty\})`$).

## Verification

```bash
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 RAYON_NUM_THREADS=1 \
  python3 verify_all.py
```

Verifies all 252 invertible 5-coordinate projections of $R_5(K^+)$, rejects the altered negative control (14 singular projections), verifies all 15 order-9 slices (both directly and via the 4 order-9 projective planes), and checks the full upward forcing chain $(8,2) \to (9,3) \to (10,4) \to \text{no }(11,5)$ (rejects `-O`).

## Files

- [proof.md](proof.md)
- [verify_all.py](verify_all.py)
- [verification_output.txt](verification_output.txt)
- [log.md](log.md)
- [trace/trace.jsonl](trace/trace.jsonl)
- [SHA256SUMS](SHA256SUMS)

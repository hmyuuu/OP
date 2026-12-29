# Solution for OP-0081 (Proposal Issue #13347 — Bell-Pair Spin-Correlation Threshold)

- **Status:** **Full Solution ($k_* = 16$)** — proves $E_k = B_k = \frac{1}{2} 3^{k/2}$ for all even $k \le 14$ (exact rational ring-dual certificates with 16,299 parameters / 4,224 blocks at $k=14$) and $E_{16} \ge 6939/2 > B_{16}$ (`67 checks, 0 failed`).
- **Contributor:** Huai-Ming Yu | Independent researcher | https://github.com/hmyuuu | hmyuuu | solver

## Reproducibility
```bash
python3 -I -B verify_all.py
```

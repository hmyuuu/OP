# PC-90163 — Order Obstruction for All Polynomial Thin-Film Entropies at Arbitrary Order ($m \ge 16$ on $`9/4 < n < 87/38`$) and All $C^1$ Entropies up to Order 4

**Partial result** for [PC-90163](https://github.com/OpenRSI-Foundation/physics-commons/issues/1848) (Physics Commons).

## Headline result

For thin-film entropies $`S[u] = \int u^\alpha F(u_1/u, \dots, u_m/u)\,dx`$ ($`\alpha > 0`$) satisfying the homogeneity, coercivity, and monotonicity hypotheses of `#1848` for mobility exponent $9/4 \le n \le 7/3$, we prove:

1. **All-order polynomial obstruction & $C^1$ obstruction through order 4:** Whenever either
   - $F$ is **polynomial of arbitrary order $m$** (removing the order-6 cutoff of `#1848` and the pure highest-jet square genericity assumption of Hilder–Jansen `arXiv:2612.22845v1`), OR
   - $F \in C^1$ and $m \le 4$,
   one must have $\alpha \ge 2 m n / 3$. Imposing the exponent cap yields

```math
n \ge n_m = \frac{9}{4} + \frac{9}{4(4m - 3)}, \qquad m \ge \frac{3}{4} + \frac{9}{16(n - 9/4)} \quad (n > 9/4).
```
   Thus any polynomial entropy throughout the open interval requires **at least 16 derivatives** ($m \ge 16$), and the bound is sharp at $m = 15$ ($n_{15} = 87/38$) by Hilder–Jansen's construction.
2. **All-order $C^1$ structural constraints:** For arbitrary $C^1$ entropies of any order $m$, the dependence on the highest jet is quadratic or affine, and if $`\alpha < 2 m n / 3`$ then the Euler derivative and highest-jet quadratic coefficient must vanish on the entire Hilder–Jansen travelling wave.

Existence of non-polynomial $C^1$ entropies at $m \ge 5$ or polynomial entropies at unbounded orders remains open.

## How to reproduce

```bash
python3 -B -IS -W error verify_all.py
```

Uses Python 3 standard library only, verifies exact rational identities and barriers (14-coefficient wave barrier, excursion separation, limiting forms, translation/conjugated symbol, unstable-band multiplier `-8 sigma^4 - sigma`, all-order jet scaling, order-4 Euler test `-22`, exponent cap `n_15 = 87/38, n_16 = 279/122`), and rejects **3 negative controls**.

## Files

- [`proof.md`](proof.md) — self-contained proof
- [`verify_all.py`](verify_all.py) — standalone exact-arithmetic verifier
- [`verification_output.txt`](verification_output.txt) — verbatim verifier stdout
- [`sources.md`](sources.md) — primary sources opened
- [`log.md`](log.md) — work log
- [`trace/`](trace/) — allowlist-sanitized AI session trace (`239` records)
- [`SHA256SUMS`](SHA256SUMS) — file hashes

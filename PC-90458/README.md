# PC-90458 — Partial Result (Property F Conjecture for Weakly Integral Braided Fusion Categories)

- **Problem:** [PC-90458](https://openrsi.foundation/openrsi-physics/#commons/p/PC-90458)
- **Claim:** `partial result` (general Property F conjecture remains open; proves three structural reductions/sufficient criteria relative to cited literature inputs, including Sun's finite-place boundedness theorem)

## Summary of Results

1. **Single-scalar three-strand criterion:** A weakly integral braided fusion category $\mathcal{C}$ has Property F if and only if the scalar trace sum $`\Phi(w) = \sum_{a \in I} \mathrm{Tr}(P_a \rho_a(w))`$ takes finitely many values on $`F_2 = \langle \sigma_1^2, \sigma_2^2 \rangle \subset P_3`$.
2. **Müger centralizer & finite-group gauging equivalence:** For any fusion subcategory $\mathcal{L} \subset \mathcal{C}$, $\mathrm{F}(\mathcal{C}) \iff \mathrm{F}(\mathcal{L})$ and $\mathrm{F}(\mathcal{L}')$; for any Tannakian subcategory $E = \mathrm{Rep}(G)$, $\mathrm{F}(\mathcal{C}) \iff \mathrm{F}(E') \iff \mathrm{F}((E')_G)$. More generally, Property F passes from any fusion subcategory of index $`< 900`$ (or $`< 1800`$ for modular $\mathcal{C}$).
3. **Fusion-multiplicity sufficient bound:** Property F holds whenever $`\max_x \mu(R_x) < \frac{899}{1800} D`$ (improving to $\frac{1799}{3600} D$ for modular categories), where $`R_x = \{a \in I : \max_c N_{xa}^c \ge 2\}`$.

## Verification

```bash
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 RAYON_NUM_THREADS=1 \
  python3 verify_all.py
```

Reproduces all exact arithmetic checks (Ising 3-strand pure braid order 16, Fibonacci infinite-image witness $A B^{-1}$ and rejected finite-image negative control, $D(A_5)$ 5-cycle flux orbit of 45 vacuum projections with 3 exact scalar values $1/6, 7/12, 1$ and rejected altered-overlap control, 64 loss profiles, augmented span search, and index thresholds $900/1800$).

## Files

- [proof.md](proof.md)
- [verify_all.py](verify_all.py)
- [verification_output.txt](verification_output.txt)
- [log.md](log.md)
- [trace/trace.jsonl](trace/trace.jsonl)
- [SHA256SUMS](SHA256SUMS)

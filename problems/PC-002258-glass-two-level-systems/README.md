# PC-2258 — Local energy splittings, basin weights, and loop obstructions to independent local levels in glasses

- **Physics Commons entry:** https://openrsi.foundation/openrsi-physics/#commons/p/PC-2258
- **Field:** Statistical physics / structural glasses
- **Claim:** Partial result (proves a thermodynamic no-gap theorem for a randomly pinned, core-regularized polydisperse glass former with an absolutely continuous splitting density extending to zero, and identifies quantitative loop obstructions to independent few-state local-level fits in the published 3D metallic-glass catalog Zenodo 7117711; the thermodynamic splitting law and entropy bend of the unpinned liquid remain open)

## Main result

1. **Finite-volume metallic-glass audit & loop obstructions (`N = 1200`, Zenodo 7117711):** Across the four preparation temperatures ($`T_f \in \{0.488, 0.509, 0.558, 0.617\}`$) in Mocanu et al.'s KA2 double-well catalog, even the coldest preparation retains 131 screened pairs in the $10^{-3}$ window (across 81 of 1,024 glasses; 15 pairs / 11 glasses in $10^{-4}$), with exact pairs/volume fractions and simultaneous 95% binomial lower bounds. Proves a Loop Lemma testing whether observed single-coordinate transitions can be fit by independent discrete local levels: after discarding all within-glass ID pairs within $10^{-4}$ in energy, observed transition loops force at least **16 states in one variable** at $W = T = 0.1, \delta = 0.02$ (and $0.4, 0.05$), and a four-state rectangle gives a conditional relative-entropy penalty `> 0.2 nat` (log-odds error `> 1.55`), alongside probability-weighted mean lower bounds across all recorded glasses.
2. **Large-volume no-gap theorem in a randomly pinned, core-regularized glass former:** Proves an absolutely continuous splitting component extending down to zero: with probability $\to 1$, at least $c V x$ distinct single-particle elementary neighbors satisfy $`0 < \Delta E \le x`$ for all $`0 < x \le 4 \times 10^{-5}`$ with $Vx \to \infty$ and barriers $`> 0.325`$. Derives the leading low- $T$ Shannon entropy of quenched basin labels and shows a binary approximation using the actual splittings reproduces this leading term even with unequal well curvatures, whereas any fixed positive gap misses it.

## Verification

```bash
python3 -B -IS -W error verify_all.py
```

Standalone Python 3 standard-library verifier (exact rational arithmetic, rejects `-O`; supports optional `--archive dataset2.zip` for full raw CSV replay from Zenodo 7117711, and runs offline from embedded observations): certifies the prism/two-well/saddle geometry and global separation across 1,173 rational boxes, curvature/pin/energy inequalities, forced 16-level obstruction and `> 0.2 nat` entropy bound, all 4 temperature summaries, and rejects a negative control (additive rectangle).

## Contents

- [proof.md](proof.md) — Self-contained proof, empirical screening rules, Loop Lemma, and pinned-model theorem
- [verify_all.py](verify_all.py) — Standalone exact-rational verifier with negative control (offline + `--archive` mode)
- [verification_output.txt](verification_output.txt) — Verbatim captured stdout from `verify_all.py`
- [sources.md](sources.md) — Primary literature and Zenodo dataset references
- [log.md](log.md) — Workflow and verification log
- [trace/trace.jsonl](trace/trace.jsonl) — Sanitized reasoning trace ([trace/README.md](trace/README.md))
- [SHA256SUMS](SHA256SUMS) — SHA-256 digests of all entry files

# PC-6110 — Lower bounds on the energy tail of spherical gradient flow in mixed p-spin models

- **Physics Commons entry:** https://openrsi.foundation/openrsi-physics/#commons/p/PC-6110
- **Field:** Statistical physics / spin glasses
- **Claim:** Partial result (establishes unconditional late-time lower bounds on $D(t) = E(t) - E_\infty$ ruling out any power law faster than $t^{-3/2}$, proves $\alpha \le 1$ under loss of initial-state memory, derives the coupled energy–radial-reaction inequality $\beta \ge 2(1+\alpha)/5$, and gives an exact component-energy undershoot test $(3/2, -1/2)$ for any $t^{-1/2}$ tail in the 3+9 model; the exact leading exponent remains open)

## Main result

For zero-temperature spherical gradient flow in the $N \to \infty$ limit of mixed spherical $p$-spin models with covariance $f(q) = \lambda q^p + (1-\lambda) q^s$ ($`s > p \ge 2`$, $`0 < \lambda < 1`$, $d = \sqrt{f''(1)}$):

1. **Unconditional energy-tail lower bound ($\alpha \le 3/2$):** At every sufficiently large $t$, $`D(t) \ge c\, t^{-3/2} L(t)^{-5/2} \ge c'\, t^{-3} \log^{-3/2}(2+t)`$ and $`\limsup_{t\to\infty} t^{3/2}\sqrt{\log(2+t)}\,D(t) > 0`$, ruling out any power law $D(t) = t^{-\alpha+o(1)}$ with $`\alpha > 3/2`$ (and removing the $\sqrt{\log}$ factor if $\mu(t) \le 2d$ eventually).
2. **Initial-state memory dichotomy ($\alpha \le 1$):** Any decay $D(t) = O(t^{-\alpha})$ with $`\alpha > 1`$ forces $C(t,0)$ to converge to a strictly positive limit; hence loss of memory along any subsequence forces $\alpha \le 1$.
3. **Coupled energy & radial-reaction exponent bound:** Proves $`A(t) = \int_0^t (2d - \mu(u))\,du \ge \frac{3}{2}\log(2+t) - O(1)`$ (making $`\beta > 1`$ impossible and forcing $B \ge 3/2$ at $\beta = 1$) and $E(t) - E(2t) \ge c_B t^{1 - 5\beta/2} / \log^{3/2}(2+t)$ for $2d - \mu(t) \sim B t^{-\beta}$ ($`\beta < 1`$), forcing $\beta \ge 2(1+\alpha)/5$.
4. **Slow-power component-energy test for 3+9:** Any power law $D(t) \sim c t^{-\alpha}$ with $`0 < \alpha < 2/3`$ (in particular $t^{-1/2}$) forces the time-averaged component differences $`(\langle E_p\rangle_t - E_{p,\mathrm{av}}, \langle E_s\rangle_t - E_{s,\mathrm{av}})/\langle D\rangle_t \to (\frac{s}{s-p}, -\frac{p}{s-p})`$, i.e. $(3/2, -1/2)$ for 3+9 (so the degree-9 component must approach its limiting average from below).

## Verification

```bash
python3 -B -IS -W error verify_all.py
```

Standalone Python 3 standard-library verifier (exact rational arithmetic, rejects `-O`): verifies the 3+9 component ratios `(3/2, -1/2)`, mixture parameters and height bounds, marked-arc matching formula through 9 pairs (59,279 matchings), tree-expansion dissipation & energy/reaction identities through order 8 for 3+9 (69 trees) and 2+5 (52 trees), and rejects 2 negative controls. The infinite-time estimates are analytical (not Lean-formalized) and require independent expert review.

## Contents

- [proof.md](proof.md) — Self-contained analytic proof and scope discussion
- [verify_all.py](verify_all.py) — Standalone exact-rational verifier with 2 negative controls
- [verification_output.txt](verification_output.txt) — Verbatim captured stdout from `verify_all.py`
- [sources.md](sources.md) — Primary literature references
- [log.md](log.md) — Workflow and verification log
- [trace/trace.jsonl](trace/trace.jsonl) — Sanitized reasoning trace ([trace/README.md](trace/README.md))
- [SHA256SUMS](SHA256SUMS) — SHA-256 digests of all entry files

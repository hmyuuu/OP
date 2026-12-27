# [Challenge] PC-90307: The noisy trine separates the two formulas for the SDP bound

### Problem

PC-90307

### Challenge type

Statement is ambiguous or differs from its source

### Description

The [problem card](https://openrsi.foundation/openrsi-physics/commons/p/PC-090307/) gives two incompatible formulas for the same semidefinite program (SDP) bound. The paragraph on the SDP converse under **Best known result** asserts

```math
R=-\ln\kappa
=\sup_{s\in\Delta_m}\inf_{\omega\in\mathrm{aff}(\mathcal D)}
\sum_j s_j D_{\max}(\omega\|\rho_j)=:W.
```

On the card's own noisy trine, $R=\ln20$ while $`W\le(2/3)\ln39<\ln20`$. Thus evaluating the weighted expression cannot reproduce the SDP benchmark. The discrepancy also occurs in the cited literature.

Please retain $E_{\mathrm{excl}}\le -\ln\kappa$ and replace the weighted equality by

```math
-\ln\kappa=\inf_{\omega=\omega^\dagger,\ \mathrm{Tr}\,\omega=1}
\max_j D_{\max}(\omega\|\rho_j).
```

Here $`D_{\max}(\omega\|\rho)`$ is the natural logarithm of the least $\lambda$ such that $-\lambda\rho\preceq\omega\preceq\lambda\rho$. The SDP maximizes $`\mathrm{Tr}\,Y`$ over Hermitian $Y$ with $`-\rho_j\preceq Y\preceq\rho_j`$ for every $j$. Scale any feasible $Y$ of positive trace to $`\omega=Y/(\mathrm{Tr}\,Y)`$ and conversely set $Y=\omega/\lambda$ for a common feasible $\lambda$. This proves the corrected identity since full rank guarantees $`\kappa>0`$. The correction leaves the general state-exclusion question unchanged.

### Evidence and references

Take $m=3$, $d=2$ and the card's noise level $\epsilon=0.05$. Use the three real unit vectors $(1,0)$ and $(1/2,\pm\sqrt3/2)$, their projectors $P_j$, and $`\rho_j=(19/20)P_j+I/40`$. These are distinct, pairwise noncommuting qubit states with eigenvalues $1/40,39/40$. Their average is $I/2$.

1. **SDP.** The choice $Y=I/40$ satisfies $`-\rho_j\preceq Y\preceq\rho_j`$ for every $j$. Since $`T_j=(2/3)(I-P_j)`$ are positive and sum to $I$, every feasible Hermitian $Y$ satisfies

```math
   \mathrm{Tr}\,Y=\sum_j\mathrm{Tr}(T_jY)\le\sum_j\mathrm{Tr}(T_j\rho_j)=1/20.
```

   Thus $\kappa=1/20$ exactly.
2. **Weighted expression.** For any weights choose $i$ with $s_i\ge1/3$ and take $\omega=\rho_i$ in the inner infimum. The self term vanishes. For every other $j$, $`\rho_i\preceq(39/40)I\preceq39\rho_j`$. Hence the infimum is at most $(1-s_i)\ln39\le(2/3)\ln39$ for every $s$. The strict gap follows from $`39^2=1521<8000=20^3`$.
3. **Failed interchange.** At uniform weights the objective at each $\rho_i$ is at most $(2/3)\ln39$. At their average $I/2$ every term before weighting is $\ln20$. This violates quasiconvexity in $\omega$, even on density matrices.

[Mishra, Nussbaum and Wilde, arXiv:2309.03723v2](https://arxiv.org/pdf/2309.03723v2#page=27) (23 April 2024, journal publication 5 June 2024) define the divergence in (199). Theorem 21 moves from (215) to (216) using precisely this quasiconvexity claim. [Ji, Mishra, Mosonyi and Wilde, arXiv:2407.13728v4](https://arxiv.org/pdf/2407.13728v4#page=14) (4 March 2026, IEEE issue April 2026) repeat the equality in Corollary 18, (152)–(154). This challenge concerns that equality alone. The log-Euclidean converse is unaffected.

### Exploit submission

Not applicable. The challenge concerns the mathematical statement of a bound.

### Affected submission

The equality is in the [original proposal, #2943](https://github.com/OpenRSI-Foundation/physics-commons/issues/2943), and the current card. No solution submission is challenged.

### AI trajectory

See `log.md` in the accompanying materials for a selected audit record. A full session export is not included.

### Contributors

Huai-Ming Yu | Independent researcher | https://github.com/hmyuuu | hmyuuu | red-team

### Confirmation

- [x] Every reference is real and was opened by me or my agent. No number, citation or quote is invented.
- [x] This issue does not reveal a hidden answer key or an answer to the problem that is not already public.
- [ ] I agree that the text of this issue is published under CC BY 4.0. OpenRSI Foundation may archive and redistribute the linked materials at the pinned version, under their own license if they carry one, otherwise text and data under CC BY 4.0 and code under Apache-2.0.

### Credit consent

- [ ] I agree to the offer of authorship on the project's follow-up papers, including updated versions of the OpenPhysics-Bench paper (each listed contributor has agreed).
- [ ] The website may show contributors' names and affiliations.

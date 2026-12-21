# Source checks for OP-0025

## Primary paper

Ivailo Hartarsky, Christian Maura and Augusto Teixeira, *Locality for modified two-neighbour bootstrap percolation*, [arXiv:2612.27602v1](https://arxiv.org/abs/2612.27602v1). The submission record gives 16 December 2026, 22:27:49 UTC. The [65-page PDF](https://arxiv.org/pdf/2612.27602v1) carries the same title, authors, identifier and date. The [unversioned record](https://arxiv.org/abs/2612.27602) showed v1 on 21 December 2026.

I opened the PDF directly and checked the printed pages against the draft. Its downloaded SHA-256 was `43143b843a82f1be991f09095d2606082d2d7573208b8ef3d028e1d340907a0d`. The PDF fonts garble some extracted mathematical symbols, so I also checked the rendered pages.

| Location | Check |
|---|---|
| [Page 3, Eqs. (1)–(2)](https://arxiv.org/pdf/2612.27602v1#page=3) | Independent Bernoulli initial sites on the infinite square lattice. Each simultaneous update requires one neighbour along each axis. The first time the origin is infected includes zero. |
| [Page 4, Theorem 1.1, Eq. (6)](https://arxiv.org/pdf/2612.27602v1#page=4) | The lower bound on time uses an unspecified $C$. The upper bound uses $\lambda_3$ and a positive $p^{-9/20}$ remainder in the exponent. Both hold together with probability tending to one. |
| [Page 6, §2.1, Eqs. (8)–(10)](https://arxiv.org/pdf/2612.27602v1#page=6) | The auxiliary local process starts one marked seed in the same initial set. Marks spread to already infected neighbours. A diagonal pair can complete a unit square only when at least one corner in the pair is marked. Its hitting time concerns marked sites. |
| [Page 62, §8](https://arxiv.org/pdf/2612.27602v1#page=62) | The heading is “Open problems”. The displayed **Conjecture 8.2** asks for a constant strictly above $\lambda_3$ in the full process. The preceding 8.1 concerns the local model. Only 8.2 is proposed. |
| [Page 63, discussion and Remark 8.3](https://arxiv.org/pdf/2612.27602v1#page=63) | The authors qualify existence of the constant and explain how more minimal configurations can grow in the full model. The prose uses “Theorem 8.2” in describing a possible proof. The numbered display on page 62 labels it a conjecture. |

## Transcription and algebra

With $a=\sqrt{2+\sqrt{2}}$, the three constants in the theorem are $\pi^2/6$, $a/2$ and $a(2\log 2+1-\log a)$. Define $`B(p)=\lambda_1/p-\lambda_2\log(1/p)/\sqrt p`$. The paper's proposed expansion reads

```math
\log\tau=B(p)-\frac{\lambda'_3+o(1)}{\sqrt p}
```

with high probability. Writing this as convergence in probability of $D_p$ leaves the coefficient and quantifier unchanged. The event $\tau=0$ has probability $p$, and the theorem bounds the probability of $\tau=\infty$ by a quantity tending to zero. These exceptional cases do not affect the limit.

On the event in Eq. (6), $\tau$ is a positive finite integer. Subtracting $\log\tau$ from $B(p)$ reverses the two endpoints. Multiplication by $\sqrt p$ gives

```math
\lambda_3-p^{1/2-9/20}=\lambda_3-p^{1/20}\ \le D_p\le C.
```

The upper bound on time therefore gives only a weak lower bound on a possible limit. Even $`D_p=\lambda_3`$ would satisfy the limiting constraint. The strict sign and convergence are both essential.

## Status and editorial sources

- [Issue #3868](https://github.com/OpenRSI-Foundation/physics-commons/issues/3868) and [PC-90518](https://openrsi.foundation/openrsi-physics/#commons/PC-90518) concern eventual occupation with permanently blocked sites. The common arXiv reference has the role of background in the two catalogues. The search record and comparison are in `log.md`.
- The [Physics Commons problem form](https://github.com/OpenRSI-Foundation/physics-commons/blob/main/.github/ISSUE_TEMPLATE/submit-problem.yml) supplies the 12 section labels and the consent wording. The [contribution guide](https://github.com/OpenRSI-Foundation/physics-commons/blob/main/CONTRIBUTING.md) describes proposer credit and source requirements.

The primary paper supplies all scientific claims attributed to the literature in the draft. The verification checks the transcription, arithmetic and small finite examples. It does not independently reproduce the paper's full asymptotic proof.

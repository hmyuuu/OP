# Can six measurement bases reveal every two-qubit marginal of three qubits?

**Literature check, 28 December 2026.** The certified range is $6\le M_{\min}\le7$. I found no six-basis scheme, no proof that six is impossible, and no published statement of the seven-setting bound.

## What was opened

| Source | Metadata checked | Text read |
| --- | --- | --- |
| Hansenne et al., [PRL **135**, 060801 (2025)](https://doi.org/10.1103/t6qb-kdcp) | Crossref: journal article, American Physical Society, 4 August 2025. The DOI resolves to the PRL page | PRL abstract page and author manuscript [2408.05730v2](https://arxiv.org/abs/2408.05730) |
| Huang, Yang and Zhou, [arXiv:2610.36525v1](https://arxiv.org/abs/2610.36525) | arXiv record, 27 October 2026. Preprint only | Definitions, Theorems 1 and 2 with proofs, Section III C, closing limits |
| Bandyopadhyay et al., [Algorithmica **34**, 512–528 (2002)](https://doi.org/10.1007/s00453-002-0980-7) | Crossref: journal article | Abstract and start of the introduction in [quant-ph/0103162v3](https://arxiv.org/abs/quant-ph/0103162) |

The typeset PRL and Algorithmica articles were **not** opened in full. Section and equation references are to the arXiv manuscripts.

Text searches in these related papers found no treatment of entangled or feed-forward settings for all pair marginals: [1908.02754](https://arxiv.org/abs/1908.02754), [2112.03924](https://arxiv.org/abs/2112.03924), [2410.13473](https://arxiv.org/abs/2410.13473), [2501.18546](https://arxiv.org/abs/2501.18546), [2601.10059](https://arxiv.org/abs/2601.10059), [2608.15795](https://arxiv.org/abs/2608.15795), [2609.02633](https://arxiv.org/abs/2609.02633), [2611.23827](https://arxiv.org/abs/2611.23827). The titles of the 21 works that OpenAlex lists as citing the PRL were also checked. The paper [2507.02849](https://arxiv.org/abs/2507.02849) uses seven settings **per pair** for a three-qubit W state. That is a different count.

## What the papers establish

- **Hansenne et al.** The section "Optimality beyond Pauli measurements" gives every qubit its own fixed axis in each setting, Eq. (3). Nine random settings then determine all pair marginals, and $3^k$ settings suffice for $k$ qubits. The paper calls this number minimal. That holds for fixed local axes, where one setting gives one product correlation per pair. It does not hold for arbitrary bases: two qubits need only five.
- **Huang, Yang and Zhou.** Eq. (5) defines the minimum number of global bases for any target space. Theorem 1 states $m\le(K-1)(d-1)+\alpha(W)-c+\lfloor h/K\rfloor$. Section III C says that tighter bounds for general target spaces remain "an open question". The paper treats two-qubit collective moments and other examples, not the three-qubit marginals.
- **Bandyopadhyay et al.** Full state determination in dimension $d$ needs at least $d+1$ orthogonal measurements. They construct $d+1$ mutually unbiased bases for $d=2^m$.

**Honest scope.** Neither [1] nor [2] asks the three-qubit question by name. The PRL motivates it and supplies the benchmark. The preprint defines the quantity and says that better general lower bounds are open. The three-qubit case is posed here.

## Why sufficiency equals the linear inclusion

Let $V$ be the real span of the 48 projectors. If $\mathcal S\subseteq V$, the probabilities give every one- and two-qubit Pauli average. This fixes the marginals. Conversely, suppose $\mathcal S\not\subseteq V$. Then some Hermitian $H$ is orthogonal to $V$ but not to $\mathcal S$. The identity lies in $V$, so $H$ is traceless. For small $\epsilon$ both $I/8\pm\epsilon H$ are states. They have equal probabilities in every setting and different marginals.

## The seven settings

Take one feed-forward setting. Let $u$ be the first axis, and let $p_\pm$, $q_\pm$ be the later axes. The traceless span has the seven generators

```math
u,\qquad (1\pm u)\thinspace p_\pm,\qquad (1\pm u)\thinspace q_\pm,\qquad (1\pm u)\thinspace p_\pm q_\pm .
```

Only the last two contain a three-body part. Six such settings and one fixed product setting give at most $6\times2+1=13$ three-body dimensions. The verifier finds that all $7\times7=49$ generators are independent. The part of the span with no three-body component then has dimension at least $49-13=36$. It lies in $\mathcal S$, which has dimension 36. So it equals $\mathcal S$.

Random choices of axes also work in floating-point tests. Only the Pauli choice in the proposal is certified exactly. No entangling gate is used.

This count does not extend to six settings. There the span has at most 42 traceless dimensions, so its three-body part may have dimension at most 6. Six feed-forward settings with two three-body directions each generically give 12.

## Theorem 1 of the preprint at six settings

Take $V=W=\mathcal S$, so $m=36$ and $d-1=7$. The strings $`Z_1,Z_2,Z_3,Z_1Z_2,Z_1Z_3,Z_2Z_3`$ commute, so $\alpha\ge6$. No nonzero element of $\mathcal S$ commutes with all of $\mathcal S$, because the strings in $\mathcal S$ generate the full matrix algebra. Hence $c=h=0$. The condition reads $36\le35+\alpha$ and holds. It does not exclude six. Other choices of $W$ were not examined.

## Exploratory numerics, not a certificate

Each run used one thread. At most five runs ran at once, and each took about a minute or less. The program optimized the bases and the reconstruction coefficients $C$ together. It added a penalty $`\lambda\Vert C\Vert^2`$ and lowered $\lambda$ in steps. The error is the sum of squared distances of the 36 normalized targets from the span.

| Search | Starts | Outcome |
| --- | ---: | --- |
| eight arbitrary bases | 10 | all reach error below $10^{-8}$ with $`\Vert C\Vert^2\approx50`$ |
| seven arbitrary bases | 39 | most stall. One was polished to $6\times10^{-14}$ with $`\Vert C\Vert^2\approx195`$ |
| seven feed-forward settings, cyclic pattern | 29 | 14 reach error below $10^{-6}$, best $`\Vert C\Vert^2\approx84`$ |
| six arbitrary bases | 62 | none solved. Smallest error $4\times10^{-4}$, only with $`\Vert C\Vert^2`$ above $10^4$ |
| six bases with an imposed symmetry or fixed Pauli bases | over 800 | none solved |

For six bases the error falls roughly as $`1/\Vert C\Vert^2`$. This is the pattern of a limit in which bases merge and coefficients diverge. It suggests that the infimum of the error may be zero without being attained. That is not proved. It would explain why a small error is not evidence for a solution, and why a lower-bound proof cannot rely on a positive numerical gap.

## Preparation record

1. Pauli-only overlapping tomography was considered first and rejected. It is already PC-90528.
2. The question was widened to arbitrary bases, and numerical searches were run for six, seven and eight.
3. Inspection of a symmetric seven-basis solution showed that one qubit always had a fixed axis. This led to the feed-forward family and then to the exact Pauli example.
4. The preprint 2610.36525 was found during the literature check. Its Theorem 1 was tested against the six-setting case.
5. The verifier was written with exact arithmetic only. It does not use the numerical search.

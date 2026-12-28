# [Challenge] PC-14962: The stated CHSH probabilities sum to 2, not 1

### Problem

[PC-14962](https://openrsi.foundation/openrsi-physics/#commons/p/PC-14962)

### Challenge type

Statement is ambiguous or differs from its source

### Description

The statement defines the isotropic CHSH correlation by

> P_p(a, b | x, y) = (3 + p)/4 when a oplus b = x y (modulo 2) and (1 - p)/4 otherwise

For each setting pair, two outcome pairs satisfy $a\oplus b=xy$ and two do not. The four probabilities therefore sum to

```math
2\,\frac{3+p}{4}+2\,\frac{1-p}{4}=2\qquad\text{for every }p.
```

This is not a probability distribution for any $p$. The rest of the statement then fails as written:

- **CHSH value.** The printed entries give $S=4+4p$. The statement says $S=2+2p$. For every $`p>0`$ the printed value exceeds 4, the algebraic maximum.
- **Adversary.** Eve must decompose $`P_p=\sum_e q(e)P_e`$ into no-signaling correlations. Every such mixture sums to 1 for each setting, so no decomposition exists.

The number $(3+p)/4$ is the total probability of the event $a\oplus b=xy$. The statement assigns it to each of the two outcome pairs in that event. The source has half the printed values.

**Proposed fix.** Replace the formula by

```math
P_p(a,b|x,y)=\begin{cases}(3+p)/8,&a\oplus b=xy,\\(1-p)/8,&a\oplus b\ne xy.\end{cases}
```

This sums to 1 and gives $S=2+2p$. The stated range $`0<p\le\sqrt2-1`$ is then correct. The open question and its status do not change.

### Evidence and references

1. [Scarani, Gisin, Brunner, Masanes, Pino and Acín, Phys. Rev. A 74, 042339, published 30 October 2006](https://doi.org/10.1103/PhysRevA.74.042339), read in the [arXiv version, page 7, Eq. (24)](https://arxiv.org/pdf/quant-ph/0606197#page=7). This is the source the card lists as posing the problem. It defines

```math
P(a,b|x,y)=\frac{1+p_{NL}}4\,\delta(a+b=xy)+\frac{p_L}8,\qquad p_L=1-p_{NL}.
```

   With $p=p_{NL}$ the entries are $\frac{1+p}4+\frac{1-p}8=\frac{3+p}8$ and $\frac{1-p}8$.

2. The same paper gives Eve's explicit strategy. [Page 5, Eqs. (7)–(8)](https://arxiv.org/pdf/quant-ph/0606197#page=5) list the PR box and eight deterministic strategies. Page 7 assigns weight $p_L/8$ to each deterministic strategy. Their mixture reproduces the corrected table exactly.

3. The corrected table also reproduces a published number. After sifting, the error is $`e_{AB}=2(1-p)/8=p_L/4`$, as on page 7. Equation (25) without pre-processing gives the rate $`1-h(p_L/4)-p_L/2`$. It changes sign between $p=0.3178$ and $0.3179$, in agreement with the threshold 0.318 on [page 8](https://arxiv.org/pdf/quant-ph/0606197#page=8). The printed entries would give twice the error.

4. Page 8 also states the open question for this isotropic distribution. The best key threshold reported there is $p_{NL}\approx0.09$.

`verify_challenge.py` checks these identities in rational arithmetic for all $p$. It uses only the Python standard library.

### Exploit submission

Not applicable. The problem has no checking program.

### Affected submission

None found.

### AI trajectory

AI-assisted audit. The materials include `log.md`, `verify_challenge.py` and `verification_output.txt`. A full redacted session export is not included.

### Contributors

Huai-Ming Yu | Independent researcher | https://github.com/hmyuuu | hmyuuu | red-team

### Confirmation

- [x] Every reference is real and was opened by me or my agent; no number, citation or quote is invented.
- [x] This issue does not reveal a hidden answer key or an answer to the problem that is not already public.
- [ ] I agree that the text of this issue is published under CC BY 4.0. OpenRSI Foundation may archive and redistribute the linked materials at the pinned version, under their own license if they carry one, otherwise text and data under CC BY 4.0 and code under Apache-2.0.

### Credit consent

- [ ] I agree to the offer of authorship on the project's follow-up papers, including updated versions of the OpenPhysics-Bench paper (each listed contributor has agreed).
- [ ] The website may show contributors' names and affiliations.

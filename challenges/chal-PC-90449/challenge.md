# [Challenge] PC-90449: The stated starting birank rules out the rank-five NPT candidate

### Problem

PC-90449

### Challenge type

Statement is ambiguous or differs from its source

### Description

In [PC-90449](https://openrsi.foundation/openrsi-physics/commons/p/PC-090449/), the Chen–Đoković bullet under **Best known result → Rank-5 candidate families** assigns birank $(8,5)$ to the PPT state $\sigma$ from which a pure product projector is subtracted. The cited paper assigns $(8,5)$ to $\sigma^\Gamma$. The two choices have opposite consequences for the one-copy distillability test.

Please specify that the starting state has **birank $(5,8)$**, meaning $`\mathrm{rank}\,\sigma=5`$ and $`\mathrm{rank}\,\sigma^\Gamma=8`$. Use the product vector in the range of $\sigma$ from the paper, with its partial conjugate outside the range of $\sigma^\Gamma$. For each fixed copy count the subtraction can be made sufficiently small. Whether one fixed positive subtraction works for all copy counts remains the conjecture.

This correction concerns the cited construction. It leaves the minimum-rank question, its $5\le r_{\min}\le9$ bracket and the separate symmetric family unchanged.

### Evidence and references

Write $P=|f,g\rangle\langle f,g|$ and $\rho_\epsilon=(\sigma-\epsilon P)/(1-\epsilon)$ with $`0<\epsilon<1`$. Both $P$ and $P^\Gamma$ have rank one. With the card's starting birank, the rank inequalities give

```math
\mathrm{rank}\,\rho_\epsilon\ge 8-1=7,\qquad
\mathrm{rank}\,\rho_\epsilon^\Gamma\le 5+1=6.
```

Thus no such subtraction can produce rank five. Moreover, whenever it produces a two-qutrit NPT state, the partial transpose is singular. Corollary 6 of the cited paper requires an **invertible** partial transpose for every one-copy-undistillable two-qutrit NPT state. The card's construction therefore fails already at one copy, for every choice of product vector and admissible positive subtraction.

- Chen and Đoković define the order of the ranks in the [abstract of Phys. Rev. A 86, 062332](https://journals.aps.org/pra/abstract/10.1103/PhysRevA.86.062332), published 27 December 2012.
- Their [2016 paper](https://journals.aps.org/pra/abstract/10.1103/PhysRevA.94.052318) was published on 14 November 2016. In [arXiv:1602.04416v1](https://arxiv.org/pdf/1602.04416v1), posted 14 February 2016, see p. 3, Corollary 6 and the text immediately before Eq. (1), p. 4, Eqs. (5)–(9), and p. 5, Lemma 8 and Conjecture 9. These equation numbers refer to the preprint. Transposing the other party gives the full transpose of the first partial transpose and preserves both ranks.

**Reproduction.** Set $b=1$, $t=e^{i\theta/2}=(12+5i)/13$, $\epsilon=1/144$ and $|f,g\rangle=(|0\rangle+t|1\rangle)\otimes(|0\rangle-\bar t|1\rangle)/2$. Apply the same normalized subtraction first to Eq. (1), then to Eq. (2). Both outputs are positive semidefinite and have trace one.

| Starting matrix | Output rank | One-copy test using $T_B$ |
|---|---:|---|
| Eq. (1), $\sigma$ | 5 | Every unit vector of Schmidt rank at most two gives at least $7/2574$. |
| Eq. (2), $\sigma^{T_A}$ | 8 | The unit vector $`(\lvert01\rangle+\bar t^{\,2}\lvert10\rangle)/\sqrt{2}`$ gives $-25/48334$. |

The first bound follows from $`\sigma^{T_B}\succeq(50/1728)(I-\Phi_3)`$ with $\Phi_3$ the normalized maximally entangled projector, and squared overlap at most $2/3$ with its ray. For the second row, the witness lies in the kernel before subtraction. Its squared overlap with the partially conjugated product vector is $25/338$. Multiplication by $-\epsilon/(1-\epsilon)$ gives the negative value above. The accompanying `verify_challenge.py` checks the matrices and inequalities exactly.

### Exploit submission

Not applicable. The discrepancy is in the public text.

### Affected submission

None. [Proposal #3566](https://github.com/OpenRSI-Foundation/physics-commons/issues/3566) contains the same wording. [Solution #4191](https://github.com/OpenRSI-Foundation/physics-commons/issues/4191) treats a different family.

### AI trajectory

`log.md` in the accompanying materials contains the redacted AI work log and selected tool results. `verify_challenge.py` and `verification_output.txt` provide the offline reproduction.

### Contributors

Huai-Ming Yu | Independent researcher | https://github.com/hmyuuu | hmyuuu | red-team

### Confirmation

- [x] Every reference is real and was opened by me or my agent. No number, citation or quote is invented.
- [x] This issue does not reveal a hidden answer key or an answer to the problem that is not already public.
- [ ] I agree that the text of this issue is published under CC BY 4.0. OpenRSI Foundation may archive and redistribute the linked materials at the pinned version, under their own license if they carry one, otherwise text and data under CC BY 4.0 and code under Apache-2.0.

### Credit consent

- [ ] I agree to the offer of authorship on the project's follow-up papers, including updated versions of the OpenPhysics-Bench paper (each listed contributor has agreed).
- [ ] The website may show contributors' names and affiliations.

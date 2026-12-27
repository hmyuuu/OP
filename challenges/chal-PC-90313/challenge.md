# [Challenge] PC-90313: Missing product-state hypothesis in the Slepian–Wolf benchmark

### Problem

PC-90313

### Challenge type

Statement is ambiguous or differs from its source

### Description

The [card](https://openrsi.foundation/openrsi-physics/#commons/p/PC-90313) allows arbitrary bipartite pure signals. Under “Best known result”, the [accepted proposal](https://github.com/OpenRSI-Foundation/physics-commons/issues/2890) gives the classical rate region whenever “all marginal states on $A$ and $B$ are mutually orthogonal or collinear”. This drops the product-signal hypothesis of Theorem II.1. As density operators, identical mixed marginals are collinear. Applying the stated test to two Bell signals admits $`(R_A,R_B)=(0,1)`$, where every code has fidelity tending to **zero**. The card’s own Bell benchmark excludes this pair.

Please replace the condition with the following.

> Suppose each signal is a product $`|\alpha_i\rangle_A\otimes|\beta_i\rangle_B`$ and, for every $i,j$, both $`|\langle\alpha_i|\alpha_j\rangle|`$ and $`|\langle\beta_i|\beta_j\rangle|`$ belong to $`\{0,1\}`$. Then the three Slepian–Wolf inequalities characterize the achievable region.

This specifies which local **pure** states the overlap test concerns. The general question and the Bell benchmark can stay unchanged.

### Evidence and references

Ahn, Doherty, Hayden and Winter, [On the distributed compression of quantum information](https://arxiv.org/pdf/quant-ph/0403042v3), [v3 dated 19 September 2005](https://arxiv.org/abs/quant-ph/0403042), *IEEE Transactions on Information Theory* **52** (10), 4349–4357 (October 2006). On p. 2 the authors identify states with density operators and define the fidelity in Eq. (2). Theorem II.1, p. 3, assumes product signals. Theorem IV.1, p. 8, Eq. (14), gives each Bell sender a minimum rate of half the label entropy. Page 10, Eqs. (21)–(22), explicitly compares the two regions.

Take the two equiprobable signals $|\Phi_\pm\rangle=(|00\rangle\pm|11\rangle)/\sqrt{2}$. Both reduced states on each side are $I_2/2$. The average state is

```math
\bar\rho_{AB}=\tfrac12\bigl(|00\rangle\langle00|+|11\rangle\langle11|\bigr).
```

Thus $S(A)=S(B)=S(AB)=1$ bit. The three inequalities reduce to $`R_A,R_B\ge0`$ and $`R_A+R_B\ge1`$. The Bell labels have entropy one bit, so Eq. (14) instead requires $`R_A,R_B\ge1/2`$. For comparison, the equally likely product signals $|00\rangle,|11\rangle$ give the very same average state and **do** allow $(0,1)$. Bob can transmit his bit and the decoder can prepare both output qubits.

**Independent finite-block check.** For a sign word $x$ of length $n$, let $\omega_x$ be the joint message state, $D$ the dimension of Alice’s message and $\sigma$ Bob’s message state. Bob’s input is $I/2^n$ for every word, so $\sigma$ is independent of $x$. Pinching Alice’s register in any basis gives

```math
\omega_x \ \le\ D\sum_{a=1}^D |a\rangle\langle a|\otimes\omega_{x,aa}
\ \le\ D I_D\otimes\sigma .
```

For the first inequality, write $`v=\sum_a |a\rangle v_a`$ and apply $`\|\sum_a w_a\|^2\le D\sum_a\|w_a\|^2`$ with $`w_a=\sqrt{\omega_x}(|a\rangle v_a)`$. The positive diagonal blocks sum to $\sigma$, giving the second inequality. Pull the mutually orthogonal target word projectors back through the decoder’s adjoint to get positive effects $T_x$ with $`\sum_x T_x\le I`$. The card’s average squared fidelity obeys

```math
F_n=2^{-n}\sum_x\mathrm{Tr}(T_x\omega_x)
\le 2^{-n}D\,\mathrm{Tr}(I_D\otimes\sigma)=D^2/2^n.
```

At $R_A=0$ even a growing message has $\log_2 D=o(n)$, so $F_n\to0$. More generally, $F_n\to1$ requires a rate of at least $1/2$ on each side by symmetry.

Run `python3 -IB verify_challenge.py` to check the two ensembles, the rate tests and an exact two-copy protocol at $(1/2,1/2)$.

### Exploit submission

Not applicable. This is a statement challenge.

### Affected submission

None. The disputed condition is in the problem description accepted from [#2890](https://github.com/OpenRSI-Foundation/physics-commons/issues/2890).

### AI trajectory

`log.md` contains a redacted audit log. A full session export is not included.

### Contributors

Huai-Ming Yu | Independent researcher | https://github.com/hmyuuu | hmyuuu | red-team

### Confirmation

- [x] Every reference is real and was opened by me or my agent; no number, citation or quote is invented.
- [x] This issue does not reveal a hidden answer key or an answer to the problem that is not already public.
- [ ] I agree that the text of this issue is published under CC BY 4.0. OpenRSI Foundation may archive and redistribute the linked materials at the pinned version, under their own license if they carry one, otherwise text and data under CC BY 4.0 and code under Apache-2.0.

### Credit consent

- [ ] I agree to the offer of authorship on the project's follow-up papers, including updated versions of the OpenPhysics-Bench paper (each listed contributor has agreed).
- [ ] The website may show contributors' names and affiliations.

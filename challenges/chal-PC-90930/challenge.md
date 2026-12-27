# [Challenge] PC-90930: Two allowed Lindblad modes can produce a double pole

### Problem

[PC-90930](https://openrsi.foundation/openrsi-physics/#commons/p/PC-90930)

### Challenge type

Statement is ambiguous or differs from its source

### Description

In “Setup and pseudomode equivalence class” the [proposal adopted by the card](https://github.com/OpenRSI-Foundation/physics-commons/issues/7911) says that $\mathcal C_{\mathrm{PM}}(N)$ “produces exactly the physical $N$-exponential BCFs” of the form $`\sum_j G_j e^{-\lambda_j t}`$. This would exclude an allowed two-mode realization that achieves zero error for all controls and is optimal in mode count even at positive tolerance.

Please keep the Lindblad definition and replace the equivalence with the implication proved in the cited paper. Every physical sum of $N$ decaying exponentials admits an $N$-mode realization. In the reverse direction use the matrix exponential below. Jordan blocks can produce polynomial factors in time.

### Evidence and references

[Müller and Strunz, arXiv:2604.06466v1](https://arxiv.org/pdf/2604.06466v1), posted 7 April 2026, define the fit in Eq. (4). Page 3, after Eq. (7), gives the vacuum correlation $\alpha(t)=g^\dagger e^{-Kt}g$ with $K=\Gamma^\dagger\Gamma/2+ih$. Their construction starts from a physical fit. The card imposes no diagonalizability condition on $K$.

Take $d=2$, $S=Z/2$, $g=(1,0)^T$ and

```math
h=\begin{pmatrix}2&1/2\\1/2&2\end{pmatrix},
\qquad \Gamma=\mathrm{diag}(1,\sqrt3).
```

Both modes are damped. Write $K=(1+2i)I+B$. Direct multiplication gives $B^2=0$ and $g^\dagger B g=-1/2$. Thus for $t\ge0$,

```math
\alpha(t)=(1+t/2)e^{-(1+2i)t},\qquad
J(\omega)=\frac{3+(\omega-2)^2}{(1+(\omega-2)^2)^2}>0.
```

Here $`\alpha(-t)=\alpha(t)^*`$. This is a continuous integrable physical bath in the card’s two-sided convention. Its one-sided Laplace transform is

```math
\frac{1}{s+1+2i}+\frac{1}{2(s+1+2i)^2}.
```

A finite sum of ordinary exponentials has only simple poles, even when repeated rates are combined. The double pole rules out **every** such exact representation. [Alford, Bettmann and Landi, Phys. Rev. B 113, 205143](https://journals.aps.org/prb/abstract/10.1103/79dp-vz29), published 22 May 2026, derive this mechanism in [Sec. II.C, Eqs. (29)–(33)](https://arxiv.org/pdf/2509.16377).

For a check at the card’s positive tolerance, take $T=6$ and $\varepsilon=10^{-8}$. The two modes reproduce the Gaussian bath exactly. Already at zero drive, the negative log of the coherence magnitude relative to its initial value is $`F(t)=\int_0^t(t-u)\mathrm{Re}\,\alpha(u)\,du`$. For zero or one mode, the second differences $d_j=F(j+2)-2F(j+1)+F(j)$ are a sum of at most two geometric sequences. Hence $`\det[d_{i+j}]_{i,j=0}^2=0`$. For this bath the determinant lies between $-0.00006350510$ and $-0.00006350509$.

To reproduce the interval, integrate the degree-96 Taylor polynomial of $e^{-(1+2i)u}$ against $(t-u)(1+u/2)$ and take real parts. Each sample error is below $`72\cdot18^{97}/97!<10^{-25}`$. The samples satisfy $`F(j)<2`$ and $`|d_j|<1/5`$. On $|+\rangle$, full diamond error $2\varepsilon$ changes the coherence multiplier magnitude by at most $2\varepsilon$. Both magnitudes exceed $1/10$, so each $d_j$ changes by at most $40(2\varepsilon)$. The matrix entries stay below one in modulus. Telescoping the six determinant products bounds the determinant change by $18\cdot40(2\varepsilon)=0.0000144$. Thus $N_{\mathrm{PM}}(2\varepsilon)=2$ for this bath. The accompanying `README.md` and `verify_challenge.py` give the bounds and reproduction.

The error concerns exact membership of the model class. Nearby simple poles can approximate a double pole. This example leaves the general polynomial comparison open for $S^2=I/4$ and is independent of the static shift in [#9659](https://github.com/OpenRSI-Foundation/physics-commons/issues/9659#issuecomment-8117018980).

### Exploit submission

Not applicable. The card uses expert review.

### Affected submission

None identified.

### AI trajectory

`log.md` in the accompanying materials contains a redacted record of tool actions and results.

### Contributors

Huai-Ming Yu | Independent researcher | https://github.com/hmyuuu | hmyuuu | red-team

### Confirmation

- [x] Every reference is real and was opened by me or my agent. No number, citation or quote is invented.
- [x] This issue does not reveal a hidden answer key or an answer to the problem that is not already public.
- [ ] I agree that the text of this issue is published under CC BY 4.0. OpenRSI Foundation may archive and redistribute the linked materials at the pinned version, under their own license if they carry one, otherwise text and data under CC BY 4.0 and code under Apache-2.0.

### Credit consent

- [ ] I agree to the offer of authorship on the project's follow-up papers, including updated versions of the OpenPhysics-Bench paper (each listed contributor has agreed).
- [ ] The website may show contributors' names and affiliations.

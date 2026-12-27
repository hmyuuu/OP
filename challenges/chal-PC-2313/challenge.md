# [Challenge] PC-2313: A published four-bit counterexample settles the linear inequality

### Problem

PC-2313

### Challenge type

Best known result or record line is wrong: misses a better published result, or relies on one published after the problem's freeze date

### Description

The [PC-2313 status paragraph](https://github.com/OpenRSI-Foundation/openrsi-physics/blob/23003b5ee38d6f6cb9e6cb8c3677b1cef9a75f23/commons/p/PC-002313/index.html#L59-L64) says the full question remains open. Its only question asks whether three fixed positive coefficients suffice for all states. **The answer is no, even for diagonal states of four qubits.**

Please mark the question resolved in the negative, add the counterexample to “Already settled”, and cross-link [PC-296, submission #68](https://github.com/OpenRSI-Foundation/physics-commons/issues/68). The [PC-296 listing](https://github.com/OpenRSI-Foundation/openrsi-physics/blob/23003b5ee38d6f6cb9e6cb8c3677b1cef9a75f23/commons/p/PC-000296/index.html#L64) already records this result. Retain [#3103](https://github.com/OpenRSI-Foundation/physics-commons/issues/3103) as a quantitative extension. The original theorem for three exactly vanishing constraints remains valid.

### Evidence and references

[Linden and Winter, Conjecture 6, p. 7](https://arxiv.org/pdf/quant-ph/0406162v1#page=7) ([published 19 May 2005](https://link.springer.com/article/10.1007/s00220-005-1361-2)) asks precisely whether $`g\le\kappa_1x+\kappa_2y+\kappa_3z`$, where

```math
g=I(C:AB)-I(C:D),\quad x=I(A:C\mid B),\quad
y=I(B:C\mid A),\quad z=I(A:B\mid D).
```

Use the distribution in [Kaced and Romashchenko, proof of Claim 4, pp. 10–11](https://arxiv.org/pdf/1207.5742v4#page=11) ([v4 dated 16 August 2013](https://arxiv.org/abs/1207.5742), IEEE Transactions on Information Theory 59(11), November 2013). Sebastian Krausch applied this example to Conjecture 6 in [#68 on 2 December 2026](https://github.com/OpenRSI-Foundation/physics-commons/issues/68), before the card's 5 December 2026 check. The [maintainer's reply](https://github.com/OpenRSI-Foundation/physics-commons/issues/68#issuecomment-7550014488) confirms the implication for PC-296. The verification report on PC-2313 mentions #68, but its status and settled results still omit the negative answer.

Take the paper's $(C,D,A,B)$ as the card's $(A,B,C,D)$. For $`0<e\le 1/8`$, assign these computational-basis probabilities and set the rest to zero.

| $ABCD$ | 0000 | 0011 | 1001 | 1011 | 0100 | 0110 |
|---|---:|---:|---:|---:|---:|---:|
| Probability | $e$ | $e$ | $1/4$ | $1/4-e$ | $1/4-e$ | $1/4$ |

For the diagonal state, every reduced density matrix has the corresponding classical marginal as its spectrum, so the entropies in bits agree. $C,D$ are independent fair bits. Given $D=0$, $A=0$ is certain, and given $D=1$, $B=0$ is certain. Hence $z=0$.

Write $h_2$ for binary entropy in bits and $`F(s)=s[1-h_2(1/2+e/s)]`$. Conditioning $C$ on $AB$ gives a fair bit for $00$ and biases of magnitude $e/(1-2e)$ for $10$ and $01$. Conditioning on either $A$ or $B$ alone gives bias magnitudes $e/(1\pm2e)$ with respective weights $(1\pm2e)/2$. Thus

```math
g=F(1-2e),\qquad x=y=\frac{F(1-2e)-F(1+2e)}{2}.
```

Since $-h_2''(p)\ge4/\ln 2$, we have $g\ge2e^2/\ln 2$. On $1-2e\le s\le1+2e$,

```math
0\le -F'(s)=-\tfrac12\log_2(1-4e^2/s^2)
\le \frac{2e^2}{(s^2-4e^2)\ln 2}
\le \frac{4e^2}{\ln 2}.
```

Here $-\ln(1-u)\le u/(1-u)$ and $s^2-4e^2\ge1-4e\ge1/2$. Integrating gives $x=y\le8e^3/\ln 2$. For **any** proposed finite positive coefficients set $`e=1/[8(1+\kappa_1+\kappa_2)]`$. Then the right side is at most $`4e(\kappa_1+\kappa_2)g<g/2`$. This disproves the universal bound.

Run `python3 -I -B -S verify_challenge.py` in the accompanying materials to check the relabeling, exact series coefficients and five direct entropy evaluations.

### Exploit submission

Not applicable. This is a literature and status correction.

### Affected submission

None. Both #68 and #3103 retain their original scope and credit.

### AI trajectory

`log.md` in the accompanying materials contains a redacted record of the checks and outputs.

### Contributors

Huai-Ming Yu | Independent researcher | https://github.com/hmyuuu | hmyuuu | red-team

### Confirmation

- [x] Every reference is real and was opened by me or my agent. No number, citation or quote is invented.
- [x] This issue does not reveal a hidden answer key or an answer to the problem that is not already public.
- [ ] I agree that the text of this issue is published under CC BY 4.0. OpenRSI Foundation may archive and redistribute the linked materials at the pinned version, under their own license if they carry one, otherwise text and data under CC BY 4.0 and code under Apache-2.0.

### Credit consent

- [ ] I agree to the offer of authorship on the project's follow-up papers, including updated versions of the OpenPhysics-Bench paper (each listed contributor has agreed).
- [ ] The website may show contributors' names and affiliations.

### Problem

[PC-90431](https://openrsi.foundation/openrsi-physics/commons/p/PC-090431/) · Does generalized quantum asymptotic equipartition admit an O(sqrt(n)) remainder?

### Challenge type

Statement is ambiguous or differs from its source

### Description

The first bullet of **Best known result** makes the upper bound in Fang–Fawzi–Fawzi, Eq. (72), uniform over every block length and every error tolerance. The card specifies one $C'$ depending only on $C,d$ and says “for all $n \ge 1$ and $\varepsilon \in (0, 1)$”. Even at $n=2$ the required $C'$ is unbounded for a single admissible family.

Write $L=\log_2(1/(1-\varepsilon))$. The disputed half of the display is

```math
D_H^\varepsilon(\mathcal A_n\|\mathcal B_n)-nD^\infty(\mathcal A\|\mathcal B)
\le C'\,n^{2/3}\log_2(n)\, L^{1/3}.
```

**Exact replacement.** In that bullet replace the text beginning “there exists a constant” through the end of the sentence referring to Eq. (73), including the display, with the following text.

> for each fixed $\varepsilon\in(0,1)$, as $n\to\infty$,
> $$\left|D_H^\varepsilon(\mathcal A_n\|\mathcal B_n)-nD^\infty(\mathcal A\|\mathcal B)\right|=O_{C,d,\varepsilon}(n^{2/3}\log_2 n).$$
> The threshold on $n$ may depend on $\varepsilon$. For a fixed smoothing parameter in $(0,1)$, the same asymptotic order holds for smoothed max-relative entropy.

Keep the fixed- $\varepsilon$ square-root question unchanged. The correction concerns the domain of the cited estimate. It requires no change of record date or adjudication of solution [#3985](https://github.com/OpenRSI-Foundation/physics-commons/issues/3985).

### Evidence and references

**Admissible family.** Take $H=\mathbb C^2$, $`\tau_n=(I_2/2)^{\otimes n}`$ and $`\mathcal A_n=\mathcal B_n=\{\tau_n\}`$. These are nonempty convex compact singletons of full-rank states, permutation invariant, with $`\tau_{m+k}=\tau_m\otimes\tau_k`$. Both positive polars consist of $X\succeq0$ satisfying $\mathrm{Tr}(X\tau_n)\le1$. For elements $X,Y$ of the two respective block polars,

```math
\mathrm{Tr}[(X\otimes Y)\tau_{m+k}]
=\mathrm{Tr}(X\tau_m)\mathrm{Tr}(Y\tau_k)\le1 .
```

Thus both polar inclusions hold. The max-divergence, relative entropy and log trace are all zero, so $C=d=2$ works even with $Cn/4$, and $D^\infty=0$.

**Exact optimum.** The testing objective and acceptance probability coincide. Every feasible effect $Q$ has $\mathrm{Tr}(Q\tau_n)\ge1-\varepsilon$. The effect $Q=(1-\varepsilon)I$ attains equality. Taking the infimum on singleton sets changes nothing, hence $D_H^\varepsilon=L$ exactly.

**Unbounded violation.** Fix $n=2$. For any positive integer $t$, put $\varepsilon=1-2^{-2t^3}$, strictly between zero and one. Then $L=2t^3$, whereas $`f(2,1-\varepsilon)=\sqrt[3]{4L}=2t`$. The upper inequality requires $C'\ge t^2$ for every $t$. No finite constant works. More generally, for any fixed $n\ge2$ set $L=nt^3$. The ratio is $t^2/\log_2 n$, so no tolerance-independent cutoff in $n$ repairs the claim. At $n=1$ and $\varepsilon=1/2$ the display already requires $1\le0$.

**Source check.** K. Fang, H. Fawzi and O. Fawzi, [Generalized quantum asymptotic equipartition](https://arxiv.org/pdf/2411.04035v4), arXiv:2411.04035v4, 2 September 2026. [Communications in Mathematical Physics 407, 208](https://doi.org/10.1007/s00220-026-05719-w), published 28 August 2026. Page numbers below refer to the cited v4 PDF.

- Page 7 fixes the log base. Definition 11, p. 9, Eq. (24) uses the same testing normalization. Assumption 24, pp. 15–16, and Table 2, p. 16, admit tensor-power singletons.
- Theorem 25, p. 17, prints Eq. (72) in this form and says “C′ only depends on C and the local dimension d.” The explicit $n\ge1$ on p. 17 qualifies the growth hypothesis. The card adds this range to the conclusion together with all $\varepsilon$. The formula itself has been transcribed faithfully.
- Page 23, before Eq. (126), says “We now use Lemma 30 for m ≥ 2” and imposes a stronger lower bound before Eq. (127). The choice after Eq. (131) is $m=(64d^4 n/((2+C)^2L))^{1/3}$. In the $n=2$ family this is $4/t$, below two for $t\ge3$. That step cannot justify uniformity. The exact optimum above settles the contradiction independently of the proof.
- Theorem 1, p. 3, Eq. (4), and the estimates on pp. 23–24, Eqs. (132) and (145), support the fixed-tolerance asymptotic wording. For the smoothing comparison in Eq. (146), one may set $\varepsilon'=(1-\varepsilon)/2$.

**Reproduction.** Run `python3 verify_challenge.py`. The exact arithmetic and three negative controls are recorded in `verification_output.txt`. The identity for arbitrary $t$ proves unboundedness independently of the sample rows.

**Non-sensitivity check.** This uses only public formulas, a public PDF and an explicit pair of identical states. It reveals no hidden answer, private test or unpublished solution to the fixed-tolerance question.

### Exploit submission

Not applicable. There is no checking program for this problem.

### Affected submission

None. This concerns the card’s statement of the background estimate.

### AI trajectory

`log.md` contains a redacted record of selected tool calls, results and verification runs. It is a partial record. A complete session export is unavailable within the authorized directories.

### Contributors

Huai-Ming Yu | Independent researcher

### Confirmation

- [ ] Every reference is real and was opened by me or my agent; no number, citation or quote is invented.
- [ ] This issue does not reveal a hidden answer key or an answer to the problem that is not already public.
- [ ] I agree that the text of this issue is published under CC BY 4.0. OpenRSI Foundation may archive and redistribute the linked materials at the pinned version, under their own license if they carry one, otherwise text and data under CC BY 4.0 and code under Apache-2.0.

### Credit consent

- [ ] I agree to the offer of authorship on the project's follow-up papers, including updated versions of the OpenPhysics-Bench paper (each listed contributor has agreed).
- [ ] The website may show contributors' names and affiliations.

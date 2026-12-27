# Evidence for PC-90194

## The record being challenged

The [public card](https://openrsi.foundation/openrsi-physics/commons/p/PC-090194/) and the [catalogue JSON](https://openrsi.foundation/openrsi-physics/data/commons_founding.json) were checked on 27 December 2026 UTC. In the JSON, select `id = PC-090194`. The record had `status = open` and `checked = 2026-12-17`. The [proposal](https://github.com/OpenRSI-Foundation/physics-commons/issues/1999) was created on 17 December at 02:10:04 UTC. The card gives a literature check date. I found no separate freeze date and used evidence available strictly before both the check day and the proposal.

The first paragraph under **Best known result** claims the multimode pure-loss case is open for entangled signals. The paragraph on De Palma calls his estimate the strongest available universal lower bound. These claims survive in the static page and the JSON. The verification report attached to the community result on the same page already identifies the earlier corollary.

## Direct sources and dates

1. OpenAI, [*The entropy photon-number inequality*](https://raw.githubusercontent.com/openai/math/adc7f1241b42e322a6451854ab7e4b4c146bf78a/preprints/The-entropy-photon-number-inequality-September-24-2026/paper.pdf), pp. 2–3. Theorem 1.1 permits arbitrary correlations within each input. Corollary 1.2 gives the bound in (1.3), the minimum in (1.4) and thermal attainment. The PDF is dated 24 September 2026. The [initial commit](https://github.com/openai/math/commit/adc7f1241b42e322a6451854ab7e4b4c146bf78a) is dated 6 October 2026 at 21:58:50 UTC. The [Open Quantum Problems C17 chronology](https://openquantumproblems.com/p/C17) also records public availability on 6 October. The [authors’ repository](https://github.com/openai/math) describes these as AI-generated research manuscripts at varying stages of verification. This is a preprint-level claim.
2. Joseph M. Shunia, [*The entropy photon-number inequality without an energy assumption*](https://hexagonmath.org/pdf/2611.00882v1), Corollary 4.1, p. 4. With $a=K$, $b=0$ and $\eta=\tau$, its value agrees for all finite-entropy inputs. It expressly credits the finite-energy case to OpenAI. The [version page](https://hexagonmath.org/2611.00882v1) shows an initial deposit on 22 November and a v1 header dated 23 November 2026. The PDF is dated 21 November. This corroborates pre-check availability and relies on the earlier theorem.
3. Guha, Shapiro and Erkmen, [arXiv:0706.3416](https://arxiv.org/abs/0706.3416), [Appendix A, p. 8](https://arxiv.org/pdf/0706.3416#page=8), submitted 22 June 2007. Strong Conjecture 2 puts the vacuum in port $a$. The weight on the signal is $1-\eta$ there. The card’s $\tau$ equals that weight.
4. De Palma, [arXiv:1805.12469](https://arxiv.org/abs/1805.12469), [Theorem 6, p. 4, Eq. (33)](https://arxiv.org/pdf/1805.12469#page=4). First submitted 31 May 2018, v3 dated 30 July 2019. Set $E=0$ in the first inequality and convert the logarithms to base two. The resulting lower bound agrees with the older formula on the card.

## Normalization and strict improvement

Use $`g_2(x)=(x+1)\log_2(x+1)-x\log_2 x`$, with $g_2(0)=0$. The same formula with natural logarithms is $`g_e=(\ln 2)g_2`$.

| Quantity | PC-90194 | OpenAI, Corollary 1.2 |
|---|---|---|
| Signal | $b$, coefficient $\sqrt{\tau}$ | $a$, coefficient $\sqrt{\eta}$ with $\eta=\tau$ |
| Other port | Independent vacuum on all modes | Independent thermal product with $N_B=0$ |
| Mode count | Finite $n\ge 2$ | Every finite $n\ge 1$ |
| Allowed inputs | Any joint state with finite mean photon number | Same, with arbitrary entanglement within the signal |
| Input constraint | $`S_2(\rho)=n g_2(K)`$ | $S_e(\rho)=ns$ with $s=g_e(K)$ |
| Minimum output | Ask for total entropy in bits | $g_e(\tau K)$ nats per mode, or $n g_2(\tau K)$ bits total |

At $\tau=1/2$ and $K=1$, the older bound is $`B=g_2((g_2^{-1}(4)+1)/2)-2`$ and the new value is $g_2(1/2)$. The verifier uses

```math
2^{b g_2(a/b)}=\frac{(a+b)^{a+b}}{a^a b^b}
```

to check $`g_2(27/5)>4`$, $`g_2(16/5)<10/3`$ and $`g_2(1/2)>4/3`$ exactly. Since $g_2$ is strictly increasing, $`B<g_2(16/5)-2<4/3<g_2(1/2)`$. This checks the numerical consequence. The full parameter match follows by substitution in the corollary.

## Duplicate and correction checks

Searched [Physics Commons issues](https://github.com/OpenRSI-Foundation/physics-commons/issues?q=is%3Aissue%20%22PC-90194%22) across all states on 27 December 2026 UTC. The separate open and closed searches returned zero and seven respectively. The seven hits were #1999, #2788, #2893, #3030, #3511, #3600 and #5030. The last five were proposals for other problems.

- The [ID and challenge prefix](https://github.com/OpenRSI-Foundation/physics-commons/issues?q=is%3Aissue%20%22PC-90194%22%20%22%5BChallenge%5D%22) and [title-only search](https://github.com/OpenRSI-Foundation/physics-commons/issues?q=is%3Aissue%20%22PC-90194%22%20%22%5BChallenge%5D%22%20in%3Atitle) both returned zero issues.
- The [challenge label](https://github.com/OpenRSI-Foundation/physics-commons/issues?q=is%3Aissue%20%22PC-90194%22%20label%3A%22type%3Achallenge%22) and [zero-padded number with that label](https://github.com/OpenRSI-Foundation/physics-commons/issues?q=is%3Aissue%20%22090194%22%20label%3A%22type%3Achallenge%22) also returned zero. A search for the [conjecture name](https://github.com/OpenRSI-Foundation/physics-commons/issues?q=is%3Aissue%20%22Strong%20Conjecture%202%22%20label%3A%22type%3Achallenge%22) found no challenge. Broader keyword hits concerned other IDs.
- [Submission #2788](https://github.com/OpenRSI-Foundation/physics-commons/issues/2788) was accepted on 18 December for classifying equality. The [review comment](https://github.com/OpenRSI-Foundation/physics-commons/issues/2788#issuecomment-7835573302) acknowledges the earlier minimum, and the [acceptance comment](https://github.com/OpenRSI-Foundation/physics-commons/issues/2788#issuecomment-7837406635) records acceptance of the refinement. Neither comment reports a correction to the problem record. The challenge requests that outstanding correction and leaves the submission intact.

The draft follows the [challenge form](https://github.com/OpenRSI-Foundation/physics-commons/blob/main/.github/ISSUE_TEMPLATE/challenge-problem.yml). All evidence is public.

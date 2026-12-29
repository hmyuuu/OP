# [Challenge] PC-11821: Identical loop survival and exit records allow both α = 0 and α = 1

### Problem

PC-11821

### Challenge type

Statement is ambiguous or differs from its source

### Description

[PC-11821](https://openrsi.foundation/openrsi-physics/#commons/p/PC-11821) asks experimenters to compare geometric survival with “an excess persistence governed by a nonzero outcome autocorrelation time” and to measure or upper-bound $\alpha=\tau/\tilde\tau$ well enough to test $\alpha\sim1$.

**The loop stops at the first rejection.** Survival measures a run of accepted outcomes. An analyzer autocorrelation also depends on what follows a rejected outcome. The statement never defines which outcome is correlated or specifies a law connecting these two quantities. Even perfect knowledge of every survival probability and every first-exit port cannot in general distinguish $\alpha=0$ from $\alpha=1$ for the analyzer outcome. This holds even for a single exponential of unit amplitude.

**Suggested correction.** Keep the test of geometric survival. For the inference about $\alpha$, name the observable, define the ensemble for repeated measurements, and require a justified model relating its correlations to the measured record. Alternatively, define the target as the correlation of the binary round-pass indicator $Y$ in a specified stationary continuation. With independent leakage removed, $S_m=\Pr(Y_1=\cdots=Y_m=1)$ and $0<S_1<1$, its lag-one correlation is

$$
C_Y(1)=\frac{S_2-S_1^2}{S_1(1-S_1)}.
$$

Under the additional hypothesis $C_Y(k)=e^{-k\Delta t/\tau}$, this identifies $\tau$ from lag one, with zero correlation interpreted as the zero-time limit. A bound obtained this way applies to $Y$. Connecting it to an individual analyzer requires further assumptions.

### Evidence and references

The [public catalog](https://openrsi.foundation/openrsi-physics/data/commons_founding.json) lists PC-011821, *Excess correlations in a repeated noncommuting measurement loop*, as open with expert verification (checked 2026-12-05, accessed 2026-12-29). The cited proposal by Sabine Hossenfelder, [arXiv:1105.4326v1](https://arxiv.org/abs/1105.4326), 22 May 2011, [Eqs. (6)–(8) and §4, pp. 6–9](https://arxiv.org/pdf/1105.4326#page=6), uses the normalized two-time product of a zero-mean observable, an exponential ansatz, and an exit-time experiment retaining one outcome combination.

**Exact counterexample at the card's spacing.** Use a three-level particle. Start in $|B_0\rangle$. Measure $A$ then $B$, each with eigenvalues $0,+1,-1$ in that order. Only $00$ continues, restoring $|B_0\rangle$ exactly. Take the overlap matrix

$$
O_{ab}=\langle A_a|B_b\rangle,\qquad
O=\frac1{99}\begin{pmatrix}1&70&70\\70&49&-50\\70&-50&49\end{pmatrix}.
$$

It is orthogonal and $[A,B]_{0,+}=70/99$ in the $B$ basis. The one-round Born probabilities are $\pi_{ab}=|O_{a0}O_{ab}|^2$. Write $o=00$ and $s=\pi_o=99^{-4}$. A $B$ value after an $A$ rejection can simply be summed out.

Define the analyzer correlation on a stationary sequence of potential rounds, each with the same input. One can think of continuing the sequence by restoring the input even after rejection. The actual loop observes only the prefix through the first rejection, with a fresh stationary start per particle. The alternative laws below describe the outcome correlations under test. Both have the same single-round quantum statistics and ideal apparatus. I make no claim that independent quantum preparations generate the correlated law.

For $0\le r\le1-s$, start with $\pi$ and use the transition probabilities

$$
P_{oj}=\pi_j,\qquad P_{io}=s\quad(i\ne o),\qquad
P_{ij}=r\,\delta_{ij}+(1-s-r)\frac{\pi_j}{1-s}\quad(i,j\ne o).
$$

All rows sum to one and $\pi P=\pi$. Two identities give the discrepancy.

- **Observed record.** After every success the next pair again has law $\pi$. Hence $S_m=s^m$ and a first failure of type $j\ne o$ on round $m$ has probability $s^{m-1}\pi_j$ for every $r$. Independent mirror leakage $p$ multiplies survival by $(1-p)^m$ in both models.
- **Analyzer outcome.** Take $f(a,b)=a$, the first analyzer's reading. Symmetry gives $\pi f=0$, $f(o)=0$, and positive variance. Thus $Pf=rf$ and $\mathbb E[f_0f_k]/\mathbb E[f_0^2]=r^k$. The second coordinate has the same identity for the full pair process.

Set $x=\Delta t/\tilde\tau=10^{-5}$. At $r=0$ the rounds are independent. At $r=e^{-x}$ the correlation time is exactly $\tilde\tau$. This choice is admissible since $1-x<e^{-x}<1/(1+x)<1-s$. **Any upper bound valid for both models on these exact data must include 1.** The small pass probability affects counting time only. The two record laws coincide even with unlimited data.

The reason is simple. The successful outcome has value zero, and every success resets the next pair's distribution. The sign of a rejected reading can persist, but the particle is already gone. If the intended correlation instead conditions on surviving to both measurements, the first reading is fixed at zero on that ensemble and has zero variance.

The ambiguity persists under homogeneous Poisson updates. Use the same kernel at rate $\lambda=10^5/\tilde\tau$. At elapsed time $t$ the row after success is $e^{-\lambda t}\delta_o+(1-e^{-\lambda t})\pi$ because any positive number of updates gives $\pi$. The analyzer correlation is $e^{-\lambda(1-r)t}$. Choosing $r=0$ or $1-10^{-5}$ gives identical exit statistics at every spacing with $\alpha=10^{-5}$ or $1$, respectively.

**Two-polarizer check.** For $X$ then $Z$ on $|Z+\rangle$, draw independent pass flags of probability $1/4$. Output $++$ on success. On failure use an independent stationary mark uniform over $+-, -+, --$, retained each round with probability $\rho$ and otherwise redrawn. The first failure has a uniform mark regardless of $\rho$. For either sign the conditional mean given the mark takes values $1,-1/2,-1/2$ in some order. Its mean square is $1/2$, so $C(k)=\rho^k/2$ for $k\ge1$. This example allows an arbitrarily long decay tail at ordinary pass probability. It has a reduced amplitude, unlike the three-level example.

**Reproduction.** Run `python3 -I -B verify_challenge.py`. The standalone verifier checks the basis, stationary laws, post-pass distributions and eigenvector identities with exact fractions. The endpoint identities extend to all intermediate parameters by linearity. The four negative controls must fail individually, for example `python3 -I -B verify_challenge.py --negative-control sticky-pass`. The default run records their rejection and ends with `RESULT: CHALLENGE CONFIRMED`. See `verification_output.txt`.

**Prior reports.** On 2026-12-29 I found no matching open or closed challenge in [Physics Commons issues](https://github.com/OpenRSI-Foundation/physics-commons/issues). Searches included both PC number formats, the title phrase, arXiv identifier, author and outcome-autocorrelation terms. The [accepted-results catalog](https://openrsi.foundation/openrsi-physics/data/commons_contributions.json) contained no solution for this card.

### Exploit submission

Not applicable. This concerns the statement of an expert-reviewed problem.

### Affected submission

None.

### AI trajectory

Codex assisted with the public card and issue searches, source check, counterexamples, verifier and draft. The reproducible computation and its output are in `verify_challenge.py` and `verification_output.txt`. No session export is attached.

### Contributors

Huai-Ming Yu | Independent researcher | https://github.com/hmyuuu | hmyuuu | red-team

### Confirmation

- [x] Every reference is real and was opened by me or my agent; no number, citation or quote is invented.
- [x] This issue does not reveal a hidden answer key or an answer to the problem that is not already public.
- [x] I agree that the text of this issue is published under CC BY 4.0. OpenRSI Foundation may archive and redistribute the linked materials at the pinned version, under their own license if they carry one, otherwise text and data under CC BY 4.0 and code under Apache-2.0.

### Credit consent

- [x] I agree to the offer of authorship on the project's follow-up papers, including updated versions of the OpenPhysics-Bench paper (each listed contributor has agreed).
- [x] The website may show contributors' names and affiliations.

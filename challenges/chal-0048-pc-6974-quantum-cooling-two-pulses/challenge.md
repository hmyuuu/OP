# [Challenge] PC-6974: The optimality question is still posed as open, but its answer is "no" for every number of levels

### Problem

[PC-6974](https://openrsi.foundation/openrsi-physics/commons/p/PC-006974/) · Leading-order optimality of bounded-interaction quantum cooling with an ideal auxiliary

### Challenge type

Statement is ambiguous or differs from its source

### Description

The card asks whether one fixed pulse of length $\pi/(2g)$ is the best possible way to cool an $N$-level target:

> Does this interaction, applied for π/(2g), attain the smallest possible target excited-state probability to leading order in γ/g among admissible controls and stopping times?

**As written, the answer is no for every $N\ge2$.** The rules do not limit the total time, and they allow any operation on the auxiliary. So one can cool twice, with a fresh auxiliary the second time. That is already better.

**The page does not say this.** Accepted result [#6605](https://github.com/OpenRSI-Foundation/physics-commons/issues/6605) proved "no" for a qubit. The page still has three problems:

- "Still open" repeats the same question, word for word.
- "A possible first step" asks for a proof of optimality for a two-level target with a three-level auxiliary. #6605 refutes exactly that case.
- The note on #6605 lists "targets with more levels" as open. The argument below settles them too.

**Example: oscillator levels, $\gamma/g=0.01$, $\bar n=0.5$**

| Target levels $N$ | Card's single pulse | Two pulses | First pulse used |
| --- | --- | --- | --- |
| 2 | 0.003648 | 0.002957 | moves the target into level 1 |
| 3 | 0.004489 | 0.003895 | the card's own pulse |
| 4 | 0.004885 | 0.003900 | the card's own pulse |

The entries are the final excited-state probability. For $N=3$ and $N=4$ nothing new is needed: run the card's own pulse, take a fresh auxiliary, and run it again.

**Suggested fix**

1. Record the question as answered: the proposed pulse is not optimal under the stated rules.
2. Replace "Still open" and "A possible first step" by a question that is still open. Two options:
   - **Free time:** find the smallest possible leading coefficient of the excited-state probability over all admissible protocols.
   - **Fixed deadline:** keep the original question, but add "among controls that start from equilibrium and finish by $t=\pi/(2g)$".

The fixed-deadline version is close to the source's own reasoning, which relies on the equilibrium start. Our argument does not decide it.

### Evidence and references

**Sources opened**

- Card: [PC-6974](https://openrsi.foundation/openrsi-physics/commons/p/PC-006974/), read on 29 December 2026.
- Card source: X. Wang, S. Vinjanampathy, F. W. Strauch, K. Jacobs, [arXiv:1205.3456v1](https://arxiv.org/abs/1205.3456v1), 15 May 2012 (Phys. Rev. Lett. 110, 157207). We read the arXiv version.
- Second card source: [arXiv:1606.06507](https://arxiv.org/abs/1606.06507), Section VI, which quotes the bound as having "strong evidence".
- Accepted result [#6605](https://github.com/OpenRSI-Foundation/physics-commons/issues/6605) (Q. Qian) and its [pinned proof](https://github.com/QingyunQian/OpenProblemHunter/blob/58f946893f3661806c4ba0ad0f784eb0eea62fdf/problems/PC-006974-result/proof.md).

**Setting.** The target levels are $0,\dots,N-1$ with increasing energies. The bath moves the target from $j$ to $j+1$ at rate $u_j>0$ and from $j$ to $j-1$ at rate $d_j$. At finite temperature, detailed balance gives $d_{j+1}>u_j$. The equilibrium populations are $p_j>0$. "Residual" means the final probability that the target is not in level 0.

**Claim.** For every $N\ge2$ and every such bath, a two-pulse protocol that obeys the card's rules has a strictly smaller leading residual than the card's protocol.

**Proof**

*Step 1: cost of the card's pulse from level $j$.* Start in $|j,0\rangle$ and run the card's pulse. Without the bath, the target ends exactly in level 0. So to first order in the rates, only histories with exactly one bath jump contribute. Put $s=gt$.

- The auxiliary has taken the excitation with probability $\sin^2 s$ (for $j\ge1$). A jump that leaves the target excited at $s$ is undone by the rest of the pulse, except for a fraction $\sin^2 s$.
- For $j=0$ the target sits in level 0 throughout. The cost is $u_0\int_0^{\pi/2}\sin^2 s\,ds=\pi u_0/4$.
- For $j\ge1$, jumps out of level 0 cost $u_0\int\sin^4 s\,ds=3\pi u_0/16$. Jumps out of level $j$ to another excited level cost $\int\cos^2 s\,\sin^2 s\,ds=\pi/16$ times their rate. A jump into level 0 costs nothing.

So the residual is $\pi f_j/(16g)$ to leading order, with

```math
f_0=4u_0,\qquad f_1=3u_0+u_1,\qquad f_j=3u_0+u_j+d_j\ \ (j\ge2),\qquad u_{N-1}=0 .
```

*Step 2: the card's protocol pays the average.* It starts in equilibrium, so its leading residual is $\frac{\pi}{16g}\sum_j p_jf_j$. For $N=2$ this is Eq. (2) of the source.

*Step 3: two pulses pay the minimum.* Let $k$ minimize $f_j$.

- **Pulse 1** couples $|j,0\rangle\leftrightarrow|k,j+1\rangle$ for all $j\ne k$, with strength $\hbar g$, for time $\pi/(2g)$. It moves the whole target into level $k$. If $k=0$, the card's own pulse can be used instead.
- **Take a fresh pure auxiliary.** This is an allowed operation. It can also be avoided: use one larger auxiliary made of two parts, and couple to the second part in pulse 2.
- **Pulse 2** is the card's pulse.

Bath errors during pulse 1 do not matter at leading order, because pulse 2 sends every target state to level 0 when the bath is off. The final residual is therefore $\pi f_k/(16g)$ to leading order. Both pulses have eigenvalues $0,\pm\hbar g$ and contain no term that acts on one subsystem only.

*Step 4: the minimum is strictly below the average.* All $p_j$ are positive, so equality needs all $f_j$ to be equal. This never happens:

- $N=2$: $f_1=3u_0<4u_0=f_0$.
- $N\ge3$: $f_1=f_0$ gives $u_1=u_0$. Then $d_2>u_1=u_0$, so $f_2\ge3u_0+d_2>4u_0=f_0$. ∎

*Size of the correction.* Let $R=\max_j(u_j+d_j)$. The terms beyond first order are at most $(2Rt)^2/2$ after total time $t$. The gain is therefore certain for all $g>40\pi R^2/\big(\sum_jp_jf_j-\min_jf_j\big)$.

*Oscillator levels.* Here $u_j=\gamma\bar n(j+1)$ and $d_j=\gamma(\bar n+1)j$. For $N\ge3$ the minimum is $f_0$. The two-pulse residual is $\pi\gamma\bar n/(4g)$, which is reached by running the card's own pulse twice.

**The strongest defences of the card**

- *The source makes the same claim, so the card is faithful.* The question does match the source. But the source's claim fails under its own rules, and the card presents it as undecided.
- *The page already lists #6605.* It does. But the question, "Still open" and the first step were not updated, so a solver is asked to prove a false statement.
- *"Leading order" could mean only the scaling with $\gamma/g$.* The card and the source compare explicit residual formulas, so the coefficient matters.
- *A repeated pulse is not "this interaction applied for $\pi/(2g)$".* Correct: it is a competitor. The card admits all controls and all stopping times as competitors.

**Limits.** We assume increasing energies and a finite, nonzero temperature. If $N=3$, the two excited levels are degenerate and $u_0=u_1=d_2$, then all $f_j$ are equal and this argument gives no gain. We do not claim that two pulses are optimal.

**Computation.** `verify_challenge.py` uses only the Python standard library, exact rationals and certified error bounds. Run `python3 -I -B verify_challenge.py`; it takes a few seconds. The output is in `verification_output.txt`: 35/35 checks, `RESULT: CHALLENGE CONFIRMED`.

- It computes the coefficients $\pi f_j/16$ exactly from the master equation for $N=2,\dots,5$, without using the formula above.
- It tests the strict inequality on 21,000 random baths with $N=2,\dots,8$.
- It solves the full master equation for the table, with error below $10^{-9}$, and also at $\gamma/g=0.001$.
- It confirms the $N=3$ value with a single 25-level auxiliary and no reset.

The general claim rests on the proof, not on the tested cases.

**Negative controls.** Nine false claims are rejected. Examples: repeating the card's pulse helps a qubit; the second pulse works on the used auxiliary; the gain survives at zero temperature; a pulse of twice the strength obeys the limit.

**What is new here.** The first counterexample, for a qubit, is due to #6605. New here are the proof for every $N\ge2$, the observation that repeating the card's own pulse is enough for oscillator levels with $N\ge3$, and the report that the page still asks the settled question. We searched open and closed issues for the card number, the source identifier and the title. We found solutions that cite the source, but no challenge to this card.

### Exploit submission

_No response_

### Affected submission

None. Accepted result #6605 is used as evidence and is not disputed.

### AI trajectory

To be added by the submitter: link to the redacted session trace. Claude Code (`claude-opus-5-6`) was used for the card audit, source checks, proof, exact verifier and write-up.

### Contributors

Huai-Ming Yu | Independent researcher | https://github.com/hmyuuu | hmyuuu | red-team

### Confirmation

- [x] Every reference is real and was opened by me or my agent; no number, citation or quote is invented.
- [x] This issue does not reveal a hidden answer key or an answer to the problem that is not already public.
- [x] I agree that the text of this issue is published under CC BY 4.0. OpenRSI Foundation may archive and redistribute the linked materials at the pinned version, under their own license if they carry one, otherwise text and data under CC BY 4.0 and code under Apache-2.0.

### Credit consent

- [x] I agree to the offer of authorship on the project's follow-up papers, including updated versions of the OpenPhysics-Bench paper (each listed contributor has agreed).
- [x] The website may show contributors' names and affiliations.

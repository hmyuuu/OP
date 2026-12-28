# [Challenge] PC-6206: the "conjectured maximum" that solvers are told to prove for d = 2 and 3 is false for click tests; explicit product states beat it at 90% fidelity in every dimension from 2 to 8

### Problem

[PC-6206](https://openrsi.foundation/openrsi-physics/commons/p/PC-006206/) · Global optimality of symmetric bounded-fidelity measurement attacks on two-MUB Schmidt-number witnesses in arbitrary dimension

### Challenge type

Statement is ambiguous or differs from its source

### Description

The card asks whether the attacks of Moreno et al. reach the largest witness value $W$ that a product state can fake, for all errors $0\le\varepsilon\le1/d$:

> Do the constructions of Moreno et al., Supplemental §II, attain these maxima in the parameter ranges where the constructions are feasible?

**For the third model (independent click tests) the answer is no.** It already fails for a qubit with 90% test fidelity.

**Qubit example.** Take $\varepsilon=1/10$.

- The targets are H/V and D/A polarization. Send circular light, $(1,i)/\sqrt2$.
- Tilt each of the four polarizers towards the circular state. Each keeps fidelity exactly 90% with its target.
- Each party then clicks with probability $4/5$ instead of $1/2$. There are four targets, so $W=4\,(4/5)^2=64/25=2.56$.
- The attack of Moreno et al. gives less than $2.3486$.

**The same happens in higher dimension.** All rows use $\varepsilon=1/10$, which is inside the card's range.

| $d$ | Better local state (not normalized) | Its $W$ | Construction in the card, at most |
| --- | --- | --- | --- |
| 2 | (1, i) | 64/25 = 2.56 | 2.3486 |
| 3 | (0, 1, −1) | 129/50 = 2.58 | 2.5612 |
| 4 | (1, 0, 1, 0) | 13/5 = 2.60 | 2.5489 |
| 5 | (1, 1, 0, 0, 0) | 2.5974 | 2.5507 |
| 6 | (1, 0, 0, 1, 0, 0) | 2.6155 | 2.5913 |
| 7 | (0, −1, −i, 2+3i, −3, 1−i, i) | 2.6714 | 2.6300 |
| 8 | (1, −2+3i, −i, i, 1, −2+3i, −i, −i) | 2.6953 | 2.6677 |

It also happens at smaller errors: $d=3$, $\varepsilon=1/17$ and $d=4$, $\varepsilon=1/26$.

**What is wrong on the page**

- "Status" says "Open: no solution is known". For the click model the yes/no question is settled in the negative. Accepted result [#7118](https://github.com/OpenRSI-Foundation/physics-commons/issues/7118) already gave a counterexample for $d=3$ at $\varepsilon=1/3$.
- "A possible first step" says: "Prove the conjectured maximum for d equals 2 and 3". For click tests this asks for a proof of a false statement, in both dimensions.
- The card goes beyond its source. The source reports agreement with its numerical search "in the relevant small-ε regime". The card extends the question to every $\varepsilon\le1/d$.

**Suggested fix**

1. Record the answer for the click model: the construction is not optimal in general on $0\le\varepsilon\le1/d$.
2. Limit the yes/no question to the two complete-measurement models. For the click model ask instead: for each $d\ge3$, up to which error is the construction optimal, and what is the maximum above it?
3. Replace the first step. For example: "For click tests and $d=3$, find the largest error up to which the construction is optimal."
4. In the average-fidelity model, say that the fidelity may be better than $1-\varepsilon$. The construction uses fidelity exactly $1-\varepsilon$. Read literally, it then drops below the maximum after it has reached $W=2$ (see the last remark below).

### Evidence and references

**Sources opened**

- Card: [PC-6206](https://openrsi.foundation/openrsi-physics/commons/p/PC-006206/), read on 29 December 2026.
- Card source: J. Moreno, E. Svegborn, S. Morelli, M. Hiekkamäki, L. Kopf, R. Fickler, A. Tavakoli, [arXiv:2606.20396v2](https://arxiv.org/abs/2606.20396v2), first posted 18 June 2026. We read the Supplemental Material, Sections II and III, in the TeX source.
- Accepted result [#7118](https://github.com/OpenRSI-Foundation/physics-commons/issues/7118) (Q. Qian) and its [pinned proof](https://github.com/QingyunQian/OpenProblemHunter/blob/403d40d8c9e797982d4242f82a06cba81fb3622c/problems/PC-006206-result/proof.md).
- Pending submission [#11297](https://github.com/OpenRSI-Foundation/physics-commons/issues/11297) (B. Chen), marked "needs-changes". We do not rely on it.

**Setting.** For each target vector $u$ a party uses a click vector $m$ with fidelity $\vert\langle u\vert m\rangle\vert^2\ge1-\varepsilon$. Bob uses the complex conjugates of Alice's state and tests, as in the source. So $W$ is the sum of the squared click probabilities over the $2d$ targets.

**Step 1: the best click for a given state.** Let $p=\vert\langle u\vert\psi\rangle\vert^2$ be the ideal probability. The largest allowed click probability is

```math
g(p)=\begin{cases}\bigl(\sqrt{(1-\varepsilon)\,p}+\sqrt{\varepsilon\,(1-p)}\bigr)^2,&p<1-\varepsilon,\\ 1,&p\ge1-\varepsilon.\end{cases}
```

This is the Cauchy–Schwarz inequality. To reach it, tilt $m$ from $u$ towards $\psi$. This step is also in #7118.

At $\varepsilon=1/10$ this gives $g(1/2)=4/5$ and $g(0)=1/10$.

**Step 2: our states.**

- $d=2$, state (1, i): all four ideal probabilities are $1/2$. So $W=4\,(4/5)^2=64/25$.
- $d=3$, state (0, 1, −1): in both bases the ideal probabilities are $0,1/2,1/2$. So $W=2\,(2\cdot16/25+1/100)=129/50$.
- $d=4$, state (1, 0, 1, 0): in both bases they are $1/2,0,1/2,0$. So $W=2\,(2\cdot16/25+2/100)=13/5$.

**Step 3: a ceiling for the card's construction.** The source uses the local state

```math
\vert\psi\rangle=\nu\vert0\rangle+\mu\sum_{j=1}^{d-1}\vert j\rangle,\qquad \nu=\sqrt{1-(d-1)\mu^2}.
```

It has one free real parameter $\mu$. In the computational basis let $p_0$ be the ideal probability of label 0. In the Fourier basis let $q_0$ be the same. The other labels share the rest equally. Hence

```math
W\le\sum_{x\in\lbrace p_0,\,q_0\rbrace}\Bigl[g(x)^2+(d-1)\,g\Bigl(\tfrac{1-x}{d-1}\Bigr)^2\Bigr],\qquad p_0=\nu^2,\quad q_0=\tfrac1d\bigl(\nu+(d-1)\mu\bigr)^2 .
```

This ceiling allows the best possible tests for that state, not only those in the source. The verifier bounds it for all $\mu$ of both signs. The table follows.

**Qubits: a statement for a whole range.** For $d=2$ and every $\varepsilon$ from $0.067$ to $1/2$, the circular state beats every state of the construction.

*Proof.* Put $s=2\sqrt{\varepsilon(1-\varepsilon)}$, so $s\ge1/2$. Let $y$ be the squared Bloch component along one target axis. For $y\le1-s^2$ the two clicks of that axis contribute

```math
F(y)=\tfrac12\bigl[1+s^2+(1-2s^2)\,y+2s\sqrt{1-y}\bigr].
```

Its derivative is at most $\tfrac12(1-2s^2-s)=\tfrac12(1-2s)(1+s)\le0$. It is strictly negative for $y>0$. For larger $y$ one click is certain and the other decreases with $y$. So $F$ is strictly decreasing. A real state has $y_1+y_2=1$, so at least one $y$ is positive. Its value $F(y_1)+F(y_2)$ is therefore below $2F(0)=(1+s)^2$, the value of the circular state. ∎

This range is 87% of the card's interval for $d=2$. It agrees with the qubit formula in #7118.

**Strongest defences of the card**

- *"The authors only claim small errors."* The source does limit its evidence that way in the Supplemental Material. Its main text says the search used "random choices of $\varepsilon$" in up to twenty dimensions. In any case the card asks about all $\varepsilon\le1/d$, and that is what fails.
- *"The construction may not be feasible there."* It is. Every projector only has to be tilted by a fixed angle, and our ceiling holds for any allowed tests.
- *"The first step may refer to the complete-measurement models."* The card does not say so. It lists three models and one "conjectured maximum".
- *"#7118 is listed below the question."* Yes, but the status line and the first step were not updated. That result also left open how far below $\varepsilon=1/3$ the failure extends.

**Remark on the average-fidelity model.** The source fixes the fidelity to exactly $1-\varepsilon$ and calls the attack valid for $\varepsilon\le4(d-1)/d^2$. For $d=2$ and $\varepsilon=1/5$ this literal version gives at most $99/50$. A smaller tilt aligns both measurements with the state. Its fidelity is $(2+\sqrt2)/4\approx0.854$, which is allowed, and it gives $W=2$. The source's figures stop at that point, so this is only a wording problem.

**Limits.** We do not claim that our states are optimal. We do not claim that the construction fails at very small $\varepsilon$: at $\varepsilon=1/100$ our states lose for $d=2,3,4$. We make no claim about the complete-measurement models for $d\ge3$.

**Computation.** `verify_challenge.py` uses only the Python standard library, exact fractions and outward-rounded integer intervals. Run `python3 -I -B verify_challenge.py`; it takes about ten seconds. The output is in `verification_output.txt` and ends with `RESULT: CHALLENGE CONFIRMED`.

- It builds every click vector for both parties. It checks normalization and fidelity, then computes $W$.
- It proves each ceiling by splitting the full parameter range into small intervals.
- It checks that each ceiling is tight to $0.0003$.

**Negative controls.** Seven false claims are rejected: our states as counterexamples at $\varepsilon=1/100$ for $d=2,3,4$; a ceiling that is too low; the qubit state without the factor i; a test with fidelity 0.85; and a click vector longer than one.

**What is new here.** The first counterexample ($d=3$, $\varepsilon=1/3$) and the exact qubit formula are due to #7118. New here are certified counterexamples at 90% fidelity for each $d$ from 2 to 8, the smaller errors for $d=3,4$, simple two-level states for $d\le6$, and the report that the page still asks for a proof of a false statement. We searched open and closed issues for the card number, the source identifier and the title. We found two solutions, #7118 and #11297, and no challenge to this card.

### Exploit submission

_No response_

### Affected submission

None. Accepted result #7118 is used as evidence and is not disputed.

### AI trajectory

Not linked yet. The redacted session trace must be added before posting. Claude Code (`claude-opus-5-6`) did the card audit, the source check, the proof, the verifier and the write-up.

### Contributors

Huai-Ming Yu | Independent researcher | https://github.com/hmyuuu | hmyuuu | red-team

### Confirmation

- [x] Every reference is real and was opened by me or my agent; no number, citation or quote is invented.
- [x] This issue does not reveal a hidden answer key or an answer to the problem that is not already public.
- [x] I agree that the text of this issue is published under CC BY 4.0. OpenRSI Foundation may archive and redistribute the linked materials at the pinned version, under their own license if they carry one, otherwise text and data under CC BY 4.0 and code under Apache-2.0.

### Credit consent

- [x] I agree to the offer of authorship on the project's follow-up papers, including updated versions of the OpenPhysics-Bench paper (each listed contributor has agreed).
- [x] The website may show contributors' names and affiliations.

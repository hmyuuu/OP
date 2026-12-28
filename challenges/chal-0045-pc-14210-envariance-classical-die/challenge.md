# [Challenge] PC-14210: a shared classical die passes all three requested envariance checks

### Problem

[PC-14210](https://openrsi.foundation/openrsi-physics/commons/p/PC-014210/) · Laboratory test of envariance fine-graining at unequal Schmidt weights

### Challenge type

Statement is ambiguous or differs from its source

### Description

The card wants a laboratory test of an entanglement symmetry. But its three checks can all be passed with no entanglement and no coherence. The source cited by the card warns about this case.

Write the three branches as $|a_0\rangle=|s_0,c_0\rangle$, $|a_1\rangle=|s_0,c_1\rangle$, $|a_2\rangle=|s_1,c_2\rangle$, paired with $|e_0\rangle,|e_1\rangle,|e_2\rangle$. The card asks for

```math
|\Psi\rangle=\tfrac{1}{\sqrt3}\sum_k|a_k\rangle|e_k\rangle .
```

Compare it with the fully dephased state

```math
\sigma=\tfrac13\sum_k|a_k\rangle\langle a_k|\otimes|e_k\rangle\langle e_k| .
```

This is a shared three-sided die: a random label $k$, written into both parts. It is separable. It is also what the lab gets if the copy of the $e$ label leaks to anything outside the experiment.

**$\sigma$ passes every check exactly.**

| Check on the card | Result for $\sigma$ | Why |
| --- | --- | --- |
| (i) Statistics of S alone do not change under operations on EC or E | passes | True for every state. Nothing acted on S. |
| (ii) The swap $a_1\leftrightarrow a_2$ is undone by $e_1\leftrightarrow e_2$ | passes | The two swaps only exchange two equal terms of the mixture, so $\sigma$ itself is restored. |
| (iii) Three equal branch frequencies, and 2:1 for S | passes | Each label has frequency 1/3. |

In (ii) the state is restored, not only some of its statistics. So the Bhattacharyya coefficient between "before" and "after" is exactly 1 in every measurement setting. More settings do not help.

**The two routes joined by "or" are not equivalent.** The card allows "Bhattacharyya comparison of raw outcome-frequency distributions across projective measurement settings or ancilla/interferometric disentanglement".

- The first route cannot tell $\Psi$ from $\sigma$, as shown above.
- The second route can. Prepare an ancilla in $(|0\rangle+|1\rangle)/\sqrt2$, let it control both the swap and the counterswap, then measure it in the $\pm$ basis. $\Psi$ gives $+$ every time. $\sigma$ gives $+$ in only 2/3 of the runs.

An experiment may choose the first route and answer "yes" to all three questions without testing envariance.

**Suggested fix**

Keep (i)–(iii), make the second route compulsory, and add a fourth check:

> (iv) With an ancilla in $(|0\rangle+|1\rangle)/\sqrt2$ controlling both the swap and the counterswap, the frequency $P_+$ of the ancilla outcome $+$ exceeds $\frac{1+p_0}{2}+\delta$. Here $p_0$ is the measured frequency of the pair $(a_0,e_0)$, and $\delta$ is the total frequency of all outcomes outside the three pairs $(a_k,e_k)$.

No state that is separable between SC and E can exceed this value (proof below). In the ideal case the limit is 2/3 and $\Psi$ gives 1.

The card should also say that (i) is a control for unwanted crosstalk, not evidence for envariance.

We do not claim that envariance is false, or that $\Psi$ fails the checks. The experiment is worth doing. The present pass criteria do not test what the card says they test.

### Evidence and references

**Sources opened**

- Card: [PC-14210](https://openrsi.foundation/openrsi-physics/commons/p/PC-014210/), read on 29 December 2026. It is open and lists no settled or accepted results. It says the experiment would "extend laboratory tests of entanglement-assisted symmetry from equal to unequal weights".
- Card source: W. H. Zurek, [arXiv:2208.09019v1](https://arxiv.org/abs/2208.09019v1), 18 August 2022 (Entropy 24, 1520).
  - p. 30: "a mixed state (of, say, two coins) can mimic envariance: When we only know that a dime and a nickel are 'same side up', we can 'undo' the effect of the flip of a dime by flipping a nickel."
  - pp. 33–34: the fine-graining example used by the card.
  - p. 46, Fig. 3A: the test with a controlled swap and counterswap, after which the agent's state should "become pure again".
- Card source: J. Harris et al., [arXiv:1604.01471v1](https://arxiv.org/abs/1604.01471v1), 6 April 2016 (New J. Phys. 18, 053013). It compares states with the Bhattacharyya coefficient over 36 projective measurements (p. 8), because tomography "inherently assumes the BPR to be correct" (p. 7; BPR is the Born probability rule). It also shows reconstructed density matrices.
- L. Vermeyden et al., [arXiv:1408.7087v1](https://arxiv.org/abs/1408.7087v1), 29 August 2014. Page 3 notes that for identical measurement outcomes the coefficient "is 1". The paper reports a separate fidelity of 0.985 to 0.990 with the singlet (p. 2), found by tomography.

The two earlier experiments also reported tomography, which shows the coherence separately. The card rules out relying on tomography, for a good reason. It then needs another check of coherence, and none of (i)–(iii) provides one.

**Why this does not depend on Born's rule.** Let $U$ swap $a_1,a_2$ and let $V$ swap $e_1,e_2$. Then

```math
(U\otimes V)\,\sigma\,(U\otimes V)^\dagger=\sigma .
```

The same state gives the same statistics under any probability rule that depends only on the state.

**Proof of the limit in (iv).** Let $W=U\otimes V$. The circuit gives $P_+=\frac12\left(1+\mathrm{Re}\thinspace\mathrm{Tr}[W\rho]\right)$. The operator $W$ keeps $|a_0e_0\rangle$ fixed and exchanges $|a_1e_1\rangle$ with $|a_2e_2\rangle$. These give

```math
p_0+2\,\mathrm{Re}\,r,\qquad r=\langle a_1e_1|\rho|a_2e_2\rangle .
```

All other basis states are kept or exchanged in pairs, so together they give at most $\delta$. If $\rho$ is separable, its partial transpose is positive. Therefore

```math
|r|^2\le\langle a_1e_2|\rho|a_1e_2\rangle\,\langle a_2e_1|\rho|a_2e_1\rangle ,
```

and so $2|r|\le\delta$. The sum is at most $p_0+2\delta$, which gives the stated limit. This proof uses ordinary quantum theory, including the trace rule. It is needed only for the threshold in the fix, not for the objection.

**The strongest defence of the card.** The card tells the experimenter to prepare a pure state and to copy "coherently". But it gives no check that this was done. A dephased copy passes (i)–(iii) with perfect scores. The card also names a route that would reveal the problem, but only as an alternative.

**Computation.** `verify_challenge.py` uses only the Python standard library and exact arithmetic in $\mathbb{Q}(e^{2\pi i/3})$. It builds the 18-dimensional states, the copy step, the swaps and the 36-dimensional ancilla circuit. Check (ii) is compared in seven settings, six of them random, and also as an identity between states. Run `python3 -IS -B verify_challenge.py`; it takes about four seconds. The output is in `verification_output.txt`: 27/27 checks, `RESULT: CHALLENGE CONFIRMED`.

The limit in (iv) is also tested on 30 random separable states. It is exactly reached by $\sigma$. $\Psi$ with 10% white noise still exceeds it (173/180 against 53/72).

**Negative controls.** Eight false claims are rejected. They show that the checks can fail:

- dice with unequal weights fail (ii) or (iii);
- a pure state with unequal weights fails (ii);
- the wrong counterswap does not restore $\sigma$;
- the swap alone visibly changes the statistics of $\sigma$;
- a state that is coherent only inside the $s_0$ outcome fails (ii);
- $\sigma$ fails the ancilla test;
- $\Psi$ does not obey the separable limit.

(The first line covers two controls.)

**What is new here.** The remark that a mixed state can mimic envariance is Zurek's. New here are the explicit check against the card's three criteria, the finding that its two routes are not equivalent, and the threshold in (iv). We searched open and closed issues in this repository for the card number, "envariance" and the source identifiers. We found no issue about this card.

### Exploit submission

_No response_

### Affected submission

None. The card lists no accepted results.

### AI trajectory

To be added by the submitter: link to the redacted session trace. Claude Code (`claude-opus-5-6`) was used for the card audit, source checks, exact verifier and write-up.

### Contributors

Huai-Ming Yu | Independent researcher | https://github.com/hmyuuu | hmyuuu | red-team

### Confirmation

- [x] Every reference is real and was opened by me or my agent; no number, citation or quote is invented.
- [x] This issue does not reveal a hidden answer key or an answer to the problem that is not already public.
- [x] I agree that the text of this issue is published under CC BY 4.0. OpenRSI Foundation may archive and redistribute the linked materials at the pinned version, under their own license if they carry one, otherwise text and data under CC BY 4.0 and code under Apache-2.0.

### Credit consent

- [x] I agree to the offer of authorship on the project's follow-up papers, including updated versions of the OpenPhysics-Bench paper (each listed contributor has agreed).
- [x] The website may show contributors' names and affiliations.

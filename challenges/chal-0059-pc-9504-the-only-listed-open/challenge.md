# [Challenge] PC-9504: The only listed open question is already answered "no", but the card still calls it open

### Problem

[PC-9504](https://openrsi.foundation/openrsi-physics/commons/p/PC-009504/) · Projective versus d-outcome simulation of Weyl–Heisenberg covariant measurements

### Challenge type

Best known result or record line is wrong: misses a better published result, or relies on one published after the problem's freeze date

### Description

The card asks one yes/no question:

> Must the two thresholds coincide for every seed in every dimension?

**The answer is no.** One counterexample settles it. The card's own accepted result [#7174](https://github.com/OpenRSI-Foundation/physics-commons/issues/7174) (25 December 2026, grade A, AI-checked) gives counterexamples in every dimension $d\ge4$. I also give a short separate proof below for $d=6,10,14,\ldots$

**The card still says the question is open.** These lines were live on 29 December 2026:

| Card field | Current text | Problem |
| --- | --- | --- |
| Status | "Open, with partial progress: special cases or weaker versions have been settled, the full problem has not." | The full question is settled. |
| Evidence that it is open | "our literature search found no solution" | The same page lists the solution. |
| Still open | "Must the two thresholds coincide for every seed in every dimension?" | This repeats the answered question word for word. |
| A possible first step | "Compute both thresholds by semidefinite programming for random qutrit and four-level seeds and look for a gap." | A four-level gap is already in #7174. |
| Already settled | Four entries, none with a counterexample | The decisive result is missing. |

A solver who follows "Still open" will repeat finished work.

**The smallest example of my proof**

| Quantity, $d=6$ | Value |
| --- | --- |
| Threshold with at most 6 outcomes | exactly 1 |
| Threshold with projective measurements | at most $\sqrt3/2\approx0.866$ |

The gap is large. It is not a numerical effect.

**Suggested fix**

1. Set the status to solved. Say that the answer is no, and that the result in #7174 is AI-checked and awaits expert confirmation.
2. Add #7174 to "Already settled".
3. Replace "Still open" with what is left. For example: "The question as posed is answered: the thresholds differ for some seeds in every $d\ge4$. Not settled here: a proof of the equality that the source reports for $d=3$, and the exact projective thresholds and largest gap for $d\ge4$."
4. Replace the first step. For example: "Prove the reported equality for all qutrit covariant seeds, or compute the exact projective threshold of the four-level seed in #7174."

There is a precedent. [PC-10977](https://openrsi.foundation/openrsi-physics/#commons/p/PC-10977) is marked solved, and its "Still open" text begins "The question as posed is answered". That followed the upheld challenge [#7691](https://github.com/OpenRSI-Foundation/physics-commons/issues/7691). Its proofs are also AI-checked and await expert confirmation.

### Evidence and references

**Sources opened**

1. The live PC-9504 page and its JSON record, on 29 December 2026. The record has `status: partially_resolved`, `checked: 2026-12-13` and the `still_open` text quoted above.
2. M. Oszmaniec, L. Guerini, P. Wittek and A. Acín, "Simulating positive-operator-valued measures with projective measurements", [arXiv:1609.06139](https://arxiv.org/abs/1609.06139) (2016). This is the source that posed the question. The Supplement, after Eq. (70), says: "We thus conjecture that for any covariant POVM, the best d-outcome simulators are already PMs."
3. Accepted result [#7174](https://github.com/OpenRSI-Foundation/physics-commons/issues/7174) by Y. Sultan Abylkairov, accepted 25 December 2026, with its [proof at the pinned commit](https://github.com/sultan11th/physics-commons-research/blob/9d1bfda1593cdb955acd5201f394eb86acfd91b6/pc-9504/proof.md). It claims $t_4=1$ and $t_{\mathrm{proj}}\le249/250$ for an explicit seed in $d=4$, and a gap in every $d\ge5$.
4. Zenodo record [10.5281/zenodo.24744541](https://doi.org/10.5281/zenodo.24744541), v1.1.0 (2 December 2026, unreviewed). I read its manuscript in the [linked repository at tag v1.1.0](https://github.com/0xVora/nonprojective-povm-d4/blob/v1.1.0/paper/manuscript.md). Theorem 2, part 1 has the operator $K$ used below.
5. [PC-10977](https://openrsi.foundation/openrsi-physics/#commons/p/PC-10977) and challenge [#7691](https://github.com/OpenRSI-Foundation/physics-commons/issues/7691), as the precedent.

**Setting.** Let $d=2m$ with $m$ odd and $m\ge3$. Since 2 and $m$ are coprime, write the basis index $j$ as the pair ($j$ mod 2, $j$ mod $m$). Then $\mathbb C^d=\mathbb C^2\otimes\mathbb C^m$. The card's $X$ and $Z$ each become a Pauli matrix on $\mathbb C^2$ times a unitary on $\mathbb C^m$.

Take four vectors that form a regular tetrahedron, and their projectors:

```math
w_1=(1,1,1),\quad w_2=(1,-1,-1),\quad w_3=(-1,1,-1),\quad w_4=(-1,-1,1),
\qquad
\phi_k=\tfrac12\Big(I+\tfrac{1}{\sqrt3}\,w_k\cdot\sigma\Big).
```

The seed is

```math
F=\frac{\phi_1\otimes I_m}{2m^2},\qquad F\ge0,\qquad \mathrm{Tr}\,F=\frac1d .
```

The Pauli matrices permute the four $\phi_k$. So every effect of the covariant measurement is $\phi_k\otimes I_m/(2m^2)$ for some $k$, and each $k$ occurs $m^2$ times.

**Claim 1. The $d$-outcome threshold is exactly 1.** Split the $d^2$ labels into $m^2$ groups by their values mod $m$. Each group has four labels, one for each $k$. For each group take the measurement with effects $\phi_k\otimes I_m/2$ on those labels and zero elsewhere. These four effects sum to $I$, and $4\le d$. The uniform mixture of the $m^2$ measurements is the target.

**Claim 2. The projective threshold is at most $\sqrt3/2$.** For a measurement $N$ with labels $g$, let $k(g)$ be the tetrahedron index of label $g$. Define

```math
T(N)=\sum_g \mathrm{Tr}\big[N_g\,(w_{k(g)}\cdot\sigma\otimes I_m)\big].
```

- The depolarized target has $T=2\sqrt3\,m\,t$.
- Let $N$ be projective. Add the projectors with equal $k$. This gives orthogonal projectors $P_1,\ldots,P_4$ with sum $I$.
- Set $A_1=P_1+P_2-P_3-P_4$, $A_2=P_1-P_2+P_3-P_4$ and $A_3=P_1-P_2-P_3+P_4$. They commute, their squares are $I$, and $A_1A_2=A_3$.
- Then $T(N)=\mathrm{Tr}(XA_1+YA_2+ZA_3)$. Here $X,Y,Z$ are the Pauli matrices on $\mathbb C^2$, times $I_m$.

Now use the Hermitian operator from source 4:

```math
K=X-A_1+\tfrac{1+i}{2}\,YA_3+\tfrac{1-i}{2}\,A_3Y,
\qquad
0\le\mathrm{Tr}\,K^2=6m-2\,T(N).
```

So $T(N)\le3m$ for every projective measurement, and also for every mixture of them. Hence $2\sqrt3\,m\,t\le3m$, which gives $t\le\sqrt3/2<1$. The two thresholds differ.

**A second proof that the projective threshold is below 1.** It does not use $K$.

1. Suppose a mixture of projective measurements gives the target at $t=1$. Each term is then supported inside the ranges of the target effects.
2. So the grouped projectors have the form $P_k=\phi_k\otimes Q_k$, with projectors $Q_k$ on $\mathbb C^m$.
3. The $P_k$ are mutually orthogonal, but $\mathrm{Tr}(\phi_k\phi_l)=1/3\ne0$ for $k\ne l$. So the $Q_k$ are mutually orthogonal, and their ranks sum to at most $m$.
4. The $P_k$ must sum to $I$, which has rank $2m$. This is a contradiction.

The set of mixtures of projective measurements with these labels is compact. So the largest feasible $t$ is attained, and it is below 1.

**Strongest defences of the card**

- *"The page already lists #7174."* Yes, but the status line, "Evidence that it is open", "Still open" and the first step all contradict it.
- *"#7174 is only AI-checked."* The proof above is separate and fits on one page. PC-10977 is marked solved on AI-checked proofs too.
- *"The case $d=3$ remains."* The question asks about every seed in every dimension, so one dimension is enough to answer it. The case $d=3$ is a new, narrower question.
- *"Status partially resolved is correct."* It would be correct if some of the posed question remained. The posed question is a single yes/no question.

**Limits**

- My proof covers $d=2m$ with $m$ odd and $m\ge3$. I do not prove the other dimensions. For those I cite #7174. I read its proof and checker, but I did not re-run the checker.
- The bound $\sqrt3/2$ is an upper bound. I do not claim that it is the exact threshold for these seeds.
- I do not check the $d=3$ equality that the source reports.

**Computation.** `verify_challenge.py` uses only the Python standard library and exact arithmetic. It runs in about 2 seconds.

- It builds the seed and all $d^2$ effects for $d=6,10,14$ in an exact cyclotomic field.
- It checks normalization, covariance, the four-outcome mixture and the witness value.
- It checks the identity for $\mathrm{Tr}\,K^2$ symbolically, so that part holds for every $m$ and every projective measurement.
- Result: 28 of 28 checks pass, including the 6 negative controls.

**Negative controls.** Each of these is correctly rejected:

1. $d=2$: four nonzero effects are more than $d$.
2. $d=4$: 2 and 2 are not coprime, so the product seeds do not give four repeated effects.
3. Wrong label groups: the components do not sum to $I$.
4. A changed coefficient in $K$: the trace identity fails.
5. The mirror-image tetrahedron: the signs do not match.
6. A seed with orthogonal projectors: the rank argument does not apply.

**What is new here.** The counterexample is not new. #7174 has the general result. Its proof notes also say that source 4 gives $d=6,10,14,\ldots$ in a few lines, and the operator $K$ is from source 4. This challenge reports the wrong card fields, writes the short argument out in full, adds the rank proof and supplies an exact check. A search of open and closed issues on 29 December 2026 found no earlier challenge to PC-9504.

### Exploit submission

_No response_

### Affected submission

None. Accepted result #7174 is used as evidence and is not disputed.

### AI trajectory

An AI agent (Claude Code, `claude-opus-5-6`) did the card audit, source reading, proof write-up and verifier. The redacted session trace is not linked yet.

### Contributors

Huai-Ming Yu | Independent researcher | https://github.com/hmyuuu | hmyuuu | red-team

### Confirmation

- [x] Every reference is real and was opened by me or my agent; no number, citation or quote is invented.
- [x] This issue does not reveal a hidden answer key or an answer to the problem that is not already public.
- [x] I agree that the text of this issue is published under CC BY 4.0. OpenRSI Foundation may archive and redistribute the linked materials at the pinned version, under their own license if they carry one, otherwise text and data under CC BY 4.0 and code under Apache-2.0.

### Credit consent

- [x] I agree to the offer of authorship on the project's follow-up papers, including updated versions of the OpenPhysics-Bench paper (each listed contributor has agreed).
- [x] The website may show contributors' names and affiliations.

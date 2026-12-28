# [Challenge] PC-9857: A trivial or duplicated setting passes the "every setting counts" test

### Problem

[PC-9857](https://openrsi.foundation/openrsi-physics/commons/p/PC-009857/) · Bell nonlocality of a prescribed incompatible measurement family

### Challenge type

Statement is ambiguous or differs from its source

### Description

The card asks which realizations of a joint measurability hypergraph $J$ are "Bell-violating". It wants violations that "genuinely use every measurement setting" (summary). To enforce this, the statement requires a violated linear Bell inequality "in such a way that none of Alice's v settings can be eliminated from the Bell functional using normalization and no-signalling (**equivalently, the violation is not an input-lifting from a proper subset of Alice's settings**)".

This clause does not do its job. It tests how the inequality is written, not whether the setting matters. The word "equivalently" is wrong for the violation itself.

**1. Two counterexamples.** Use the state $(|00\rangle+|11\rangle)/\sqrt2$. Alice's settings 1 and 2 are the Pauli measurements $Z$ and $X$. Bob measures along $(z,x)=(3/5,4/5)$ and $(-3/5,4/5)$. Settings 1 and 2 alone give $S=14/5>2$ for the CHSH expression $S=E_{11}+E_{21}+E_{22}-E_{12}$.

| Alice's setting 3 | Violated inequality that depends on setting 3 | Value | Card's clause |
|---|---|---:|---|
| Trivial: $\lbrace 0,I\rbrace$, outcome 1 always occurs | $S+p_A(1\vert 3)\le 3$ | $19/5$ | passes |
| Exact copy of setting 1: $Z$ | $S$ with setting 1 replaced by the average of settings 1 and 3, $\le 2$ | $14/5$ | passes |

In both cases setting 3 cannot be eliminated from the functional. But setting 3 adds nothing. Its data follow from the data of the other settings. Delete it, and the same violation $14/5$ remains.

**2. The clause is almost empty.** Take any measurements for Alice with at least two outcome labels (0, 1, …) per setting. If they can violate any Bell inequality at all, they pass the clause. Proof: let the violation exceed the local bound by $\gamma>0$. For each setting $x$ that can be eliminated, add $\delta_x\thinspace p_A(1\vert x)$ with $0<\delta_x\le\gamma/(4v)$. Every setting now counts. The value and the local bound each move by at most $\gamma/4$, so the inequality is still violated.

So the "every setting" condition excludes only settings with a single label. Even this depends on notation. The trivial measurement written as $\lbrace I\rbrace$ always fails, and the same measurement written as $\lbrace 0,I\rbrace$ passes. The hypergraph $J$ plays no role beyond being nontrivial.

**3. The source rejects a case that the card accepts.** The source is Yadavalli, Andrejic and Kunjwal, arXiv:2008.10100v3.

- Definition 5 (p. 3) asks for "v non-redundant settings for Alice". The card drops "non-redundant". A copy of another setting is redundant.
- On p. 4 the authors give trivial measurements $\lbrace 0,1\rbrace$ to the extra settings. They still have $I_{vv22}>0$, and this functional depends on all $v$ settings. They say this "is really just" the smaller violation "(since v − N settings are trivial on each side), so it is not (yet) a Bell-violating realization of J". The card's clause accepts this case.

We checked $v=3$. $I_{3322}\le0$ is a facet that depends on all three settings. The realization $(Z,X,\lbrace 0,I\rbrace)$ gives $I_{3322}=1/5$, which is exactly $I_{2222}$ of settings 1 and 2. So asking for a violated **facet** that uses every setting does not repair the card either.

The source is not fully precise. On p. 2 it explains "contribute" as "a non-constant function of the outcome probabilities", which has the same weakness. The card turned this loose phrase into its formal rule and lost the intended exclusion.

**Suggested fix**

Test the data, not the functional. For example:

> Alice's realization is Bell-violating for $J$ if some state and some measurements for Bob give a nonlocal $P(a,b|x,y)$ that becomes local when any one of Alice's settings is deleted.

- Both counterexamples then get the answer "no". More generally, a setting that is a classical post-processing of another setting can never be necessary.
- The answer no longer depends on empty labels.
- The card's entry point is unaffected. If only the full set of settings is incompatible, every deletion leaves a compatible set, so any violation passes both tests.
- Delete "(equivalently, …)", or say that it describes only the form of the inequality.
- Check the "settled" line that quotes Theorem 1 against the new definition. The source's construction gives a trivial measurement to any setting that belongs to no minimal incompatible set.

If the literal clause is what the maintainers want, the card should say that it means only "can violate some Bell inequality, with at least two labels per setting". It should then list [#2859](https://github.com/OpenRSI-Foundation/physics-commons/issues/2859) as the answer submitted for that reading.

We have not solved the repaired question.

### Evidence and references

- Card text: [PC-9857](https://openrsi.foundation/openrsi-physics/commons/p/PC-009857/), read on 28 December 2026.
- Source: S. A. Yadavalli, N. Andrejic, R. Kunjwal, [arXiv:2008.10100v3](https://arxiv.org/abs/2008.10100v3), 20 November 2024; published as [Phys. Rev. A 110, L060201](https://doi.org/10.1103/physreva.110.l060201), 10 December 2024. We read the arXiv version: p. 2 (input-lifting), Definition 5 (p. 3), p. 4 (trivial settings) and Eq. (13) ($I_{vv22}$).
- Accepted result [#2859](https://github.com/OpenRSI-Foundation/physics-commons/issues/2859), 18 December 2026, and its [proof](https://github.com/DTitovAI/physics-commons-research/blob/51eaa553a2d889f3a3939555df917f9f10df6cb3/pc-9857-bell-operators/proof.md), Section 5.
- Accepted result [#9172](https://github.com/OpenRSI-Foundation/physics-commons/issues/9172), 26 December 2026. It uses the stronger condition that the data become local when Alice inputs are deleted.

**What is new here.** #2859 already has a perturbation argument like the one in point 2, and it notes that the clause says nothing about proper restrictions of the data. It uses this to solve the literal reading. It does not report the clause as an error. New here are the two counterexamples, the dependence on empty labels, the conflict with p. 4 of the source, and the check that a facet condition also fails.

**Why a post-processed setting is never necessary.** Let setting 3 have $p(a_3|a_1)$ as a classical post-processing of setting 1. Suppose the data without setting 3 have a local model. In each run of that model, draw $a_3$ from $p(a_3|a_1)$. This gives a local model for all the data. So if the full data are nonlocal, the data without setting 3 are nonlocal too. A constant outcome is a special case.

**Computation.** `verify_challenge.py` uses only the Python standard library and exact rational arithmetic. It builds all data from the operators. It finds local bounds by listing all deterministic strategies. It decides elimination in two ways: by changing one setting's answer, and by building the functional without that setting. It proves that $I_{3322}\le0$ is a facet by exact rank (polytope dimension 15, face dimension 14). Run `python3 -IS -B verify_challenge.py`. It takes under one second. The output is in `verification_output.txt`: 29/29 checks, `RESULT: CHALLENGE CONFIRMED`.

**Negative controls.** All are rejected: plain lifted CHSH; CHSH with nonzero but removable coefficients on setting 3; a compatible set of measurements; an unentangled state; visibility exactly $5/7$, where the excess is zero; a wrong local bound; a perturbed CHSH claimed as a facet; $I_{3322}$ with one wrong coefficient; and $(Z,X,X)$ claimed as a copy of setting 1.

### Exploit submission

_No response_

### Affected submission

None is invalidated. [#2859](https://github.com/OpenRSI-Foundation/physics-commons/issues/2859) answers the literal reading and should be labelled that way. [#9172](https://github.com/OpenRSI-Foundation/physics-commons/issues/9172) already uses the stronger deletion condition.

### AI trajectory

Claude Code (`claude-opus-5-6`) made the card audit, the issue and literature check, the derivations, `verify_challenge.py` and this text. A redacted session trace is not linked yet.

### Contributors

Huai-Ming Yu | Independent researcher | https://github.com/hmyuuu | hmyuuu | red-team

### Confirmation

- [x] Every reference is real and was opened by me or my agent; no number, citation or quote is invented.
- [x] This issue does not reveal a hidden answer key or an answer to the problem that is not already public.
- [x] I agree that the text of this issue is published under CC BY 4.0. OpenRSI Foundation may archive and redistribute the linked materials at the pinned version, under their own license if they carry one, otherwise text and data under CC BY 4.0 and code under Apache-2.0.

### Credit consent

- [x] I agree to the offer of authorship on the project's follow-up papers, including updated versions of the OpenPhysics-Bench paper (each listed contributor has agreed).
- [x] The website may show contributors' names and affiliations.

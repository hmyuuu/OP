# [New problem] Can two qutrits always reach the quantum precision limit without communication?

### Field

Quantum metrology — quantum Fisher information under local measurements.

### Statement

Alice and Bob share a pure state of two qutrits, $`|\psi_\theta\rangle\in\mathbb C^3\otimes\mathbb C^3`$. It depends smoothly on one real parameter $\theta$. They want to estimate $\theta$ near a known value $`\theta_0`$.

A **local measurement** (LM) is a pair of finite POVMs, $`E_1,\dots,E_k`$ for Alice and $`F_1,\dots,F_l`$ for Bob. Both POVMs are fixed in advance. There is no communication during the measurement. The outcome probabilities are $`p_{ij}(\theta)=\langle\psi_\theta|E_i\otimes F_j|\psi_\theta\rangle`$.

The LM **reaches the quantum limit** if its classical Fisher information tends to the quantum Fisher information $`F_Q`$ as $`\theta\to\theta_0`$:

```math
\lim_{\theta\to\theta_0}\sum_{ij}\frac{\bigl(\partial_\theta p_{ij}\bigr)^2}{p_{ij}}=F_Q(\theta_0).
```

**Does every such two-qutrit state, with $`F_Q(\theta_0)>0`$, have an LM that reaches the quantum limit?**

**Equivalent algebraic form.** Let $`|\psi\rangle=|\psi_{\theta_0}\rangle`$. Let $`|\phi\rangle`$ be the part of $`\partial_\theta|\psi_\theta\rangle`$ orthogonal to $`|\psi\rangle`$. It is enough to use rank-one POVMs, $`E_i=|e_i\rangle\langle e_i|`$ and $`F_j=|f_j\rangle\langle f_j|`$. The vectors need not have unit length. The LM reaches the quantum limit if and only if

```math
\mathrm{Im}\bigl[\langle\psi|e_if_j\rangle\langle e_if_j|\phi\rangle\bigr]=0\qquad\text{for all } i,j .
```

So the question is: do such POVMs exist for every pair of nonzero orthogonal vectors $`\psi,\phi\in\mathbb C^3\otimes\mathbb C^3`$?

**Finite form** (proved in `sources.md`). The answer is "yes" if and only if every state has such an LM with at most $k+l\le 9$ outcomes. Since $k,l\ge3$, only the types (3,6), (4,5), (5,4) and (6,3) must be considered. It is enough to prove this for a dense set of states.

### Best known result

**Published.**

- With one-way communication the answer is yes, for all pure states [1].
- Zhou, Zou and Jiang [1] (2020) solve the condition above for a qubit and a qudit, with projective measurements. For two qutrits they give one state for which no projective LM works, but an LM with 3 + 4 outcomes does. They write: "It is an interesting open question to classify" bipartite pure states "by the existence of the QCRB-saturating LM."
- Liu, Yang, Shi and Yu [2] (2025) show that two-qubit pure states always have an optimal LM. This can fail for three qubits. They name the extension to qudits as future work.
- Miyazaki and Akibue [3] (2024) find optimal product measurements from conjugation symmetry. By their Theorem 3, this method gives a product basis, so a projective LM. It cannot handle the two-qutrit example in [1].

| System | Projective LM always enough? | Some LM always enough? |
|---|---|---|
| qubit + qubit | yes [1,2] | yes [1,2] |
| qubit + qudit | yes [1] | yes [1] |
| **qutrit + qutrit** | no [1] | **open** |
| three qubits | no [2] | no [2] |

**A note on the definition.** In [1], an outcome with $p=0$ at $`\theta_0`$ must satisfy an extra condition. With that strict rule, some two-qubit states already fail. The limit in the statement above removes this artefact, as in [2].

**Derived for this proposal** (proofs in `sources.md`).

- The finite form above.
- The failure of projective LMs is not a rare accident. It holds on an open set of two-qutrit states.
- If a state has no optimal LM, then its loss is strictly positive. No sequence of LMs can approach the quantum limit.
- A projective LM exists for every state in these four classes:
  1. $`\mathrm{Tr}_A`$ or $`\mathrm{Tr}_B`$ of $`i(|\phi\rangle\langle\psi|-|\psi\rangle\langle\phi|)`$ is zero;
  2. $`\psi`$ has Schmidt rank at most 2;
  3. $`\psi`$ is maximally entangled;
  4. a real combination $`a\psi+b\phi`$ satisfies 2 or 3.

**Numerical evidence for "yes" (not a proof).**

| Test set | States | No projective LM found | No LM found |
|---|---|---|---|
| random, extreme and near-example states | 1,252 | 201 | 0 |
| random and near-example states, 3 + 4 outcomes only | 3,061 | 57 | 0 |

For the example in [1], the best projective LM that I found gives 94.49% of $`F_Q`$. The LM with 3 + 4 outcomes gives 100%.

**Why counting does not settle this.** An LM with 3 + 4 outcomes has 17 free real parameters. It must satisfy 11 independent real equations. But projective LMs also have more parameters than equations (12 against 8), and they fail on an open set. Real equations can have no solution. A proof must exclude this for every state.

### Why it matters

An optimal measurement often needs entangling gates or fast feed-forward between the sensors. This question asks if two separated sensors can drop the feed-forward at no cost. For two qubits they can. For three qubits they cannot. Two qutrits are the smallest open bipartite case. A "yes" means that non-projective local measurements replace communication. A "no" gives the smallest pure two-party sensor for which communication has a metrological value.

### How an answer can be checked

**Answer "yes".** Submit a proof that covers all pairs $`\psi,\phi`$. A proof for a dense set is enough. An explicit construction of the POVMs can be tested on any rational state.

**Answer "no".** Submit one state with exact entries, and a proof that no LM exists for it. If the linear map $L$ in `sources.md` is invertible for this state, then only the four types above must be excluded. This is a finite polynomial system on a compact set. A sum-of-squares or interval certificate can be checked by a program. A failed numerical search is not a proof.

Two commands help to test a claim. Both use exact arithmetic:

- `python3 -I -B verify_proposal.py --lm FILE` checks an LM for a given state. An accepted file refutes a claimed counterexample.
- `python3 -I -B verify_proposal.py --state FILE` tests if a state is in a solved class. It covers class 1, class 2 and the class 2 part of class 4.

**Partial results.** These help, but do not settle the question:

- a proof that 3 + 4 outcomes are enough, or a state that needs more;
- a proof for all diagonal pairs $`\psi=\sum_i a_i|ii\rangle`$, $`\phi=\sum_i b_i|ii\rangle`$;
- a proof for all states near the example in [1].

**What the default run checks.** It runs 37 checks. It verifies the example of [1] exactly, with the steps of a short proof that projective LMs fail. It verifies a second, generic state with an exact LM of 3 + 4 outcomes. It tests the identities behind the finite form and the solved classes. It rejects 11 negative controls. It uses only the Python standard library and runs in less than one second. It does not decide the question.

### Sources

1. S. Zhou, C.-L. Zou and L. Jiang, [Saturating the quantum Cramér–Rao bound using LOCC](https://doi.org/10.1088/2058-9565/ab71f8), *Quantum Science and Technology* **5**, 025005 (2020). Read as [arXiv:1809.06017v3](https://arxiv.org/abs/1809.06017). Section IV has Lemma 2, the two-qutrit example (Eq. 27) and the open question. Appendix G has the LM with 3 + 4 outcomes.
2. J.-X. Liu, J. Yang, H.-L. Shi and S. Yu, [Optimal local measurements in single-parameter quantum metrology](https://doi.org/10.1103/PhysRevA.111.022436), *Physical Review A* **111**, 022436 (2025). Read as [arXiv:2310.00285v2](https://arxiv.org/abs/2310.00285). It has the condition with the limit rule (Eq. 7), the two-qubit result and a three-qubit state with no optimal LM.
3. J. Miyazaki and S. Akibue, [Non-locality of conjugation symmetry: characterization and examples in quantum network sensing](https://doi.org/10.1088/1367-2630/ad4208), *New Journal of Physics* **26**, 053017 (2024). Read in part as [arXiv:2309.12523v2](https://arxiv.org/abs/2309.12523). It characterizes two-qubit conjugations. It says that its computable test does not generalize to higher dimensions.
4. J. Yang, S. Imai and L. Pezzè, [A geometric criterion for optimal measurements in multiparameter quantum metrology](https://arxiv.org/abs/2601.21801), arXiv:2601.21801v1 (January 2026). Read in part. It treats joint single-copy measurements for several parameters. It does not treat the two-qutrit question.

Source [1] asks for the general classification. No source that I read singles out the two-qutrit yes/no question. I found no answer in the literature (searched 29 December 2026).

### Materials

To be pinned at submission: `proposal.md`, `sources.md`, `duplicate_check.md`, `verify_proposal.py`, `verification_output.txt`.

### Tools used

Claude Code (`claude-opus-5-6`) for the literature check, duplicate screening, derivations, numerical search and verifier. The searches use single-threaded NumPy and SciPy. The verifier uses only the Python 3 standard library.

### AI trajectory

To be added at submission.

### Contributors

Huai-Ming Yu | Independent researcher | https://github.com/hmyuuu | hmyuuu | proposer

### Confirmation

- [x] The statement is written in my own words (or quotes are marked and attributed), and every source is real.
- [x] I agree that the text of this issue is published under CC BY 4.0. OpenRSI Foundation may archive and redistribute the linked materials at the pinned version, under their own license if they carry one, otherwise text and data under CC BY 4.0 and code under Apache-2.0.

### Credit consent

- [x] I agree to be credited as an author on OpenRSI-Physics follow-up papers according to contribution (each listed contributor has agreed).
- [x] The website may show contributors' names and affiliations.

# [New problem] Can a Fredkin gate be built from six CNOTs?

### Field

Quantum control — exact gate synthesis.

### Statement

The Fredkin gate (controlled-SWAP) acts on three qubits: a control $c$ and two targets $`t_1,t_2`$. It exchanges $`t_1`$ and $`t_2`$ when $c$ is 1, and does nothing when $c$ is 0:

```math
F=|0\rangle\langle 0|\otimes I_4+|1\rangle\langle 1|\otimes \mathrm{SWAP}.
```

A **circuit** is a finite product of CNOT gates and one-qubit gates on these three qubits.

- A CNOT may act on any ordered pair of qubits.
- One-qubit gates are arbitrary elements of $U(2)$. They cost nothing.
- There are no extra qubits, no measurements and no higher levels.

A circuit implements $F$ if its matrix equals $`e^{i\varphi}F`$ for some real $`\varphi`$. The equality must be exact.

**Is there a circuit with at most six CNOT gates that implements $F$?**

### Best known result

**The minimum is 5, 6 or 7.**

- **Upper bound 7.** The textbook circuit has 8 CNOTs. Cruz and Murta [2] (2024) save one. They call 7 optimal only "to the best of our knowledge".
- **Lower bound 5.** Yu and Ying [3] (2015) prove that $F$ needs five two-qubit gates, even if these gates are arbitrary. So it needs at least five CNOTs.
- **The question is open in print.** Shende and Markov [1] (2009) prove that the Toffoli gate needs exactly six CNOTs. They then write that "the CNOT-cost of the controlled-swap (Fredkin gate) remains unresolved."

| Gate | Fewest CNOTs |
|---|---|
| SWAP | 3 [4] |
| Peres | 5 [1] |
| Toffoli | 6 [1] |
| **Fredkin** | **5, 6 or 7** |

Song, Chen and Hu [5] (2021) say that five CNOTs and local gates suffice for $F$. They cite the circuit of Liu and Wei [6]. That circuit uses a third level of one particle, so it is not a circuit in the sense above.

**Derived for this proposal** (proofs in `sources.md`).

- In every circuit for $F$, each of the three qubits takes part in at least three CNOTs. This gives a second, short proof of the lower bound 5.
- If the control takes part in exactly three CNOTs, then at least three more CNOTs act between $`t_1`$ and $`t_2`$.
- So a five-CNOT circuit has only one possible shape: two CNOTs on $`(c,t_1)`$, two on $`(c,t_2)`$ and one on $`(t_1,t_2)`$.
- There is an explicit six-CNOT circuit for a close relative of $F$. It implements $`F\,e^{\pm i(\pi/8) Z\otimes Z\otimes Z}`$ exactly. Its process fidelity with $F$ is $`\cos^2(\pi/8)=(2+\sqrt2)/4\approx0.8536`$.

**Numerical evidence for "no" (not a proof).** The process fidelity is $`|\mathrm{Tr}(F^\dagger U)|^2/64`$. I minimized the distance to $F$ from random starting angles, over every CNOT layout that the degree rule allows.

| CNOTs | Layout classes | Random starts | Best process fidelity found |
|---|---|---|---|
| 5 | 25 (all) | 6,400 | 0.728553 $`=\cos^4(\pi/8)`$ |
| 6 | 134 (all) | 25,728 | 0.853553 $`=\cos^2(\pi/8)`$ |
| 7 | 467 (all) | 7,472 | 1 (18 layout classes) |

Three independent runs with six CNOTs gave the same best value. The same code finds the six-CNOT Toffoli circuit in 15 layout classes.

**Why the known proofs do not settle this.** The Toffoli gate is diagonal after a one-qubit basis change. The proof in [1] uses this on all three qubits. The Fredkin gate has this block structure only on its control. The general bound of [3] allows arbitrary two-qubit gates, and five of those are enough.

### Why it matters

The CNOT is usually the noisiest gate in a processor, so its count sets the error of the Fredkin gate. The Fredkin gate drives the SWAP test, which measures the overlap of two unknown states. The answer also shows if a controlled exchange is harder than a controlled-controlled NOT: the Toffoli gate needs six.

### How an answer can be checked

**Answer "yes".** Submit one circuit with at most six CNOTs. A program multiplies the matrices exactly:

`python3 -I -B verify_proposal.py --circuit FILE`

The file format is in `sources.md`. The program accepts exact entries in $`\mathbb Q(e^{i\pi/8})`$. It also has a floating-point mode for other angles. A floating-point match is evidence only, and the exact angles then need a proof.

**Answer "no".** Submit a proof that covers every layout and all one-qubit gates. The rules above leave a finite list of layouts. Each layout gives a system of real polynomial equations on a compact set. An infeasibility certificate for each system can be checked by a program. A failed numerical search is not a proof.

**Partial results.** These help, but do not settle the question:

- a proof that five CNOTs are not enough (only the shape above remains);
- a proof that excludes a class of six-CNOT layouts, for example those with exactly three CNOTs on the control;
- a proof that $`\cos^2(\pi/8)`$ is the largest process fidelity with six CNOTs. This stronger statement would give the answer "no".

**What the default run checks.** It runs 27 checks in exact arithmetic. It verifies the seven-CNOT circuit, the five- and six-CNOT near misses and the facts used in the lemmas. It counts the layouts. It rejects eight negative controls. It uses only the Python standard library and runs in less than one second. It does not decide the question.

### Sources

1. V. V. Shende and I. L. Markov, [On the CNOT-cost of TOFFOLI gates](https://doi.org/10.26421/QIC8.5-6-8), *Quantum Information and Computation* **9**(5&6), 461–486 (2009). Read as [arXiv:0803.2316v1](https://arxiv.org/abs/0803.2316). Section 7 states the open question. Theorems 15, 18 and 22 are used here.
2. P. M. Q. Cruz and B. Murta, [Shallow unitary decompositions of quantum Fredkin and Toffoli gates for connectivity-aware equivalent circuit averaging](https://doi.org/10.1063/5.0187026), *APL Quantum* **1**, 016105 (2024). Read as [arXiv:2305.18128](https://arxiv.org/abs/2305.18128). It has the seven-CNOT circuit (Fig. 1f, Table I).
3. N. Yu and M. Ying, [Optimal simulation of Deutsch gates and the Fredkin gate](https://doi.org/10.1103/PhysRevA.91.032302), *Physical Review A* **91**, 032302 (2015). Read in part as [arXiv:1301.3727](https://arxiv.org/abs/1301.3727).
4. F. Vatan and C. Williams, [Optimal quantum circuits for general two-qubit gates](https://doi.org/10.1103/PhysRevA.69.032315), *Physical Review A* **69**, 032315 (2004). Read in part as [arXiv:quant-ph/0308006](https://arxiv.org/abs/quant-ph/0308006). Section VI proves that SWAP needs three CNOTs.
5. Z. Song, L. Chen and M. Hu, [Constructing three-qubit unitary gates in terms of Schmidt rank and CNOT gates](https://doi.org/10.1007/s11128-021-03031-1), *Quantum Information Processing* **20**, 96 (2021). Read in part as [arXiv:2007.02490](https://arxiv.org/abs/2007.02490).
6. W.-Q. Liu and H.-R. Wei, [Optimal synthesis of the Fredkin gate in a multilevel system](https://doi.org/10.1088/1367-2630/ab8e13), *New Journal of Physics* **22**, 063026 (2020). Read in part as [arXiv:2004.03134](https://arxiv.org/abs/2004.03134).

I found no later answer in the literature (searched 29 December 2026).

### Materials

- `proposal.md`
- `sources.md` (proofs, literature audit and file format)
- `duplicate_check.md`
- `verify_proposal.py` and `verification_output.txt`

The pinned repository link must be added when the proposal is submitted.

### Tools used

Claude Code (`claude-opus-5-6`) for the literature check, duplicate screening, derivations, numerical search and verifier. The searches use single-threaded NumPy. The verifier uses only the Python 3 standard library.

### AI trajectory

The redacted session trace must be added when the proposal is submitted.

### Contributors

Huai-Ming Yu | Independent researcher | https://github.com/hmyuuu | hmyuuu | proposer

### Confirmation

- [x] The statement is written in my own words (or quotes are marked and attributed), and every source is real.
- [x] I agree that the text of this issue is published under CC BY 4.0. OpenRSI Foundation may archive and redistribute the linked materials at the pinned version, under their own license if they carry one, otherwise text and data under CC BY 4.0 and code under Apache-2.0.

### Credit consent

- [x] I agree to be credited as an author on OpenRSI-Physics follow-up papers according to contribution (each listed contributor has agreed).
- [x] The website may show contributors' names and affiliations.

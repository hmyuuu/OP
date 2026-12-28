# [New problem] Can twelve expectation values identify every qutrit gate?

### Field

Quantum tomography — fewest measured numbers that identify an unknown unitary gate.

### Statement

An unknown gate $U\in U(d)$ acts on a $d$-level system. Two gates are the same if they differ only by a global phase. Apply $U$ to one half of a maximally entangled pair and measure an observable on both halves. Up to scaling, the result is one real number

```math
\langle H\rangle_U=\langle U|H|U\rangle,\qquad |U\rangle=\sum_{j=1}^{d}U|j\rangle\otimes|j\rangle ,
```

where $H$ is a Hermitian $d^2\times d^2$ matrix.

A list $H_1,\dots,H_m$, fixed in advance, **identifies every gate** if two different gates never give the same $m$ numbers. The numbers are known exactly. No gate may be excluded, not even a set of measure zero. It is known that the gate is unitary.

Let $N(d)$ be the smallest such $m$.

**Is $N(3)\le12$? That is, can twelve observables identify every qutrit gate?**

**Equivalent form.** The list fails if and only if two different gates satisfy $\langle U|H_k|U\rangle=\langle V|H_k|V\rangle$ for all $k$.

### Best known result

| Gate | Lower bound | Published upper bound | Upper bound here |
|---|---|---|---|
| qubit, $d=2$ | 5 | 6 [1, 2] | **5** (proof), so $N(2)=5$ |
| qutrit, $d=3$ | 9 | 15 [2] | **14** (proof), 13 (numerical) |

- **Published.** Gutoski and Johnston [1] ask for this minimum. They give 6 observables for a qubit and $4d^2-2d-4$ for $d\ge3$, which is 26 for a qutrit. Kech, Vrana and Wolf [2, Proposition IV.10] give $d^2+4d-6$, which is 15 for a qutrit.
- **Almost all gates.** Baldwin et al. [3] need only $d^2+d$ measurement outcomes, which is 12 for a qutrit. Their method fails on a set of gates of measure zero. The question here allows no exception.
- **Qubit, new.** Five Pauli correlations are enough: $XZ$, $YZ$, $ZY$, $XX-2YY$ and $YX+2XY$. The first letter is the output axis and the second is the input axis. Four are never enough, because the space of qubit gates does not embed in $\mathbb R^4$ [4].
- **Qutrit, new.** An explicit set of 14 observables identifies every gate. The proof is in `sources.md`, Section 5. This set needs exact data: at some gates it is insensitive to small changes.
- **Lower bound.** Qutrit gates form a closed space of dimension 8. It has no continuous one-to-one map into $\mathbb R^8$. So 8 numbers are not enough.

**Thirteen (numerical, not a proof).** `verify_proposal.py` contains 13 observables with small integer coefficients. For two gates, compare the distance between their measured numbers with the distance between their full data. This ratio is never below 0.077 in 8,000 optimised starts.

**Twelve (numerical, not a proof).** I ran the same kind of search for sets of twelve.

| Observables | Random starting sets | Good sets found |
|---|---|---|
| 13, with $SU(2)$ symmetry on one side | 154 | 3 |
| 12, with $SU(2)$ symmetry on one side | 3,777 | 0 |
| 12, other symmetries or none | 2,262 | 0 |

Good sets of thirteen are rare in this search, so the evidence against twelve is not conclusive.

**Why counting does not settle it.** A pair of qutrit gates has 16 real parameters. Twelve equations should then leave a 4-dimensional family of ambiguous pairs. But real equations can have no solution. The same count predicts ambiguous pairs for 13 and 14 observables too, and 14 observables have none.

### Why it matters

A gate has $d^2-1$ parameters, but more numbers are needed to exclude every ambiguity [1, 2]. The excess is a topological cost. It is known exactly for a qubit: 5 numbers for 3 parameters. The qutrit is the first open case. A set of twelve would show that the count $d^2+d$ of [3] can be reached with no exceptional gates.

### How an answer can be checked

**Yes.** Submit twelve observables with a proof that no ambiguous pair exists. An exact algebraic certificate or an interval-arithmetic proof is valid. A failed numerical search is not a proof.

**No.** Prove that every list of twelve observables has an ambiguous pair. For one given list, an exact pair can be checked with

`python3 -I verify_proposal.py --ambiguous FILE`

**Partial results.** Prove that the listed 13 observables work, or give any proved set of 13. Raise the lower bound above 9. Decide the question for sets with a symmetry, for example $SU(2)$ acting on two output levels.

The default run needs only the Python standard library and takes about 3 seconds. It checks the five-observable proof and the steps of the 14-observable proof in exact arithmetic. It tests the 13 observables numerically. Its negative controls are rejected. It does not decide the question.

### Sources

1. G. Gutoski and N. Johnston, [Process tomography for unitary quantum channels](https://doi.org/10.1063/1.4867625), *Journal of Mathematical Physics* **55**, 032201 (2014). Read as [arXiv:1309.0840](https://arxiv.org/abs/1309.0840). It poses the question in Section 1.
2. M. Kech, P. Vrana and M. M. Wolf, [The role of topology in quantum tomography](https://doi.org/10.1088/1751-8113/48/26/265303), *Journal of Physics A: Mathematical and Theoretical* **48**, 265303 (2015). Section IV.D read as [arXiv:1503.00506](https://arxiv.org/abs/1503.00506).
3. C. H. Baldwin, A. Kalev and I. H. Deutsch, [Quantum process tomography of unitary and near-unitary maps](https://doi.org/10.1103/PhysRevA.90.012110), *Physical Review A* **90**, 012110 (2014). Section III read as [arXiv:1404.2877](https://arxiv.org/abs/1404.2877).
4. R. Budney and B. A. Burton, [Embeddings of 3-manifolds in S⁴ from the point of view of the 11-tetrahedron census](https://doi.org/10.1080/10586458.2020.1740836), *Experimental Mathematics* **31**, 988 (2022). Theorem 2.2 read as [arXiv:0810.2346](https://arxiv.org/abs/0810.2346).

I found no later paper that gives the minimum for a qutrit (searched 29 December 2026). The choice of twelve, the sets of 5, 14 and 13 observables, the proofs and the searches are mine.

### Materials

`proposal.md`, `sources.md` (proofs, search record, file format), `duplicate_check.md`, `verify_proposal.py`, `verification_output.txt`. Pinned public links are to be added when the issue is posted.

### Tools used

Claude Code (`claude-opus-5-6`) for the literature check, duplicate screening, derivations, numerical search and verifier. NumPy for the search. The verifier needs only the Python 3 standard library.

### AI trajectory

Link to the redacted session trace is to be added when the issue is posted.

### Contributors

Huai-Ming Yu | Independent researcher | https://github.com/hmyuuu | hmyuuu | proposer

### Confirmation

- [ ] The statement is written in my own words (or quotes are marked and attributed), and every source is real.
- [ ] I agree that the text of this issue is published under CC BY 4.0. OpenRSI Foundation may archive and redistribute the linked materials at the pinned version, under their own license if they carry one, otherwise text and data under CC BY 4.0 and code under Apache-2.0.

### Credit consent

- [ ] I agree to be credited as an author on OpenRSI-Physics follow-up papers according to contribution (each listed contributor has agreed).
- [ ] The website may show contributors' names and affiliations.

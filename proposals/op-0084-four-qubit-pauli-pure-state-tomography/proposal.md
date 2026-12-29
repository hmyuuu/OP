# [New problem] Can fewer than 88 Pauli averages identify every pure state of four qubits?

### Field

Quantum information — quantum state tomography (fewest observables for an unknown pure state)

### Statement

A **Pauli string** on $n$ qubits is a tensor product of $n$ factors from $I,X,Y,Z$. Choose a fixed set $S$ of Pauli strings that contains the identity. For a pure state $|\psi\rangle$, the data are the exact averages

```math
\langle\psi|P|\psi\rangle ,\qquad P\in S .
```

The set $S$ **identifies every pure state** if two different pure states never give the same data. States that differ only by a global phase are the same. No pure state may be excluded, not even a set of measure zero.

Let $m(n)$ be the smallest size of such a set. The identity is counted, as in the literature.

**Is $m(4)\le 87$?** The full goal is the exact value of $m(4)$.

**Equivalent form.** Let $T$ be the set of omitted strings. Then $S$ identifies every pure state if and only if no real combination of strings in $T$ is a matrix of rank two. (The difference of two different pure states is traceless, has rank two, and is a combination of omitted strings. Conversely, a traceless Hermitian matrix of rank two is a multiple of such a difference.)

### Best known result

| Qubits | Lower bound on $m$ | Upper bound on $m$ |
|---|---|---|
| 2 | 11 [1] | 11 [1] |
| 3 | 31 [1] | 31 [1] |
| 4 | **71** (proof here) | 106 published, numerical [2]; **99** (exact certificate here); **88** (numerical, here) |

- **Published status.** Ma et al. [1] solve two and three qubits. They write that the method "can not be easily generalized to larger systems". Zhang, Zhu and Zeng [2, Section IV] say that beyond these cases "the general case remains undetermined". Their search gives 106 strings for four qubits. An October 2026 preprint [3] still quotes 106.
- **A necessary condition.** Take a maximal commuting group $L$ of 16 strings. The measured strings in $L$ must generate $L$. If not, two joint eigenstates of $L$ have the same data. There are 2295 such groups. For two and three qubits, the smallest sets that meet this condition have exactly 11 and 31 strings.
- **Lower bound 71.** The 255 non-identity strings split into 17 commuting groups. Each group needs four measured strings, so $m(4)\ge 17\cdot4+1=69$. An averaging argument that uses $m(3)=31$ raises this to 71.
- **Upper bound 99.** An exact sum-of-squares certificate proves that the 99 strings in `verify_proposal.py` identify every pure state.
- **The 88-string set (listed in `verify_proposal.py`).** It meets the necessary condition in all 2295 groups. No string can be dropped. Two numerical tests found no ambiguous pair. **This is not a proof.** The certificate method that works for 99 strings fails for this set.

**Evidence that 87 is too few (not a proof).** I searched for smaller sets that meet the necessary condition.

| Search | Result |
|---|---|
| local search, 11 long runs, $6\cdot10^7$ moves in total | each run reaches 88, none reaches 87 |
| integer programs for sets with an imposed symmetry of order 3 to 17 | best value 88, found only for a symmetry of order 5 |

The integer programs that gave 88 stopped at the time limit. Their proven lower bounds were only 64 to 69 strings.

### Why it matters

Every string is one more quantity to measure and to calibrate. Full tomography of four qubits needs 256 strings. Knowing that the state is pure should remove most of them, and $m(4)$ is the exact saving. The choice of strings matters more than their number. All 175 strings that act on at most three qubits fail, because they cannot separate $|0000\rangle+|1111\rangle$ from $|0000\rangle-|1111\rangle$. The values 11, 31 and possibly 88 would also show whether commuting groups alone decide the cost of pure-state tomography.

### How an answer can be checked

**Yes ($m(4)\le87$).** Submit at most 87 strings and a proof that no rank-two combination of the omitted strings exists. The program checks the necessary condition exactly. It also checks a sum-of-squares certificate in integer arithmetic:

`python3 -I -B verify_proposal.py --candidate FILE --certificate CERT`

The certificate format is in `sources.md`, Section 5. Other exact proofs are also valid. A failed search for an ambiguous pair is not a proof.

**No ($m(4)\ge88$).** Prove that every set of 87 strings has an ambiguous pair. It is enough to show that no set of 87 strings meets the necessary condition. This is a finite covering problem with 255 binary variables and 34,425 constraints (`sources.md`, Section 2). A proof log from an exact solver, or a written proof, would settle it. If 87-string sets that meet the condition do exist, each one needs an ambiguous pair of another kind.

**Exact value.** A "no" answer together with a proof for one 88-string set gives $m(4)=88$.

**Partial results.** Raise the lower bound above 71. Or certify a set with fewer than 99 strings.

The default run uses only the Python standard library and takes about 3 seconds. It needs `certificate_99.txt` in the same folder. It checks the counting facts, the 88-string set, the 99-string proof and six negative controls. It does not decide the question.

### Sources

1. X. Ma et al., [Pure-state tomography with the expectation value of Pauli operators](https://doi.org/10.1103/PhysRevA.93.032140), *Physical Review A* **93**, 032140 (2016). Theorems 1 and 2 and Section VI, read as [arXiv:1601.05379](https://arxiv.org/abs/1601.05379).
2. C. Zhang, X. Zhu and B. Zeng, [Variational approach to unique determinedness in pure-state tomography](https://doi.org/10.1103/PhysRevA.109.022425), *Physical Review A* **109**, 022425 (2024). Section IV and Table I, read as [arXiv:2305.10811v2](https://arxiv.org/abs/2305.10811v2).
3. H. Li, B. Sun and B. Zeng, [Quartic Certificates for Pure-State Tomography with Pauli Measurements](https://arxiv.org/abs/2610.12320v1), preprint (October 2026). Theorems 1 and 2 and Section IV.C.

### Materials

To be added when the materials are published: `proposal.md`, `sources.md`, `duplicate_check.md`, `verify_proposal.py`, `certificate_99.txt`, `verification_output.txt`.

### Tools used

Claude Code (`claude-opus-5-6`), web search, Crossref, OpenAlex, arXiv and GitHub search. Exploratory numerics used C, NumPy and SciPy (HiGHS). The verifier uses only the Python 3 standard library.

### AI trajectory

To be added when the materials are published.

### Contributors

Huai-Ming Yu | Independent researcher | https://github.com/hmyuuu | hmyuuu | proposer

### Confirmation

- [x] The statement is written in my own words (or quotes are marked and attributed), and every source is real.
- [x] I agree that the text of this issue is published under CC BY 4.0. OpenRSI Foundation may archive and redistribute the linked materials at the pinned version, under their own license if they carry one, otherwise text and data under CC BY 4.0 and code under Apache-2.0.

### Credit consent

- [x] I agree to be credited as an author on OpenRSI-Physics follow-up papers according to contribution (each listed contributor has agreed).
- [x] The website may show contributors' names and affiliations.

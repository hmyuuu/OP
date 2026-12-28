# [New problem] Can six qubits be decoupled in fewer than 32 intervals?

### Field

Quantum control — dynamical decoupling of qubit registers (first-order average Hamiltonian theory).

### Statement

Six qubits have unknown local fields and unknown pair couplings:

```math
H=\sum_{i=1}^{6}\sum_{a}h_{i,a}\thinspace\sigma_a^{(i)}+\sum_{i<k}\sum_{a,b}J_{ik,ab}\thinspace\sigma_a^{(i)}\sigma_b^{(k)},\qquad a,b\in\{x,y,z\}.
```

All coefficients are real and arbitrary. Fast local pulses divide the evolution into $N$ intervals. Interval $j$ has relative length $`p_j>0`$, with $`\sum_jp_j=1`$. During it, the pulses hold the register in a local frame $`U_j=U_j^{(1)}\otimes\cdots\otimes U_j^{(6)}`$, where each factor is any single-qubit unitary. This is a **decoupling scheme** if

```math
\sum_{j=1}^{N}p_j\thinspace U_j^\dagger H\thinspace U_j=0\qquad\text{for every such }H .
```

Let $m(n)$ be the smallest possible $N$ for $n$ qubits. Known schemes give $m(6)\le32$.

**Is $m(6)=32$?** Prove it, or give a scheme with fewer than 32 intervals.

The lengths may be unequal, and the unitaries need not be Pauli matrices. The scheme must not depend on $H$. Pulses are ideal and instantaneous.

**The local fields matter.** Without them, one qubit needs no pulses, and 16 intervals are enough for six qubits [4].

**Equivalent form.** Write $`U_j^{(i)}=q_0I-i(q_1X+q_2Y+q_3Z)`$ with a real unit vector $`q\in\mathbb R^4`$, and set $`P_{ij}=qq^{T}`$. The condition is

```math
\sum_{j=1}^{N}p_j\thinspace P_{ij}\otimes P_{kj}=\tfrac1{16}I_{16}\qquad\text{for all }i<k .
```

### Best known result

```math
20\le m(6)\le32,\qquad m(2)=m(3)=m(4)=m(5)=16 .
```

So six qubits is the first unsettled size.

**Upper bound (published).** Stollsteimer and Mahler [4] (2001) build schemes from orthogonal arrays with four symbols I, X, Y, Z. The array OA(32, 9, 4, 2) handles up to nine qubits in 32 equal intervals. OA(16, 5, 4, 2) handles five qubits in 16.

**What is settled (published).** Rötteler and Wocjan [1] (2006) allow unequal lengths in their definition. They call a scheme *regular* if all lengths are equal. They prove that regular schemes with frames from one unitary error basis, here the Pauli matrices, are the same objects as orthogonal arrays of strength 2. In such an array $N$ is a multiple of 16. With $N\ge19$ (below), 32 is optimal for regular Pauli schemes.

**The gap.** Paper [1] also gives a three-qubit Pauli scheme that cannot be refined into equal intervals. So the equivalence does not cover all schemes. For unequal lengths or general unitaries, I found no published proof that 32 is minimal.

**Published lower bound.** Janzing, Wocjan and Beth [2] (2002) count time steps for any local unitaries and lengths. Their inversion bound of $n-1$ steps gives only $m(n)\ge n$.

**Better lower bounds (elementary, derived for this proposal).**

1. *$N\ge16$ for $n\ge2$.* The right side of the equivalent form has rank 16. Each term on the left has rank 1.
2. *$N\ge3n+1$.* View the entries of $`P_{ij}-\frac14I`$ as functions of $j$, with inner product $`\sum_jp_jf_jg_j`$. Functions of different qubits are orthogonal to each other and to the constant function. For one qubit, $`\sum_jp_jP_{ij}=\frac14I`$, so its vectors $q$ span $\mathbb R^4$. Four independent vectors give four independent matrices $qq^T$. So each qubit adds at least 3 dimensions.
3. *$N\ne19$ for $n=6$.* Equality forces each qubit to use exactly four frames, given by an orthonormal basis of $\mathbb R^4$. It also forces $`p_j=\frac1{19}`$. Each pair of frames on two qubits must then last for a total time $\frac1{16}=\frac m{19}$ with integer $m$. This is impossible, so $m(6)\ge20$.
4. *$N\ge23$ if every qubit uses only the four Pauli frames.* Let $a$ be the number of qubits with the same label in intervals $j$ and $l$. For fixed $j$, the weighted mean over $l$ of $(a-1)(a-2)$ is $\frac78$. This product is never negative, and it is 20 at $l=j$. So $`p_j\le\frac7{160}`$.

**New numerical evidence (not a proof).** I took 90 random linear 32-interval schemes for six qubits. Each belongs to a continuous family of non-Pauli schemes. I followed each family for four random steps and then tried to shorten one interval. Its length stayed at $\frac1{32}$ to first order in every case. This test covers only neighbourhoods of known schemes.

Two smaller problems, with two or three symbols instead of four, behave the same way. Unequal lengths did not beat the best equal-length array there (see `sources.md`).

### Why it matters

Decoupling switches off unwanted couplings in a register. Fewer intervals mean fewer pulses, or a shorter cycle and a smaller higher-order error. Orthogonal arrays remain the standard tool for arbitrary pair couplings, also in a 2026 journal paper [5].

Bookatz, Roetteler and Wocjan [3] (2016) treat a related setting with bounded controls. They write: "An open question is whether the schemes so derived are optimal in the asymptotic sense". The question here is the exact, finite version for ideal pulses. A shorter scheme would show that unequal timing or non-Pauli frames save intervals. A proof would show that they do not help at this size.

### How an answer can be checked

**A shorter scheme.** Submit the lengths $`p_j`$ and six quaternions per interval.

- Rational data: `python3 -I verify_proposal.py --candidate FILE` decides exactly.
- Algebraic data: give the number field, and check the same finite list of equations in it.
- Floating-point data: a small residual is not enough. An existence proof is needed, for example by an interval Newton test on a square subsystem, plus a proof that the other equations hold.

**A proof that $m(6)=32$.** It must cover unequal lengths and all single-qubit unitaries. Suitable forms are an analytic proof, or an exhaustive or dual certificate in exact arithmetic for each $N$ from 20 to 31.

**Partial results.** These help but do not settle the question:

- the Pauli case with unequal lengths, where $23\le N\le32$;
- a better general lower bound than 20;
- a scheme with $N<32$ that does not reach the minimum.

The default run of `verify_proposal.py` uses only the Python standard library and rational arithmetic. It checks the 16- and 32-interval schemes with two independent tests. It checks the finite steps of the lower bounds. It solves one small case by exhaustive search. As negative controls, it rejects nine false schemes. It does not decide the question.

### Sources

1. M. Rötteler and P. Wocjan, [Equivalence of Decoupling Schemes and Orthogonal Arrays](https://doi.org/10.1109/TIT.2006.880059), *IEEE Transactions on Information Theory* **52**(9), 4171–4181 (2006). Published version read. Preprint: [arXiv:quant-ph/0409135](https://arxiv.org/abs/quant-ph/0409135).
2. D. Janzing, P. Wocjan and T. Beth, [Complexity of decoupling and time reversal for n spins with pair interactions: Arrow of time in quantum control](https://doi.org/10.1103/PhysRevA.66.042311), *Physical Review A* **66**, 042311 (2002). Read as [arXiv:quant-ph/0106085](https://arxiv.org/abs/quant-ph/0106085).
3. A. D. Bookatz, M. Roetteler and P. Wocjan, [Improved Bounded-Strength Decoupling Schemes for Local Hamiltonians](https://doi.org/10.1109/TIT.2016.2535183), *IEEE Transactions on Information Theory* **62**(5), 2881–2894 (2016). Read as [arXiv:1509.00408](https://arxiv.org/abs/1509.00408), Conclusion.
4. M. Stollsteimer and G. Mahler, [Suppression of arbitrary internal coupling in a quantum register](https://doi.org/10.1103/PhysRevA.64.052301), *Physical Review A* **64**, 052301 (2001). Read as [arXiv:quant-ph/0107059](https://arxiv.org/abs/quant-ph/0107059), Section IV and the appendix.
5. M. T. P. Nguyen, M. Rimbach-Russ and S. Bosco, [Color It, Code It, Cancel It: k-Local Dynamical Decoupling from Classical Additive Codes](https://doi.org/10.1103/8q24-zj73), *PRX Quantum* **7**, 020338 (2026). Read in part as [arXiv:2508.08213](https://arxiv.org/abs/2508.08213).

No source states this exact yes-or-no question. The gap is that the equivalence in [1] needs equal lengths and frames from one error basis. I found no solution in the literature (searched 28 December 2026).

### Materials

Prepared locally and not yet published: `proposal.md`, `sources.md`, `duplicate_check.md`, `verify_proposal.py`, `verification_output.txt`.

### Tools used

Claude Code (`claude-opus-5-6`) for the literature search, duplicate screening, problem formulation, lower-bound arguments, numerical searches and the verifier. Python 3 standard library for the verifier. NumPy, SciPy and HiGHS for the searches.

### AI trajectory

To be added by the proposer before posting: a link to the redacted session trace.

### Contributors

Huai-Ming Yu | Independent researcher | https://github.com/hmyuuu | hmyuuu | proposer

### Confirmation

- [ ] The statement is written in my own words (or quotes are marked and attributed), and every source is real.
- [ ] I agree that the text of this issue is published under CC BY 4.0. OpenRSI Foundation may archive and redistribute the linked materials at the pinned version, under their own license if they carry one, otherwise text and data under CC BY 4.0 and code under Apache-2.0.

### Credit consent

- [ ] I agree to be credited as an author on OpenRSI-Physics follow-up papers according to contribution (each listed contributor has agreed).
- [ ] The website may show contributors' names and affiliations.

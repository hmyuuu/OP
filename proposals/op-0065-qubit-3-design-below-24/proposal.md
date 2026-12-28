# [New problem] Can fewer than 24 rotations form an exact qubit 3-design?

### Field

Quantum information theory — unitary designs for qubit twirling, process tomography and randomized measurements.

### Statement

A set of $N$ distinct single-qubit gates $`U_1,\dots,U_N`$ (distinct up to phase) is an **exact unitary 3-design** if a uniformly random choice from the set has the same third moments as a Haar-random gate:

```math
\frac1N\sum_{j=1}^{N}U_j^{\otimes3}\,A\,(U_j^{\dagger})^{\otimes3}=\int_{U(2)}U^{\otimes3}A\,(U^{\dagger})^{\otimes3}\,dU\qquad\text{for every }8\times8\text{ matrix }A .
```

All $N$ gates have the same probability $1/N$. The gates need not form a group.

The 24 single-qubit Clifford gates form such a design.

**Is there an exact qubit 3-design with $N<24$ gates?**

Only $N=21,22,23$ are open. An answer is either an explicit design with one of these sizes, or a proof that none exists.

**Equivalent form.** Write $`U_j=r_{j0}I+i(r_{j1}X+r_{j2}Y+r_{j3}Z)`$ up to phase. Then $`r_j`$ is a unit vector in $\mathbb R^4$, up to sign. The gates form a 3-design if and only if

```math
\frac1{N^2}\sum_{j,k=1}^{N}(r_j\cdot r_k)^6=\frac5{64}.
```

The left side is never smaller than $5/64$. So the question asks if the minimum is reached for $N=21$, 22 or 23.

### Best known result

| Case | Lower bound | Upper bound | Source |
|---|---|---|---|
| 3-design, equal probabilities | 21 | 24 | Scott 2008 [1], Table I |
| 3-design, any probabilities | 21 | 23 | [1], Table I; the 23 points are from [2] |
| 2-design, equal probabilities | 12 | 12 | [1], Table I; solved |

Scott [1] lists the open gap between 21 and 24. I found no later paper that closes it.

**Numerical evidence in the literature.** Elzenaar and Waldron [3] (2025) searched for the same objects as spherical $(3,3)$-designs in $\mathbb R^4$. Their Table 1 gives 24 as the smallest equal-norm size, "as calculated numerically". This is not a proof.

**My numerical search.** I minimized the left side of the equation above from more than 700 random starts for each of $N=21,22,23$. All stop at a positive value. For $N=24$ all 382 starts reach zero:

| $N$ | 21 | 22 | 23 | 24 |
|---|---|---|---|---|
| smallest value found minus $5/64$ | $9.0\times10^{-4}$ | $2.4\times10^{-4}$ | $1.3\times10^{-4}$ | $0$ |

I therefore expect the answer "no". This is evidence, not a proof.

**Why standard arguments do not settle it.**

- The linear programming bound gives $N\ge20.55$, so it stops at 21. The verifier contains an exact certificate.
- A bound that also holds for unequal probabilities cannot exclude $N=23$, because a weighted 23-gate design exists. A proof must use the equal probabilities.
- No group works. The rotation groups of order 21, 22 and 23 are cyclic or dihedral, and they are not 3-designs.
- The 24-gate designs are not rigid. They include a continuous family of sets that are not groups. So uniqueness of the Clifford group cannot be used.
- I tried a three-point semidefinite relaxation numerically, up to total degree 18. It did not exclude 22 or 23. It suggests that 21 is impossible, but I have no certificate.

### Why it matters

Unitary designs replace Haar-random gates in twirling and process tomography [1]. Zhu [4] notes that "unitary designs with fewer elements are desirable". The paper proves that, except in dimension 4, no proper subgroup of the multiqubit Clifford group is a 3-design. That result does not cover sets that are not subgroups. For one qubit, this problem asks if the 24 Clifford gates are the smallest set of any kind. For 2-designs the answer is known: 12 gates are necessary and sufficient [1].

### How an answer can be checked

**A design with $N\le23$.** Submit the gates as unit vectors in $\mathbb R^4$ with algebraic coordinates. Run

`python3 -I verify_proposal.py --candidate FILE`

The program checks exactly that the vectors have unit length, that the gates are distinct, and that all 84 moments of degree 6 are correct. A positive result settles the question with "yes". If real solutions exist for some $N$, solutions with algebraic coordinates also exist, so this format loses nothing.

**A proof that no such design exists.** It must exclude $N=21$, 22 and 23. Each case is a finite system of polynomial equations and inequalities. Suitable evidence is an exact sum-of-squares or semidefinite certificate in rational arithmetic, a verified interval search, or a formal proof. A floating-point search is not enough.

**Partial results.** A proof that excludes one or two of the three sizes improves the published lower bound, or narrows the list.

The default run of the program uses only the Python standard library. It checks the 12-gate 2-design, the 24 Clifford gates, a 24-gate set that is not a group, the weighted designs with 11 and 23 points, and the lower bound 21. Twelve negative controls are rejected. It does not decide the question.

### Sources

1. A. J. Scott, [Optimizing quantum process tomography with unitary 2-designs](https://doi.org/10.1088/1751-8113/41/5/055308), *Journal of Physics A: Mathematical and Theoretical* **41**, 055308 (2008). Read as [arXiv:0711.1017](https://arxiv.org/abs/0711.1017), Section 5.1 and Table I. This is the source of the gap.
2. R. H. Hardin and N. J. A. Sloane, [Expressing $(a^2+b^2+c^2+d^2)^3$ as a sum of 23 sixth powers](https://doi.org/10.1016/0097-3165(94)90118-X), *Journal of Combinatorial Theory, Series A* **68**, 481–485 (1994). Only the abstract of the technical report was read.
3. A. Elzenaar and S. Waldron, [Putatively optimal projective spherical designs with little apparent symmetry](https://doi.org/10.1002/jcd.21979), *Journal of Combinatorial Designs* **33**, 222–234 (2025). Read as [arXiv:2405.19353](https://arxiv.org/abs/2405.19353), Table 1 and Example 6.1.
4. H. Zhu, [Multiqubit Clifford groups are unitary 3-designs](https://doi.org/10.1103/PhysRevA.96.062336), *Physical Review A* **96**, 062336 (2017). Read in part as [arXiv:1510.02619](https://arxiv.org/abs/1510.02619).

I found no solution in the literature (searched 28 December 2026). The sources give the gap and the numerical evidence. The wording as one yes-or-no question is mine.

### Materials

`proposal.md`, `sources.md` (proofs and search code), `duplicate_check.md`, `verify_proposal.py`, `verification_output.txt`. Pinned public links are to be added when the issue is posted.

### Tools used

Claude Code (`claude-opus-5-6`) for the literature check, duplicate screening, derivations, numerical search and verifier. NumPy, SciPy/HiGHS, CVXPY and Clarabel for the search. The verifier needs only the Python 3 standard library.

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

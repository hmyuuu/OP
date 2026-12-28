# [New problem] Can fewer than 72 gates form an exact qutrit 2-design?

### Field

Quantum information theory — unitary designs for qutrit twirling and process tomography.

### Statement

Take a set of $N$ qutrit gates $`U_1,\dots,U_N\in U(3)`$, distinct up to phase. It is an **exact unitary 2-design** if a uniformly random gate from the set has the same second moments as a Haar-random gate:

```math
\frac1N\sum_{j=1}^{N}(U_j\otimes U_j)\,A\,(U_j\otimes U_j)^{\dagger}=\int_{U(3)}(U\otimes U)\,A\,(U\otimes U)^{\dagger}\,dU\qquad\text{for every }9\times9\text{ matrix }A .
```

All gates have the same probability $1/N$. The gates need not form a group.

A design with 72 gates is known.

**Is there an exact qutrit 2-design with fewer than 72 gates?**

Only $N=65,66,\dots,71$ are open. An answer is an explicit design with one of these sizes, or a proof that none exists.

**Equivalent form** [1, Theorem 2]. The gates form a 2-design if and only if

```math
\frac1{N^2}\sum_{j,k=1}^{N}\bigl|\mathrm{tr}(U_j^{\dagger}U_k)\bigr|^4=2 .
```

The left side is never smaller than 2.

### Best known result

| Qutrit 2-design, equal probabilities | Value | Source |
|---|---|---|
| Proved lower bound, $d^4-2d^2+2$ | 65 | Gross, Audenaert, Eisert [1], Theorem 5 |
| Conjectured lower bound, $d^4-d^2$ | 72 | [1], Conjecture 4 |
| Smallest design known | 72 | [1], Table I; Roy and Scott [2], Table 2 |

- **The conjecture.** Gross et al. [1] conjecture that $d^4-d^2$ is a lower bound in every dimension $d$. They write that they "were not able to prove this conjecture". The qubit case is solved: the minimum is 12 [2]. So $d=3$ is the first open dimension.
- **A reason for doubt.** Qubit designs with unequal probabilities need only 11 gates. Scott [3] therefore expects smaller weighted designs in higher dimensions too. This question asks for equal probabilities.
- **One recent paper states the bound as a theorem.** Maggi et al. [4] (2026) write that $d^4-d^2$ follows from [2]. The arXiv version of [2] proves only $d^4-2d^2+2$, which is 65 here. Its proof also covers unequal probabilities. It therefore cannot give 12 for qubits, because the 11-gate design exists.

**New here: translation symmetry is almost excluded.** Suppose that a design with $N<72$ is unchanged when all its gates are multiplied from the left by a fixed gate $V$, or all from the right. Then the order of $V$ up to phase is 1, 2 or 4:

| $N$ | Possible orders of $V\neq1$ |
|---|---|
| 65, 67, 69, 71 | none |
| 66, 70 | 2 |
| 68 | 2 or 4 |

The proof is in `sources.md`, Section 3. It follows that a smaller design is not a group. It is also not a union of cosets of a group with 3 or with more than 4 elements. The known design is a group of order 72. So a smaller design needs a different construction.

**Numerical evidence.** I minimized the sum above for sets with an imposed symmetry. The same method finds 72-gate designs.

| Imposed left symmetry | Size | Starts | Designs found | Smallest excess over 2 |
|---|---|---|---|---|
| order 4 | 72 | 291 | 12 | 0 |
| order 4 | 68 | 457 | 0 | 0.0519 |
| order 2 | 72 | 121 | 0 | 0.0312 |
| order 2 | 70 | 73 | 0 | 0.0473 |
| order 2 | 66 | 22 | 0 | 0.0999 |

The evidence is weak without symmetry or with order 2. There the search does not even find a design at 72, where one exists. So these runs do not suggest an answer for $N\ne68$.

### Why it matters

Unitary 2-designs replace Haar-random gates in twirling. Weighted unitary 2-designs also give optimal measurements for ancilla-assisted process tomography of unital channels [3]. In that use, each gate is one measurement outcome. The minimum $N$ is thus the smallest exact equal-weight set for these tasks. A design below 72 would disprove a conjecture from 2007. A proof would settle its first open case.

### How an answer can be checked

**A design.** Submit $N$ matrices with exact entries and run

`python3 -I verify_proposal.py --candidate FILE`

The program accepts entries in any cyclotomic field $\mathbb Q(e^{2\pi i/n})$ with $n\le2000$. A common scale factor per gate is allowed. It checks unitarity, distinctness and the equation above exactly. Other algebraic numbers need an exact check of the same equation. A small numerical residual is not enough.

**A proof that no design exists.** It must cover all sizes from 65 to 71 and all sets, with or without symmetry. Suitable evidence is a written proof or an exact infeasibility certificate.

**Partial results.** Useful steps are: exclude $N=65$, where all pairs must have $`|\mathrm{tr}(U_j^\dagger U_k)|^2=7/8`$, or decide $N=68$ with a symmetry of order 4.

The default run needs only the Python standard library and takes about 3 seconds. It checks the 72-gate design in two independent ways, the bound 65 and the symmetry table. Its negative controls are rejected. It does not decide the question.

### Sources

1. D. Gross, K. Audenaert and J. Eisert, [Evenly distributed unitaries: On the structure of unitary designs](https://doi.org/10.1063/1.2716992), *Journal of Mathematical Physics* **48**, 052104 (2007). Read in part as [arXiv:quant-ph/0611002](https://arxiv.org/abs/quant-ph/0611002): Sections II.C, III and IV.C, Table I.
2. A. Roy and A. J. Scott, [Unitary designs and codes](https://doi.org/10.1007/s10623-009-9290-2), *Designs, Codes and Cryptography* **53**, 13–31 (2009). Read in part as [arXiv:0809.3813v1](https://arxiv.org/abs/0809.3813): Theorem 8, Corollaries 19 and 20, Section 7, Table 2.
3. A. J. Scott, [Optimizing quantum process tomography with unitary 2-designs](https://doi.org/10.1088/1751-8113/41/5/055308), *Journal of Physics A: Mathematical and Theoretical* **41**, 055308 (2008). Read in part as [arXiv:0711.1017](https://arxiv.org/abs/0711.1017): Sections 5 and 7.
4. R. Maggi, C. Lupo and S. Pascazio, [Explicit construction of 2-designs of U(2) from the theory of angular momentum](https://doi.org/10.1088/1402-4896/ae59bf), *Physica Scripta* **101**, 305201 (2026). Read in part as [arXiv:2509.17127v2](https://arxiv.org/abs/2509.17127): the introduction and the statements on minimum size.

I found no solution in the literature (searched 29 December 2026). The conjecture is from [1]. The restriction to qutrits, the symmetry result and the numerical searches are mine.

### Materials

`proposal.md`, `sources.md` (proofs and search code), `duplicate_check.md`, `verify_proposal.py`, `verification_output.txt`. Pinned public links are to be added when the issue is posted.

### Tools used

Claude Code (`claude-opus-5-6`) for the literature check, duplicate screening, derivations, numerical search and verifier. NumPy and SciPy for the search. The verifier needs only the Python 3 standard library.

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

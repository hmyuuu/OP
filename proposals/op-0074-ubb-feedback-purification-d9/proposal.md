# [New problem] Can unbiased-basis feedback purify a nine-level system 80/3 times faster than measurement alone?

### Field

Quantum measurement and control — rapid purification of a qudit by continuous measurement and feedback.

### Statement

A $D$-level system has a full-rank state $\rho$ with distinct eigenvalues. The observable $`J_z`$, with levels $`-\tfrac{D-1}{2},\dots,\tfrac{D-1}{2}`$, is measured continuously at strength $\gamma$ and with no loss:

```math
d\rho=-\gamma\,[X,[X,\rho]]\,dt+\sqrt{2\gamma}\,\bigl(X\rho+\rho X-2\langle X\rangle\rho\bigr)\,dW .
```

Feedback is instantaneous and unlimited. It can therefore choose $`X(t)=U(t)J_zU(t)^{\dagger}`$ at every time, using the past record. The protocol is an **unbiased-basis (UBB) protocol** if the eigenbasis of $X(t)$ is always unbiased to the eigenbasis of $\rho(t)$: all squared overlaps equal $1/D$.

Let $L=1-\mathrm{Tr}\rho^2$ be the impurity. Measurement alone gives a mean impurity $`\langle L\rangle\sim e^{-\gamma t}`$, up to a power of $t$. The **speed-up** $S(D)$ is the largest $s$ such that UBB protocols reach the decay $`\langle L\rangle\sim e^{-s'\gamma t}`$ for every $s'<s$.

I prove below that $`S(D)\le (D^2-1)/3`$ for $D\ge3$. The first dimension where I cannot tell if this limit is reached is $D=9$.

**Is $S(9)=80/3$?**

**Equivalent finite form.** Let $H$ be a $9\times9$ complex Hadamard matrix: all entries have modulus 1 and $`H^{\dagger}H=9\cdot I`$. Rows are the levels $`x_r\in\lbrace-4,\dots,4\rbrace`$, in any order. Columns are the eigenstates of $\rho$. Define

```math
w_{ij}=\frac1{81}\,\Bigl|\sum_{r} x_r\,\overline{H_{ri}}\,H_{rj}\Bigr|^2 ,\qquad i\neq j .
```

For an order of the nine columns, let $W(M)$ be the sum of $`w_{ij}`$ over pairs in the first $M$ columns. Then $S(9)=80/3$ if and only if there is a finite probability distribution over triples (matrix, level order, column order) with

```math
\langle W(M)\rangle\ \ge\ \tfrac{10}{3}\,(M-1)\qquad\text{for } M=2,3,\dots,8 .
```

### Best known result

**Published.** Combes, Wiseman, Jacobs and O'Connor [1] (2010) proved $`\tfrac23(D+1)\le S(D)\le D^2/2`$ for UBB protocols. They state the upper bound for large $D$. For $D=9$ this gives 6.67 and 40.5. They write that "it remains an open question" whether the UBB speed-up is $O(D)$ or $O(D^2)$. Shabani and Jacobs [2] (2008) treat general feedback near a pure state. They find an optimal protocol for a qutrit, but not for larger systems.

**Derived for this proposal** (proofs in `sources.md`).

- The finite form above, for every $D$.
- The upper bound $`(D^2-1)/3`$ for $D\ge3$.
- The Fourier matrix gives at least 98.5% of this bound for large $D$. So the UBB speed-up is of order $D^2$. This answers the scaling question in [1], but not the exact value.

| $D$ | 3 | 4 | 5 | 6 | 7 | **9** |
|---|---|---|---|---|---|---|
| Limit $(D^2-1)/3$ | 8/3 | 5 | 8 | 35/3 | 16 | **80/3 = 26.667** |
| $S(D)$ | 8/3 | 5 | 7.935 | 35/3 | 16 | **between 26.337 and 26.667** |
| Limit reached? | yes | yes | no | yes | yes | **open** |

The value for $D=5$ is $4+44\sqrt5/25$. It uses Haagerup's theorem that all complex Hadamard matrices of order 5 are equivalent to the Fourier matrix, as stated in [3].

**Numerical evidence (not a proof).**

- For $D=8$ and $D=10$ a numerical search reaches the limit, with floating-point matrices.
- For $D=9$ the best mixture that I found gives $S\approx26.4165$. Five seeded searches did not pass this value.
- The conditions $M=4$ and $M=5$ seem to block $D=9$. Together they need one matrix with two disjoint sets of four columns whose summed weights add up to at least 20. In about 12,000 optimisation runs the largest value was 19.828835. It was found from the Fourier matrix and also from random starts.

The evidence points to "no". I have no proof.

### Why it matters

Pure states are a basic resource, and slow measurement can limit how fast they are prepared [1]. UBB feedback is the direct extension of the optimal qubit protocol. The question asks if this simple rule reaches its own speed limit. It also gives complex Hadamard matrices a direct dynamical meaning: the fastest purification rate depends on which of these matrices exist. The classification is complete only up to order 5 in [3].

### How an answer can be checked

**Answer "yes".** Submit a finite list of protocols: probability, matrix, level order and column order. The program `verify_proposal.py --candidate FILE` checks everything in exact arithmetic. Matrix entries can be roots of unity or rational combinations of roots of unity. Probabilities are rational. Decimals are rejected, because the limit is missed by less than 1%.

**Answer "no".** Submit a proof that covers all complex Hadamard matrices of order 9. It is enough to prove

```math
\sum_{i<j\in Q}w_{ij}+\sum_{i<j\in Q'}w_{ij}<20
```

for all matrices, all level orders and all disjoint sets $Q$, $Q'$ of four columns. Other valid proofs can use another nonnegative combination of the seven conditions. An interval or algebraic certificate can be checked by a program. A written proof needs expert review.

**Partial results.** These help, but do not settle the question:

- the exact value for the four-parameter Fourier family of order 9 in [3];
- any proved upper bound on $S(9)$ below $80/3$ that holds for all matrices of order 9;
- the same question for $D=11$, where my search reached only 99.3% of the limit.

**What the default run checks.** It compares the eigenvalue equation with a direct weak-measurement step. It verifies the protocols for $D=3,4,6,7$ exactly, the value for $D=5$, and the lower bound for $D=9$. It rejects 11 negative controls. It uses only the Python standard library and runs in a few seconds. It does not decide the question.

### Sources

1. J. Combes, H. M. Wiseman, K. Jacobs and A. J. O'Connor, [Rapid purification of quantum systems by measuring in a feedback-controlled unbiased basis](https://doi.org/10.1103/PhysRevA.82.022307), *Physical Review A* **82**, 022307 (2010). Read as [arXiv:1005.4230v2](https://arxiv.org/abs/1005.4230). It states the bounds and the open scaling question.
2. A. Shabani and K. Jacobs, [Locally Optimal Control of Quantum Systems with Strong Feedback](https://doi.org/10.1103/PhysRevLett.101.230403), *Physical Review Letters* **101**, 230403 (2008). Read as [arXiv:0803.2705v2](https://arxiv.org/abs/0803.2705).
3. W. Tadej and K. Życzkowski, [A Concise Guide to Complex Hadamard Matrices](https://doi.org/10.1007/s11080-006-8220-2), *Open Systems & Information Dynamics* **13**, 133–177 (2006). Read in part as [arXiv:quant-ph/0512154v2](https://arxiv.org/abs/quant-ph/0512154).
4. J. Combes and K. Jacobs, [Rapid State Reduction of Quantum Systems Using Feedback Control](https://doi.org/10.1103/PhysRevLett.96.010504), *Physical Review Letters* **96**, 010504 (2006). Read in part as [arXiv:quant-ph/0508007](https://arxiv.org/abs/quant-ph/0508007). It introduced the protocol and asks if it is optimal.
5. J. Liu, Z. Wang, F. Li and D. Ma, [Efficiency-Induced Freezing in Quantum-State Purification](https://arxiv.org/abs/2607.07434), arXiv:2607.07434v2 (July 2026). Read in part. It treats lossy detection. It says that for higher dimensions "the full-rank optimum remains open".

Source [1] asks for the scaling of the UBB speed-up. No source that I read states the limit $`(D^2-1)/3`$ or the $D=9$ question. I found no answer in the literature (searched 29 December 2026).

### Materials

- `proposal.md` (this text)
- `sources.md` (proofs, literature notes, candidate format)
- `duplicate_check.md`
- `verify_proposal.py` and `verification_output.txt`
- `search/` (numerical searches behind the evidence)

### Tools used

Claude Code (`claude-opus-5-6`) for the literature check, duplicate screening, derivations, numerical search and verifier. The searches use single-threaded C, NumPy and SciPy. The verifier uses only the Python 3 standard library.

### AI trajectory

To be added: redacted trace of the preparation session.

### Contributors

Huai-Ming Yu | Independent researcher | https://github.com/hmyuuu | hmyuuu | proposer

### Confirmation

- [ ] The statement is written in my own words (or quotes are marked and attributed), and every source is real.
- [ ] I agree that the text of this issue is published under CC BY 4.0. OpenRSI Foundation may archive and redistribute the linked materials at the pinned version, under their own license if they carry one, otherwise text and data under CC BY 4.0 and code under Apache-2.0.

### Credit consent

- [ ] I agree to be credited as an author on OpenRSI-Physics follow-up papers according to contribution (each listed contributor has agreed).
- [ ] The website may show contributors' names and affiliations.

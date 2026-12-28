# [New problem] Can the fidelity of a six-photon Dicke state be measured with fewer than 13 local settings?

### Field

Quantum measurement and quantum state estimation — the fewest local measurement settings that determine a state fidelity.

### Statement

The six-qubit Dicke state with three excitations is

```math
|D\rangle=\frac1{\sqrt{20}}\sum_{\text{bit strings with three ones}}|b_1b_2\cdots b_6\rangle .
```

A **local setting** is a choice of six axes, one for each qubit. Each qubit is measured along its axis, with outcome $+1$ or $-1$. The experiment records the joint statistics of all six outcomes. The axes can differ from qubit to qubit.

A list of settings **determines the fidelity** if its outcome statistics fix $\langle D|\rho|D\rangle$ for every six-qubit state $\rho$.

**Is there a list of fewer than 13 local settings that determines the fidelity?**

Only $k=10,11,12$ settings are open. An answer is an explicit list with one of these sizes, or a proof that 13 is the minimum.

**Equivalent form.** Let $T$ be the table of the $3^6$ correlations $\langle D|\sigma_{j_1}\otimes\cdots\otimes\sigma_{j_6}|D\rangle$ with $j_q\in\lbrace x,y,z\rbrace$. Then $k$ settings are enough if and only if

```math
T=\sum_{i=1}^{k}c_i\;a_{i1}\otimes a_{i2}\otimes\cdots\otimes a_{i6},\qquad c_i\in\mathbb R,\quad a_{iq}\in\mathbb R^3 .
```

So the question asks for the real tensor rank of $T$. The lower-order correlations give no extra condition (proof in `sources.md`). If all six qubits use the same axis, the condition becomes a sum of sixth powers:

```math
r^6-9r^4z^2+9r^2z^4-z^6=\sum_{i=1}^{k}c_i\,(a_i\cdot(x,y,z))^6,\qquad r^2=x^2+y^2 .
```

### Best known result

| Settings | Status | Source |
|---|---|---|
| 21 | enough | Tóth et al. 2009 [1]; used in the experiments [2] and [3] |
| 17 | enough | this proposal: four of the 21 axes in [1] are not needed |
| 13 | enough | this proposal, exact certificate |
| 10, 11, 12 | **open** | |
| 9 or fewer | not enough | this proposal, rank argument |

Reference [1] says that "optimal decomposition of an operator is a very difficult, unsolved problem". It adds that "it would be interesting to look for better upper bounds". I found no later paper with fewer than 21 settings. A preprint of 2026 [3] still uses 21.

**The 13 settings.** All qubits use the same axis. The axes, before normalization, are

- $`(\pm X,Y,1)`$ with $`(X,Y)\approx(0.7185,\,0.6),\ (0.4712,\,0.3),\ (0.9939,\,0.8866),\ (0.6162,\,0.0168)`$;
- $`(0,Y,1)`$ with $`Y=0,\,-0.9,\,-0.4`$ and $`Y\approx-1.4385`$;
- $`(1,0,0)`$.

With real weights $W_i$ that add up to 1, the fidelity is

```math
\langle D|\rho|D\rangle=\frac12\sum_{i=1}^{13}W_i\;\Pr{}_i(\text{all six outcomes are equal}).
```

The verifier proves in rational arithmetic that an exact real solution exists next to these decimals.

**The lower bound 10.** Split $T$ into qubits 1–3 and qubits 4–6. This gives a $27\times27$ matrix of rank 10. Each setting adds a matrix of rank one.

**Numerical evidence.** I fitted $T$ with $k$ product terms from random starts. Each qubit had its own axes.

| $k$ | 10 | 11 | 12 | 13 |
|---|---|---|---|---|
| random starts | 570 | 723 | 2433 | 506 |
| starts that reach zero error | 0 | 0 | 0 | 161 |
| smallest squared error found | 0.80 | 0.42 | 0.14 | below $10^{-18}$ |

The squared size of $T$ is 29.4. I therefore expect the answer "no". This is evidence, not a proof.

**Why standard arguments do not settle it.**

- The rank argument stops at 10. The $27\times27$ matrix cannot have a larger rank, because $T$ is symmetric.
- A general real sextic in three variables can need 10 or 11 sixth powers [4]. That result does not treat this special sextic. It also does not treat different axes on different qubits.
- For W states a short induction gives the exact minimum $2N-1$ (`sources.md`). The same induction does not reach 13 here.

### Why it matters

Dicke states are used in sensing and in quantum networks. Their fidelity is the standard figure of merit. In the first six-photon experiment the 21 settings took 31.5 hours [2]. A smaller number reduces the changes of the analyzers. An optimal number would also be a rare exact result: the published bounds for Dicke states fix only the growth with $N$ [5].

Fewer settings do not always mean fewer photons. The weights of the 13 settings are large ($\sum|W_i|\approx234$). For the 17 settings $\sum|W_i|=47$ is possible. This problem asks only for the number of settings.

### How an answer can be checked

**A list with $k\le12$.** Submit the axes and weights and run

`python3 -I verify_proposal.py --candidate FILE`

- Exact rational data are checked on all 729 components of $T$. The axes can differ between qubits.
- If all qubits use the same axis, decimals with 12 or more digits are enough. The program then tries to prove that an exact real solution exists nearby. It uses the Newton–Kantorovich theorem in rational arithmetic.
- Other algebraic solutions need an exact check of the same 729 equations.

A very small numerical error is not enough. A tensor can sometimes be approximated with fewer terms than it needs.

**A proof that 13 is the minimum.** It must exclude $k=12$ for all real axes, also different ones on each qubit. This also excludes 10 and 11. Suitable evidence is a written proof, an exact algebraic certificate, or a verified interval search.

**Partial results.** These would be useful steps: exclude $k=10$ or $k=11$, or settle the case of equal axes on all qubits.

The default run uses only the Python standard library and takes less than a second. It checks the published 21 settings, the 17 and 13 settings and the lower bound 10. Fourteen negative controls are rejected. It does not decide the question.

### Sources

1. G. Tóth, W. Wieczorek, R. Krischek, N. Kiesel, P. Michelberger and H. Weinfurter, [Practical methods for witnessing genuine multi-qubit entanglement in the vicinity of symmetric states](https://doi.org/10.1088/1367-2630/11/8/083002), *New Journal of Physics* **11**, 083002 (2009). Read as [arXiv:0903.3910](https://arxiv.org/abs/0903.3910). This is the source of the 21 settings and of the open question.
2. W. Wieczorek, R. Krischek, N. Kiesel, P. Michelberger, G. Tóth and H. Weinfurter, [Experimental Entanglement of a Six-Photon Symmetric Dicke State](https://doi.org/10.1103/PhysRevLett.103.020504), *Physical Review Letters* **103**, 020504 (2009). Read in part as [arXiv:0903.2213](https://arxiv.org/abs/0903.2213).
3. J. Sun et al., [Experimental certification of multipartite Bell correlations using only few-body symmetric correlations](https://arxiv.org/abs/2609.37442), arXiv:2609.37442 (2026), preprint. Read in part.
4. M. Michałek, H. Moon, B. Sturmfels and E. Ventura, [Real rank geometry of ternary forms](https://doi.org/10.1007/s10231-016-0606-3), *Annali di Matematica Pura ed Applicata* **196**, 1025–1054 (2017). Read in part as [arXiv:1601.06574](https://arxiv.org/abs/1601.06574), Section 6.
5. Y. Zhou, C. Guo and X. Ma, [Decomposition of a symmetric multipartite observable](https://doi.org/10.1103/PhysRevA.99.052324), *Physical Review A* **99**, 052324 (2019). Read in part as [arXiv:1902.07496](https://arxiv.org/abs/1902.07496), Table I and Section V.

I found no solution in the literature (searched 28 December 2026). The source asks for better upper bounds. The number 13, the lower bound 10 and the wording as one yes-or-no question are mine.

### Materials

`proposal.md`, `sources.md` (proofs and search code), `duplicate_check.md`, `verify_proposal.py`, `verification_output.txt`. Pinned public links are to be added when the issue is posted.

### Tools used

Claude Code (`claude-opus-5-6`) for the literature check, duplicate screening, derivations, numerical search and verifier. NumPy, SciPy and SymPy for the search. The verifier needs only the Python 3 standard library.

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

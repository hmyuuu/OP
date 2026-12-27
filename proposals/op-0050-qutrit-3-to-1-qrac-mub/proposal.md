# [New problem] Are mutually unbiased bases optimal for reading one of three trits from a qutrit?

### Field

Quantum measurement theory and quantum information — quantum random access codes.

### Statement

Alice receives three independent uniform trits $`x=(x_1,x_2,x_3)\in\lbrace0,1,2\rbrace^3`$. She sends Bob a single qutrit in a state $\rho_x$. Bob then learns an independent uniform index $`y\in\lbrace1,2,3\rbrace`$ and must guess $x_y$. There is no other communication, shared entanglement or postselection. Input-independent shared randomness is allowed. Averaging over it cannot improve the best fixed strategy.

Each $\rho_x$ is a positive semidefinite complex $3\times3$ matrix of trace one. For each $y$, Bob may use any three-outcome positive operator-valued measure (POVM) with effects $M_{b|y}\succeq0$ on $\mathbb C^3$ satisfying $`\sum_{b=0}^2 M_{b|y}=I_3`$. Zero effects are allowed. The outcome is his guess.

Let $r$ be the unique real root of $3r^3-3r-1=0$ with $`r>1`$. **Does every strategy satisfy the following bound?**

```math
p=\frac{1}{81}\sum_x\sum_{y=1}^{3}
\mathrm{Tr}(\rho_x M_{x_y|y})
\ \le\ p_{\mathrm{MUB}}=\frac{4+2r}{9}.
```

Equivalently, put $`S_x=\sum_{y=1}^3 M_{x_y|y}`$. For fixed measurements Alice can choose a top eigenstate of $S_x$ separately for each string. The question is whether $`\sum_x\lambda_{\max}(S_x)\le 81p_{\mathrm{MUB}}`$ for every triple of POVMs.

### Best known result

Farkas, Miklin and Tavakoli (25 February 2025) [1, pp. 8–10] identify this case as open. The best strategy they report uses three mutually unbiased bases and attains approximately $0.69715$. Corollary 1 gives the unrestricted upper bound $(1+2/\sqrt{3})/3\approx0.71823$. The smaller numerical estimate $0.69853$ in Table 1 assumes projective measurements. Figure 2 also reports a numerical relaxation for general POVMs.

Here is the exact benchmark. Use the computational basis for $y=1$. For $y=2,3$ take the projectors onto the following vectors, with $a=y-2$ and $\omega=e^{2\pi i/3}$.

```math
|v_{a,b}\rangle=\frac{1}{\sqrt3}\sum_{j=0}^{2}\omega^{a j^2+bj}|j\rangle,
\qquad b=0,1,2.
```

Vectors from different bases have squared overlap $1/3$. For nine strings the characteristic polynomial of $S_x$ is $t(t-1)(t-2)$. For the other eighteen it is $t(t-1)(t-2)-1/3$. The largest roots are $2$ and $1+r$, respectively. The resulting score is $`[9\cdot2+18(1+r)]/81=p_{\mathrm{MUB}}\approx0.69714623169`$.

### Why it matters

Two mutually unbiased bases already give optimal readout for two trits encoded in a qutrit [1, Eq. (3)]. With three bases, the phase of a cyclic product of three overlaps affects the score for a given string even when all pairwise squared overlaps are fixed [1, Eq. (32) and Sec. 4]. This case tests whether the same measurement design remains optimal when Bob can choose among three questions.

### How an answer can be checked

For **yes**, prove the spectral inequality for all allowed effects. Any restriction to projective measurements needs a proof that it preserves the optimum. One checkable route is a polynomial certificate for the probability inequality in the real and imaginary matrix entries. For Hermitian matrices, positive semidefiniteness is equivalent to nonnegativity of all principal minors. A checker can verify the identities and signs over the real algebraic numbers, with $`1<r<2`$ selecting the required root.

For **no**, give nine effects and 27 states. A checker can verify Hermiticity, all principal minors, traces and measurement sums exactly, then certify $`p>p_{\mathrm{MUB}}`$ using rational root isolation. A strictly better score suffices without finding the new optimum.

The accompanying verifier certifies the benchmark and small cases. Global optimality remains the question.

### Sources

1. Máté Farkas, Nikolai Miklin and Armin Tavakoli, [Simple and general bounds on quantum random access codes](https://doi.org/10.22331/q-2025-02-25-1643), *Quantum* **9**, 1643 (25 February 2025). See [p. 8 for the open case](https://quantum-journal.org/papers/q-2025-02-25-1643/pdf/#page=8), [p. 9 for the projectivity assumption](https://quantum-journal.org/papers/q-2025-02-25-1643/pdf/#page=9) and [p. 10 for Table 2 and the explicit optimality question](https://quantum-journal.org/papers/q-2025-02-25-1643/pdf/#page=10).

### Materials

Local draft with `sources.md`, `duplicate_check.md`, `verify_proposal.py` and `verification_output.txt`. No public upload.

### Tools used

OpenAI Codex, web search, Crossref, GitHub search and Python 3 standard library.

### AI trajectory

`sources.md` and `duplicate_check.md` summarize the AI-assisted preparation and screening. No public trajectory is linked.

### Contributors

Huai-Ming Yu | Independent researcher | https://github.com/hmyuuu | hmyuuu | proposer

### Confirmation

- [x] The statement is written in my own words (or quotes are marked and attributed), and every source is real.
- [ ] I agree that the text of this issue is published under CC BY 4.0. OpenRSI Foundation may archive and redistribute the linked materials at the pinned version, under their own license if they carry one, otherwise text and data under CC BY 4.0 and code under Apache-2.0.

### Credit consent

- [ ] I agree to be credited as an author on OpenRSI-Physics follow-up papers according to contribution (each listed contributor has agreed).
- [ ] The website may show contributors' names and affiliations.

# [New problem] How sharply can one measurement reproduce all 210 quartic Majorana observables on five modes?

### Field

Quantum information — measurement incompatibility and partial fermionic tomography

### Statement

On the full five-mode Fock space $\mathbb C^{32}$, let $`\gamma_1,\ldots,\gamma_{10}`$ be Hermitian Majorana operators with $`\gamma_j\gamma_k+\gamma_k\gamma_j=2\delta_{jk}I`$. For each of the $m=\binom{10}{4}=210$ four-element subsets $`S=\{i,j,k,\ell\}`$ of $`\{1,\ldots,10\}`$, take $`i<j<k<\ell`$ and define $`A_S=-\gamma_i\gamma_j\gamma_k\gamma_\ell`$. Its two effects at common sharpness $\eta\in[0,1]$ are

```math
M_S^\eta(a)=\tfrac12(I+a\eta A_S),\qquad a\in\{-1,1\}.
```

**Determine the exact largest $\eta=\eta_\star$ for which all 210 measurements are jointly measurable.** One parent measurement on one copy must work for every input state. Equivalently, find the threshold for the existence of positive semidefinite operators $G_s$ indexed by sign strings $`s\in\{-1,1\}^{210}`$ with

```math
\sum_s G_s=I,\qquad
\sum_{s:\,s_S=a}G_s=M_S^\eta(a)\quad\text{for every }S,a.
```

The parent may be any positive operator-valued measure (POVM). Classical randomization and post-processing are allowed. The marginals alone are prescribed. No quadratic observables are requested.

### Best known result

McNulty, Calegari and Oszmaniec [1, p. 10, Lemma 1] reduced this threshold to an exact spectral maximum. Writing $`H_s=\sum_S s_S A_S`$ gives

```math
210\eta_\star=\max_s\|H_s\|_\infty
=\max_{\|\psi\|=1}\sum_S|\langle\psi|A_S|\psi\rangle|,
```

where the norm is the largest absolute eigenvalue. Their Theorem 2(ii) establishes order $1/n$ for quartics at large mode number $n$. The finite-size optimum is explicitly left open in Section 8. Later work [2, 3] gives asymptotic bounds and a general parent construction. The five-mode value still requires evaluating the maximum.

**Benchmarks derived for this proposal.** Let $\alpha$ be the unique root in $(51.65811618,51.65811619)$ of

```math
x^4-36x^3-792x^2-1008x+7056=0.
```

The accompanying certificate and argument give

```math
0.2459910294<\alpha/210\le\eta_\star<1/\sqrt{15}.
```

For the lower bound, read the hexadecimal integer `353cdf6d2f5934dea295409865435597a278bcfeb022068c2c064` as 210 bits, most significant bit first, with 1 encoding $+1$ and 0 encoding $-1$. Assign the bits to increasing four-tuples in lexicographic order. With $`\gamma_{2j-1}=Z_1\cdots Z_{j-1}X_j`$ and $`\gamma_{2j}=Z_1\cdots Z_{j-1}Y_j`$ in Pauli notation, the even-parity block has eigenvalue $\alpha$. Whether this signing is optimal is unresolved.

The upper bound uses a five-mode constraint proved in `sources.md`. Every pure parity eigenstate has at least one unit of squared bilinear expectations in total, leaving at most 14 for the quartics. Cauchy–Schwarz gives $\eta_\star\le1/\sqrt{15}$ and the integer characteristic polynomial of each block excludes equality.

### Why it matters

Dividing each reported sign by $\eta$ estimates the corresponding four-point correlation with second moment $1/\eta^2$ [1, p. 3]. A parent whose normalized effects are mixtures of pure fermionic Gaussian states can reach at most $1/\sqrt{21}$ at five modes (derivation in `sources.md`). The witness already exceeds this limit, and the exact threshold would quantify how far the improvement can go.

### How an answer can be checked

Submit an exact value $L/210$, a signing attaining $L$, and a proof that every signing has norm at most $L$. A direct parent with a matching impossibility proof also suffices. Each $H_s$ splits into two $16\times16$ parity blocks. A verifier can check an attaining block by exact characteristic polynomials and root isolation. For a computer-assisted upper bound, supply reproducible coverage of all cases, including the justification for any symmetry reductions, and checkable bounds for every remaining case. A better signing alone would improve the lower bound.

### Sources

1. D. McNulty, S. Calegari and M. Oszmaniec, [Optimal Fermionic Joint Measurements for Estimating Non-Commuting Majorana Observables](https://doi.org/10.22331/q-2025-11-17-1914), *Quantum* **9**, 1914 (2025). See [p. 15, Section 8](https://quantum-journal.org/papers/q-2025-11-17-1914/pdf/#page=15) for the open finite-size problem.
2. D. McNulty, [A Graph-Theoretic Approach to Quantum Measurement Incompatibility](https://arxiv.org/pdf/2511.15954#page=11) (2025), Proposition 11 and the paragraph before Section VII.
3. D. McNulty, P. Facchi and S. Pascazio, [Compatibility of Pauli Observables](https://arxiv.org/pdf/2611.06592#page=11) (2026), Theorem 3, Eqs. (40)–(41).

### Materials

Local draft package with `sources.md`, `duplicate_check.md`, `verify_proposal.py` and `verification_output.txt`. Run `python3 verify_proposal.py` with Python 3.8 or later.

### Tools used

OpenAI Codex, web and citation searches, GitHub issue search and Python 3 standard library. The numerical search suggested a signing. The certificate uses exact arithmetic.

### AI trajectory

`sources.md` under “Preparation record” gives a redacted account of source selection, duplicate checks, the search and independent verification.

### Contributors

Huai-Ming Yu | Independent researcher | https://github.com/hmyuuu | hmyuuu | proposer

### Confirmation

- [x] The statement is written in my own words (or quotes are marked and attributed), and every source is real.
- [ ] I agree that the text of this issue is published under CC BY 4.0. OpenRSI Foundation may archive and redistribute the linked materials at the pinned version, under their own license if they carry one, otherwise text and data under CC BY 4.0 and code under Apache-2.0.

### Credit consent

- [ ] I agree to be credited as an author on OpenRSI-Physics follow-up papers according to contribution (each listed contributor has agreed).
- [ ] The website may show contributors' names and affiliations.

# [New problem] When does raising the power of collective spin by two reduce metrological gain?

### Field

Quantum Estimation and Quantum Metrology — single-parameter estimation with nonlinear spin generators

### Statement

For $N\ge 2$ qubits let $`J_z=\frac12\sum_{i=1}^N Z_i`$, where $Z_i$ is Pauli $Z$ on qubit $i$. An unknown phase $\theta$ acts once through $\exp(-i\theta J_z^k)$, with integer $k\ge1$. Take the ordinary operator power, including repeated site indices. There is no noise or ancillary system.

Write $F_Q(\rho,H)$ for the symmetric logarithmic derivative quantum Fisher information (QFI) of this unitary model with generator $H$. Define the gain from allowing entangled input states by

```math
s_k(N)=
\frac{\max_{\rho}F_Q(\rho,J_z^k)}
     {\max_{\rho\in\mathrm{Sep}}F_Q(\rho,J_z^k)},
```

where the numerator ranges over all $N$-qubit states and $\mathrm{Sep}$ is the convex hull of all pure product states. The individual qubits can have different states.

**Determine the least integer $N_\star\ge2$ such that**

```math
s_k(N)>s_{k+2}(N)
\qquad\text{for every integer }N\ge N_\star
\text{ and every integer }k\ge1,
```

**or prove that no finite threshold exists. Is $N_\star=7$?** The same cutoff must work for both parities and for powers that grow with $N$. This makes the large- $N$ conjecture in [1] precise. Seven is a candidate motivated by the linear-to-cubic crossover.

An equivalent formulation uses only independent Bernoulli variables $B_i$ with $`\Pr(B_i=1)=p_i`$. Put $`X=\sum_i B_i`$, $g_k(j)=(2j-N)^k$ and $`D_k=\max_{0\le j\le N}g_k(j)-\min_{0\le j\le N}g_k(j)`$ over integer $j$. Then

```math
R_k(N)=\frac{1}{s_k(N)}
=\frac{4}{D_k^2}\max_{p\in[0,1]^N}\mathrm{Var}\bigl(g_k(X)\bigr).
```

Indeed, QFI is convex and equals four times the variance on pure states. The unrestricted optimum is the squared spectral width, attained by an equal superposition of extreme eigenstates. A product state's probabilities for $Z_i=+1$ realize any $p$ in the cube. The factor $2^{-k}$ cancels from the ratio. Thus the required comparison is $`R_k(N)<R_{k+2}(N)`$.

### Best known result

Imai, Smerzi and Pezzè [1] (2025, Observation 3) report $`s_2<s_1<s_3`$ for $3\le N\le6$ and $`s_2<s_3<s_1`$ for $N\ge7$. They conjecture $`s_k>s_{k+2}`$ for large $N$ and plot $3\le N\le9$, $1\le k\le9$. Their Observation 1(b) gives numerical evidence for identical local states at higher powers. A proof using that restriction must justify it.

The fixed- $k$ expansion of Boixo et al. [2] (2008) gives $`s_k(N)\sim N/A_k`$ for odd $k$ and $`s_k(N)\sim N/(4A_k)`$ for even $k$, where $A_1=1$ and $A_k=k(1-1/k)^{k-1}$ for $k\ge2$. The error control depends on $k$, leaving the uniform cutoff unresolved.

The accompanying exact checks establish $`s_1(6)<s_3(6)`$ and certify all 640 comparisons with $7\le N\le16$ and $1\le k\le64$ over the full separable class.

### Why it matters

A larger power can increase the absolute sensitivity of both separable and entangled probes [2]. The ratio $s_k$ isolates the potential improvement due to entanglement [1]. The threshold would tell us when that improvement decreases at every step within each parity class.

### How an answer can be checked

For a finite answer $M$, prove the inequality for all $N\ge M$ and all $k\ge1$, and certify a failure at $M-1$ if $`M>2`$. For an infinite answer, prove failures for unbounded $N$. A single violation at $N\ge7$ rules out seven and gives a lower bound on any finite cutoff.

For fixed $(N,k)$ it suffices to maximize over $X=a+\mathrm{Binomial}(m,p)$ for integers $a,m\ge0$, $a+m\le N$, and $0\le p\le1$. The reduction in `sources.md` retains deterministic qubits. Each resulting objective is a rational polynomial in $p$. A checker can verify strict separation by rational Bernstein bounds, or compare endpoints and all real stationary values by exact root isolation, including equality cases. A proof covering the remaining infinite ranges needs a checkable argument with explicit quantifiers.

### Sources

1. S. Imai, A. Smerzi and L. Pezzè, [Metrological usefulness of entanglement and nonlinear Hamiltonians](https://doi.org/10.1103/PhysRevA.111.L020402), *Physical Review A* **111**, L020402 (2025). [Author PDF, p. 4 after Observation 3](https://arxiv.org/pdf/2405.15703v2#page=4) and [Appendix C](https://arxiv.org/pdf/2405.15703v2#page=8).
2. S. Boixo et al., [Quantum-limited metrology with product states](https://doi.org/10.1103/PhysRevA.77.012317), *Physical Review A* **77**, 012317 (2008). [Author PDF, Sec. III, Eqs. (3.7) and (3.19)](https://arxiv.org/pdf/0710.0285v2#page=5).

### Materials

Local accompanying files are `sources.md`, `duplicate_check.md`, `verify_proposal.py` and `verification_output.txt`. Run `python3 -I -B -S verify_proposal.py`. The separate `--negative-control` invocation deliberately exits with code 1.

### Tools used

OpenAI Codex, web and scholarly literature search, Crossref, OpenAlex, Semantic Scholar, GitHub issue search and Python 3 standard-library exact arithmetic.

### AI trajectory

`duplicate_check.md`, section “Redacted activity log”, records the research and verification steps with their results.

### Contributors

Huai-Ming Yu | Independent researcher | https://github.com/hmyuuu | hmyuuu | proposer

### Confirmation

- [x] The statement is written in my own words (or quotes are marked and attributed), and every source is real.
- [ ] I agree that the text of this issue is published under CC BY 4.0. OpenRSI Foundation may archive and redistribute the linked materials at the pinned version, under their own license if they carry one, otherwise text and data under CC BY 4.0 and code under Apache-2.0.

### Credit consent

- [ ] I agree to be credited as an author on OpenRSI-Physics follow-up papers according to contribution (each listed contributor has agreed).
- [ ] The website may show contributors' names and affiliations.

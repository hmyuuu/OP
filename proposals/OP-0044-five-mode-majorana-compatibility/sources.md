# Five-mode quartic Majorana measurements

Literature and verification notes for OP-0044. Checked on 28 December 2026 in Taipei (27 December UTC).

## Published source and scope

**[1] Daniel McNulty, Susane Calegari and Michał Oszmaniec.** [Optimal Fermionic Joint Measurements for Estimating Non-Commuting Majorana Observables](https://doi.org/10.22331/q-2025-11-17-1914). *Quantum* **9**, 1914, published 17 November 2025. The [Crossref record](https://api.crossref.org/works/10.22331/q-2025-11-17-1914) returned `journal-article`, the same authors, journal, title, volume, article number and date, and DOI **10.22331/q-2025-11-17-1914**. The [journal PDF](https://quantum-journal.org/papers/q-2025-11-17-1914/pdf/) records acceptance on 5 November 2025. [arXiv:2402.19349](https://arxiv.org/abs/2402.19349) is the corresponding preprint.

The following page references are to the opened journal PDF.

| Location | What is relevant |
| --- | --- |
| [p. 3, Eqs. (1)–(7)](https://quantum-journal.org/papers/q-2025-11-17-1914/pdf/#page=3) | The phase in Eq. (3) is $i^{\binom{4}{2}}=-1$ here. Eq. (6) sets the binary noise model. The paragraph after Eq. (7) explains the unbiased sign estimator. Larger marginal sharpness can be reduced by flipping the reported sign at random. |
| [p. 10, Lemma 1, Eqs. (37)–(38)](https://quantum-journal.org/papers/q-2025-11-17-1914/pdf/#page=10) | The maximum norm of the signed sum, divided by the number of monomials, gives the common threshold. Lemma 1 uses $k$ for the degree, hence $k=4$. |
| [p. 10, Theorem 2(ii)](https://quantum-journal.org/papers/q-2025-11-17-1914/pdf/#page=10) | The theorem changes the degree notation to $2k$, hence $k=2$. The restriction “all n sufficiently large” matters. The upper bound is $\sqrt{\binom n2/\binom{2n}4}$ in this case. |
| [pp. 14–15, Section 8](https://quantum-journal.org/papers/q-2025-11-17-1914/pdf/#page=15) | On p. 15 the authors write, “A full characterization of the incompatibility robustness, as well as an optimal joint measurement for every system size, also remains open.” |

The paper poses a general finite-size problem. This draft selects its five-mode, degree-four instance. The authors do not single out five modes or propose the algebraic number below. The scaling question in Conjecture 1 is a separate matter.

## Follow-up and citation check

**[2] Daniel McNulty.** [A Graph-Theoretic Approach to Quantum Measurement Incompatibility](https://arxiv.org/pdf/2511.15954#page=11), arXiv:2511.15954, 20 November 2025. Page 11, Eq. (38) and Proposition 11 give asymptotic scaling for fixed even degree. The paragraph just before Section VII says “it remains open to find the optimal joint measurements for this task.” Here the graph has four-subsets of ten labels as vertices, with odd intersection giving an edge. The asymptotic result supplies no five-mode optimum.

**[3] Daniel McNulty, Paolo Facchi and Saverio Pascazio.** [Compatibility of Pauli Observables](https://arxiv.org/pdf/2611.06592#page=11), arXiv:2611.06592, 4 November 2026. Theorem 3, Eqs. (40)–(41), covers vertex-transitive families. It gives the state optimization and a parent from an optimizing seed. The worked [Majorana construction on pp. 15–16](https://arxiv.org/pdf/2611.06592#page=15) uses quadratic operators attached to edges. Those results do not evaluate the maximum over the complete quartic family.

The [INSPIRE citation query](https://inspirehep.net/api/literature?q=refersto%3Arecid%3A2763338&size=50&fields=titles,dois,arxiv_eprints,earliest_date) for [record 2763338](https://inspirehep.net/literature/2763338) returned nine records. Two cover the preprint and journal versions of the projective simulation work. The [Semantic Scholar citation query](https://api.semanticscholar.org/graph/v1/paper/ARXIV:2402.19349/citations?fields=title,externalIds,year&limit=100) returned six records, all represented in the INSPIRE results. I screened the eight distinct works, including [3] above. I found [2] separately by topic search.

| Other citing work, by first appearance | Relevance to the threshold |
| --- | --- |
| J. Majsak, D. McNulty and M. Oszmaniec, [A simple and efficient joint measurement strategy for estimating fermionic observables and Hamiltonians](https://doi.org/10.1038/s41534-025-00957-7), [2024 manuscript](https://arxiv.org/pdf/2402.19230#page=1), *npj Quantum Information* (2025) | Gives a Gaussian measurement protocol for quadratic and quartic estimation and sample-complexity guarantees. It does not optimize over arbitrary parents on five modes. |
| [The fermionic linear optical extent is multiplicative for 4 qubit parity eigenstates](https://arxiv.org/abs/2407.20934) (2024) | Concerns a decomposition cost for states. |
| [Pretty-good simulation of all quantum measurements by projective measurements](https://arxiv.org/abs/2501.09339) (2025), [IEEE publication](https://doi.org/10.1109/TIT.2026.3678498) (2026) | Asks which individual POVMs can be implemented with projective measurements and classical resources. |
| [No Free Compression in Quantum Relaxations for Optimization](https://arxiv.org/pdf/2608.25151#page=2) (2026) | Its exact Majorana result covers the complete quadratic family. |
| [Learning Local Fermionic Lindbladians under Parity Superselection](https://arxiv.org/abs/2610.00448) (2026) | Studies learning generators of dynamics. |
| [Sample complexity of learning fermionic and bosonic Gaussian states with single-copy and entangled measurements](https://arxiv.org/abs/2611.13428) (2026) | Estimates Gaussian states given copies. The proposed effects must work on arbitrary inputs. |
| J. Cai and S. Yu, [Optimal Error Trade-offs for Jointly Measuring Sharp Binary Observables](https://arxiv.org/pdf/2612.17628#page=1) (10 December 2026) | Treats pairs and pairwise anticommuting families. Distinct quartics in the proposed family can commute, for instance when disjoint. |

Additional web searches included `"Majorana" "incompatibility robustness" McNulty 2026`, `"quartic Majorana" "sharpness" measurement 210 ten 2026 5 modes signed Hamiltonians`, `"Majorana" "210" "joint measurability" five modes 10 Majoranas 4 signed fermionic correlations norm`, `"degree-4 Majorana" "five modes" joint measurements optimal four-point correlations 2026 l1-norm` and `"Majorana" "51.658116" fermionic quartic "210" norm sharpness`. The searches found no evaluation of this maximum or larger proved lower bound for these 210 effects. This assessment covers indexed work seen on the check date. Citation indexes can lag.

## Derivations specific to this proposal

The arguments below supply benchmarks and show what the checker establishes. They are separate from the published results.

### From a signing to a joint measurement

Write $d=32$, $m=210$. Taking traces against $A_S$ in the marginal difference equation and summing gives

```math
dm\eta=\sum_s\mathrm{tr}(G_s H_s)
\le d\max_s\lambda_{\max}(H_s).
```

Negating every sign exchanges the two spectral extremes. Maximizing the expectation over states and then choosing each sign independently yields the absolute-expectation expression in the draft.

For the reverse direction, fix any $s$ and a density matrix $\rho$ with $\mathrm{tr}(\rho H_s)=L\ge0$. Take the $d^2$ Majorana monomials $U_T$ up to phase, one for each subset $T$ of the ten labels. These are the five-qubit Pauli operators up to phases. The effects $`E_T=U_T\rho U_T^\dagger/d`$ sum to $I$ by Pauli averaging. Write $`U_T^\dagger A_S U_T=\chi_T(S)A_S`$. Report $`s_S\chi_T(S)`$ on outcome $T$. Orthogonality of Pauli conjugation characters gives

```math
\sum_T s_S\chi_T(S)E_T=s_S\mathrm{tr}(\rho A_S)A_S .
```

Now randomize uniformly over permutations of the ten labels. Conjugate the parent by the corresponding unitaries, permute the reported coordinates and correct any induced signs. Adjacent signed exchanges suffice by [1, Eq. (36)]. Each target then sees the mean coefficient $L/m$. Some coefficients before averaging may be negative, which is allowed for this classical reporting rule. A recorded outcome includes the permutation, so grouping outcomes by their full sign strings gives the stated parent. Thus a single attained eigenvalue already provides a lower bound on the full space.

### Exact witness

Use $`\gamma_{2j-1}=Z_1\cdots Z_{j-1}X_j`$ and $`\gamma_{2j}=Z_1\cdots Z_{j-1}Y_j`$, with mode 1 the least significant occupation bit. Read the integer

`353cdf6d2f5934dea295409865435597a278bcfeb022068c2c064`

in binary with width 210, discarding only the two leading padding bits of the 53 hexadecimal digits. Start with bit 209 for $(1,2,3,4)$ and end with bit 0 for $(7,8,9,10)$. A one means $+1$. The even block has characteristic polynomial $F(x)G(x)^3$ with

```math
\begin{aligned}
F(x)&=x^4-36x^3-792x^2-1008x+7056,\\
G(x)&=x^4+12x^3-8x^2-432x-944 .
\end{aligned}
```

The checker obtains this identity from integer power traces and Newton identities. For every signing, each block has $`\mathrm{tr}(H_s^2)=16\cdot210=3360<2\cdot50^2`$ by orthogonality. Consequently at most one eigenvalue per block has magnitude at least 50, counted with multiplicity. Exact rational substitutions at $51.65811618$ and $51.65811619$ give opposite signs for $F$, in that order negative and positive. The root $\alpha$ between them is the even block's top eigenvalue. The construction above with its eigenprojector proves $\eta_\star\ge\alpha/210$.

### A strict upper bound at five modes

Every signed sum preserves parity. For its largest eigenvalue one may take a unit eigenvector $\psi$ of definite parity. In either sector the identity, the 45 bilinears $`i\gamma_j\gamma_k`$ for $`j<k`$, and the 210 quartics form a trace-orthogonal basis. Indeed the product of two distinct such monomials has support of size between 1 and 8, so its trace against both the identity and the ten-label parity operator vanishes. Each basis element has squared Hilbert–Schmidt norm 16. For $B_2$ and $B_4$ the sums of squared expectations of the two respective families, expanding the pure-state projector therefore gives $`1+B_2+B_4=16`$.

**Why $B_2\ge1$.** A product of individual Majoranas can send any occupied basis string to the vacuum up to phase and only flips signs of Majorana coordinates. Choose a string with nonzero amplitude. The transformed state has even parity, vacuum component $c\ne0$ and the exterior-algebra form $\psi=c+\beta+\delta$, with degrees $0,2,4$ on $\mathbb C^5$. Put $B=\beta/c$. Then $e^{-B}\wedge\psi=c+\omega$ with $\omega$ a four-form. There is a nonzero contraction $\iota_u$ annihilating $\omega$. Indeed every four-form in five dimensions is contraction of a fixed volume form by some vector $u$, and $\iota_u^2=0$. For $\omega=0$ any nonzero $u$ works. Differentiating the exterior exponential gives

```math
\big(\iota_u-(\iota_u B)\wedge\big)\psi=0 .
```

Contraction and exterior multiplication are linear combinations of annihilation and creation operators. Thus a nonzero complex linear combination $\gamma(a)+i\gamma(b)$ annihilates $\psi$, where $a,b\in\mathbb R^{10}$ and $`\gamma(a)=\sum_j a_j\gamma_j`$. Squaring it forces $a\cdot b=0$ and $`\|a\|=\|b\|>0`$. Normalize both vectors. Then $i\gamma(a)\gamma(b)$ has expectation $-1$. Its coefficient vector on the bilinears is the unit bivector $a\wedge b$. Cauchy–Schwarz gives $B_2\ge1$.

It follows that $B_4\le14$ and $210\eta_\star\le\sqrt{210\cdot14}=14\sqrt{15}$. Equality would put $14\sqrt{15}$ in one block's spectrum. Its characteristic polynomial has integer coefficients because the matrix entries are Gaussian integers and the matrix is Hermitian. Its algebraic conjugate $-14\sqrt{15}$ would occur in that same block, contradicting the trace-square bound. Hence $`\eta_\star<1/\sqrt{15}`$.

### A Gaussian comparison

For an occupation eigenstate the only nonzero bilinear expectations come from the five mode pairs, each of magnitude one. A fermionic Gaussian unitary rotates the Majorana coordinates orthogonally, preserving $B_2$. Thus all such pure Gaussian states have $B_2=5$ and $B_4=10$. For every signing their expectation of $H_s$ is at most $\sqrt{210\cdot10}$, also valid for convex mixtures. Applying the trace argument to parents whose nonzero effects divided by their trace are such mixtures gives $\eta\le1/\sqrt{21}$. Classical post-processing preserves this restriction. The certified lower bound is strictly larger. This explains the usefulness of the five-mode instance.

## Preparation record

1. Read the brief and current issue form. Screened candidate questions against both live catalogs and all-state GitHub issue searches. The search record is in `duplicate_check.md`.
2. Checked the published PDF, Crossref metadata, the two citing-paper lists and follow-ups above. Selected only the finite quartic question.
3. Explored the even block using single-threaded Python with random complex starting vectors. Alternated signs of the 210 expectations with power iterations on the signed matrix. This heuristic supplied the displayed sign string. Its floating-point values are unnecessary for verification.
4. Reconstructed the matrices from the bit string and checked the factorization, isolating interval and two deliberately inadequate all-plus blocks with `python3 verify_proposal.py`. The script uses integer pairs for complex entries. The optional `--signs HEX` argument compares both block norms with $\alpha$ by exact polynomial arithmetic. The upper bound and measurement construction require the arguments above. No claim of a global search is made.
5. Prepared the files locally. No submission or public upload was made.

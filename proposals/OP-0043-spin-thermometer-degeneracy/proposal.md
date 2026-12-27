# [New problem] Does the star maximize the degeneracy of an Ising thermometer’s first excited level?

### Field

Quantum Estimation and Quantum Metrology — equilibrium quantum thermometry

### Statement

Let $N\ge 2$ be an integer. Consider a thermometer of $N$ spin- $1/2$ particles with Hamiltonian

```math
H=\sum_{i=1}^N h_i Z_i+\sum_{1\le i<j\le N}J_{ij}Z_iZ_j,
```

where $Z_i$ is Pauli $Z$ on spin $i$. All coefficients are finite real numbers of either sign or zero. Any interaction graph is allowed. The $2^N$ spin configurations $s_i=\pm1$ have energies $E(s)$ obtained by substituting $s_i$ for $Z_i$.

Suppose exactly one configuration has minimum energy $E_0$. Let $E_1$ be the smallest energy strictly above $E_0$, set $`\Delta=E_1-E_0`$, and write $`g_1=\#\{s:E(s)=E_1\}`$.

**Prove or disprove** the conjecture of Abiuso et al. [1, p. 7, footnote 10] that for every such thermometer

```math
g_1\le 2^{N-1}+N-1.
```

A common positive rescaling lets one fix any desired gap $`\Delta>0`$. Only exact coincidences at the first excited energy count.

### Best known result

Abiuso et al. [1, 12 April 2024, Eqs. (13)–(17)] attain the proposed bound for every $N$. Take $`b>0`$ and

```math
H_\star=b(N-3)Z_1+b\sum_{i=2}^N(1+Z_1)Z_i .
```

For $s_1=+1$ and $k$ positive leaves, the energy is $b(4k-N-1)$ with multiplicity $\binom{N-1}{k}$. For $s_1=-1$, all $2^{N-1}$ configurations have energy $b(3-N)$. The unique ground state has $s_1=+1$ and $k=0$. The two branches meet at $k=1$, giving gap $4b$ and the claimed multiplicity.

An elementary upper bound is $3\cdot 2^{N-2}$. If $J_{ij}\ne0$, fix every spin except $i,j$. The alternating sum of the four energies is $4J_{ij}$, so at most three can equal $E_1$. With no bonds, uniqueness forces every field to be nonzero. Flip costs are then positive and additive, so only single flips can attain the gap and $g_1\le N$.

The accompanying exact check gives maxima $3,6,11,20,37$ for $N=2,\ldots,6$, respectively. The general upper bound in the conjecture remains open in the literature checked through 28 December 2026.

### Why it matters

With $k_{\mathrm B}=1$, the temperature quantum Fisher information of the Gibbs state is $`F_T=\mathrm{Var}_T(H)/T^4`$ [1, Sec. 2]. For each fixed probe with a unique ground state, $`\lim_{T\downarrow0} T^4 e^{\Delta/T} F_T/\Delta^2=g_1`$ [2, Eq. (113)]. The conjecture would give the sharp low-temperature coefficient at fixed gap for this whole class of two-body probes.

### How an answer can be checked

A proof must cover arbitrary real fields and pair couplings at every size. For a disproof, one finite example suffices. Supply the coefficients and exact evidence of a unique minimum and at least $2^{N-1}+N$ configurations tied at the next distinct energy. Rational certificates suffice in principle because any prescribed ordering with ties imposes rational linear equalities and strict inequalities on the coefficients. Rational points are dense in the linear subspace defined by those equalities.

The checker enumerates all configurations of a supplied rational Hamiltonian. To check the upper bound at small sizes, let $D(S)$ be the energy cost of flipping precisely the set $S$ from the ground state. For disjoint nonempty $A,B,C$, cancellation of all one- and two-spin terms gives

```math
D(A\cup B)+D(A\cup C)+D(B\cup C)
=D(A)+D(B)+D(C)+D(A\cup B\cup C).
```

The right side is at least $4\Delta$, so at least one of the three pairwise unions costs more than $\Delta$. The checker finds the smallest family of flip sets containing at least one member of each such triple. If its size is $m$, then $g_1\le 2^N-1-m$. For $2\le N\le6$ this matches the star. A proof for arbitrary $N$ requires separate review.

### Sources

1. P. Abiuso et al., [Optimal thermometers with spin networks](https://doi.org/10.1088/2058-9565/ad37d3), *Quantum Science and Technology* **9**, 035008 (2024). [Published PDF](https://iopscience.iop.org/article/10.1088/2058-9565/ad37d3/pdf), Eq. (3), Sec. 3.1 and footnote 10.
2. Y. Aiache et al., [From Spectral Structure to Sensing Limits in Quantum Thermometry](https://doi.org/10.3390/e28121377), *Entropy* **28**, 1377 (2026), Eq. (113).
3. J. López González et al., [Quantum thermometry with k-local Hamiltonians](https://arxiv.org/abs/2611.18327v1), preprint (2026), Eqs. (22)–(24). The authors compute spectra for a family of stars and compare heat capacities. The multiplicity bound concerns every diagonal pair Hamiltonian.

### Materials

Local proposal package with `sources.md`, `duplicate_check.md`, `verify_proposal.py` and `verification_output.txt`.

### Tools used

OpenAI Codex, web and literature search, GitHub issue search, Crossref, OpenAlex and Python 3 standard library.

### AI trajectory

See the redacted activity record under “Research and verification log” in `sources.md`.

### Contributors

Huai-Ming Yu | Independent researcher | https://github.com/hmyuuu | hmyuuu | proposer

### Confirmation

- [x] The statement is written in my own words (or quotes are marked and attributed), and every source is real.
- [ ] I agree that the text of this issue is published under CC BY 4.0. OpenRSI Foundation may archive and redistribute the linked materials at the pinned version, under their own license if they carry one, otherwise text and data under CC BY 4.0 and code under Apache-2.0.

### Credit consent

- [ ] I agree to be credited as an author on OpenRSI-Physics follow-up papers according to contribution (each listed contributor has agreed).
- [ ] The website may show contributors' names and affiliations.

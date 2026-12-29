# [New problem] Are three copies always enough to make a noisy Bell pair useful for metrology?

### Field

Quantum metrology — quantum Fisher information, metrologically useful entanglement, multi-copy activation.

### Statement

Alice and Bob share $n$ copies of a two-qubit state $\rho$. Alice holds all first qubits. Bob holds all second qubits. A phase is imprinted by a local Hamiltonian $`H=A\otimes 1+1\otimes B`$. Here $A$ and $B$ can act jointly on all $n$ qubits of one side. The **metrological gain** [1] compares the quantum Fisher information $`F_Q`$ with the best value for separable states:

```math
g(\rho^{\otimes n})=\max_{A,B}\frac{F_Q[\rho^{\otimes n},H]}{(a_{\max}-a_{\min})^2+(b_{\max}-b_{\min})^2},
```

where $`a_{\max},a_{\min},b_{\max},b_{\min}`$ are the extreme eigenvalues of $A$ and $B$. The state $\rho$ is **useful with $n$ copies** if $`g(\rho^{\otimes n})>1`$. A useful state stays useful if more copies are added.

Let $\rho$ be a **Bell-diagonal state**: a mixture of the four Bell states with weights $`q=(q_I,q_X,q_Y,q_Z)`$. Up to local unitaries, these are all two-qubit states with maximally mixed marginals [3].

**If a Bell-diagonal state is useful with some number of copies, is it always useful with three copies?**

**Equivalent finite form** (proved in `sources.md`). A string is $`k\in\{I,X,Y,Z\}^n`$, not all $I$. Let $`\mu(s)=\prod_i q_{s_i}`$ for each $`s\in\{I,X,Y,Z\}^n`$. Let $sk$ be the sitewise Pauli product without phase. Define

```math
g^{\pm}_k(q)=\sum_{s\,:\,\sigma_s\sigma_k=\pm\sigma_k\sigma_s}\frac{\bigl(\mu(s)-\mu(sk)\bigr)^2}{\mu(s)+\mu(sk)} ,
```

where terms with zero denominator are omitted. Then $`g(\rho^{\otimes n})`$ is the largest $`g^{\pm}_k(q)`$ over strings of length $n$. Only the numbers $(a,b,c)$ of $X$, $Y$ and $Z$ in $k$ matter. So the question is:

> Does $`g^{\pm}_k(q)>1`$ for one string $k$ of any length imply $`g^{\pm}_{k'}(q)>1`$ for some string $k'$ of length at most 3?

### Best known result

**Published.**

- Tóth, Vértesi, P. Horodecki and R. Horodecki [1] (2020) show that extra copies can activate useless states. For a singlet mixed with white noise, they find the noise limits 0.3596 (one copy) and 0.3675 (two copies). They write that the relation between metrology and the structure of quantum states "requires further study".
- Trényi et al. [2] (2024) use $`\sigma_z^{\otimes M}`$ on $M$ copies of the two-qubit isotropic state. They see "an optimal number of copies above which the metrological performance does not improve". They do not say how many copies activation can need.

**Derived for this proposal** (proofs in `sources.md`).

1. The finite form above. Local ancillas do not help a Bell-diagonal state.
2. **Werner states are solved.** Let $`\rho=p\,|\Phi^+\rangle\langle\Phi^+|+(1-p)\,1/4`$. Copies activate it if and only if $`p>p_3=0.61021\ldots`$ Three copies are enough, and more copies never help. For $`1/3<p\le p_3`$ the state is entangled, but no number of copies makes it useful.

| Copies | 1 | 2 | 3 | 4 or more |
|---|---|---|---|---|
| Useful for $p$ above | 0.64038… | 0.63255… | 0.61021… | no change |

3. **For general two-qubit states the answer is no, for every number.** Here each side may also use an ancilla qubit in a pure state. Take

```math
\rho=(1-2\varepsilon)|\psi\rangle\langle\psi|+\varepsilon\bigl(|01\rangle\langle01|+|10\rangle\langle10|\bigr),\qquad |\psi\rangle\approx|00\rangle+x\varepsilon|11\rangle ,
```

with $x>1$ close to 1 and $\varepsilon$ small. Every such state is activated by enough copies. The number of copies that it needs grows without limit as $x\to1$. For $\varepsilon=1/100$, two exact examples need 4 and 5 copies. With fewer copies they stay useless, even with ancillas.

So the restriction to maximally mixed marginals is essential. Three is the smallest possible answer, because the Werner state with $p=0.62$ needs three copies.

**Numerical evidence for "yes" (not a proof).** No Bell-diagonal state needed four or more copies.

| Test set | States | Copies tested |
|---|---|---|
| grid, step 0.0025 | 223,872 | 5 |
| grid, step 0.004 | 54,894 | 6 |
| grid, step 0.01 | 3,572 | 7 |
| grid, step 0.02 | 458 | 10 |
| random, weighted to the boundaries | 8,758,519 | 5 to 8 |

**What is not known.** I have no proof that any finite number of copies is enough for all Bell-diagonal states.

**Why this is not a routine limit.** There is no uniform gap to use. If an entangled state has full rank, then $`g_k`$ tends to 1 for long strings. Also, the largest gain of the remaining states tends to 1 near the separable boundary $`q_{\max}=1/2`$. A computer check up to a fixed length therefore cannot settle the question alone.

### Why it matters

Copies are a cheap resource only if few are needed. Joint Hamiltonians on many qubits are hard to build. A "yes" gives a complete and simple test: check three copies, then stop. A "no" gives a noisy Bell pair whose metrological value is invisible to every three-copy experiment. For general two-qubit states such hidden value exists at every level, so the marginals would decide if it can hide.

### How an answer can be checked

**Answer "no".** Submit four rational weights and one string of length at least 4. The program checks everything exactly:

`python3 -I -B verify_proposal.py --candidate FILE`

with `FILE` such as `{"q": ["7/10","1/10","1/10","1/10"], "string": [0,0,4]}`. The string is given by its numbers of $X$, $Y$ and $Z$. The program accepts only if all strings of length 1, 2 and 3 are certified useless and the submitted string is certified useful. It takes strings up to length 16. Longer strings need a larger limit in the code.

**Answer "yes".** Submit a proof for all $q$ and all lengths. A natural form has two parts: an analytic bound for long strings, and an interval or sum-of-squares certificate for the short ones. A program can check the second part. The first part needs expert review.

**Partial results.** These help, but do not settle the question:

- a proof that some finite number of copies is always enough;
- a proof for a face or a line, for example rank-3 states ($`q_Z=0`$) or $`q=(q_I,q_X,r,r)`$;
- a proof that four copies never help when three copies fail.

**What the default run checks.** It runs 31 checks in about one second. It compares the string formula with the definition of $`F_Q`$ on one and two copies, exactly. It certifies the three Werner thresholds and the bound for all longer strings. It certifies the two examples that need 4 and 5 copies, against all $A$, $B$ and all local ancillas. It rejects 13 negative controls. It uses only the Python standard library. One small grid scan is floating point and is marked as numerical. The run does not decide the question.

### Sources

1. G. Tóth, T. Vértesi, P. Horodecki and R. Horodecki, [Activating Hidden Metrological Usefulness](https://doi.org/10.1103/PhysRevLett.125.020402), *Physical Review Letters* **125**, 020402 (2020). Read as the source of [arXiv:1911.02592](https://arxiv.org/abs/1911.02592). It defines the gain, shows activation by copies and ancillas, and gives the one-copy and two-copy limits.
2. R. Trényi, Á. Lukács, P. Horodecki, R. Horodecki, T. Vértesi and G. Tóth, [Activation of metrologically useful genuine multipartite entanglement](https://doi.org/10.1088/1367-2630/ad1e93), *New Journal of Physics* **26**, 023034 (2024). Read in part as the source of [arXiv:2203.05538](https://arxiv.org/abs/2203.05538). It treats many copies, and has a section on the two-qubit isotropic state.
3. R. Horodecki and M. Horodecki, [Information-theoretic aspects of inseparability of mixed states](https://doi.org/10.1103/PhysRevA.54.1838), *Physical Review A* **54**, 1838–1843 (1996). Read in part as [arXiv:quant-ph/9607007](https://arxiv.org/abs/quant-ph/9607007). It gives the tetrahedron of two-qubit states with maximally mixed marginals.

Sources [1] and [2] frame the problem. Neither source states the three-copy question. I found no answer and no bound on the number of copies in the literature (searched 29 December 2026).

### Materials

`proposal.md`, `sources.md` (proofs and literature audit), `duplicate_check.md`, `verify_proposal.py`, `verification_output.txt`. The pinned repository links must be added at submission.

### Tools used

Claude Code (`claude-opus-5-6`) for the literature check, duplicate screening, derivations, numerical search and verifier. The searches use single-threaded C, NumPy, SciPy and mpmath. The verifier uses only the Python 3 standard library.

### AI trajectory

The link to the redacted session trace must be added at submission.

### Contributors

Huai-Ming Yu | Independent researcher | https://github.com/hmyuuu | hmyuuu | proposer

### Confirmation

- [x] The statement is written in my own words (or quotes are marked and attributed), and every source is real.
- [x] I agree that the text of this issue is published under CC BY 4.0. OpenRSI Foundation may archive and redistribute the linked materials at the pinned version, under their own license if they carry one, otherwise text and data under CC BY 4.0 and code under Apache-2.0.

### Credit consent

- [x] I agree to be credited as an author on OpenRSI-Physics follow-up papers according to contribution (each listed contributor has agreed).
- [x] The website may show contributors' names and affiliations.
